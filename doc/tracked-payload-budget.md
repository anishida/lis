# Process-local tracked allocation payload budget

`lis_memory_set_payload_limit(bytes)` places an opt-in ceiling on requested payload bytes for the global tracked LIS allocation registry. Existing allocations and pending reservations count; a tracked realloc reserves the new payload while the old block is live. A rejected request returns NULL via existing OOM paths. Set limits at quiescent points. Zero disables the ceiling; a nonzero limit below existing reservations is rejected without changing the prior limit. Query via `lis_memory_get_payload_stats(&reserved,&peak,&limit,&rejections)`; peak includes reservations even if raw allocation subsequently fails. Stats are process-local (per MPI rank), not attributed to a session.

This deliberately excludes application-owned buffers, raw/untracked allocations, the registry/hash and allocator overhead, MPI/device allocations, and process RSS. It does NOT guarantee all LIS allocation paths recover cleanly from OOM: the limit is experimental and must be validated for each solver/preconditioner combination. OpenMP registry locking protects the accounting with the same threading contract as the existing allocator. Do not initialize/finalize or alter limits concurrently with solver work. Finalization resets accounting with the registry. Existing disabled-limit allocation semantics are retained apart from overflow rejection and accounting overhead.

## Allocator contention benchmark

The additional reservation/release critical sections may affect all OpenMP
users even when the limit is disabled. Compare the same standalone
`test/bench_tracked_allocator.c` linked against two matching OpenMP builds:
the unmodified base and the candidate. Keep compiler, optimization, affinity,
allocator and hardware identical; use separate installed prefixes. Example:

```sh
cc -O2 -fopenmp -DLIS_USE_INSTALLED_CONFIG \
   -I"$PREFIX/include" test/bench_tracked_allocator.c \
   "$PREFIX/lib/liblis.a" -lm -o bench-allocator
for t in 1 2 4 8; do
    OMP_DYNAMIC=FALSE OMP_NUM_THREADS=$t OMP_PROC_BIND=close ./bench-allocator 100000
done
```

Record actual worker counts, seven samples, median allocation/free pairs per
second and min/max times. Use multiple independent process runs and alternate
base/candidate order; compare matching worker counts. This microbenchmark
alternates malloc/calloc and frees immediately, so it measures contention
rather than solver throughput or long-lived allocation pressure. Supplement it
with timed representative CCX workloads. No measured overhead is claimed yet.

The registry uses one matching reservation for every tracked malloc/calloc entry; tracked realloc reserves the replacement and releases the previous payload. Bulk matrix work-storage frees already execute inside `lis_memory_registry`. All release paths use a checked locked helper. If an impossible accounting underflow occurs, the budget is disabled and the telemetry/configuration APIs fail with `LIS_ERR_ILL_ARG` until finalization; ordinary allocation proceeds rather than failing every request or publishing a false count. The OOM regression checks both assembled and unassembled matrix destruction against the original tracked byte and entry counts.
