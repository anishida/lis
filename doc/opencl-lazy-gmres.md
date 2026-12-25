# Experimental lazy FP64 OpenCL GMRES/FGMRES basis

Use the same solver-local option on CPU and compatible OpenCL builds:

```c
lis_solver_set_option("-i fgmres -scale none -restart 80 "
                      "-krylov_lazy 1 -opencl_krylov_lazy_max_bytes 0 "
                      "-print out", solver);
```

As before, enable resident OpenCL separately (`LIS_OPENCL=1
LIS_OPENCL_GMRES=1`). The solver option does not select a device or
force GPU execution. `-krylov_lazy 0` explicitly selects eager
allocation; `1` selects lazy allocation for both real FP64 CPU
GMRES/FGMRES and the eligible scalar resident OpenCL trial.
The internal default sentinel -1 (not an accepted input value)
preserves legacy backend-specific environment controls.

The options are scoped to the solver, including complete-profile
replacement and comparison. Explicit `-krylov_lazy` overrides all
legacy CPU and OpenCL lazy switches, limit and basis trace settings.
The optional device limit can also be supplied independently; in that
case the lazy sentinel continues to consult the legacy enable switch,
but the explicit limit and output policy take precedence.

For effective restart capacity m and n rows, the eager trial allocates
(2m+1) device vectors (V[0..m], Z[0..m-1]). The lazy trial starts with V[0],
then creates Z[j] and V[j+1] immediately before Arnoldi step j. Allocated
slots remain live across restart cycles and are freed on every exit.
If the trial converges before the first full restart, after k steps the
basis payload is (2k+1)*n*8 bytes instead of (2m+1)*n*8. If it fills a
restart, the peak basis payload is unchanged. Allocation overhead may
increase; no speedup is promised.

Optional `-opencl_krylov_lazy_max_bytes` is a strictly parsed unsigned
decimal byte limit on **V/Z payload only**. Default 0 means unlimited.
A positive limit requires a compatible non-MPI, real FP64/int32,
single-device OpenCL CSR GMRES/FGMRES build, no scaling or ADDS, lazy
allocation and an eligible resident preconditioner (none/Jacobi/ILU/ILUT,
or FGMRES with MFAMG/MFAMG_ILUTP). Unsupported positive-limit
configurations return `LIS_ERR_NOT_IMPLEMENTED`. Invalid or overflowing
option values return `LIS_ERR_ILL_ARG`. Runtime unavailability and an
ineligible speculative trial may still fall back to the CPU.
If automatic precision selection chooses a non-FP64 resident path with a
positive limit, it falls back to CPU instead of ignoring the limit.

The byte cap applies only to the requesting solver's device V/Z basis.
It is not propagated to preconditioner child solvers and is **not
enforced on the CPU**, including CPU fallback; host lazy allocation
continues to follow `-krylov_lazy`. This is not a limit on total device
memory or a query for free VRAM: matrix buffers,
preconditioners, work vectors, runtime overhead and host Krylov workspace
are excluded. Allocation and kernel failures still reject the device
trial; the existing CPU fallback starts from the original host guess,
not necessarily zero. A cap or allocation failure after some GPU
iterations therefore discards their work and repeats the solve on CPU.
Lazy mode does not silently reduce the restart capacity to fit the cap.
Host x is not published until independent original-CSR certification
succeeds.

For explicit policy, `-print out` or `-print all` reports the
basis allocation summary (vector counts, bytes, effective capacity,
acceptance and allocation/limit rejection). Ordinary scalar resident
iteration history is kept privately until certification and published
only when accepted, with the final entry set to the independently
certified residual. A rejected trial leaves the host guess and history
untouched, then CPU computes its own residual history. `-print mem`
retains the existing CPU path. Full-solve adaptive FSAI/multi candidates
fall back to CPU when output or a positive explicit cap is requested.
The ordinary device policy and history pointer are passed locally to
the trial, never retained in an OpenCL context or recycled snapshot.
Only full-solve adaptive timing choices include the effective basis
allocation/trace policy in their bounded cache keys. Factor/action-only
preconditioner timing keys remain unaffected.

Legacy controls remain compatible when no explicit policy is supplied:
`LIS_OPENCL_GMRES_LAZY=1` enables lazy mode, and
`LIS_OPENCL_GMRES_LAZY_MAX_BYTES` limits the V/Z payload. Unlike the new
solver option, the historical environment value 0 rejects even V[0].
An invalid legacy cap rejects the eligible trial; unset means unlimited.
`LIS_OPENCL_GMRES_BASIS_TRACE=1` enables eager/lazy summaries, and
legacy verbose/GMRES trace still reports lazy summaries. These environment
controls are deprecated for new applications; do not mutate them while
solvers are running. For legacy-only solvers, the former print
eligibility and CPU workspace behavior of OpenCL builds are unchanged.

The change applies to the shared non-recycling scalar FP64 kernel
(including eligible resident preconditioners). FP32/mixed precision,
MPI, multi-device, block Krylov and recycling/snapshot paths have their
own allocation policies and are not changed. The new fields are appended
to the public solver struct without changing preceding offsets; rebuild
consumers using the struct or its size with matching headers and library.

Regression: `test/test_opencl_lazy.c` checks strict limit parsing,
idempotent allocation, a mock CL_MEM_OBJECT_ALLOCATION_FAILURE, real
device early convergence/restarts, rejection after partial growth and
a fault-injected driver allocation failure with release tracking.
`test_opencl_cg --lazy-basis` checks public solver certification with
none/Jacobi/ILU/ILUT/MFAMG, and correct CPU fallback on a zero basis limit.
CI asserts accepted lazy-basis summaries for all ten public solves,
qualifies eager and lazy native ISAI separately, exercises CGS2, batched
updates, fused AXPY/NRM2 and norm reuse, and verifies that GCRO-DR/FGCRO-DR
ignore the lazy payload limit and retain eager allocation. The driver
allocation fault is injected only in the test translation unit, directly
at the V/Z allocation seam, so unrelated scratch buffers cannot shift it.
The private regression also reuses the same device context across
explicit and legacy trials, verifying that rejected trials leave
history and the original guess untouched. The policy-only test checks
effective timing key equivalence, inequality and capacity rejection.
CI uses the software OpenCL runtime (PoCL), not a physical GPU.

The unified-policy regression (`test_opencl_cg --unified-lazy`) checks
opposite settings in live solver objects, strict parsing, atomic profile
replacement, unlimited explicit zero, positive-limit rejection, CPU
fallback and certified residual history. PoCL CI also proves eager/lazy
device allocations and suppression of the legacy trace when explicit
`-print none` is selected.
