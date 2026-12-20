# Experimental bounded ILUTP and lazy GMRES/FGMRES

This is an opt-in experimental implementation. Existing defaults and
dispatch are preserved if neither per-solver options nor legacy environment
variables are supplied. Prefer the descriptive solver options below.

## Per-solver options (preferred)

For example, after creating a solver:

```c
lis_solver_set_option(
    "-i gmres -p ilut -ilutp 1 -ilutp_budget 10000000 "
    "-ilutp_threads 4 -ilutp_consistent_drop 1 -ilutp_fast 7 "
    "-ilutp_direct_csr 1 -ilutp_arena_target 65536 "
    "-ilutp_drop_l 0.001 -ilutp_drop_u 0.003 -ilutp_store_l 0 "
    "-restart 80 -krylov_lazy 1", solver);
lis_solver_set_num_threads(solver,1);
```

Check the return codes as usual. These are experimental options; the
existing public status `LIS_ERR_ILUTP_BUDGET = 7` is unchanged.

| Option | Value | Explicit default |
|---|---|---|
| `-ilutp_budget` | Unsigned decimal 64-bit retained L+U+D slot count; 0 disables | 0 |
| `-ilutp_threads` | Setup workers 1–8 | 1 |
| `-ilutp_consistent_drop` | 0 or 1 | 0 |
| `-ilutp_fast` | Decimal fast-path bitmask 0–7 (7 selects all) | 0 |
| `-ilutp_direct_csr` | 0 or 1 | 0 |
| `-ilutp_arena_target` | Slots per chunk, 4096–262144 | 4096 |
| `-ilutp_drop_l` | [0,1] or `default` (uniform ILUT drop) | default |
| `-ilutp_drop_u` | [0,1] or `default` (uniform ILUT drop) | default |
| `-ilutp_store_l` | [0,1] or `default` (zero) | default |
| `-krylov_lazy` | 0 eager / 1 lazy CPU and eligible FP64 OpenCL GMRES/FGMRES | 0 if no legacy flag |
| `-opencl_krylov_lazy_max_bytes` | Unsigned decimal 64-bit device V/Z payload cap; 0 unlimited | 0 |

Setting **any** of the nine ILUTP memory options makes the entire ILUTP
memory group solver-local: no legacy values are mixed into it. Provide
a positive budget to activate this group; zero explicitly disables it,
even if other group settings remain stored. A nonzero budget requires
global incomplete FP64 ILUTP (`-p ilut -ilutp 1`) in a non-MPI
real64/int32 CSR build with double solver arithmetic. It requires a positive
`-ilutp_threshold` in (0,1] (existing default 0.5); full LU, symbolic LU,
MD, numeric reuse, RAS, Schur, additive Schwarz, packed/FP16 storage and
composite preconditioners are not supported. Split-drop settings require the
eligible parallel path; `default` clears an explicitly specified split threshold.
The option parser reports invalid values as `LIS_ERR_ILL_ARG`; preconditioner
creation reports valid but unsupported bounded configurations (including
split-drop without an eligible parallel candidate) as `LIS_ERR_NOT_IMPLEMENTED`.
Exceeding the retained-slot cap returns `LIS_ERR_ILUTP_BUDGET`, distinct from
actual allocation failure (`LIS_OUT_OF_MEMORY`).
The separate `-krylov_lazy` option overrides the legacy CPU and eligible OpenCL lazy switches;
the internal sentinel -1 means consult the legacy switch for the chosen solver,
not a valid public option value. Unsupported precision/builds remain eager.
The OpenCL byte cap does not limit host memory or CPU fallback. Explicit
zero means unlimited, unlike legacy `LIS_OPENCL_GMRES_LAZY_MAX_BYTES=0`,
which rejects even V[0]. A positive cap in an unsupported configuration
returns `LIS_ERR_NOT_IMPLEMENTED`. See [OpenCL lazy GMRES/FGMRES](opencl-lazy-gmres.md)
for eligibility, the device V/Z payload limit and diagnostics.

`lis_solver_set_option` updates the current solver incrementally, as for
existing options: values accepted before a later invalid value may remain
applied. Use the complete-profile `lis_solver_set_option_replace` or
`_replace_if_changed` to validate before replacing the active profile.
The new option names and keyword `default` are case-insensitive,
including when passed directly to the internal option parser. Explicit ILUTP memory-group changes invalidate a
retained sequence preconditioner. The new state is appended to the solver
structure without renumbering existing options/parameters or changing prior
field offsets. Rebuild consumers that include the solver struct or depend
on its size; do not mix old headers and the new library.

## Legacy environment compatibility

The historical stage-prefixed variables below are deprecated for new
applications but retained during the transition. A solver with no explicit
ILUTP memory options still observes the legacy ILUTP controls; a solver with
no explicit lazy option still observes the historical CPU lazy controls.
Set environment variables before starting solvers or worker threads; never
modify the process environment concurrently with library calls. For
explicit groups, use `-print out` for diagnostics, rather than the legacy
trace variable. The two groups are independent: an explicit ILUTP group
ignores legacy ILUTP diagnostics, and an explicit `-krylov_lazy` ignores
legacy CPU and device Krylov basis diagnostics. The other, unconfigured group still reads
its legacy settings. Hybrid, extracted RAS (including Schur), and
MFAMG_ILUTP child solvers inherit the ILUTP memory policy and lazy
enable switch; a direct RAS view uses its parent policy directly.
The OpenCL byte cap stays local to the solver whose device basis it
limits; it is not inherited by internal preconditioner children. Deprecation does not remove any legacy
control in this PR.

## Supported initial scope

The parallel candidate supports Linux GNU-compatible and native 64-bit
Windows MinGW-w64/GCC-compatible real-double, 32-bit-index, non-MPI
OpenMP builds, sorted structurally symmetric CSR matrices, up to 262144
columns, and 2–8 setup threads. Windows uses a native exclusive SRW lock
and condition variable (Vista+ APIs) in place of pthreads, with the same
locked wait predicate, wakeup, fail-fast arbitration and acquire/release
row publication. Other Windows toolchains (including MSVC) remain
unsupported. Native Windows applications using the experimental CRT
environment controls must link LIS with the same CRT as the application. The Krylov solve
continues to use a single solver thread. The existing incomplete ILUTP
guard requires `omp_get_max_threads()==1` on entry to the factorization:
use `OMP_NUM_THREADS=1`, or, with the public `lis_solve` API, call
`lis_solver_set_num_threads(solver,1)` to scope and restore the caller's
OpenMP setting. Direct internal `lis_precon_create` callers must establish
the one-thread scope themselves; merely setting the solver override is not
enough. The explicit setup team size is independent of that one-thread
solver scope. Static elimination-tree scheduling
never consumes an unpublished factor row; a needed dynamic column pivot or
unsupported dependency rejects the candidate. A uniform-drop request can
fall back to the serial implementation where supported. Late rejection can
approach the cost of two setups (parallel attempt plus serial retry). Explicit split-drop
requests fail rather than silently switch to uniform dropping.
Each worker owns its deferred arena chains and writes only its assigned
factor rows. After the OpenMP join, the parent attaches every worker's
chains, including those from failed candidates, before any factor can be
published or destroyed. The upstream arena API itself protects attachment
with `omp critical(lis_ilu_arena_chain)` and the allocation registry with
`omp critical(lis_memory_registry)`.

When multiple in-flight workers report errors, the queue selects the
highest observed priority, independently of notification order: allocation
failure, invalid argument, numerical breakdown, other hard errors
(ties: lower numeric code), unsupported/pivot rejection, then slot-limit
rejection. This preserves terminal allocation failures and prevents a
breakdown from being replaced by a serial-pivot fallback. The queue stops
dispatching new work immediately: which rows have started can still vary
with scheduling, so failures in unexecuted rows are not discoverable and
the status is not a deterministic diagnosis of every row in the matrix.
The retained-slot cap and no-publication-on-failure guarantees are unchanged.

- `ILUTP_EXPERIMENTAL_BUDGET`: positive decimal, hard limit on retained
  L+U+D slots (including the diagonal), not a process memory or arena byte
  limit. A budget violation returns `LIS_ERR_ILUTP_BUDGET`; real allocation
  failures still return `LIS_OUT_OF_MEMORY`. Arena slack and
  per-worker scratch (typically about 44 bytes per row per setup thread on LP64)
  are outside this bound. Code 7 is an additive public return status
  (`lis.h` and the generated Fortran `lisf.h`); existing return-code values are unchanged. The solver option state
  is appended as described above. Callers with an exhaustive status
  switch or a hard-coded status table must handle this additional
  nonzero value when opting in; it is not an allocation failure.
- `ILUTP_EXPERIMENTAL_CONSISTENT_DROP=1`: consistent numeric dropping.
- `ILUTP_EXPERIMENTAL_FAST=7`: activates the experimental bitmap / limited
  selection / no-swap fast path.
- `ILUTP_EXPERIMENTAL_THREADS=4`: four setup threads; retain one solver
  thread. Valid range is 1–8.
- `LIS184_DIRECT_CSR=1`: avoid the redundant identity CSR copy for validated
  eligible inputs. CSR type and row bounds are checked before direct access.
- `LIS184_ARENA_TARGET=65536`: preferred factor arena chunk target.
  Decimal integer 4096–262144, default 4096.
- `LIS185_DROP_L`, `LIS185_DROP_U`, `LIS185_STORE_L`: optional split
  lower elimination, upper and lower storage thresholds in [0,1].
- `LIS183_LAZY_FGMRES=1` or `LIS186_LAZY_GMRES=1`: allocate real CPU
  Krylov basis vectors on first use and retain across restart cycles.
  Non-default precision, MPI, complex and OpenCL paths remain eager.
  Only an early termination before a full restart saves basis memory;
  after any full restart all vectors are allocated and retained.
- `LIS_EXPERIMENTAL_TRACE=1`: explicitly enable experimental diagnostics
  (also emitted with `-print out` or `-print all`).

For a bounded request, consistent-drop accepts 0 (disabled) or 1, FAST
accepts a decimal bitmask 0–7, DIRECT_CSR accepts 0 or 1, and invalid
integer/range values return
LIS_ERR_ILL_ARG. THREADS defaults to 1. Parallel setup is selected only
with a budget, CONSISTENT_DROP=1, FAST=7 and THREADS in 2–8, subject to
the eligibility checks above; otherwise uniform dropping uses the serial
path. A split-drop setting without an eligible parallel candidate returns
LIS_ERR_NOT_IMPLEMENTED, including a split request without a budget.
GCC on Linux links pthread automatically with -fopenmp. The Windows
MinGW-w64 path uses native Windows synchronization, with no additional
pthread linkage required for this queue. Native MSYS2 UCRT64 OpenMP CI
must run the regression and the standalone FEA profile without a skip.

Use ordinary GMRES only with a fixed linear preconditioner; use FGMRES when
the preconditioner is variable or nonlinear. There is no universal
guarantee that a given fill budget or restart converges.

## FEA application profile

The existing `examples/fea_quickstart/fea_contact` CLI includes
`contact-bounded-low-memory`, an opt-in application-side profile with
automated ordering, diagonal scaling, a retained-factor budget and
independent physical residual certification. See
[Contact snapshot profiles](../examples/fea_quickstart/CONTACT.md).
The CLI now configures its own solver through the per-solver options above, without modifying the process environment.

## Native regression

`make check` runs the focused `check-ilutp-low-memory` target, with exit
77 treated as a skip on unsupported builds. To run it independently:

```sh
make -C test check-ilutp-low-memory
```

The regression additionally checks live solver isolation in a hostile legacy environment, strict parsing, explicit zero, factor parity, lazy/eager workspace and sequence budget changes.

The internal regression constructs a generated 20×20 2D Laplacian with a limited-fill ILUTP
factorization and also exercises the public `lis_solve` entry point under an
explicit solver-thread override. It checks physical residuals, canonical factor fingerprints
and slot counts for serial/2/4 setup threads, split dropping, eager versus
lazy GMRES/FGMRES, restart cycles, exact budget rejection (LIS_ERR_ILUTP_BUDGET),
invalid settings, all ordered error priority pairs and triples (including
OOM versus budget and breakdown versus pivot rejection), and a
small-diagonal pivot case that requires serial
dynamic pivoting or rejects explicit split dropping. The fallback must
match explicitly selected serial factorization with the same numeric
policy. The zero-valued consistent-drop flag rejects a split request.
The test verifies live workspace ownership via the allocation registry
after a successful native kernel solve and exercises partial-workspace
destruction, including NULL slots. A four-thread arena regression
creates, checks and destroys all 64 distinct chunks. Six interleaved
budget cancellations and successful split-policy builds with 8 workers
(4 if the configured thread limit is lower) check queue progress, exact
slot rejection and factor parity; the Windows CI job explicitly requires
8 workers, a successful public solve, and the bounded FEA profile.

On the local GNU/OpenMP build the Laplacian retained 2752 slots (832
fill-in entries), with identical fingerprints and 16 iterations compared
across serial/2/4 setup threads. Active split thresholds of 0.1 (lower
elimination) and 0.2 (lower storage) retained 2300 slots with equal
fingerprints at 2 and 4 setup threads, and physical relative residual
3.39e-11. A hand-derived 2×2 reference distinguishes elimination dropping
from storage dropping and checks the upper threshold separately.

### Targeted arena sanitizer diagnostic

GCC 14's local libgomp is not recognized by ThreadSanitizer for
`omp critical` synchronization: even a minimal protected counter produced
a race report. A raw TSan run of the full OpenMP regression is therefore
inconclusive. For the actual native arena functions, a diagnostic mode
uses pthread worker lifetimes and annotates the real GNU named-critical
lock acquire/release boundaries. It changes no LIS library code and takes
the real locks. It is not a full scheduler race check or a suppression of
arbitrary races. Compile all native library objects with
`-fsanitize=thread -g -O1 -fopenmp` and archive them into a **static**
instrumented library, then run (adjust include/config/library paths):

```sh
gcc -g -O1 -fsanitize=thread -fopenmp -no-pie \
  -DLIS_TEST_ARENA_TSAN -Iinclude -DHAVE_CONFIG_H -I. \
  test/test_ilutp_low_memory_experimental.c /path/to/tsan/liblis.a \
  -Wl,--wrap=GOMP_critical_name_start \
  -Wl,--wrap=GOMP_critical_name_end -lm -o /tmp/lis_arena_tsan
OMP_NUM_THREADS=1 TSAN_OPTIONS=halt_on_error=1 /tmp/lis_arena_tsan
```

The priority regression directly tests the production arbitration function;
a simultaneous real allocation failure and budget rejection in distinct
in-flight rows is not a fault-injection test of the full scheduler.

The targeted mode passed 50 runs (3200 chunks), alternating concurrent
attachment and attachment only after joining workers. The expanded
standard regression passed ASan/UBSan with leak detection disabled
(the sandbox cannot run LeakSanitizer); chunk release was independently
checked against the LIS allocation registry. Full OpenMP TSan with a
compatible runtime and complete leak checking remain open.

## Evidence and limits

Earlier native prototypes (FP64, 15 real FEA contact systems, 60265 unknowns,
12 distinct input matrices and 15 right-hand sides) achieved:

| Variant | Certified | Average retained fill | Mean peak RSS (wait4) | Mean wall |
| --- | ---: | ---: | ---: | ---: |
| Native Symbolic LU | 15/15 | 4.419x | 307.5 MiB | 3.61 s |
| Optimized incomplete ILUTP + FGMRES | 15/15 | 3.707x | 231.8 MiB | 3.84 s |
| Tighter-budget ILUTP + GMRES lazy, restart 80 | 15/15 | 2.750x | 202.4 MiB | 4.54 s |

The prototypes used application-level graph ordering/scaling and an immutable
on-disk A release/reload lifecycle; that lifecycle is not implemented inside
this change. The historical comparison was across sessions, includes
application-level memory management and case-specific split thresholds, and
excludes the earlier tuning cost. The numbers are not a library-only speed
or memory claim. The restart-80 variant was the sole fully certified policy
among restart 20, 40, 60 and 80 at the selected thresholds and limits.
No raw proprietary matrices, RHS, or solutions are included.

For this port, all native C source/header files used in the manual build
were checked against upstream develop blob hashes before applying changes.
The C/OpenMP build compiled 119 translation units. The same 15 Contact
cases were independently certified with exactly matching retained factor
counts and coefficient/index fingerprints; after adding explicit dispatch
and budget parsing guards, Contact 03, 05 and 11 were repeated successfully.
The expanded internal regression and public solve smoke passed on the local
GNU/OpenMP build. All 15 Contact cases were re-certified after the
parent-only arena attachment change with unchanged factor fingerprints and
slot counts.
These checks are not a full upstream Autotools/CI run. Runtime results need broader CI,
MPI/complex/quad/Windows/OpenCL/OOM qualification before merge or enabling
these options by default. Windows support is experimental; CI must
establish native runtime behavior, not merely successful compilation.
