# Experimental bounded ILUTP and lazy GMRES/FGMRES

This is an opt-in research implementation. With the environment variables
below unset, existing ILUTP/GMRES defaults and their existing dispatch are
preserved. These variables are experimental, process-wide controls, not a
stable public API or per-solver option contract. Set them before starting any
solver or worker and never call setenv/unsetenv concurrently with a solve.
A supported public interface requires per-solver options and descriptive
names; the current stage-prefixed names are research-only.

## Supported initial scope

The parallel candidate is limited to Linux GNU-compatible real-double,
32-bit-index, non-MPI OpenMP builds, sorted structurally symmetric CSR
matrices, up to 262144 columns, and 2–8 setup threads. The Krylov solve
continues to use a single solver thread. Static elimination-tree scheduling
never consumes an unpublished factor row; a needed dynamic column pivot or
unsupported dependency rejects the candidate. A uniform-drop request can
fall back to the serial implementation where supported. Explicit split-drop
requests fail rather than silently switch to uniform dropping.

- `ILUTP_EXPERIMENTAL_BUDGET`: positive decimal, hard limit on retained
  L+U+D slots (including the diagonal), not a process memory or arena byte
  limit. A budget violation returns LIS_OUT_OF_MEMORY. Arena slack and
  per-worker scratch (typically about 44 bytes per row per setup thread on LP64)
  are outside this bound.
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
GCC on Linux links pthread automatically with -fopenmp; other
compiler/toolchain combinations require CI qualification.

Use ordinary GMRES only with a fixed linear preconditioner; use FGMRES when
the preconditioner is variable or nonlinear. There is no universal
guarantee that a given fill budget or restart converges.

## Native regression

`make check` runs the focused `check-ilutp-low-memory` target, with exit
77 treated as a skip on unsupported builds. To run it independently:

```sh
make -C test check-ilutp-low-memory
```

The test constructs a public 20×20 2D Laplacian with a limited-fill ILUTP
factorization. It checks physical residuals, canonical factor fingerprints
and slot counts for serial/2/4 setup threads, split dropping, eager versus
lazy GMRES/FGMRES, restart cycles, exact budget rejection (LIS_OUT_OF_MEMORY),
invalid settings, and a small-diagonal pivot case that requires serial
dynamic pivoting or rejects explicit split dropping. The zero-valued
consistent-drop flag is tested against the enabled policy. On the local
GNU/OpenMP build the Laplacian retained 2752 slots (832 fill-in entries),
with identical fingerprints and 16 iterations in the compared variants.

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
The replacement public regression passed on the local GNU/OpenMP build.
These checks are not a full upstream Autotools/CI run. Runtime results need broader CI,
MPI/complex/quad/Windows/OpenCL/OOM qualification before merge or enabling
these options by default.
