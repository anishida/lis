# Experimental bounded ILUTP and lazy GMRES/FGMRES

This is an opt-in research implementation. With the environment variables
below unset, existing ILUTP/GMRES defaults and their existing dispatch are
preserved. These variables are experimental, process-wide controls, not a
stable public API or per-solver option contract.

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
  limit. A budget violation returns an error.
- `ILUTP_EXPERIMENTAL_CONSISTENT_DROP=1`: consistent numeric dropping.
- `ILUTP_EXPERIMENTAL_FAST=7`: activates the experimental bitmap / limited
  selection / no-swap fast path.
- `ILUTP_EXPERIMENTAL_THREADS=4`: four setup threads; retain one solver
  thread.
- `LIS184_DIRECT_CSR=1`: avoid the redundant identity CSR copy for validated
  eligible inputs.
- `LIS184_ARENA_TARGET=65536`: preferred factor arena chunk target.
- `LIS185_DROP_L`, `LIS185_DROP_U`, `LIS185_STORE_L`: optional split
  lower elimination, upper and lower storage thresholds in [0,1].
- `LIS183_LAZY_FGMRES=1` or `LIS186_LAZY_GMRES=1`: allocate real CPU
  Krylov basis vectors on first use and retain across restart cycles.
  Non-default precision, MPI, complex and OpenCL paths remain eager.

Use ordinary GMRES only with a fixed linear preconditioner; use FGMRES when
the preconditioner is variable or nonlinear. There is no universal
guarantee that a given fill budget or restart converges.

## Public smoke test

After building a real-double, int32, non-MPI OpenMP LIS, compile and run
the standalone test (adjust include and library paths for the installation):

```sh
cc -std=gnu11 -fopenmp -Iinclude -DHAVE_CONFIG_H -I. \
  test/test_ilutp_low_memory_experimental.c -Lsrc/.libs -llis -lm \
  -o /tmp/test_ilutp_low_memory_experimental
OMP_NUM_THREADS=1 LD_LIBRARY_PATH=src/.libs \
  /tmp/test_ilutp_low_memory_experimental
```

The test constructs a small public tridiagonal matrix, checks independently
computed physical residuals with both eager and opt-in lazy GMRES/FGMRES,
and checks rejection of an insufficient retained-slot budget. It returns 77
on unsupported build modes. This standalone test is not yet incorporated
into the default CI matrix.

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
The public smoke test passed including an insufficient-budget rejection.
These checks are not a full upstream Autotools/CI run. Runtime results need broader CI,
MPI/complex/quad/Windows/OpenCL/OOM qualification before merge or enabling
these options by default.
