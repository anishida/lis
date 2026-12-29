# Adaptive CSR sequences

This opt-in C driver runs after lis_initialize and before lis_finalize.
It owns its solvers and a private copy of the operator. Existing solver
defaults are unchanged. Use assembled, unscaled, unsplit real double CSR
with 32-bit indices, no MPI, distinct default-precision vectors and finite
entries. The Schur detector expects rows with sorted, unique columns.
Use one session per sequence and do not call it concurrently.

```c
#include "lis_adaptive.h"

lis_adaptive_session *session = NULL;
lis_adaptive_report report;
int flags = LIS_ADAPT_HISTORY | LIS_ADAPT_ORDER | LIS_ADAPT_FIRST_TOUCH;
LIS_INT err = lis_adaptive_create(flags, &session);
if (err) return err;

/* Repeat for each new A, b and initial x. */
err = lis_adaptive_solve(session, A, b, x, 1e-9, 300, &report);

lis_adaptive_destroy(session);
return err;
```

The return code includes numerical failures. On success the driver has checked
the original full system in double precision after undoing the permutation
and reconstructing eliminated unknowns. The criterion is ||b - Ax||₂ / ||b||₂,
or the absolute residual for zero RHS. Failed solves leave x unchanged.
A call can do several solves. The iteration cap applies separately to each
method, and LIS sequence recovery can also run internally.

## Method and parameter selection

- Set LIS_ADAPT_SPD only when every operator is known to be symmetric positive
  definite. This enables Jacobi-preconditioned CG as the first choice.
  General systems start with FGMRES. Breakdown, exhausted iterations or a
  failed residual check allow a different method from zero. The general
  alternatives are unpreconditioned FGMRES and GCRO-DR. Each is selected
  at most once per operator attempt. API errors propagate immediately.
- LIS_ADAPT_HISTORY keeps the last certified strategy in memory for matching
  CSR patterns. After an FGMRES solve of at least 12 iterations it tries
  GCRO-DR to recycle across RHS changes. The restart length is estimated
  from the previous iteration count plus one third, bounded to 16 through 64.
  A changed pattern resets this prediction. Use separate sessions for
  unrelated problems with identical patterns. No profile is saved to disk.
- LIS_ADAPT_MIXED computes three damped Jacobi corrections with row-normalized
  binary16 coefficients and float arithmetic, accepting the guess only when
  its double-precision residual decreases. A missing diagonal, overflow or
  nonfinite result skips the correction. Krylov iterations remain FP64.
  With history enabled, the driver estimates time saved from the change in
  log residual assuming geometric convergence. If the measured overhead
  exceeds the estimate, the next four calls skip this stage before retrying.
  Inspect mixed_accepted and mixed_skipped. Initial and mixed residuals refer
  to the working system and are infinite when not evaluated.

## Matrix layout and parallel work

- LIS_ADAPT_ORDER reverses a degree-ordered breadth-first traversal. For
  unsymmetric rows it follows outgoing edges. The row and column permutation
  is used only if it reduces the sum of absolute row-column distances.
  The driver caches the permutation and coefficient gather map.
- LIS_ADAPT_FIRST_TOUCH initializes CSR column indices, values and gather
  indices by static OpenMP row partitions. This relies on OS first-touch
  placement. Bind threads appropriately, for example with OMP_PLACES=cores
  and OMP_PROC_BIND=spread. No platform-specific page binding is forced.
  first_touch_threads reports the initializing team size.
- LIS_ADAPT_OFFLOAD requires LIS_ADAPT_MIXED. With OpenMP 4.5 or later,
  at least two threads, 512 rows and an available default target, a
  nonblocking target region handles the first three quarters of the rows
  while CPU tasks handle the rest. A task wait precedes each buffer swap.
  Only the Jacobi sweeps use this split. Data transfers occur per sweep.
  Build with the compiler's target flags and appropriate runtime. Without
  a target the CPU handles all rows. device_rows counts rows executed on
  a device per sweep and is zero for host execution.
- LIS_ADAPT_CONDENSE discovers no-fill internal blocks of 1 to 16 equations.
  It skips elimination when at most 1/512 of the rows would be removed.
  Identical input reuses the plan, changed coefficients trigger numerical
  refactorization and a different pattern triggers rediscovery. Unsupported
  patterns and singular internal blocks use the original system. A numerical
  failure of the reduced solve or full residual check allows one full-system
  retry. full_retry records that path. eliminated refers to the final operator.

## Validation and timing

Run testadaptive for the permuted SPD and general sequence tests, bounded
failure checks and a changing singular internal block. To time a simple
permuted tridiagonal problem use

```sh
OMP_NUM_THREADS=2 OMP_PROC_BIND=spread LIS_BENCH_ADAPTIVE=1 ./testadaptive
```

For each flag set sum six consecutive solve times and take the median
of five sequences. This includes driver setup and updates. Compare costs
on the target workload. On one CPU run with 20,011 equations all 90 solves
met 1e-9. Flags 1, 77 and 127 took 25.6, 26.3 and 33.0 ms respectively.
The full configuration sometimes reduced CG iterations from 41 to 38,
but overhead outweighed that saving. Only two rows were eligible for
elimination, so condensation was skipped. No accelerator was present.
