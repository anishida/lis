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
A call can do several solves. The first may use maxiter iterations. All
fallbacks together, including the retry of the full system, get the same number
again. A guess that already meets the tolerance is returned without a solve,
with solver 0 in the report. With the optional LIS_ADAPT_EARLY_EXIT flag,
this check can bypass setup entirely, as described below.

## Method and parameter selection

- Set LIS_ADAPT_SPD only when every operator is known to be symmetric positive
  definite. The methods are tried in this order, from zero after a failure:

  | methods | with LIS_ADAPT_SPD | general |
  |---|---|---|
  | after lis_adaptive_set_mfamg | CG, MFAMG | FGMRES, MFAMG |
  | then | CG, Jacobi | |
  | then | FGMRES, ILUT | FGMRES, ILUT |
  | last | GCRO-DR | GCRO-DR |

  Each is selected at most once per operator attempt. If a preconditioner
  refuses the matrix, the next method follows. Lack of memory is returned.
- Use lis_adaptive_set_mfamg for finite elements. It takes the modes of
  smoothed aggregation (for solids the six rigid body modes) and optional node
  labels on the full system. The driver restricts them to the unknowns left by
  condensation and applies its permutation. The hierarchy is refreshed when
  only values change, see mfamg-smoothed-aggregation.md.

```c
/* z[0..5]: rigid body modes, zero in constrained rows */
err = lis_adaptive_set_mfamg(session, 6, z, 3, NULL);
```

- LIS_ADAPT_MFAMG_LOCAL opts in to localized numeric refresh of the
  smoothed-aggregation hierarchy (`-mfamg_sa_refresh 2`). It is useful for
  local stiffness changes on a fixed pattern (e.g. changes in a small
  plastic or contact region). The existing SA updater can fall back to a
  global refresh or rebuild. The flag has no effect without MFAMG and does
  not modify the residual target or choose a device.
- LIS_ADAPT_EARLY_EXIT checks the supplied nonzero guess on the original
  full FP64 CSR operator before condensation, permutation, mixed correction
  or preconditioner setup. A guess meeting the same full-system tolerance
  returns immediately, unchanged, with zero solver, precon, attempts,
  iterations, eliminated and reordered in the report. relative_residual
  contains the certified residual; initial_residual and mixed_residual
  remain infinite because no working system was formed. Zero RHS with an
  all-zero guess exits directly; ordinary zero starts with nonzero RHS
  skip the extra matrix-vector product. A rejected nonzero guess adds one
  full-system residual check before the normal path. An early success does
  not update the previously cached strategy or operator.

- LIS_ADAPT_HISTORY keeps the last certified strategy in memory for matching
  CSR patterns. After an FGMRES solve of at least 12 iterations it tries
  GCRO-DR to recycle across RHS changes. The restart length is estimated
  from the previous iteration count plus one third, bounded to 16 through 64.
  The preconditioner stays the same.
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
failure checks, a changing singular internal block, local MFAMG updates
and full-system early exits (including zero RHS). To time a simple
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
