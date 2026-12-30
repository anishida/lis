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

## Optional adaptive tuning

The following three switches are independent and disabled by default.
They may be combined with the other flags. They select existing native
algorithms; no additional library or accelerator selection is required.

- `LIS_ADAPT_MFAMG_FEEDBACK` enables the existing explicit AUTO feedback
  policy for standalone CG/SA-MFAMG (with SPD guaranteed by the caller)
  and FGMRES/SA-MFAMG. It starts with a maximum stale age of 4 and iteration
  budget of 50. Both use an RHS-relative tolerance and a fixed restart
  option so that ordinary history-based restart prediction does not evict
  the feedback hierarchy. CG refreshes only between independent kernel
  calls. Local SA refresh can also be requested with LIS_ADAPT_MFAMG_LOCAL.
  A history-triggered GCRO-DR promotion is suppressed for this profile.
- `LIS_ADAPT_PREDICT` keeps up to two independently certified full-system
  solutions. It tests the most recent and a constant-increment extrapolation
  `x_last + (x_last - x_previous)` against the current full system.
  Accept a candidate only if its residual is at least 10% smaller than the
  better of the caller's guess and a zero start (and the current best
  prediction). If it already meets the full physical tolerance, skip
  all setup. The accepted guess is private until a solve succeeds.
  Nonfinite extrapolation is rejected. Zero RHS skips prediction.
  A changed full CSR pattern, a failed solve or resetting MFAMG metadata
  clears solution history. The caller must keep the physical numbering
  and use separate sessions for unrelated problems, as for other reuse.
  The history owns two vectors and an exact copy of the full CSR pattern;
  at most two more SpMVs for candidate tests plus one for the original
  guess are needed on calls with solution history. Allocation failure of the
  optional prediction buffers skips prediction rather than failing the solve.
  A poor or discontinuous Newton correction need not benefit from this
  policy; the independent residual check prevents a worse initial guess.
- `LIS_ADAPT_ILUTP` adds a native limited-fill pivoted ILUTP option before
  the existing ordinary ILUT fallback. It uses two-sided equilibration,
  column-pivot threshold 0.1 and the existing serial factorization contract
  (one active solver-local OpenMP thread, restored after the call).
  It starts at the balanced profile, with these discrete candidates:

  | Profile | Drop tolerance | Fill rate |
  |---|---:|---:|
  | 0 economy | 0.02 | 3 |
  | 1 balanced | 0.005 | 6 |
  | 2 strong | 0.001 | 12 |

  A slow or unsuccessful attempt selects a stronger profile for subsequent
  solves; one stronger candidate is available as a fallback in the current
  call if iterations remain. Three consecutive easy certified solves
  permit a cheaper profile. The proxy uses iterations per requested
  residual decade, adjusted for a good warm start: easy is at most one
  iteration per decade, slow exceeds twice the requested decades plus
  three iterations. This is a bounded heuristic, not a measured total-time
  optimizer or guarantee that denser factors always converge faster.
  The native ordinary ILUT and unpreconditioned GCRO-DR fallbacks remain.
  A changed working pattern resets the profile to balanced.

With any of these flags, the private sequence entry point charges internal
Krylov retries against the current attempt's remaining iteration allowance.
The first attempt still receives maxiter, and all subsequent attempts share
one additional maxiter. Existing public sequence calls retain their historical
retry behavior. The Adaptive CSR iterations field counts charged kernel
iterations (conservatively charged on a hard kernel error, saturating at
the representable integer limit).

Use `lis_adaptive_get_tuning(session, &tuning)` with a
`lis_adaptive_tuning_report` to inspect the most recent validated call.
prediction_used is 0 for no accepted prediction, 1 for the last solution,
2 for extrapolation. prediction_initial and prediction_residual are full
relative residuals (infinite if not evaluated). mfamg_age is -1 if unused;
mfamg_attempts counts underlying sequence attempts. ilutp_profile is the
last attempted ILUTP profile (-1 if unused), ilutp_next the selected
next profile, and ilutp_attempts counts its attempted profiles. On failure
the reported decisions describe the failed call; the reusable solver and
solution history are retired. The existing report layout is unchanged.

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
and full-system early exits (including zero RHS). The same test exercises
feedback reuse with and without condensation, rejected extrapolation,
full-pattern invalidation, and ILUTP profile transitions and bounded
failure. testmfamgsmoothed additionally checks the private aggregate
budget across feedback refresh/continuation. To time a simple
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


For feedback and prediction on a manufactured three-field SPD grid
(17,496 equations, eight systems, scaling coefficients by 1.01 per
update, linearly changing solution), use

```sh
OMP_NUM_THREADS=2 LIS_BENCH_ADAPTIVE_TUNING=1 ./testmfamgsmoothed
```

All configurations include the existing SPD, history and early-exit flags.
The timing includes driver setup and solve work, excludes construction of
the matrix/RHS, and independently certifies every result at 1e-8. Compare
the three configuration medians. On one CPU run, the default took
276.03 ms (56 iterations), feedback alone 171.94 ms (56 iterations),
and feedback plus prediction 65.29 ms (13 iterations, three solves
skipped entirely). Maximum true relative residual was 8.8e-9.
This deliberately smooth linear sequence illustrates the potential benefit,
not a performance guarantee for real nonlinear FEA or changing contact
constraints. The benchmark does not measure ILUTP tuning.
