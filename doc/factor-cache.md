# Factor cache for matrix sequences (opt-in)

In a Newton analysis with contact, matrix states come back: contact opens,
closes and opens again. The matrix of the previous iteration may be far away
while one from several iterations ago is almost identical. The cache keeps a few
complete ILUTP factorizations and uses the closest one as preconditioner.

```c
#include "lis_factor_cache.h"

LIS_FACTOR_CACHE cache = NULL;
LIS_FACTOR_CACHE_REPORT report;
lis_factor_cache_create("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 "
    "-ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1 -ilutp_full_limit 60000000 -maxiter 100",
    2, 1e-8, &cache);
err = lis_factor_cache_solve(cache, A, b, x, &report);  /* every Newton system */
lis_factor_cache_destroy(cache);
```

## Policy

1. The stored factorization with the fewest rows whose absolute sum changed by
   more than 50% is selected.
2. The outcome of the most similar earlier attempt decides whether to try it.
   A change smaller than every failure so far is always tried.
3. The attempt is a GMRES without restart. After 20 iterations it is abandoned
   if finishing is predicted to cost more than a new factorization, and after
   150 iterations in any case.
4. Otherwise the matrix is factorized into a free slot, or into the least used
   one. The first factorization is normally kept as the reference.

The policy only decides what is tried. Every accepted solution satisfies
`||b-Ax||/||b|| <= tolerance`, computed from the caller's data. On failure `x` is
unchanged and an error code is returned.

Decisions use measured times. `lis_factor_cache_set_factor_iterations()` replaces
them by an iteration count, which makes runs reproducible.

## Cost and limits

- Memory: `slots` factorizations, up to 150 vectors of length n during an
  attempt. Two slots were enough in the measurement below.
- `A` may be a new object with another pattern in every call; freeing the old one
  is safe. The same object and pattern allow a cheaper numerical factorization.
- The column indices of a row have to be unique but may be in any order. For
  unsorted ones, which `lis_matrix_assemble()` leaves as they are, the cache
  works on a sorted copy that stays in memory.
- Symbolic ILUTP needs a structurally symmetric pattern: store explicit zeros
  where only one of `a_ij` and `a_ji` is present, for example with friction.
- `lis_factor_cache_create()` rejects unsupported combinations of options, such
  as `-ilutp_reuse` without `-ilutp_md`.
- `x` is output only. Only `-p ilut` configurations are accepted.
- Real FP64, int32, no MPI. The ILUTP factorization and its application are serial.
- If no matrix state comes back, abandoned attempts make the sequence slower.

## Measurement

One CalculiX contact model, 15 successive Newton systems, about 60,000 equations, four
core laptop, one run each, solve phase only:

| Configuration | Total |
|---|---:|
| symbolic ILUTP, numerical refactorization of every system | 53.1 s |
| factor cache, 2 slots | 37.2 s |

All 15 solutions were certified at 1e-8. Two systems were 3 to 4 s slower because
of abandoned attempts. In a simulation with the same systems in random order the
cache was about 6% slower than refactorizing, so the gain depends on states that
return in a favourable order. This is one model and not a general claim.
