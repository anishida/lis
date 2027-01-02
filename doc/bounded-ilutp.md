# GMRES with an incomplete factor of limited size

`lis_solve_bounded_ilutp` solves one unsymmetric system by GMRES, preconditioned with
ILUTP, and never stores more factor entries than the caller allows. It is a fallback
for matrices on which multigrid fails, when memory is limited.

The options it needs exist already (doc/ilutp-low-memory-experimental.md). The function
adds what an application had to write around them:

- a fill-reducing ordering and symmetric diagonal scaling;
- up to four pairs of drop tolerances, the cheapest first. The next one is tried if
  GMRES does not converge, or a smaller one if the factor does not fit;
- the residual of the original system, in long double, as the only criterion;
- one thread for GMRES and a team for the factorization, with the OpenMP settings of
  the caller restored.

## Use

```c
#include "lis_bounded_ilutp.h"

LIS_BOUNDED_ILUTP_REPORT report;
if (lis_bounded_ilutp_supported())
    err = lis_solve_bounded_ilutp(A, b, x, 0, 4, 1000, 1e-8, &report);
if (!err && report.status == LIS_SUCCESS) { /* x is the solution */ }
```

- `max_entries`: entries of L, U and the diagonal; 0 means six times those of A. An
  entry takes 12 bytes. The ordering, a permuted copy of A and up to 81 GMRES vectors
  come on top.
- `LIS_ERR_ILUTP_BUDGET`: the factor does not fit.
- `LIS_ERR_NOT_IMPLEMENTED`: the build or the matrix is not supported, or the
  factorization would need to exchange columns.
- `x` is written only on convergence.
- Nothing is kept between calls.

## Results

Tangents from CalculiX, contact with friction (unsymmetric), and a shell model.
Relative residual 1e-8, limit 6 times the entries of A, 2 threads, one run each.

| matrix | n | factor / A | factorizations | iterations | time |
|---|---|---|---|---|---|
| two blocks | 8304 | 3.5 | 1 | 17 | 0.7 s |
| stack of three plates | 15528 | 3.1 | 1 | 21 | 1.3 s |
| the same, finer | 51843 | 3.7 | 1 | 43 | 7.3 s |
| the same, incompatible modes | 50232 | 1.5 | 1 | 20 | 1.7 s |
| cylinder of four-node shells | 57696 | 1.9 | 2 | 156 | 4.8 s |

With a limit of once the entries of A all five end with `LIS_ERR_ILUTP_BUDGET`, after
0.2 to 2.1 s. Where smoothed-aggregation MFAMG works it is faster.

Supported: serial real FP64 with 32-bit indices, OpenMP, GCC or Clang on Linux or
MinGW-w64, at most 262144 equations.

Regression: `test/testboundedilutp.c`.
