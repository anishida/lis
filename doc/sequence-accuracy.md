# Residual restarts and backward error in sequence solves

Two options of `lis_solve_sequence()` for ill-conditioned systems, such as thin
walls in bending. Both are off by default and do not change a solve that reaches
its tolerance.

## `-sequence_residual_restarts N`

CG updates its residual by recursion. After many iterations it can drift away from
`b-A*x`: the solver stops, but the residual that `lis_solve_sequence()` computes
from `A`, `b` and `x` misses the tolerance, although `x` can still be improved.

With `N>0` the solver starts again from the true residual, with the same
preconditioner, at most `N` times:

- only after `LIS_MAXITER` or `LIS_BREAKDOWN`, and only while the last pass
  reduced the residual by two digits or more;
- all passes together stay within `-maxiter`; `iter` in the solver is their sum;
- a pass that did not reduce the residual is undone.

Restarts are counted in `attempts` and `retries` of `LIS_SEQUENCE_DIAGNOSTICS`.
They come before the recovery that `lis_solve_sequence()` already does, which
rebuilds a preconditioner kept from an earlier solve.

A beam in bending, n=1000, rigid translation as the solution, `-i cg
-conv_cond nrm2_b -tol 1e-13`, one thread:

| preconditioner | off | on |
|---|---|---|
| jacobi | 6.4e-13 after 50803 iterations, not converged | 9.8e-14 after 50805 |
| ssor | 2.9e-13 after 13880 iterations, not converged | 4.8e-14 after 13881 |

## `-sequence_backward_error E`

If `||A||*||x||` is much larger than `||b||`, no `x` in double precision may give
the requested relative residual. With `E>0` a solve that missed its tolerance is
also accepted if

    ||b-A*x|| / (||A||*||x|| + ||b||) <= E

in the infinity norm: `x` is then the exact solution of a system whose
coefficients differ by a relative `E` at most. Values near 1e-14 mean that
iterating further does not help. The status is `LIS_SUCCESS`; the solver and
`true_relative_residual` still report the relative residual, which is above the
tolerance. A small backward error does not bound the error of `x` on an
ill-conditioned system, so a caller that also needs a small residual must check
`true_relative_residual`.

A thin cylinder of quadratic bricks from CalculiX, radius to thickness 100,
n=15887, CG with smoothed-aggregation MFAMG, `-conv_cond nrm2_b -tol 1e-10
-maxiter 600`, 2 threads:

| options | iterations | relative residual | status |
|---|---|---|---|
| none | 196 | 8.4e-7 | not converged |
| `-sequence_residual_restarts 50` | 342 | 1.00007e-10 | not converged |
| the same with `-sequence_backward_error 1e-14` | 340 | 1.004e-10 | converged |

The check costs one matrix-vector product and one matrix norm, only after a solve
that missed its tolerance.

## When they apply

Unscaled real double CSR matrices, the same matrix for the operator and the
preconditioner, CG, BiCGSTAB, (F)GMRES and (F)GCRO-DR with `nrm2_r` or `nrm2_b`,
the default refresh policy, and no null space, convergence callback or monitor.
Otherwise the options have no effect. `lis_solve()` ignores them.

## A good initial guess

With `-initx_zeros false`, `-conv_cond nrm2_r` (the default) asks for `tol` times
the residual of the initial guess. If the guess is already good, that can be
below what double precision allows, and the solve fails. `-conv_cond nrm2_b` asks
for `tol` times `||b||`. Use it for warm starts whose accuracy must not depend on
the guess.

Regression: `test/testsequencerestart.c`.
