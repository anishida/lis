# Inexact Newton with Eisenstat–Walker forcing

Use a dedicated linear solver for corrections J(u) d = -F(u). The application
owns the Newton loop, stopping test and globalization. Call the setter after
configuring the solver and before each linear solve. It sets persistent
RHS-relative L2 convergence and the linear tolerance. Ordinary solves do not
enable this policy automatically.

For each new nonlinear solve or load increment, initialize previous_norm and
previous_eta to zero. At an accepted iterate use the finite positive global
2-norm of F(u). Stop first if the nonlinear convergence criterion is met.
Use the same inputs on all MPI ranks.

```c
/* Once per load increment */
double previous_norm = 0.0, previous_eta = 0.0;

/* Inside the Newton loop, after assembling J and rhs = -F(u) */
double eta;
LIS_INT status, err;
err = lis_solver_set_eisenstat_walker(solver, fnorm, previous_norm,
                                       previous_eta, 1e-8, 0.1, &eta);
if (err) return err;
err = lis_solve_sequence(J, rhs, correction, solver);
if (err) return err;
err = lis_solver_get_status(solver, &status);
if (err || status) return err ? err : status;

/* Check the true linear residual, then apply the application's line search.
   Execute these assignments only after accepting the correction. */
previous_norm = fnorm;
previous_eta = eta;
```

A rejected trial keeps the old pair. After a successful retry with a tighter
tolerance, record the tolerance actually used. Pass two zeros to restart.
The setter does not change the solver or output on error. Use distinct
input and output variables in Fortran. Norms and tolerances use C double.

## Policy

Eisenstat and Walker, *Choosing the Forcing Terms in an Inexact Newton Method*
(1996), choice 2. Require 0 < eta_min <= eta_max < 1. Start at eta_max.
Subsequent steps use 0.9 times the squared ratio of current to previous
nonlinear norms. If 0.9 times the previous eta squared exceeds 0.1, use
that quantity as a lower bound before clamping to [eta_min, eta_max].
An increase in the norm can loosen the tolerance. The driver remains
responsible for stagnation, failed linear solves and load cutbacks.

The target is ||rhs - J d||_2 <= eta ||rhs||_2 even with a warm start.
Use an iterative method supporting LIS_CONV_COND_NRM2_B. Custom convergence
callbacks and solver scaling are rejected. For condensed or externally
scaled systems the solver tests the supplied system. Verify the full
residual after reconstruction before accepting a step and tighten if needed.

For standalone MFAMG a change to the outer tolerance alone leaves the
sequence setup eligible for reuse. Other parameters, matrix generation
and reuse policies still apply. The first change of convergence norm can
invalidate a pre-existing setup.
