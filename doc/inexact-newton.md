# Inexact Newton with Eisenstat–Walker forcing

Use a dedicated linear solver for corrections J(u) d = -F(u). The application
owns the Newton loop, stopping test and globalization. Call the setter after
configuring the solver and before each linear solve. It sets a persistent
RHS-relative L2 convergence test and the linear tolerance. Ordinary solves do
not enable this policy automatically.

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
err = lis_vector_set_all(0.0, correction);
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
Solvers that implement LIS_CONV_COND_NRM2_B use it. These now include GMRES,
FGMRES, GCRO-DR and FGCRO-DR in the default precision, so a good initial guess
saves iterations with them too. MINRES, TFQMR, Jacobi, Gauss-Seidel and SOR
implement only LIS_CONV_COND_NRM2_R. They use it with a zero initial guess (the default),
where both tests are the same. With `-initx_zeros false` the setter returns
LIS_ERR_NOT_IMPLEMENTED for them.

lis_solve_sequence keeps the supplied x whenever its residual is smaller than
||rhs||, whatever `-initx_zeros` says. NRM2_B is not affected. NRM2_R is then
relative to that smaller residual, so the solve is stricter than requested,
never looser. From a nearly exact x the target can be below rounding error and
the solver runs to its iteration limit. For the solvers limited to NRM2_R zero
the correction before each call, as above.

Select the solver and the initial guess before calling the setter, and call it
again after changing either. Custom convergence callbacks and solver scaling
are rejected. For condensed or externally scaled systems the solver tests the
supplied system. Verify the full residual after reconstruction before accepting
a step and tighten if needed.

## Avoiding an unnecessarily accurate last step

Near the solution choice 2 can ask for more accuracy than the nonlinear
stopping test needs. With an absolute target tau for ||F||, the driver can
raise the lower bound for the current step (Kelley, 1995):

```c
double lower = fmax(1e-8, fmin(0.1, 0.5 * tau / fnorm));
err = lis_solver_set_eisenstat_walker(solver, fnorm, previous_norm,
                                       previous_eta, lower, 0.1, &eta);
```

If the first attempt of lis_solve_sequence fails and reusable state from an
earlier call exists, it is discarded and the solve continues from the last x.
The retry aims at the residual norm requested at the start of the call, not at
a further reduction by the whole tolerance. With a convergence callback the
tolerance is passed on unchanged.

## With an FEA profile

The profiles of lis_fea_select_profile hold fixed options and do not enable
forcing: the tolerance needs ||F|| of the current step, which only the
application knows. Set the options of the profile once and call the setter
before every linear solve. `test/testfeanewton.c` is a complete example with
LIS_FEA_PROFILE_AUTO_V4, load increments, step halving and the lower bound
above. It takes the mesh, increments, load and tolerances as arguments:

```sh
test/testfeanewton 60 24 24 3 3e-3 1e-6
```

Bars of bricks with a strain-dependent shear modulus, three increments,
Newton tolerance 1e-6, two OpenMP threads:

| Unknowns | Linear tolerance | Newton steps | CG iterations | Linear solves | Total |
|---|---|---|---|---|---|
| 35547 | 1e-6 | 10 | 78 | 1.34 s | 2.57 s |
| 35547 | 1e-4 | 10 | 56 | 1.21 s | 2.45 s |
| 35547 | forcing | 11 | 32 | 1.13 s | 2.45 s |
| 114375 | 1e-6 | 10 | 115 | 5.23 s | 9.37 s |
| 114375 | 1e-4 | 10 | 83 | 4.48 s | 8.64 s |
| 114375 | forcing | 11 | 48 | 4.05 s | 8.55 s |

Forcing more than halves the iterations against 1e-6, but the MFAMG refresh
and the assembly of every step remain, and there can be one step more. It gains
little over a well chosen fixed tolerance. Contact was not measured.

## Preconditioner reuse

In lis_solve_sequence a change to the outer tolerance alone keeps the setup of
the built-in preconditioners. Hybrid and user-defined preconditioners are
rebuilt, because their setup may depend on it. Other parameters, matrix
generation and reuse policies still apply. The first change of convergence
norm can invalidate a pre-existing setup.

The iteration budget of lis_solver_set_sequence_mfamg_adaptive does not scale
with the forcing term. Choose it for the tightest tolerance expected, or a
small eta can trigger a rebuild of a hierarchy that is still good.
