# Adaptive MFAMG sequence reuse

Applications solving related nonlinear finite element systems can
opt in to bounded reuse of the existing MFAMG hierarchy through a
typed configuration API:

```c
lis_solver_set_option("-i fgmres -p mfamg -scale none -tol 1e-10", solver);
/* Supply the application interpolation basis as for ordinary MFAMG. */
lis_solver_set_amg_coarse_basis(solver, nmodes, modes);
lis_solver_set_sequence_policy(solver, LIS_SEQUENCE_POLICY_AUTO);
lis_solver_set_sequence_mfamg_adaptive(solver, 2, 40);
/* Repeatedly update A, mark its values changed, and solve. */
lis_solve_sequence(A, b, x, solver);
```

The two arguments are the maximum stale-hierarchy age and the
iteration budget. Both must be positive, or both zero to disable.
Changing this policy invalidates the cached preconditioner; the
existing manual age setting is independent.

A compatible, value-only change may reuse the hierarchy for at most
the specified number of solves. The finest MFAMG level borrows the
current matrix; coarse matrices, interpolation and smoother data can
remain stale. This is not an immutable copy of the full hierarchy.
Structural changes, configuration changes and age exhaustion rebuild
the preconditioner; age exhaustion requests full aggregation rather
than an in-place numerical refresh.

The sequence manager uses its existing independent physical residual
certificate. If a stale solve exceeds the iteration budget, fails
numerically or has an unacceptable physical residual, it discards
the hierarchy and performs at most one recovery solve with a fresh
hierarchy. The budget is a rebuild trigger, not a hard iteration
limit or a new stopping criterion. A fresh solve is not repeated
solely because it exceeds the budget. The existing warm-start logic
is retained: the current iterate is reused only if its independently
computed initial residual is finite and smaller than the zero-guess
residual (or already zero). A nonfinite or poor iterate causes a zero
initial guess, including on recovery. API errors are returned unchanged;
final iterative status remains available from lis_solver_get_status.
The adaptive acceptance gate always uses ||b-Ax||_2/||b||_2 (absolute
||b-Ax||_2 for a zero RHS), regardless of the kernel's -conv_cond.
A kernel success with a physical residual above the requested tolerance
cannot be accepted as successful by this policy.

The existing sequence diagnostics report attempts, retries and
recovery rebuilds. Age-limit rebuilds are visible through the age
reset and current matrix generations, not counted as recovery retries.
Use lis_solver_get_sequence_precon_age to observe the reuse.

Initial scope: AUTO sequence solves on the same real-double serial,
unscaled CSR operator and preconditioning matrix, standalone MFAMG
and FGMRES, with default convergence (no monitor or custom convergence
callback), no exact nullspace projection and no setup-only solve.
MPI, complex, paired matrices, MANUAL policy, other solvers and
other preconditioners are rejected while the policy is enabled.
Normal MFAMG and other sequence configurations are unchanged when
disabled. Existing MFAMG basis and coarsening requirements still
apply. The added fields extend LIS_SOLVER_STRUCT; rebuild applications
and library together. No new dependency or performance guarantee.

The native regression checks a 32-row chain sequence, the ages
0,1,2,0, a strict budget that triggers a single retry only on a stale
solve, independent physical residuals, unchanged structure generations,
invalid configuration, poor and nonfinite initial iterates with
initial-residual kernel normalization, and disabling the policy.

## Fortran

The Fortran interface uses the same solver and vector handles as other
Lis subroutines, with ierr appended:

```fortran
call lis_solver_set_amg_coarse_basis(solver, nmodes, modes, ierr)
call lis_solver_set_sequence_policy(solver, LIS_SEQUENCE_POLICY_AUTO, ierr)
call lis_solver_set_sequence_mfamg_adaptive(solver, 2, 40, ierr)
call lis_matrix_mark_values_changed(A, ierr)
call lis_solve_sequence(A, b, x, solver, ierr)
call lis_solver_get_sequence_precon_age(solver, age, ierr)
```

Use the appropriate LIS_INTEGER and LIS_VECTOR types, check every
return code, and check the final iterative status. The basis setter
owns copies. The native Fortran test exercises invalid configuration,
ages 0,1,2,0 and independent physical residuals.
