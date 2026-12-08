# Balanced near-nullspace correction

This optional mode extends the existing generic near-nullspace
correction without adding a new preconditioner ID. For real SPD A,
positive diagonal Jacobi inverse M^-1 and a full-rank basis Z, define

    E = Z^T A Z
    Q = Z E^-1 Z^T
    B = (I-Q A) M^-1 (I-A Q) + Q

Then B is symmetric positive definite and B A Z = Z in exact
arithmetic. The application is responsible for the SPD assumption;
the implementation checks the actual Jacobi inverse diagonal and
the coarse matrix, not the definiteness or symmetry of all of A.

## Usage

```c
lis_solver_set_option("-i cg -p jacobi -scale none -tol 1e-10", solver);
lis_solver_set_near_nullspace(solver, nmodes, modes);
lis_solver_set_near_nullspace_balanced(solver, LIS_TRUE);
lis_solve(A, b, x, solver);
```

All API return codes and final iterative status should be checked.
Use LIS_FALSE to restore the existing one-sided correction.
The typed setting persists across text option replacement and sequence
reset; clearing the basis while enabled makes subsequent solves invalid
until a new basis is supplied or balanced mode is disabled.

The solver owns copies of the input basis. Setup normalizes each
mode, computes AZ and E using the existing block matvec, and
factorizes the symmetric coarse matrix by Cholesky. A relative pivot
threshold of 64 * DBL_EPSILON * nmodes times the largest absolute
coarse entry rejects numerical rank deficiency. For normalized basis
vectors the coarse skew and positive Cholesky pivots also use an
operator-scale roundoff floor of 16 * DBL_EPSILON * sqrt(nrows)
times the maximum absolute CSR row sum of A. This avoids rejecting
small positive coarse energies merely because AZ contains cancellation,
while rejecting energies at the physical operator's roundoff floor.
Ill-conditioned or nearly dependent bases should be cleaned by the caller.

Apply uses the existing workspace, two small coarse triangular
solves, one Jacobi application and stored AZ for the second
projection. There is no extra full matrix matvec per application.
The real adjoint dispatcher uses the same symmetric action.
No allocations are introduced per application. The coarse state is
rebuilt on every solve (including sequence solves), and direct
application rejects matrix identity/generation changes. Call
lis_matrix_mark_values_changed after in-place numerical edits.
A stale positive Jacobi diagonal allowed by existing sequence policy
remains SPD, but may be less effective.

Initial support is non-MPI, real-double, unscaled assembled CSR with
CG or FGMRES, Jacobi, and a nonempty near-nullspace basis. Exact
nullspace projection, ADDS, FP16, complex and extended precision
are excluded. Symmetry and SPD are application contracts, not
certificates of the physical operator. No convergence or performance
improvement is guaranteed. The solver struct gains one field;
rebuild library and applications together. USERDEF IDs are unchanged.

The native regression covers two nonorthogonal modes, BAZ=Z,
bilinear symmetry, positive energy, forward/adjoint and in-place
agreement, stale generation rejection, rank-deficient basis,
CG and FGMRES physical residuals, disabling the new mode, and a
weakly coupled two-mode low-energy fixture with a separate coarse skew
rejection check.

## Fortran

```fortran
call lis_solver_set_near_nullspace(solver, nmodes, modes, ierr)
call lis_solver_set_near_nullspace_balanced(solver, LIS_TRUE, ierr)
call lis_solve(A, b, x, solver, ierr)
```

Use initialized LIS_VECTOR handles in modes, and check each ierr and
the final iterative status. The solver copies the basis. LIS_FALSE
disables balanced correction. The native Fortran test exercises the
configuration, invalid flag rejection, physical residual and disable.
