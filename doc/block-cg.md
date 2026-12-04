# Native block conjugate gradient (CG)

This typed, opt-in API solves several systems with the same real SPD
operator. It does not change the existing scalar CG solver, solver
options, preconditioner IDs or solver structure.

```c
LIS_INT block_steps, scalar_steps[3], rc;
LIS_REAL relative_residual[3];
rc = lis_solve_block_cg(A, 3, b, x, 200, 1e-10,
                       &block_steps, scalar_steps, relative_residual);
```

Here b and x are arrays of three LIS_VECTOR handles. The initial x
vectors must be initialized by the application (zero or a warm start).
The right-hand sides are read-only and can be repeated or dependent;
solution storage must not overlap any RHS or other solution.
All diagnostics are required; the last two arrays have nrhs entries.
The width is bounded by LIS_BLOCK_CG_MAX_RHS (16).
The initial implementation uses no preconditioner.

## Algorithm

With R=B-AX and P=R, define G=R^T R and H=P^T A P. Each block step
solves H Alpha=G and updates X+=P Alpha, R-=AP Alpha.
For continued full-rank iteration, solve G Beta=R_new^T R_new and
form P_new=R_new+P Beta. Small dense systems are solved using
Cholesky, with relative pivot and symmetry checks. No explicit
matrix inverse is formed. A relative threshold of 64 times double
machine epsilon times block width detects numerical rank loss.
Gram matrices are not column-equilibrated: very differently scaled
RHS may trigger the bounded scalar fallback earlier than necessary.
This is a robustness policy, not a guarantee of block acceleration.
Residual norms use a scaled sum of squares; the recurrence still uses
ordinary FP64 dot products. At extreme scales those products can
underflow or overflow, resulting in a numerical breakdown rather than
false success. Rescale the problem if necessary.

If the residual block loses rank or any column reaches its recursive
tolerance, the algorithm certifies every physical residual and
finishes unconverged columns independently using the same recurrence
at width one. It does not implement dynamic block deflation or
locking; scalar fallback is deliberate and bounded. Duplicate RHS
may therefore result in zero full block steps.

The API calls lis_matvec_block for shared Krylov updates and physical
residuals. CSR currently uses its scalar matvec fallback, so this
does not claim a fused CSR kernel or a speedup. Workspace is three
vectors per RHS and bounded small dense matrices on the stack.
No dynamic allocation occurs in the recurrence itself.

## Status and budget

LIS_SUCCESS means each recomputed physical residual meets tol:
||b-Ax||/||b|| for a nonzero RHS, ||Ax|| for a zero RHS.
LIS_MAXITER means at least one column did not meet tol within its
budget. LIS_BREAKDOWN means a numerical failure (e.g. negative
curvature in scalar recovery); invalid arguments and allocation
failures retain the corresponding LIS error code. This API returns
the final iterative status directly, rather than via LIS_SOLVER.
A failure can leave partially computed solutions.

block_steps counts completed shared Krylov steps; scalar_steps[j]
counts additional completed scalar steps. Their sum never exceeds
maxiter per RHS. Residual certification matvecs are not Krylov steps
and do not count toward maxiter. A zero budget checks only the
initial solution. Diagnostic arrays are initialized after argument
validation; on an early numerical or allocation error not all
residuals may have been computed (infinity indicates unavailable).

## Scope

Real-double, non-MPI, assembled, unscaled and unsplit CSR only.
The caller guarantees symmetry and positive definiteness of A;
small projected systems are checked, not the full matrix.
No modifications of A or b are intended. The caller must not
change the matrix or vectors while solving. OpenMP follows existing
matvec/vector kernels. No new dependency or ABI struct change.

## Tests

The block-matvec regression also exercises the native Block CG API:
three independent RHS with actual block steps, dependent RHS with
scalar recovery, zero RHS, exact warm start, width one, alias and
argument rejection, zero and one-step budgets, negative curvature,
physical residual certification with a tiny RHS, and fail-closed
Gram underflow at a positive iteration budget. OOM-enabled builds inject
failures into every observed workspace allocation.

## Fortran

Using the generated lisf.h header and initialized LIS_VECTOR handle arrays:

```fortran
call lis_solve_block_cg(A, nrhs, b, x, maxiter, tol, &
                        block_steps, scalar_steps, relative_residual, ierr)
```

Use LIS_INTEGER for counts, ierr and scalar_steps, and LIS_REAL for tol
and residuals. The wrapper converts handles using bounded stack arrays;
no extra dynamic allocation is needed. The return status and diagnostic
contract are identical to the native C API. See lis_solve_block_cg(3f).
