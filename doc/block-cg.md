# Several right-hand sides for one matrix

## With multigrid: lis_solve_sequence_block

Load cases, such as weight, pressure, temperature and wind on a pipe, share the
stiffness matrix. This call solves them together, with the options, the
near-nullspace and the persistent preconditioner of `lis_solve_sequence`:

```c
LIS_INT iterations, status;
LIS_REAL residual[6];
lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 "
                      "-mfamg_smoothed_aggregation 2 -tol 1e-8", solver);
lis_solver_set_near_nullspace(solver, 6, modes);
err = lis_solve_sequence_block(A, 6, b, x, solver, &iterations, residual);
lis_solver_get_status(solver, &status);
```

`x` holds the initial guesses; one that is worse than zero is replaced by zero. Every
column has to reach `||b-Ax|| <= tol*||b||`, or `||Ax|| <= tol` for b=0,
whatever `-conv_cond` says. The residuals are computed from A. As with `lis_solve`,
the return value reports errors and the solver status convergence. `iterations`
is the largest count of any column.

The block method needs CG, MFAMG with smoothed aggregation, unscaled real FP64 CSR
in one process, 32-bit indices and the default refresh policy. The matrix must be
symmetric positive definite. Other settings are solved one after another with
`lis_solve_sequence`, so the call may always be used; the tolerance then has the
meaning set by `-conv_cond`. More than 16 columns are solved in groups of up to 16, including a possible one-column tail. The
block method runs on the CPU, also with OpenCL enabled.

It is the breakdown-free block CG of Ji and Li (BIT 57, 2017): search directions
are orthogonalized in every step and dependent ones are dropped. Equal, zero and
linearly dependent right-hand sides or very different load magnitudes need no
special care. Each load is normalized by a power of two to avoid overflow or
underflow in its squared norm. The block solver rejects overlapping external
solution storage, and a group containing non-finite loads reports numerical
breakdown and non-finite residuals instead of changing its solutions. OpenMP
reductions use the actual team size, including dynamically reduced teams.
The gain comes from one pass over the matrix and the hierarchy for
all columns; with multigrid the iteration count hardly falls. Vectors are
stored for 2, 4, 8, 12 or 16 columns, so 5 or 6 cost nearly as much as 8. Memory: 5
vectors per column, and 4 in the precision of the cycle.

Generated cylinders of 20-node bricks, degree 2, six rigid body modes, 1e-8,
`-projected_maxiter 0`, 2 threads, one run each. Different loads (pressure, weight,
lateral, thermal, torsion and variations); times include one setup and are compared
with one call of `lis_solve_sequence` per load, which reuses the hierarchy.

| model | loads | one by one | together |
|---|---|---|---|
| R/t 1, 6 elements through the wall, n=41472 | 4 | 121 it, 2.0 s | 31 it, 1.1 s |
| | 12 | 353 it, 4.9 s | 30 it, 1.9 s |
| R/t 50, 2 elements, n=67584 | 2 | 250 it, 4.5 s | 121 it, 3.6 s |
| | 4 | 383 it, 9.2 s | 130 it, 4.2 s |
| | 8 | 867 it, 17.4 s | 137 it, 7.4 s |
| | 12 | 1267 it, 28.5 s | 135 it, 10.1 s |
| R/t 50, 1 element, n=96768 | 6 | 673 it, 14.3 s | 116 it, 8.1 s |

"One by one" counts the iterations of all loads. A thermal load of a long, slender
pipe stopped near 1e-7 in both ways (7.5e-8 and up to 2.1e-7), the limit of
its conditioning.

Regression: `test/testsequenceblock.c`.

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

## Optional resident OpenCL trial

With `LIS_OPENCL=1`, `LIS_OPENCL_BLOCK_SPMM=1` and
`LIS_OPENCL_BLOCK_CG=1`, eligible real FP64 CG/diagonal PCG systems may
first run a speculative full-rank device trial. A finite recursive
residual reaching `tol` triggers an independent original-CSR physical
certificate. If it misses, another certificate is attempted at half
that recursive threshold or at the last available trial step. Only a
physical residual at or below the original `tol` for every RHS permits
publication. Numerical rank loss, invalid arithmetic or device failure
still abort the private trial. No trial iterate is published on failure;
the native CPU recurrence starts from the original iterate with its full
budget. Consequently total work may exceed `maxiter`, and the reported
steps exclude discarded trial work. Rejection also disables staged block
SpMM for the remaining lifetime of this solve-local device workspace.
A subsequent independent solve starts fresh. The option is not a speed
guarantee.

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

## Fixed positive diagonal Block PCG (experimental C API)

```c
rc = lis_solve_block_pcg_diag(A, nrhs, b, x, invdiag,
                             maxiter, tol, &block_steps,
                             scalar_steps, relative_residual);
```

All existing Block CG layout, alias, budget and physical-residual
contracts apply. invdiag is a borrowed vector of finite, strictly
positive entries, compatible with A, and must not overlap solutions.
It must remain constant throughout the solve. For Jacobi, supply
1/A_ii after verifying finite positive diagonal entries. The API does
not infer SPD or alter A, b, or invdiag. No new persistent solver fields,
matrix copy, or extra per-RHS workspace are required.

With Z=M^-1 R and P=Z, the block Gram matrix is G=R^T Z.
The weighted residual Gram is checked for asymmetry before averaging
its off-diagonal pairs; the symmetric result is used consistently on
both sides of the small projected solves. The step solves (P^T A P) Alpha=G. The update uses
P_new=Z_new+P (G_old^-1 G_new). Rank loss and physical-residual
certification reuse the same bounded width-one PCG recovery. The
preconditioner is fixed; this is not flexible CG or support for arbitrary
ILUTP/MFAMG callbacks. SPD of the operator remains the caller's duty.
The existing unpreconditioned API passes no inverse diagonal internally.

For DOF-group scaling, assign the same positive inverse weight to each
row belonging to a physical class. This is equivalent in exact
arithmetic to CG on the congruence D A D, D=sqrt(M^-1), without
forming that matrix. The reported residual and solution stay in the
original physical coordinates. The optional helper and manufactured
regression live in examples/fea_quickstart. The example uses a
classwise maximum diagonal; this is a heuristic and not a universal
choice for shells, beams or mixed fields. Zero or negative diagonals
and indefinite KKT systems are outside its scope.

See lis_solve_block_pcg_diag(3) for the installed C API manual page.
This initial addition is C-only, with the same real-double non-MPI
CSR restrictions as native Block CG. Fortran wrappers, general fixed
SPD operators, MPI and measured large-mesh speedups are not included.
