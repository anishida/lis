# Native restarted flexible block GMRES

The typed lis_solve_block_fgmres API solves multiple real systems with
a common nonsymmetric operator. It does not change scalar GMRES,
FGMRES, solver structures or preconditioner IDs.

```c
LIS_INT directions, batches;
LIS_REAL residuals[3];
LIS_INT rc = lis_solve_block_fgmres(A, 3, b, x, 200, 30, 1e-10,
                                    NULL, NULL, &directions, &batches,
                                    residuals);
```

The optional LIS_BLOCK_FGMRES_PRECON callback receives a global
zero-based direction index, a borrowed input vector v, a borrowed
output vector z and application data. It writes z=M_j^-1 v without
changing v, the matrix, vector metadata or storage ownership.
The borrowed v is a live Arnoldi basis vector and must be treated
as read-only; the API does not make a defensive copy.
NULL selects identity preconditioning. A callback may vary between
directions; its error code is propagated unchanged. Native scalar
preconditioner profiles are not automatically used by this API.

## Method

The residual block is orthogonalized by two-pass modified
Gram-Schmidt. Dependent columns are represented in the existing
basis, not discarded as right-hand sides. Arnoldi processes the
current frontier with lis_matvec_block and appends independent
directions; the frontier can shrink. Flexible search vectors Z are
stored separately from the orthonormal basis V. The projected
relation is A Z = V H up to orthogonalization error.

A column-pivoted Givens QR solves the common rectangular least-squares
problem for all active right-hand sides. A numerical rank-deficient
projected problem uses a basic solution with free components zero,
not a minimum-norm pseudoinverse. Relative rank thresholds are
64 times binary64 machine epsilon (times projected width for QR).
QR rank detection is relative to the largest projected column norm,
not individually column-equilibrated; extreme scaling differences
can cause early rank truncation. This may limit convergence, but
physical certification still governs success.
After each restart cycle, residuals are independently recomputed
from the physical operator; already-converged columns are skipped in
the next cycle. No recursive or projected residual is used to
certify success.

## Status, bounds and memory

1–8 RHS, restart from nrhs to 64 directions, and a nonnegative total
direction budget. The budget counts completed Arnoldi directions,
not block batches or residual verification matvecs.
block_matvecs counts successful Arnoldi batch matvec calls only.
Each direction generates at most one new basis vector.
The workspace contains up to 2*restart+3*nrhs vectors plus bounded
dense projected arrays. Setup allocates all vectors before iteration.
CSR block matvec currently uses scalar fallback; no fused kernel or
performance improvement is claimed.

LIS_SUCCESS requires every physical relative residual <= tol.
Zero RHS uses absolute residual. LIS_MAXITER means the direction
budget was exhausted without certification. LIS_BREAKDOWN covers
nonfinite arithmetic or a rank-zero projected problem.
Error codes from callbacks or vector/matrix operations are propagated.
On failure solutions may contain the most recently completed update;
diagnostics describe completed work and the most recent certification.

Initial x must be initialized. RHS data are read-only and may be
dependent; solution vectors must not overlap RHS or each other.
Diagnostic output arguments are required and residuals has nrhs entries.
A zero budget only certifies the initial iterate.

Initial support is assembled unscaled unsplit real-double CSR in
non-MPI builds. No requirement of symmetry or SPD; the caller
provides a suitable linear system and fixed operator for the solve.
No external dependency and no existing struct ABI change.

The native regression covers nonsymmetric systems, actual multi-column
Arnoldi batches, direction-dependent preconditioning, dependent and
zero RHS, exact warm starts, width one, callback errors, rank-zero
breakdown, budget and alias guards, and allocation failure cleanup.

## Fortran

For identity preconditioning, use the generated lisf.h interface:

```fortran
call lis_solve_block_fgmres(A, nrhs, b, x, max_directions, restart, tol, &
                            directions, block_matvecs, relative_residual, ierr)
```

For a flexible preconditioner, declare an external subroutine and use:

```fortran
call lis_solve_block_fgmres_with_precon(A, nrhs, b, x, &
     max_directions, restart, tol, precon, user_data, directions, &
     block_matvecs, relative_residual, ierr)
```

The callback signature is subroutine precon(direction,v,z,user_data,ierr).
Use LIS_INTEGER direction, user_data(*) and ierr, and LIS_VECTOR v,z.
Direction is zero-based. The callback may update its caller-owned integer
context array, which must contain at least one element. It must set ierr
and write z without modifying v or retaining/destroying either borrowed
handle. The adapter preserves native errors and uses per-call state, not
global callback state. See the corresponding .3f manual pages.

## Experimental resident OpenCL identity path

For real-double serial CSR, explicitly set `LIS_OPENCL=1 LIS_OPENCL_BLOCK_SPMM=1 LIS_OPENCL_BLOCK_FGMRES=1` (FP64). The initial resident trial handles identity preconditioning and full-rank blocks of 2–8 RHS, multiple bounded restart cycles, using existing device block CSR SpMM, Gram and AXPY. Guarded Cholesky QR2 normalizes each block; two block orthogonalization passes and explicit Gram checks reject loss of rank/orthogonality. The native pivoted Givens projected least-squares code is reused. Identity permits Z=V; only small Gram/coefficient blocks cross the device boundary within each cycle; candidate X and independently recomputed original CSR residual cross at restart boundaries. Device basis allocations and private X are reused. No callback is invoked by the resident trial. A candidate is published only after independent original CSR residual checks of every RHS and successful cleanup. Unsupported cases, arbitrary callbacks, rank loss, stagnation, mixed convergence or exhausted direction budget or a rejected device trial use the existing native CPU algorithm from the unchanged initial iterate. Zero-budget and exact warm-start behavior remain unchanged. The trial is speculative; failed device directions do not change public CPU diagnostics. No physical GPU speed claim.

A rejected resident trial disables the shared block device workspace for the rest of that solve, including ordinary staged block SpMM. This conservative policy avoids retrying a possibly failed runtime but can reduce acceleration even when the rejection was numerical rather than a device error. The next independent solve starts with a fresh workspace.

## Internal fixed-diagonal resident extension

The existing callback-based solver also recognizes the exact internal named callback lis_bfg_diag_precon declared in lis_solver.h, with a compatible, immutable vector of finite nonzero inverse diagonal entries as user_data. This is an exported experimental compatibility helper, not a stable solver-selection API or a change to the meaning of NULL. It reuses the established block-diagonal kernel, stores physical Z separately from V, and updates X with Z. Device allocation estimate includes all additional Z and diagonal storage. If the speculative device attempt fails, the same native callback performs the diagonal operation on CPU. Arbitrary user callbacks are never substituted. Invalid or aliased inverse diagonals are rejected. CI checks actual resident diagonal applications, original residuals, disabled OpenCL CPU execution and invalid/alias guards. No arbitrary device callback or general ILU/FSAI block preconditioner yet.


## Bounded inverse-pencil inner preconditioning

`lis_eigen_block_inverse_pencil` keeps its unpreconditioned inner Block
FGMRES policy. `lis_eigen_block_inverse_pencil_ex` accepts an explicit
borrowed Block FGMRES callback and context. Each inner solve restarts
its direction numbering. A callback error or exhausted inner budget
leaves caller Ritz outputs untouched. The outer independent physical
residual and K-orthogonality requirements are unchanged. An initial shortage
of positive reciprocal Ritz values skips certification and continues the
shifted iteration within the original outer budget. A shortage at the
outer limit returns `LIS_BREAKDOWN` without publishing outputs. Exactly
symmetric canonical CSR is required; the function does not silently
symmetrize assembled inputs. The six outer vector blocks are limited to
128 MiB (349,525 rows at width 8), excluding the inner solver workspace.
A preconditioner can improve convergence but is not a general guarantee
for poorly conditioned finite-element matrices. No physical GPU speed claim.
