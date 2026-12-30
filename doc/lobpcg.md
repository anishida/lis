# Native generalized LOBPCG

The opt-in typed lis_gesolve_lobpcg API computes approximations to
the smallest algebraic eigenvalues of the real symmetric pencil

    A X = B X Lambda,   X^T B X = I.

The caller supplies symmetric A, symmetric positive definite B,
and an initial full-rank block of 1–8 vectors. Both matrices must
be assembled, unscaled, unsplit real-double CSR, with compatible
serial layouts. The implementation is intended for modal analysis
(K,M), including semidefinite stiffness, but does not certify full
matrix symmetry or positive definiteness of the mass matrix.

```c
LIS_SCALAR lambda[3];
LIS_REAL residual[3], physical[3];
LIS_INT iterations, rc;
/* For nonzero modal targets, also request an action-relative gate. */
rc = lis_gesolve_lobpcg_ex(K, M, 3, modes, 300, 1e-10, 1e-8,
                         NULL, NULL, lambda, residual, physical, &iterations);
```

The optional LIS_LOBPCG_PRECON callback receives the improvement
iteration, mode index, borrowed residual and correction vectors,
and application data. It writes the correction without modifying
the residual, matrix, vector metadata or storage ownership.
NULL selects identity. A positive definite correction operator
is normally appropriate; native scalar preconditioner profiles
are not automatically used. Callback errors are returned unchanged.

## Algorithm

First B-orthonormalize the initial block by two-pass modified
Gram-Schmidt and perform Rayleigh-Ritz within it. Each improvement
uses the span of current Ritz vectors X, preconditioned residuals
W and previous search directions P. Dependent correction or
previous-direction columns are dropped using a relative rank
threshold; the initial block must have full rank. The B-inner
product is recomputed during orthogonalization. The small projected
problem is scaled, explicitly symmetrized (the caller guarantees
symmetry of A), and solved with the existing
lis_eigen_projected_solve helper. Select the lowest Ritz values.
The new P consists of the non-X part of the Ritz update, retaining
the locally optimal recurrence. Converged residual columns do not
generate W, but their Ritz vectors remain in the trial block
(no hard locking).

The independent certificate recomputes AX and BX, the Rayleigh
quotients and the physical residuals. It checks B-orthogonality
against 1e-9 and reports the normwise residual

    ||Ax-lambda Bx||_2 /
      ((||A||_inf + |lambda| ||B||_inf) ||x||_2).

If the scale is zero, use the absolute residual. The row-sum norm
scales the certificate even for a zero or nearly zero eigenvalue.
The opt-in lis_gesolve_lobpcg_ex API additionally returns

    rho = ||Ax-lambda Bx||_2 / (||Ax||_2 + |lambda| ||Bx||_2).

A zero denominator uses the absolute residual. A finite positive
physical_tol requires both rho <= physical_tol and the normwise
residual <= tol for success and for skipping a residual correction.
physical_tol=0 disables this second gate, preserving the original
API behavior. The three output arrays must be disjoint; overlapping ranges are rejected. Near exact zero
modes the action-relative denominator can be tiny, so this gate
can be inappropriate; the caller selects it explicitly.

Cancellation in a highly scaled symmetric operator can cause
relative skew in Q^T A Q even with accurate reference vectors.
The projected matrix is symmetrized rather than rejected based on
its relative skew. This does not certify full operator symmetry.

The certificate is not an eigenvalue error bound or proof that
no smaller eigenvalue exists: the input subspace must have adequate
overlap with the wanted eigenspace. Repeated eigenvalues do not
require unique individual eigenvectors.

## Status and memory

LIS_SUCCESS requires every normwise residual <= tol and, when
enabled through the extended API, every action-relative residual
<= physical_tol.
LIS_MAXITER means the improvement budget was exhausted.
LIS_BREAKDOWN covers rank loss of the initial block, invalid mass
energy, nonfinite data or failure of the local projected solve.
A zero budget performs initial orthonormalization, Rayleigh-Ritz
and certification only. Outputs may be partial on failure.
iterations counts completed improvement steps, not the initial
Ritz solve. Result arrays and vectors are caller-owned and required.
Vector storage must be distinct. The caller must not modify the
operator during the solve.

Workspace contains at most 11*nmodes+1 vectors and small dense
arrays. No allocations are introduced inside the new iteration
itself beyond any existing matrix/vector helpers. No new dependency,
scalar eigensolver dispatch change or struct ABI change. MPI,
complex, an indefinite B and extended precision are outside the initial
scope. For buckling see `buckling.md`. No performance guarantee.

The native projected-eigen regression adds a 24-row generalized
tridiagonal pencil with nonidentity mass and analytic eigenvalues,
including a shifted zero mode. It checks three lowest modes,
independent residuals, B-orthogonality, correction callback and
error propagation, zero iteration budget, duplicate vectors,
negative mass, rank deficiency and allocation failure cleanup.

## Fortran interface

The generated `lisf.h` provides `LIS_LOBPCG_MAX_MODES` and
`lis_gesolve_lobpcg` / `lis_gesolve_lobpcg_ex` subroutines.
The ordinary bindings use identity correction. The optional
`lis_gesolve_lobpcg_with_precon` and `lis_gesolve_lobpcg_ex_with_precon`
accept a Fortran subroutine (iteration, mode, residual, correction,
user_data, ierr). Both indices remain zero-based, integer context
is caller-owned and all arguments are by reference. The adapter is
local to the synchronous solve. See the .3f manual pages for signatures.

Both INT32 and INT64 index builds are supported by the native real-double
non-MPI APIs. Vector handles use LIS_VECTOR, not LIS_INTEGER. The callback
must assign ierr explicitly (zero for success); an unset ierr is treated
as LIS_ERR_ILL_ARG. If context is unused, pass a one-element dummy
LIS_INTEGER array. A null context passed by a compatible C caller uses
a local dummy element. Never retain the borrowed handles after return.
