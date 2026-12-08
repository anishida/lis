# Native KKT Schur preconditioner

The opt-in preconditioner `-p kkt` is intended for real symmetric
saddle-point systems arising from Lagrange multipliers, constraints
and mixed finite element formulations:

    A = [ K    G^T ]
        [ G    -C  ]

The caller supplies the number of primal unknowns through
`-kkt_primal NP`. Unknowns must be arranged contiguously, with all
primal DOFs first and all multiplier DOFs last. No automatic field
detection is attempted. The default split of zero is invalid for KKT:
the caller must explicitly supply a positive split strictly below n. K and C are assumed symmetric, and the
upper-right block is assumed to be the transpose of the lower-left
block. The upper-right block is checked for valid finite CSR entries
but is not used in the approximation. Modes 0 and 1 ignore off-diagonal
entries of K and C; mode 2 uses the strict lower K and full C. Mode 2 checks numerical symmetry; modes 0 and 1 retain the original
assumption. No mode certifies definiteness, rank or invertibility of the
full system.

For modes 0 and 1 let D = diag(K), S = diag(C + G D^-1 G^T). The implementation
requires strictly positive finite entries of D and S, a nonnegative
diagonal of C, unique finite CSR entries and finite inverse diagonals.

## Options

    -i fgmres -p kkt -kkt_primal 240 -kkt_triangular 0 -scale none
    -i fgmres -p kkt -kkt_primal 240 -kkt_triangular 1 -scale none

Mode 0 (default) applies diag(D,S)^-1.
Mode 1 applies the inverse of the lower triangular approximation

    P = [ D   0 ]
        [ G  -S ]

with an independent transpose implementation. Both modes support
exact in-place application. Mode 1 owns a copy of the lower-left
block G; mode 0 stores only the inverse diagonal. No application
USERDEF callbacks are needed.

Setup costs O(n + nnz(A)) time and O(n) temporary row markers.
Storage is O(n) in mode 0, O(n + nnz(G)) in mode 1. The apply costs
O(n) or O(n + nnz(G)), respectively, and uses no allocations.
The inner apply is serial; this is not a distributed or parallel
Schur solver. There is no guarantee of iteration reduction.

## Compatibility

The initial implementation supports non-MPI, real-double, unscaled,
assembled, unsplit CSR and GMRES, FGMRES, GCRO-DR and FGCRO-DR.
Use `-scale none`; complex, extended-precision, ADDS, FP16 and
nested Hybrid are not supported. CG and MINRES are intentionally unsupported in this initial scope,
including the SPD diagonal variant that could be useful with MINRES. Modes 0 and 1 are diagonal approximations, not primal multigrid or full Schur solvers.

Sequence configuration comparison includes the split and Schur mode.
AUTO rebuilds the owned snapshot after a numerical matrix change.
The existing bounded manual stale-age policy may reuse the old
snapshot coherently: the apply never reads current matrix values.
No in-place numeric update of the snapshot is provided. A change to
the iterative method, field split or mode invalidates cached state.

The built-in type list is extended by one entry and the first USERDEF
numeric ID shifts by one. The solver and preconditioner structs have
new appended fields. Recompile dependent applications, use symbolic
USERDEF registration rather than hard-coded numeric IDs, and do not
mix library and header versions.

## Regression

`test/testcondense_lis.c` exercises both built-in modes on manufactured
regularized and unregularized saddle-point systems. It independently
checks block equations, transpose, aliasing, snapshot ownership,
physical residuals, numerical sequence refresh, option parsing and
invalid split/empty constraint rejection. Additional cases exercise
cached method changes, duplicate/nonfinite CSR entries, unassembled
input, unsupported configurations, empty G and boundary splits.
The existing condensation integration test also covers these KKT cases.
MPI and complex builds
skip these numerical cases.

## Fortran

The same text options are available through the existing Fortran
solver interface. The generated lisf.h header defines
LIS_PRECON_TYPE_KKT (14) and LIS_PRECON_TYPE_USERDEF (15).
The serial real-double test7f regression exercises both KKT modes
and checks the physical residual and selected preconditioner ID.

## Mode 2: SGS primal and full small Schur (experimental)

    -i fgmres -p kkt -kkt_primal NP -kkt_triangular 2 -scale none

For 1–64 multiplier equations, approximate K with the positive definite
symmetric Gauss-Seidel matrix H=(D+L)D^-1(D+L)^T, where L is the strict
lower triangle of K. Define Q=H^-1, applied by two triangular sweeps,
and build the dense Schur S=C+G Q G^T. Factor S by Cholesky (no inverse).
The apply is the full block inverse of [H G^T; G -C]:

    u0 = Q b_primal
    lambda = S^-1 (G u0 - b_multiplier)
    u = u0 - Q G^T lambda

Both transpose and normal callbacks use the same symmetric indefinite
operator. Use a GMRES-family solver, not CG or MINRES. The application
must supply a physically meaningful split. Mode 2 checks symmetry of K,
C and the G/G^T blocks before setup, with local coefficient-relative
tolerance 64*DBL_EPSILON; explicit zeros and missing entries compare as
zero. A mismatch returns LIS_ERR_ILL_ARG. This check is linear in n+nnz(A)
and temporarily uses n+2*nnz(A) extra integer entries beyond row markers.
The dense Schur is checked for finite entries and positive diagonals;
symmetry uses a tolerance of 64*DBL_EPSILON*m after normalizing by
sqrt(S_ii*S_jj). Cholesky pivots are tested relative to the original S_ii,
not the largest entry in S, to avoid rejecting disparate constraint
units. These tests are scale-aware, but extreme FP64 arithmetic can
still break down. Rank-deficient or indefinite Schur fails with
LIS_BREAKDOWN. Nonpositive primal diagonals are still rejected.

Storage is O(n + nnz(L) + nnz(G) + m^2), m=n-NP <=64. Setup costs
O(m*(NP+nnz(L)+nnz(G)) + m^3 + nnz(A)), apply costs
O(NP+nnz(L)+nnz(G)+m^2). No dense primal matrix is formed and no
allocation occurs during apply. The snapshot owns lower K, G, Schur
factor and scratch; do not apply the same instance concurrently.
The existing sequence configuration comparison covers mode 2, and
AUTO rebuilds the snapshot on matrix changes. A request exceeding the
constraint cap returns LIS_ERR_NOT_IMPLEMENTED, not a silent fallback.

This is appropriate for small sets of global MPC or Lagrange constraints
with a large primal problem. Large contact active sets need a scalable
sparse/iterative Schur approximation instead; mode 2 is not intended
for them. No speedup is promised. Existing modes 0 and 1 and their
default behavior are unchanged. No public structure or preconditioner
ID change is introduced.

Regression: testcondense_lis covers mode 2 including exact inverse when
K is diagonal, transpose, in-place apply, snapshot and AUTO refresh.
examples/fea_quickstart/test_kkt_dense.c independently checks a coupled
K, overlapping G, off-diagonal C, rank-deficient Schur rejection,
constraint scales spanning 12 orders of magnitude, and asymmetric
K, G/G^T and C rejection.
