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
but is not used in the approximation; off-diagonal entries of K and C
are also ignored numerically. The implementation does not certify symmetry, definiteness,
rank or invertibility of the full system.

Let D = diag(K), S = diag(C + G D^-1 G^T). The implementation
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
including the SPD diagonal variant that could be useful with MINRES. This is a diagonal
approximation, not a primal multigrid solver or full Schur complement.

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
