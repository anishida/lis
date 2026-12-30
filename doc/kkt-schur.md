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
entries of K and C; mode 2 uses the strict lower K and full C. Mode 3 uses all of K and G and the diagonal of C. Modes 2 and 3
check numerical symmetry; modes 0 and 1 retain the original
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
AUTO rebuilds the owned snapshot after a numerical matrix change (mode 3
can refresh the AMG hierarchy as described below).
The existing bounded manual stale-age policy may reuse the old
snapshot coherently: the apply never reads current matrix values.
Modes 0–2 do not provide an in-place numeric update. A change to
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
C and the G/G^T blocks before setup. Two coefficients agree if they differ by
at most 64*DBL_EPSILON relative to themselves, or 1e-12 relative to the
smaller of the largest entries of their two rows (assembly cancellation
leaves rounding errors in small coefficients); explicit zeros and missing entries compare as
zero. A mismatch returns LIS_ERR_ILL_ARG. This check is linear in n+nnz(A)
and temporarily uses n+2*nnz(A) integer and n real entries beyond row markers.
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

## Mode 3: smoothed aggregation for many constraints (experimental)

    -i fgmres -p kkt -kkt_primal NP -kkt_triangular 3 -mfamg_block_size 3 -scale none

Modes 0 and 1 use only the diagonal of K and mode 2 one Gauss-Seidel sweep, so
their iteration counts grow with the mesh. Mode 3 uses one cycle of the
smoothed aggregation of `-p mfamg` (`mfamg-smoothed-aggregation.md`). The
constraints are relaxed to `G u - W^-1 lambda = g` with the diagonal
`W^-1 = diag(C) + 0.2 diag(G D^-1 G^T)`. Eliminating lambda gives

    (K + G^T W G) u = f + G^T W g,    lambda = W (G u - g)

and the cycle is applied to `K + G^T W G`. If K is positive semidefinite
and W is positive, this matrix is positive definite exactly when
`ker(K) intersect ker(G) = {0}`. K may be singular, but every primal
rigid mode must be constrained and the diagonal of K must remain strictly
positive to define D. An indefinite tangent stiffness (e.g. buckling)
is not covered by this guarantee; setup is not an SPD certificate. The
relaxation is part of the preconditioner only: the solution satisfies the
original constraints to the solver tolerance. Rescaling a constraint does not
change the preconditioner, but it changes the weight of that equation in the
residual norm.

The application has to pass the near-nullspace, normally the six rigid body
modes, with `lis_solver_set_near_nullspace` (or as AMG coarse basis). The
vectors have the length n of the whole system, with zeros for the multipliers
and for prescribed displacements. Set `-mfamg_block_size` or a node map as for
`-p mfamg`; `-mfamg_smoothed_aggregation` selects the prolongator degree
(default here 2) and `-mfamg_sa_fp32` single precision storage.

The preconditioner is symmetric and indefinite: use a GMRES-family solver.
Limits: those of mode 2 except the number of constraints; 32-bit indices; at
most 512 entries per constraint, because a constraint couples all its
unknowns. LIS_ERR_ILL_ARG is returned without modes or for an unsymmetric
matrix, which includes Coulomb friction with sliding, LIS_ERR_NOT_IMPLEMENTED
for longer constraints. Off-diagonal entries of C are ignored in the
preconditioner only.

### Newton sequences: refresh rather than rebuild

Call `lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO)` and
`lis_solve_sequence`. Use `lis_matrix_mark_values_changed(A)` after each
numeric matrix update. With the same matrix identity, CSR structure,
field split and profile, mode 3 recomputes G, W and the augmented primal
operator H using the current coefficients. It can reuse the SA aggregates
and numerical hierarchy storage:

| Option | Effect on a new value generation |
| --- | --- |
| `-mfamg_sa_refresh 0` | Rebuild every time (reference behavior) |
| `-mfamg_sa_refresh 1` (default) | Full numerical SA refresh; reuse the aggregates and level patterns |
| `-mfamg_sa_refresh 2` | Local fine refresh and fixed transfer for sparse changes; otherwise full numeric refresh |

A refresh keeps no stale G or W. The hierarchy is rebuilt when refresh
refuses the new couplings/values, when a basis or node map changes, after
eight successful numeric refreshes, or when the previous positive
iteration count exceeds 1.5 times the initial count plus three.
If the old hierarchy was partly refreshed before refusal, it is
discarded before any new setup. A changed structure, split, or actual
preconditioner setup configuration triggers a new setup; modes 0–2 and
the bounded MANUAL stale-age contract remain unchanged. The local mode
is optional for slowly varying tangents; prefer full refresh for
changing contact. The explicit H pattern is still counted and assembled
on every numeric update, including the fill cap. No GPU or MPI selection,
nonlinear convergence criterion, or complete memory cap is introduced.

The native, explicit FEA AUTO_V5 selector can supply these settings:
`lis_fea_select_profile_v5` (see `lis_solver_options.h` and the
[FEA quickstart](../examples/fea_quickstart/README.md)).
It never infers a multiplier block or selects KKT for sliding Coulomb
contact.

A single constraint with k primal entries can contribute k*k entries to
the augmented block H. To limit fill before allocating the assembled
CSR values and indices, set `-kkt_max_nnz N`. N is the maximum permitted
number of structural entries of H (including explicit zeros), not the
number of contributions or the total memory used by AMG. The default 0
disables this user cap; index and byte-size overflow are always checked.
Exceeding the cap returns LIS_ERR_NOT_IMPLEMENTED without creating the
hierarchy. Changing the cap invalidates a cached sequence preconditioner.

For mixed units, global relative residual alone may hide an excessive
force or constraint residual. After solving, in serial real FP64 C:
```c
LIS_REAL r[2], rhs[2];
int err = lis_solver_compute_kkt_residuals(A, b, x, NP, r, rhs);
```
On success, r[0] and r[1] are the absolute 2-norms of the primal and
multiplier portions of b-A*x; rhs[0] and rhs[1] are the corresponding
RHS norms. Divide by the relevant nonzero RHS norm for a relative
diagnostic; for zero RHS use a physically meaningful absolute tolerance.
Use the original unscaled assembled CSR matrix and vectors. This API
does not change convergence criteria or certify the original nonlinear
contact problem. No Fortran wrapper is added.

Regression: `test/testkkt.c` exercises local and full refresh, changes to G/C,
periodic/degradation rebuild, refusal cleanup and structure/policy changes.
`test/testsolveroptionreplace.c` checks the AUTO_V5 selector and fill-cap
profile replacement.

### Results

Hexahedral meshes, FGMRES(100), relative residual 1e-8, two threads, setup
included. Generated matrices, not taken from an application.

| System | NP | constraints | mode 1 | ILUT 1e-2 | mode 3 |
|---|---|---|---|---|---|
| tied bodies, upper one floating | 45006 | 1587 | not converged | 439 it, 8.6 s | 15 it, 0.49 s |
| same, finer | 147858 | 3675 | | | 16 it, 1.9 s |
| normal contact, both clamped | 45006 | 506 | not converged | 285 it, 5.5 s | 35 it, 0.68 s |
| same, finer | 147858 | 1190 | | | 44 it, 3.7 s |
| 24 point ties, floating | 45006 | 24 | not converged | 849 it, 10.2 s | 14 it, 0.38 s |
| Q1P0 displacement-pressure, nu 0.499 | 27783 | 8000 | not converged | not converged | 59 it, 0.47 s |
| same, nu 0.5 | 46875 | 13824 | not converged | zero pivot | 153 it, 2.1 s |

"Not converged" means 1500 iterations. For the point ties mode 2 takes 1424
iterations and 12.9 s. The incompressible case still depends on the mesh
size: point smoothing does not resolve the volumetric penalty well.

## Bolt preload

A pre-tension section cuts the shank and prescribes the mean displacement between the
two faces: one constraint per bolt with an entry for every node of both faces.

- While the bolt force is prescribed, no constraint is needed: apply the force to
  the two faces.
- When the bolt is locked, eliminate one unknown per bolt and use CG, or keep the
  constraint and use mode 3. Elimination adds a dense block for the nodes of the
  section, which costs little up to some hundred nodes. The multiplier is the bolt
  force, up to the scaling of the constraint.
- Multiply the constraint and its right-hand side by a stiffness, about Young's
  modulus times the element size. With a constraint in units of length, forces and
  gaps are not comparable in the residual norm: mode 3 needed 1225 iterations
  instead of 143 on the first model below.
- The section must hold in the tangential directions, e.g. by using the same
  unknowns on both faces.

Two plates with bolts and penalty contact, quadratic bricks, 1e-8, 2 threads, one run each,
smoothed aggregation in both cases:

| model | entries per constraint | eliminated, CG | mode 3, FGMRES(100) |
|---|---|---|---|
| 6 bolts, n=76359 | 42 | 143 it, 6.8 s | 143 it, 7.9 s |
| 4 bolts, n=232907 | 130 | 235 it, 49.8 s | 175 it, 42.8 s |

Most of the time goes into the contact between the plates, not into the bolts.
