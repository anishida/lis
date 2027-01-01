# Elastic models with element-internal unknowns

Bricks with incompatible modes, and shells expanded to them, have unknowns that belong
to one element only. They hide the nodes from smoothed-aggregation MFAMG.
`lis_sc_solver_session_create_elastic` eliminates them and sets up the solver for the
rest:

1. `lis_sc_lis_find_blocks` finds the unknowns in the matrix.
2. `lis_sc_solver_session_create` eliminates them exactly.
3. `lis_matrix_find_node_groups` joins the two faces of a wall that is one element
   thick. Such a pair is one node with six unknowns.
4. The interpolation basis gets six rigid body modes and, for walls, up to six bending
   modes. Normals and thickness come from the two nodes; the numbering does not matter.
5. The solver is CG with smoothed aggregation and `-conv_cond nrm2_b`.

## Use

```c
lis_sc_solver_session *s = NULL;
lis_sc_elastic_info info;
st = lis_sc_solver_session_create_elastic(A, nodes, xyz, equation_node, dof_class,
                                          "-tol 1e-9", &s, &info);
if (st == LIS_SC_OK && s) {
    st = lis_sc_solver_session_solve(s, b, x, 1e-8);      /* any number of times */
    st = lis_sc_solver_session_refresh(s, A_new);         /* new values, same pattern */
}
lis_sc_solver_session_destroy(s);
```

- `equation_node` and `dof_class` are those of `lis_solver_prepare_amg_rigid_body_basis`.
  Only translations are accepted. What the internal unknowns have there does not matter.
- `s == NULL` with `LIS_SC_OK` means that the matrix has no such unknowns: solve it
  directly.
- An unsymmetric matrix, as with friction, needs another solver:
  `"-i fgmres -restart 60"`.
- The tolerance of `lis_sc_solver_session_solve` refers to the full system.
- `lis_sc_solver_session_refresh` keeps the geometry. After large displacements or
  with new contacts, which change the pattern, create a new session.

## Buckling and frequencies

`lis_gesolve_buckling_condensed` takes the full matrices K and G and a session made
from K. Here the elimination is only the preconditioner: G may have any entries for the
internal unknowns, and the factors are those of the full problem. Otherwise it is
`lis_gesolve_buckling` (doc/buckling.md).

```c
err = lis_gesolve_buckling_condensed(K, G, 4, x, s, 300, 1e-4, factor, residual, &iter);
lis_solver_get_status(lis_sc_solver_session_get_solver(s), &status);
```

## Results

Matrices from CalculiX, 2 threads, one run each, setup included. The cylinders have
radius 500, length 1000, four-node shells (S4), which CalculiX expands to one layer of
bricks with incompatible modes. The contact model is a stack of three plates with
friction, bricks with incompatible modes, unsymmetric. "Direct" means the full matrix
with the same MFAMG options, rigid body modes and node size 3.

| model | n | left | direct | condensed |
|---|---|---|---|---|
| buckling, t=10, 4 modes, 1e-4 | 57696 | 23136 | not converged, 1000 it, 54.6 s | 15 it, 1.3 s |
| buckling, t=5 | 153760 | 61600 | stopped after 90 s | 23 it, 4.5 s |
| frequencies, t=10 | 57696 | 23136 | 254 it, 15.3 s | 12 it, 1.1 s |
| contact with friction, 1e-8 | 50232 | 15492 | 82 it, 1.6 s | 32 it, 0.5 s |

The buckling factors 74.5029, 75.2213 (t=10) and 12.7159, 12.9885 (t=5) are the same
as with a sparse direct factorization and ARPACK on the full matrices.

Requirements: serial real FP64, 32-bit indices. Complex and MPI builds
return `LIS_SC_UNSUPPORTED`.

Regression: `test/testcondensedelasticity.c`.
