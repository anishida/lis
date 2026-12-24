# Smoothed-aggregation MFAMG (opt-in)

```text
-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2
```

`-mfamg_smoothed_aggregation` is `0` (default, the existing hierarchy) or the
degree, 1 to 4, of a fourth-kind Chebyshev smoother. It replaces the MFAMG
hierarchy with smoothed aggregation:

- `mfamg_block_size` gives the unknowns of one mesh node, 3 for solids. If it
  does not divide the matrix size, single unknowns are used.
- The near-nullspace (or AMG basis) vectors are the interpolation basis. For
  elasticity pass the six rigid body modes; three translations also work but
  converge more slowly.
- Nodes are aggregated over strong couplings, the piecewise basis is smoothed
  with one block-Jacobi step, and coarse operators are Galerkin products. A
  row without neighbours is left to the smoother.
- The smoother has equal pre- and post-smoothing, so the cycle is symmetric
  and may be used with CG.
- The last level (at most 600 unknowns, 2000 if coarsening stops early) is
  solved with an explicit inverse.

Limits: serial real FP64 CSR matrices with 32-bit indices, no contact
partition, explicit groups or half storage. The matrix has to act as positive
definite; an indefinite one is refused at setup. `vcycle_smooth_steps`,
`fine_agg_factor` and `deep_sibling_merge` have no effect. A change of matrix
values rebuilds the hierarchy.

## Measurements

CPU, 2 threads, relative residual 1e-8, setup included, one machine:

| matrix | CG+Jacobi | MFAMG | smoothed, degree 2 |
|---|---|---|---|
| hex8 cantilever, n=139656 | 453 it, 3.65 s | 116 it, 7.04 s | 14 it, 1.01 s |
| 2D Poisson, n=160000 | 734 it, 0.45 s | 73 it, 0.28 s | 10 it, 0.26 s |
| 3D 3-dof grid, n=81000 | 113 it, 0.06 s | 33 it, 0.39 s | 8 it, 0.31 s |

These are regular meshes. Nonlinear contact and distorted meshes have not been
measured. A well-conditioned system, like the last one, is still faster with
Jacobi.
