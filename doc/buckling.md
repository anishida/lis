# Buckling factors and natural frequencies

`lis_gesolve_buckling` finds the smallest positive factors with

    (K + factor*G) x = 0

K is the symmetric positive definite stiffness, G the geometric stiffness from the
stresses of a reference load. The structure buckles at factor times that load.

```c
LIS_SCALAR factor[6];
LIS_REAL residual[6];
LIS_INT iterations, status;
lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 "
                      "-mfamg_smoothed_aggregation 2", solver);
lis_solver_set_near_nullspace(solver, 6, modes);
lis_solver_set_mfamg_node_map(solver, n, node);
/* x[0..5]: start vectors, or zero */
err = lis_gesolve_buckling(K, G, 6, x, solver, 300, 1e-3,
                           factor, residual, &iterations);
lis_solver_get_status(solver, &status);
```

- G may be indefinite. The factors are ascending. A negative factor on return means
  that no positive one was found: the reference load does not cause buckling.
- With `G = -M`, M the mass matrix, the factors are the squares of the lowest
  natural angular frequencies. K has to be positive definite, so the structure
  must be supported.
- The modes are orthonormal in the inner product of K. They are good start
  vectors for a similar problem. Dependent initial vectors trigger a single
  restart from the internally generated block. If no valid Ritz basis is
  found, factors and residuals are NaN and the input modes are not overwritten.
- `residual` estimates the relative error of each mode in the energy norm, with one
  multigrid cycle in place of the inverse of K. The error of the factor is about
  its square: with 1e-2 the first factors below had 4 correct digits, with 1e-3
  about 6. The residual ||Kx+factor*Gx|| relative to ||Kx|| is much larger.
- As with `lis_solve`, the return value reports errors and the status convergence.
- Supports in single directions remove unknowns from nodes. Then the node map is
  essential: without it `-i cg` needed 2146 iterations instead of 130 on the first
  model below, and the modes did not converge.

Requirements: CSR, unscaled, one process, real FP64, 32-bit indices, at most 12
modes, smoothed-aggregation MFAMG. K and G may have different patterns. CPU only.
Symmetry and definiteness are not checked. Like other subspace methods it cannot
prove that no smaller factor was missed; ask for more modes than needed.

Models with element-internal unknowns, such as incompatible modes, converge far
better with `lis_gesolve_buckling_condensed`, see doc/condensed-elasticity.md.

The method is LOBPCG for `-G x = mu K x` with factor = 1/mu. Because K is the inner
product, G need not be definite. Two or more spare vectors speed up the last modes.
Products and cycles run over 4, 8, 12 or 16 vectors at once (doc/block-cg.md), and
the preconditioner is that of `lis_solve_sequence` for K. Memory: 9 vectors per
column besides those of the cycle.

## Results

Generated cylinders of 20-node bricks with reduced integration under external
pressure on the wall, radius 500, length 2000, E=210000, ends held in the
cross-section. The pressure does not follow the deformation. Reference: sparse
direct factorization with ARPACK on the same matrices, and the formula of Donnell for
the smallest value. Six modes, 2 threads, one run each, setup included.

| model | n | Donnell | direct | here | 1e-3 | 1e-4 |
|---|---|---|---|---|---|---|
| t=10 (R/t 50), 32 x 12 elements | 7744 | 2.9529 | 2.942127 | 2.942127 | 65 it, 0.6 s | 88 it, 0.8 s |
| t=5 (R/t 100), 48 x 16 | 15648 | 0.5107 | 0.530165 | 0.530165 | 124 it, 2.1 s | 169 it, 2.8 s |
| t=10, 64 x 24, 2 through the wall | 49664 | 2.9529 | 2.936164 | 2.936164 | 42 it, 2.7 s | 62 it, 4.0 s |
| t=2.5 (R/t 200), 128 x 48 | 127744 | 0.0872 | 0.088768 | 0.088768 | | 188 it, 26.8 s |

"Here" is the value with 1e-4. `lis_gesolve_lobpcg_ex` with the same preconditioner
as callback, A=G and B=K gives the same values for the first and third
model in 4.8 and 30.6 s, and stops with LIS_BREAKDOWN for the other two.

Regression: `test/testbuckling.c`.
