# Experimental Gram and absolute-value block congruence for contact systems

This application-linked example addresses real symmetric indefinite systems, such as
linearized contact problems. It adds two bounded numerical techniques without
changing the LIS core, solver/preconditioner IDs, ABI, defaults or dependencies.

For Gram blocks, with `d_i = 1 / ||A[:,i]||_2`, `D = diag(d)`, `K = A D` and
`H_B = K[:,B]^T K[:,B]`, the transformation is

```
C = sqrt(D) blockdiag(H_B^(-1/4)).
```

All rows contribute to each local Gram matrix, including rows outside the block.
There is no full `A^T A`. The alternative constructs `C_B = |A_B|^(-1/2)`
from signed principal blocks. Both use a relative spectral floor of 1e-3 to
regularize local eigenvalues, not the physical matrix. Both use deterministic
normalized-coupling greedy disjoint blocks of size 1..32. The AV grouping here
is shared with Gram and differs from earlier diagonal-based AV experiments.

Apply the original linear operator through a USER callback for `C^T A C`, solve
`C^T A C y = C^T b` with **`-i minres -p none -scale none`**, and recover
`x = C y`. This is a congruence, not a left USERDEF preconditioner. For nonzero
`x0`, apply it to `b-A*x0` and recover `x=x0+C*y`. Always certify the original
relative residual `||b-A*x||/||b||` independently. The transformed residual and
native status alone do not certify physical convergence.

## Scope and limits

- Strictly sorted, duplicate-free, exactly symmetric finite square CSR, real
  binary64; zero columns and zero spectral blocks are rejected. The native
  example is single-rank, serial and application-owned. Near-symmetric inputs
  are not silently symmetrized. No physical input is altered.
- Conservative caps: 250000 rows, 6000000 nonzeros, blocks up to 32, a 256 MiB
  kernel heap payload estimate (not a process RSS or global memory guarantee),
  and a bounded dense-work estimate. The local cyclic Jacobi eigensolver has
  a finite sweep limit; failure rejects the factor. The kernel requires
  separate input/output buffers; a failed apply may leave partial output.
  The native callback uses scratch and publishes output only on success.
- Setup is transactional for a zero-initialized owned factor. Destroy and
  rebuild after changing matrix values or structure. No concurrent mutation
  or overlapping callbacks on the same native context. No MPI, complex,
  extended precision, automatic selection or performance guarantee.
- This is not a production `gramblock` or AV preconditioner; no core dispatch
  changes. Larger/near-singular cases, native allocation-failure tests,
  end-to-end timings and application integration are follow-up work.

## Build and regression

From the repository root, after configuring and building a supported LIS:

```sh
cc -std=c99 -O2 -Wall -Wextra -Werror -pedantic \
  examples/fea_quickstart/fea_contact_block.c \
  examples/fea_quickstart/test_contact_block.c -lm -o /tmp/test_contact_block
/tmp/test_contact_block
./libtool --tag=CC --mode=link cc -std=c99 -DHAVE_CONFIG_H -I. -Iinclude \
  -O2 -g -Wall -Wextra -Werror \
  examples/fea_quickstart/fea_contact_block.c \
  examples/fea_quickstart/test_contact_block_minres.c src/liblis.la -lm \
  -o /tmp/test_contact_block_minres
/tmp/test_contact_block_minres
```

Optional independent reference (requires Python NumPy and SciPy, not a LIS build dependency):

```sh
OPENBLAS_NUM_THREADS=1 python examples/fea_quickstart/test_contact_block_reference.py
```

Local validation of this draft: strict C99 build, standalone kernel regression,
ASan/UBSan with leak detection, 240 independent NumPy eigendecomposition
comparisons (max relative factor error 6.47e-13, adjoint error 0), and a public
256-equation manufactured symmetric indefinite chain using SciPy MINRES.
With a 3000-iteration limit and transformed tolerance 1e-12, identity exhausted
the budget (physical residual 1.25e-5), Gram converged in 8 iterations
(7.57e-13), and AV converged in 6 (6.06e-13). This is one synthetic example,
not a runtime benchmark or general convergence guarantee. The native LIS
regression in prior CI reported 8 Gram and 6 AV iterations (original residuals
6.88e-13 and 4.25e-13, both SUCCESS). Combined refactored native CI and real
contact qualification remain open. No private matrices or vectors.
