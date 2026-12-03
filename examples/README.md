# Optional FEA iterative reference drivers

The single C program in this directory demonstrates use of LIS with
Newton-like matrix sequences, balanced rank-one deflation, two-RHS
block CG, locally optimal single-vector eigeniteration and algebraic
singularity diagnostics. It is not part of the installed API or the
default regression suite.

The driver targets real-double, non-MPI, unscaled CSR matrices. It
intentionally uses internal LIS headers and factor/solver fields for
experiments that lack a public equivalent. Compile it only against a
matching source checkout and library. MPI, complex and other scalar
builds skip execution rather than claim support.

## Build and run

From a clean source checkout, using the normal GNU Autotools build:

```sh
./configure --enable-test --disable-mpi --disable-fortran --disable-f90 --disable-saamg \
  CFLAGS="-O2 -g -Wall -Wextra"
make -j2
./libtool --mode=link gcc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra \
  examples/fea_iterative_reference.c src/liblis.la -lm -o examples/fea_iterative_reference
OMP_NUM_THREADS=1 ./examples/fea_iterative_reference
```

For a sanitizer build, configure in a fresh checkout with
`CFLAGS="-O1 -g -Wall -Wextra -fno-omit-frame-pointer -fsanitize=address,undefined"`
and `LDFLAGS="-fsanitize=address,undefined"`. Pass those sanitizer flags
when linking the example as well. Run with
`ASAN_OPTIONS=detect_leaks=1:halt_on_error=1` and
`UBSAN_OPTIONS=halt_on_error=1`. Run valgrind separately on the
non-sanitized binary. The compiler/link command assumes the default
library name and a serial, non-OpenMP build.

## Numerical contracts

- Adaptive reuse sets the manual preconditioner age cap once, checks
  the age sequence 0,1,2,0 and requires no retry on the four ordinary
  steps. It separately forces an iteration-budget retry and injects a
  zero iterate to force a physical-residual rejection. It preserves
  the second solver/API error code. Its output is scratch until a
  successful certification; it does not implement a Newton solver.
- Balanced deflation implements one coarse direction and checks
  coarse recovery, symmetry and a positive tested quadratic form.
  This assumes an SPD matrix and positive diagonal. It is an operator
  example, not a registered CG preconditioner.
- Block CG handles exactly two right-hand sides. Rank loss or failed
  residual certification falls back to native CG with a separate
  iteration allowance. This conservative Gramian threshold is not
  a robust general rank-revealing method. Block FGMRES, general block
  size, locking and preconditioning are not implemented.
- LOPCG uses a fixed MFAMG preconditioner and the internal projected
  symmetric eigensolver on a standard eigenproblem. It is the
  block-size-one special case, not a generalized LOBPCG solver.
- Singularity diagnostics localize supplied candidate modes by graph
  components and certify them using matrix-vector products. The
  zero-row scan assumes unique CSR entries. They do not prove complete
  nullity or infer finite-element geometry.

These manufactured problems illustrate numerical contracts rather
than performance on production FEA meshes.
