# Structured Q1 elasticity benchmark

This optional Linux benchmark assembles plane-strain 2D and three-dimensional
isotropic linear elasticity with unit Q1 cells, lambda=mu=1, exact tensor
two-point Gauss quadrature, and homogeneous Dirichlet constraints on x=0.
The component-major numbering deliberately places nodal DOFs far apart.
A manufactured displacement generates the RHS; residual and displacement
error are recomputed independently using the original matrix.

Compile using the repository libtool and real-double int32 non-MPI build:

```sh
./configure --disable-mpi --disable-fortran --disable-f90 --disable-saamg --enable-omp
make -j2
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -fopenmp \
  examples/fea_vector_amg/elasticity.c src/liblis.la -lm -o vector-fea
OMP_NUM_THREADS=1 ./vector-fea 2 72 grouped
OMP_NUM_THREADS=1 ./vector-fea 3 15 grouped
```

Profiles: jacobi, ilutp, mfamg (scalar smoothing with explicit rigid-body
modes), grouped (same rigid-body modes with nodal groups and variable-width
block smoothing). All use FGMRES, restart 30, at most 1000 iterations, no
scaling and tolerance 1e-10; acceptance requires physical residual <=1e-8
and relative displacement error <=1e-4. The benchmark explicitly separates
assembly, preconditioner setup and solve wall times. Grid and operator
complexity are sums over all hierarchy levels divided by fine sizes;
peak RSS is process-wide Linux KiB, not preconditioner-only memory. Run each
case in a fresh process. One thread is the common baseline because native
numerical ILUTP requires it. A four-thread grouped smoke test is separate.

The workflow runs strict grouped 2D/3D smoke cases and records both successes
and failures in approximate 10k-DOF comparisons. Manual large mode adds
2D grids of about 100k, 500k and 1m DOF; each attempt has a timeout.
No claim of mesh-independent convergence, speedup, or production performance
is made until measured. The grouped-scalar profile is an internal benchmark-only reference, using the
same group IDs, aggregation target, interpolation modes and Galerkin hierarchy
as grouped, with only the smoother changed to scalar Jacobi. Both run from
the same binary and on the same runner. The ungrouped mfamg profile remains a
comparison of different aggregation strategies, not an isolated smoother test.
Unstructured and heterogeneous elasticity cases and MPI remain future coverage.
