# Installed LIS consumer example

Install the combined LIS build to a dedicated prefix with the existing Autotools build. Use a matching header/library set (non-MPI, real double). Example for GCC on Linux:

```sh
./configure --prefix=/your/lis --enable-omp
make -j4 && make check && make install
cmake -S examples/fea_embedding -B build-embedding -DLIS_ROOT=/your/lis -DLIS_WITH_OPENMP=ON
cmake --build build-embedding
ctest --test-dir build-embedding --output-on-failure
```

Without CMake, `pkg-config` gives the flags of the installed build:

```sh
export PKG_CONFIG_PATH=/your/lis/lib/pkgconfig
cc -std=c99 $(pkg-config --cflags lis) examples/fea_embedding/embedding_real64.c $(pkg-config --libs lis) -o embedding
```

For a serial build omit `--enable-omp` and use `-DLIS_WITH_OPENMP=OFF`. For a static build with extra dependencies pass `-DLIS_EXTRA_LIBRARIES='...'`. The example checks the linked ABI and compiled feature mask before using typed objects. It demonstrates application-owned split arrays, configured SPD solve, independent residual certification and value update. For a Windows consumer use the matching installed headers/import or static library and its runtime/compiler dependencies; the CMake example is not a new native LIS Windows build system. No successful standalone build is claimed until CI/consumer tests run.

The same installed consumer also compiles and executes the public managed A/P API: feature discovery, explicit mixed-width A/P descriptors, FGMRES/Jacobi, configuration preflight, certified solves, reuse after a physical A update with unchanged explicit P (zero P drift), and trial commit. This is a public installed-library smoke test, not a drift or performance benchmark. The deeper reuse/rebuild, age, nonzero drift, topology replacement, retry, rollback and invalid-configuration regressions run in testmatrixautosession. The existing CMake/CTest target covers both examples; no additional build target is needed.
