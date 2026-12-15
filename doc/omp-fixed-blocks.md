# Opt-in OpenMP fixed logical blocks (issue #330)

Applications can request reproducible native CPU Krylov solves when only the
OpenMP worker count changes. Pass the initialization option to `lis_initialize`
(C or Fortran command-line initialization):

```
-omp_block_size 1024
```

The default is `0`, which retains the existing thread-dependent partition and
reduction order. A positive integer `B` selects consecutive logical blocks
`[b*B, min(n, (b+1)*B))`, including the final short block. The number of
blocks is independent of the actual OpenMP team. `B` is immutable throughout
one initialization/finalization lifetime; destroy LIS objects before finalizing.
The setting is not a per-solver option. `lis_solver_set_option` and the
option-replacement APIs return `LIS_ERR_ILL_ARG` if their option string
contains `-omp_block_size`, including a missing value. The command-line
`lis_solver_set_optionC` remains compatible with an initialized setting.
Invalid, missing, negative, fractional or overflowing values are rejected
during initialization, as are repeated
`-omp_block_size` options (even when the two values are equal).

## Supported scope

The initial contract is the native CPU, non-MPI, real binary64 OpenMP build,
assembled CSR with `-scale none`, double-precision CG, BiCG, BiCGSTAB, GMRES and FGMRES, and the
standard NONE, Jacobi, SSOR, ILU(k), ILUC, ILUT and `ilut-ras` preconditioners.
The last is the native block ILUTRAS path from #314/#325, not the separate
explicit-domain ILUTP-RAS option. Unsupported solver modes, other storage,
ILUTP, solver scaling, advanced ILUT ordering/scaling, half factor storage, random shadow
residuals and additive wrapper options are rejected in fixed-block mode.
Native CSR OpenCL dispatch is disabled in this mode. This is not a claim about
managed/block Krylov, matrix-free, GPU, QUAD, MPI or user-defined algorithms.
The standard and generalized eigensolver entry points reject fixed-block mode. No guarantee across different executables, compilers, FP environments,
architectures, input ordering, initial guesses or application callbacks is made.
Serial builds accept zero; nonzero is rejected in unsupported build variants.

Standalone ordinary vector dot, non-Hermitian dot, 1/2/infinity norms and sum
use fixed-block partials in ascending row order, then combine the partials in
ascending block order. The call-local 1024-entry workspace (8 KiB for FP64)
is reused across batches within one OpenMP parallel region and requires no heap allocations or process-global
mutable scratch. It supports tiny B without allocating an array proportional
to the full block count. CSR transpose SpMV uses the existing serial scatter
order to avoid a worker-dependent scatter reduction; adjoint-heavy solvers
may therefore have a performance tradeoff.

SSOR's forward and adjoint sweeps and the #325 logical block infrastructure
for ILU(k), ILUC, ILUT and ILUTRAS use the same fixed ranges. Increasing the
worker count schedules the same factors, not a different preconditioner.
Default SSOR keeps the nominal thread-based boundaries; its block loop also
covers all rows if OpenMP grants fewer workers than requested. The infinity
norm's existing private maximum is explicitly initialized.

Changing B changes the reduction grouping and the preconditioner. It can
change convergence and setup cost; deterministic mode is not a guarantee of
faster solves or identical results to the old one-thread preconditioner.
Very small B can increase block metadata and synchronization overhead.
Start with B=1024 (or larger, e.g. 4096, if factor metadata is significant);
B=1 is a correctness edge case, not a recommended production setting. No new
external dependency or public structure layout change is introduced.

## Reproduction

```
./configure --enable-omp --disable-mpi --disable-fortran --disable-f90 --disable-saamg --enable-test
make -j2
make -C test check-omp-fixed-blocks OMP_FIXED_TEST_SIDE=200 OMP_FIXED_TEST_BLOCK=1024
```

The public variable-coefficient 200 x 200 diffusion system is based on the
example provided by @alex-robinson in #330. The test compares binary vector
reductions, CSR transpose products, iteration counts, reported residuals and
all solution entries across independent processes with 1/2/4/8/16 workers.
It also tests reduced teams, dynamic scheduling capacity, B=1, non-divisible
and oversized blocks, explicit zero, malformed values, independent physical
residuals, and unsupported options. A Fortran initialization and dot regression
is included for the actual `lis_initialize` binding used by applications such
as Yelmo. CI uses B=127 on the 40 x 40 INT64 and sanitizer profiles (13
logical blocks), and B=1024 on the 200 x 200 release profile. The regression
checks split CSR against unsplit CSR and a deliberately modified split diagonal,
verifies the residual using the original stencil and RHS, and exercises the
eigen, storage, QUAD, scaling and additive-wrapper guards. Symmetric diagonal
scaling can encounter a pre-existing final residual-certification failure
with or without fixed blocks; it is outside this initial contract. The serial CI
profile builds from the committed generated Autotools files without autoreconf.
The focused regression is also part of `make check` via `check-local`;
run `make -C test check-omp-fixed-blocks` for the small case (40 x 40, B=127).
It skips MPI, complex and long-double builds, or hosts without the required
shell utilities. Set `OMP_FIXED_TEST_REQUIRED=1` to make such skips fail. CI
requires this flag and checks every profile-specific success marker. Dedicated
CI runs the same target with the larger model
in the release profile. The tests exercise rejection of initialization-only
options in solver strings in both legacy and fixed-block mode.

Initial local GCC/OpenMP FP64 test at B=1024, n=40000, tol=1e-10:

| Method | Preconditioner | Iterations (identical for 1/2/4/8/16) |
|---|---|---:|
| CG | Jacobi | 643 |
| CG | SSOR | 342 |
| CG | ILU(0) | 309 |
| FGMRES | ILUC | 463 |
| FGMRES | ILUT | 443 |
| FGMRES | ILUTRAS | 215 |

All 30 initial solves succeeded, and their independently computed relative
residuals were below 1e-8. These are reproducibility results for the tested
configuration, not a claim about cross-platform or full Yelmo model output.
