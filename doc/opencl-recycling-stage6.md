# Experimental OpenCL recycling and MFAMG composition

This opt-in extension uses the native GCRO-DR and FGCRO-DR APIs and
preserves their host-owned recycle state and physical residual tolerance.
It depends on the explicit sparse preconditioner extension.

## Supported configurations

- Set `LIS_OPENCL=1 LIS_OPENCL_RECYCLE=1`. For FGCRO-DR select
  `-fgcrodr_intra 1`. Real int32 CSR, native relative residual convergence,
  supported solver options, finite input and nonzero iteration budget are
  required. Unsupported policies retain the CPU path.
- Serial FP64 supports identity, fixed Jacobi, supported native exact
  ILU/ILUT and MFAMG. Fixed GCRO-DR never silently substitutes an
  approximate inverse for the native preconditioner. The recycling path
  does not apply the ordinary resident Krylov ILU CPU-preference heuristic;
  long triangular dependency chains may be slower than native CPU solves.
- Explicit serial flexible combinations use `LIS_OPENCL_RECYCLE_ISAI=1`,
  `LIS_OPENCL_RECYCLE_TNS=1` or `LIS_OPENCL_RECYCLE_FSAI=1` together with
  the corresponding preconditioner selector. The historical physical Z
  directions remain distinct from companion W directions. Unsupported
  combinations and conflicting policies reject the trial.
- Explicit `LIS_OPENCL_PRECISION=fp32` or `mixed` supports identity and
  Jacobi; final original-operator residual and basis certification use
  FP64. Serial multi-device recycling uses `LIS_OPENCL_DEVICES=0,1` with
  eligible devices and host-staged row partitions, not peer-to-peer or
  distributed vector storage.
- MPI additionally requires `LIS_OPENCL_MPI_RECYCLE=1`, with identity or
  Jacobi, matching configuration and collective eligibility. FP64,
  FP32 and mixed trials use global projections and root-selected harmonic
  coefficients, and reject together on voted local device failures.
  The existing native solver must still be correctly configured on all
  ranks. No persistent MPI device-basis cache is claimed. In OpenCL-enabled
  MPI builds, the new GCRO-DR allocation votes and collective preparation /
  eligibility checks can add reductions even when OpenCL is disabled at
  runtime. These votes are retained for rank-consistent entry and recovery.

## Ownership and memory

Private candidate solution and basis buffers are committed only after
independent original-operator residual and image/orthogonality checks.
`LIS_OPENCL_RECYCLE_CACHE=1 LIS_OPENCL_CONTEXT_CACHE=1` optionally retains
an accepted serial device basis in the exclusive idle context. Exact CSR
structure, values and host direction bytes are checked; a changed
operator misses. The retained inverse, basis and tuning snapshot share
an approximate 128 MiB payload cap. Persistent SELL accounting must be
included in this same cap when the separate SELL changes are integrated.
The 1 GiB conservative recycle workspace gate includes CSR and multiple
Krylov and recycle vectors; the MPI estimate includes ghost-extended
vectors and detached candidates per rank. Neither cap represents total
process or driver memory. Native CPU allocations are not bounded by
these experimental device gates.

## MFAMG and disjoint local factors

`LIS_OPENCL_MFAMG_COMPOSITE_ISAI=1` enables the fixed-weight MFAMG+ISAI
trial for FGMRES, with explicit ISAI, `LIS_OPENCL_ADAPTIVE=0`, supported
coarse execution and supported factor-storage policy. `LIS_OPENCL_RECYCLE_MFAMG_ISAI=1`
additionally permits flexible recycling for the supported fresh LS
FP64/FP32 factor path. The partitioned variant is selected with
`LIS_OPENCL_MFAMG_PARTITION_ISAI=1`, zero overlap, no Schur complement,
2--16 domains, LS and no residual correction or recycling. Native RAS
exports are owned private snapshots: permutations, scaling and local
factor schedules are preserved and cross-domain couplings remain in the
original residual certificate, not in the local factors.

These features support future CalculiX sequence integration; they do not
modify CalculiX itself. An explicit constant basis in synthetic fixtures
is not evidence for physical finite-element near-nullspace quality.

## Qualification

The dedicated workflow tests CPU references, sanitizer builds, exact
cache ownership, strict software OpenCL certificates, disjoint factor
applications and two-rank collective recovery with ASan/UBSan (driver
and MPI leak detection disabled in the MPI job). The two-device tests
require a completed partitioned SpMV witness for each of FP64, FP32 and
mixed precision, not just resident solve certificates. Software devices
are not physical GPU benchmarks. The optional evidence runner
`tools/qualify_opencl_recycling.py --self-test` checks evidence parsing.
For hardware qualification use `test_opencl_cg` and, optionally, the
separate MPI build of `test_opencl_mpi`; `--devices 0,1` requires actual
partitioned execution. Native packed ISAI, combined ISAI-cache sequences,
block products and pencil qualification are not modes of this runner.
Inspect the untested-scope report. No new physical GPU speedup is claimed.
