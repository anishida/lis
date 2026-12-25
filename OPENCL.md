# Experimental native OpenCL GPU support

Base: upstream LIS develop 2.1.27, commit
3fb08b52937b195887047086acbe1881fc630c8c. This branch is a draft,
not a qualified release.

## Build: no OpenCL SDK or numerical libraries

The default CPU build is unchanged. For GPU support:

```sh
sh configure-opencl.sh --enable-omp
make -j
```

Four original Khronos OpenCL 3.1 headers and the Apache-2.0 license are
bundled in src/matvec/opencl_headers, from
https://github.com/KhronosGroup/OpenCL-Headers/tree/669be0b6da0d23988025586045d9514d5a893bcd.
A C11 thread-local capable host compiler is required. LIS does not link
libOpenCL and needs no SDK, installed development headers, CLBlast, clBLAS,
CUDA, rocBLAS, or third-party numerical library. The system loader uses
dlopen (libdl only where necessary) or Windows LoadLibraryEx/GetProcAddress.
Actual GPU execution requires a compatible vendor driver/runtime and FP64
source compilation. Missing runtime or device falls back to CPU. Windows
UCRT64 loading and resident execution were qualified on AMD RX 9060 XT
at revision 0f863ffc; see the hardware qualification section below.
macOS loading has not been qualified.

Git snapshots may contain an older generated configure that merely warns
about an unknown --enable-opencl option and builds CPU-only. The wrapper
always runs autoreconf -fi, makes unrecognized options fatal and checks
LIS_ENABLE_OPENCL in include/lis_config.h. It is an in-tree build helper.
For manual or out-of-tree builds, regenerate explicitly and use
--enable-option-checking=fatal; verify the generated configuration.
GPU-enabled builds
currently support real FP64 and 32-bit indices. MPI is optional; resident
CG/PCG, BiCGSTAB, GMRES and FGMRES are also available experimentally for compatible MPI CSR matrices.

## Software OpenCL validation (PoCL, not GPU qualification)

On a Linux machine with PoCL installed, build the test-only CPU device
variant (use a fresh checkout/build tree):

```sh
CPPFLAGS=-DLIS_OPENCL_TEST_CPU_DEVICE sh configure-opencl.sh --enable-omp --enable-half --disable-shared
make -j
export OMP_NUM_THREADS=1 LIS_OPENCL=1 LIS_OPENCL_CG=1
export LIS_OPENCL_BICGSTAB=1 LIS_OPENCL_GMRES=1 LIS_OPENCL_VERBOSE=1
./test/test_opencl_csr
./test/test_opencl_cg --require-resident
```

The strict serial integration test fails if the build lacks OpenCL or
if any case does not increment the private certification counter exactly
once. It requires 20 cases without half support or 23 with half support.
A normal invocation checks solver correctness and permits CPU fallback;
its output reports the actual resident count separately. The test-only
CPU selector is not a production GPU build option. PoCL verifies software
execution of supported kernels, not GPU acceleration.

## Runtime selection

```sh
export LIS_OPENCL=1
export LIS_OPENCL_MIN_VERSION=auto
export LIS_OPENCL_VERBOSE=1
# Optional: require OpenCL API and OpenCL C 3.1
export LIS_OPENCL_MIN_VERSION=3.1
```

CL_TARGET_OPENCL_VERSION=310 targets OpenCL API 3.1 (specification
revision 3.1.2). Kernel compiler options are CL3.1, CL3.0, CL2.0, CL1.2.
Default selects the highest supported compiler version on an available
FP64 GPU, then API version. With equal compiler and API versions, prefer
more reported compute units; if tied, preserve enumeration order. This
is not a measured performance ranking, especially across architectures.
For systems with multiple GPUs, select an explicit compatible ordinal
for predictable benchmarking and deployment. OpenCL 3.x compiler versions are queried
explicitly; older runtimes use the legacy compiler-version query.
Only the 1.2 API uses legacy queue creation. A build or runtime error
falls back to CPU; an unsupported device is not silently accepted in
strict mode.

LIS_OPENCL_DEVICE=auto is the default. Set an integer ordinal (zero-based
among compatible devices in enumeration order) to select a specific GPU.
LIS_OPENCL_DEVICE=local-rank reads OMPI_COMM_WORLD_LOCAL_RANK,
MPI_LOCALRANKID, or SLURM_LOCALID. It does not modulo-wrap when ranks
outnumber compatible devices; an invalid or unavailable ordinal falls
back to CPU. These settings are per process, not per thread.

### Work-group size

Most kernels are launched without a work-group size. The driver then derives one
from the global size alone and can only use its divisors: on NVIDIA a prime
number of rows runs in groups of one work-item, each occupying a whole warp. On
a Quadro K1100M a block smoother over 146347 blocks took 60 ms per launch,
against 3 ms for 175616 blocks of the level above. Launches of at least 256
items are therefore split into a multiple of 64 with that group size, followed
by the remainder. `LIS_OPENCL_LOCAL_SIZE=0` restores the driver's choice (for
comparison), another value up to 256 replaces 64.

## Native GPU primitives and resource ownership

- FP64 CSR SpMV, COPY, SCALE, AXPY, DOT, stable NRM2 and Jacobi.
- Multi-pass reductions keep intermediate partials on GPU; only final
  scalars reach CPU. NRM2 uses hypot instead of naive squaring. From 32768
  entries a second kernel accumulates 32 interleaved entries per work-item and
  scales NRM2 by a power of two.
- A solve-scoped thread-local context owns queues, compiled kernels,
  buffers, reductions and optional preconditioner plans. Nested solves
  restore the parent scope; mutable resources are released on return.
  The opt-in idle context cache described below retains only programs and context.
- Generic SpMV reuses unchanged CSR arrays via exact host snapshots.
  This costs additional host memory and comparisons; no borrowed mutable
  CSR pointers are retained. The generic path transfers x and y each time.
  Production builds require `LIS_OPENCL_GENERIC_SPMV=1` in addition to
  `LIS_OPENCL=1`, within an active solve scope. An explicit multi-device
  list also opts into the generic path. Standalone `lis_matvec` outside a
  solve uses CPU even with these flags; a software-device CI build retains
  the legacy standalone probe solely for regression testing. The resident
  solver and its CPU certification/fallback do not require this flag.
- Resident Krylov trials keep working vectors on device, with CPU
  scalar recurrence and independent native CSR residual certification.
  Host x and metadata are committed only after certification.
  A failed or exhausted trial restarts the CPU method from the original
  state. The speculative trial is limited independently of the CPU budget.

### Experimental FP64 CSR transfers

`LIS_OPENCL_CSR_UPLOAD` controls changes to row pointers (slot 0), column
indices (1) and values (2) in the shared FP64 CSR uploader. Unchanged slots
retain their existing snapshot within a solve. Set the environment before
starting solves; the mode is read once per newly initialized OpenCL state.
This setting does not change factor, vector, SELL-specific or independent
FP32 uploads.

* `write` (default, also used for unknown values) keeps blocking writes.
* `map` maps and overwrites the destination via OpenCL.
* `stage` maps a solve-local CL_MEM_ALLOC_HOST_PTR buffer and queues a copy
  into the original device buffer. One staging buffer is shared by the CSR
  slots. Growing it releases the old allocation before allocating the new
  one, so at most one staging allocation is retained. Allow extra memory
  for the largest uploaded slot.

The map is blocking; unmap and optional copy can overlap host snapshot
creation. Completion is checked before marking each snapshot valid. Staging
is released at state teardown, before the idle context cache is populated.
Even with `LIS_OPENCL_RECYCLE=1`, only eligible recycle vectors and other
explicitly cached resources can survive a solve, not the staging allocation
or its rejected-size policy.

**Failure handling.** A missing entry point, rejected allocation or rejected
map falls back to a blocking write. If staging allocation or mapping fails,
that size and larger requests bypass staging for the rest of the state;
smaller requests may still try. This avoids repeated allocation/map overhead
after a rejection, and the next solve starts with a fresh policy. Later
errors invalidate the slot and disable the GPU trial; the solve falls back
to CPU. Rejected unmap commands receive a bounded recovery attempt; persistent
driver failure can prevent complete cleanup.

**Measurements.**
With `LIS_OPENCL_VERBOSE=1`, check for `CSR upload slot=2` and the actual mode
followed by `complete`. A mapped pointer may refer to a driver-managed copy.
Mapping and staging can be slower than blocking writes; measure on the
target device and driver.
Neither mode requires, detects or guarantees PCIe Resizable BAR or zero-copy.

Build from a clean LIS 2.2.0 tree after applying the patch. In MSYS2 (prefer
UCRT64 for standard C99 size formatting) or sh:

```sh
sh configure-opencl.sh --enable-omp --disable-shared
make -j
make -C test test_opencl_csr bench_opencl_native
./test/test_opencl_csr --upload-test
export OMP_NUM_THREADS=1 LIS_OPENCL=1 LIS_OPENCL_VERBOSE=1 LIS_OPENCL_RECYCLE=1
export LIS_OPENCL_PROFILE=1
export LIS_OPENCL_BENCH_REUSE_REPEATS=6
for update in 0 1; do
    export LIS_OPENCL_BENCH_UPDATE_VALUES="$update"
    for mode in write map stage; do
        export LIS_OPENCL_CSR_UPLOAD="$mode"
        ./test/test_opencl_csr || exit $?
        ./test/bench_opencl_native matrix.mtx known gcrodr ilu 1e-5 >"$mode-$update.csv" 2>"$mode-$update.log" || exit $?
    done
done
```

Use a representative nonsingular Matrix Market system in place of matrix.mtx.
The upload probe runs without a GPU. The full CSR test returns 77 if no
suitable GPU is found. With `LIS_OPENCL_BENCH_UPDATE_VALUES=1`, the benchmark
alternates the original matrix and D*A*D (positive diagonal D with entries
1.01 to 1.03), preserving sparsity and rebuilding the known RHS and
independent residual reference outside the solve timer. This is a controlled
coefficient-update workload, not a representative nonlinear FEM model.
Check the benchmark logs for resident GCRO-DR certification on each run and
exclude mapped modes that fell back to write or failed. With resident
profiling enabled, each successful changed-slot upload records a host
`wall_s` interval including the transfer, staging allocation if needed,
snapshot and completion checks (not the initial destination allocation).
Compare these per-slot times separately from CSV whole-solve `wall_s` and
independent residuals. Use medians after warm-up and repeat with a different
mode order. Logging and profiling can affect timing; confirm end-to-end
measurements with diagnostics disabled as a separate run. To measure a
ReBAR effect separately, repeat
the same tests with verified platform settings and the same GPU and driver.
Rebuild statically linked clients with matching LIS headers and library.

### Limit speculative GPU work

`LIS_OPENCL_TRIAL_MAXITER` limits the resident GPU trial, not the native
CPU solver. When unset the cap is 256 iterations, bounded by the native
maxiter. Set a positive decimal integer for another cap, or `0` to allow
the full native budget. Malformed or overflowing values disable the
resident trial. MPI ranks agree on the minimum effective cap and reject
invalid settings collectively. The native maxiter and original initial
guess are unchanged on fallback. This bounds extra iteration count,
not elapsed time: initialization, device compilation and driver stalls
can still dominate. The default 256 is a conservative experimental
policy, not a hardware-tuned crossover.

CG still reads rho, pq and a stable residual norm on each iteration;
BiCGSTAB and (F)GMRES can require additional scalar synchronization.
The explicitly enabled generic SpMV path compares exact snapshots on every
call to detect in-place changes. It repeats structural validation when the
validated bytes or relevant dimensions change; a lower-level upload alone
is not a validation certificate. It also
transfers host vectors and is not expected to accelerate typical host
Krylov iterations. Resident trials avoid these repeated transfers.
Do not enable experimental paths as production performance defaults
without measured, certified CPU/GPU timings.

## Experimental SELL-C-sigma (FP64)

`LIS_OPENCL_SPMV=sell` keeps an additional FP64 SpMV representation next to CSR. It is the default for the resident matrix on a single device; `LIS_OPENCL_SPMV=scalar` restores CSR. MPI builds, `LIS_OPENCL_DEVICES`, and an explicit `LIS_OPENCL_CG_FUSED_SPMV=1` or `LIS_OPENCL_BICGSTAB_FUSED_SPMV=1` keep scalar CSR when `LIS_OPENCL_SPMV` is unset. The default was chosen from measurements on one NVIDIA GPU (Quadro K1100M); AMD and Intel GPUs have not been measured. Building SELL costs host time and roughly doubles the device memory used by the matrix. `LIS_OPENCL_SELL_C=16|32|64` (default 32) and `LIS_OPENCL_SELL_SIGMA` (default 256, multiple of C in C..4096) control deterministic local row-length sorting. Rows are written in original order; CSR remains authoritative and individual row accumulation order is preserved. The additional packing/mirror estimate counts host and device copies and is limited to half of the device memory (never less than 128 MiB) and padding to 50% of nnz; `LIS_OPENCL_SELL_MAX_MB` sets the limit explicitly. A rejected matrix stays on CSR, reported with `LIS_OPENCL_VERBOSE=1`. The kernel takes each row's length with its row map, so it never reads or tests a padding slot. FP32 SELL is not affected. MFAMG levels use the same kernel when the resident matrix uses SELL; `LIS_OPENCL_MFAMG_SPMV=sell|scalar` selects it separately, and the opt-in fused level kernels keep CSR. `LIS_OPENCL_MFAMG_STORAGE=fp32` stores the SELL level coefficients in binary32 (8 instead of 12 bytes per entry) with FP64 vectors and arithmetic; a level whose values do not fit keeps FP64. The outer solver and its certification stay FP64. Identical CSR bytes reuse the mirror; changed values scatter through an owned map and update only the SELL value buffer, structural changes repack. Preparation failure uses scalar CSR; failed enqueue rejects the trial. Fused scalar SpMV is disabled for this policy. No cross-solve mirror retention, API/ABI change, automatic SELL selection, FP32 SELL, or physical GPU speedup claim. The first qualification targets serial real FP64/int32; special halo and preconditioner kernels remain CSR. The strict test runs device SpMV/refresh/fallback and certified CG/FGMRES with original-CSR residuals. Use PoCL only for correctness, physical GPUs for timings.

## Experimental block CSR SpMM (FP64)

`LIS_OPENCL_BLOCK_SPMM=1` with `LIS_OPENCL=1` explicitly permits the existing `lis_matvec_block` API to use one row-major device product for 2–32 RHS in real-double, serial 32-bit-index CSR. Up to four RHS per work-item share coefficient/index loads within each tile; additional tiles reread CSR, and the final tile may have unused lanes. The transaction stages output and publishes only finite results after successful completion. Aliased input/output vectors, unsupported formats, USER operators, MPI, mixed/FP32 policies, device failure and the 256 MiB estimated payload cap retain the original scalar path. No default, existing ABI or cross-solve workspace change. The public block API creates and destroys a temporary OpenCL state per call. Native Block CG/PCG and FGMRES can instead retain a private workspace within one solve, independently certifying physical residuals on the CPU. `LIS_OPENCL_BLOCK_SELL=1` together with `LIS_OPENCL_SPMV=sell` optionally enables SELL SpMM within the block payload budget, with CSR fallback on rejected packing. `LIS_OPENCL_BLOCK_CG=1` or `LIS_OPENCL_BLOCK_FGMRES=1` additionally enables bounded resident trials. Full-rank blocks only; rejected trials leave the original iterate and full CPU iteration budget intact. See `doc/block-cg.md` and `doc/block-fgmres.md` for limits and the new bounded inverse-pencil API. No speedup is implied. PoCL tests cover tail widths, empty rows, event rejection and the public sequential alias contract. Physical GPU timings are not yet available.

## Experimental native TNS (FP64)

Set `LIS_OPENCL_ILU_TNS_DEGREE=0..16` with native serial real FP64 FGMRES/ILUT, `LIS_OPENCL=1`, `LIS_OPENCL_GMRES=1` and `LIS_OPENCL_ADAPTIVE=0`. Unset preserves exact triangular substitution. Each factor applies initialization and a fixed number of Jacobi polynomial sweeps with immutable input and three bounded device scratch vectors (128 MiB payload). Existing ILUT factor setup and original CSR residual certification remain authoritative. Ordered/scaled/packed or symbolic factors, RAS, Schur, batch/command-buffer policy, other solvers, MPI and FP32/mixed are excluded from this initial path. Rejected trials use native CPU recovery. No public API/ABI change, automatic policy or physical GPU speed claim.

## Experimental native ISAI (FP64 solver)

Set `LIS_OPENCL=1`, `LIS_OPENCL_GMRES=1`, `LIS_OPENCL_ADAPTIVE=0` and `LIS_OPENCL_ILU_NATIVE_ISAI=1` for the serial real FP64 FGMRES/ILUT path. The adaptive sparse approximate inverses of L and U are constructed by bounded host row solves, using deterministic residual-driven pattern growth; apply with two existing scalar CSR device products. Row caps `LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP` / `LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP` default to 12/24 (range 1–64). `LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT` defaults to 20 (range 0–100); the cap can be reached before this local defect target, so the existing independent physical solve certificate remains mandatory. Estimated additional payload is bounded by 256 MiB and per-factor row-builder work by 200 million charged visits. Existing permutations/scaling are supported; packed factors, command buffers, MPI, mixed/FP32 solver paths and unsupported policies fall back to CPU. The inverse can use `LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=fp64|fp32|fp16|bf16` (row-scaled packed representations) and `LIS_OPENCL_ILU_NATIVE_ISAI_LANES=1|2|4|8|16|32|64` when the device supports the requested work-group width. The solver and final physical residual remain FP64. `LIS_OPENCL_ISAI_BUILD_THREADS=1..16` parallelizes independent row construction in OpenMP builds; the native ILUT solver itself still requires one OpenMP thread. Invalid options, allocation or numerical failures select the original CPU path. Construction can dominate small and medium problems.

- `LIS_OPENCL_ISAI_CACHE=1` with `LIS_OPENCL_CONTEXT_CACHE=1` retains certified exact-value inverses in the idle context (64 MiB retained inverse payload bound; shared idle-cache payload bounded by 128 MiB). Factor bytes, policy and storage layout must match. A failed trial must not publish the inverse.
- `LIS_OPENCL_ISAI_REFRESH=1` enables bounded frozen-pattern numeric refresh; `LIS_OPENCL_ISAI_REFRESH_MAX_PCT` sets the local defect threshold (default 50). `LIS_OPENCL_ISAI_REFRESH_DEVICE=1` requests device refresh. `LIS_OPENCL_ISAI_REFRESH_AUTO=1` adds drift and age guards (`LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT`, default 10; `LIS_OPENCL_ISAI_REFRESH_MAX_AGE`, default 4). Refresh rejection rebuilds when safe; runtime failure rejects the trial.
- `LIS_OPENCL_ISAI_LS=1|2` selects bounded fixed-pattern least-squares refinement (sequential or ranked). Set both row caps at most 8, one builder thread, FP64 or FP32 inverse storage, and disable cache/refresh. `LIS_OPENCL_ISAI_LS_BUDGET_PCT` bounds the LS work fraction. Local improvement is checked before accepting new coefficients.
- `LIS_OPENCL_ISAI_RESIDUAL_CORRECTION=1|2` requests one safeguarded residual correction (separate or paired reductions) in standalone FP64 FGMRES, with FP64 inverse storage or the supported LS FP32 storage. It is not a recycling or general mixed-precision path.

No new default or ABI change. PoCL validation is numerical/software-runtime validation, not physical GPU speed.

## Experimental native FSAI (FP64)

Set `LIS_OPENCL=1`, `LIS_OPENCL_GMRES=1`, `LIS_OPENCL_ADAPTIVE=0` and `LIS_OPENCL_FSAI_CAP=1..32` for serial real FP64 FGMRES with `-p jacobi`. On an eligible device trial, FSAI replaces the diagonal application with G^T G, using two existing CSR SpMV operations. The host builds normalized restricted inverse rows from the strongest lower neighbors and diagonal, with deterministic tie-breaking and local Cholesky checks. The input must be CSR with unique column indices per row, finite coefficients, exact symmetry and positive diagonal. Noncanonical row order (including Matrix Market input) is handled by sorting a private copy of the column/value arrays, with its memory and work charged against the same budgets. Duplicate columns are rejected, not silently summed. The original matrix and physical residual certification are unchanged. Local SPD checks do not certify global SPD. Estimated additional payload is bounded by 256 MiB and construction work by 200 million charged operations. Rejected setups or solves use the original CPU path for that solve; the next solve starts a fresh OpenCL scope. Independent physical residual certification remains mandatory. `LIS_OPENCL_FSAI_BUILD_THREADS=1..16` enables deterministic parallel host construction; `LIS_OPENCL_FSAI_CACHE=1` with context caching enables certified exact-value reuse. `LIS_OPENCL_FSAI_REFRESH=1` permits frozen-pattern normalization on changed values, guarded by `LIS_OPENCL_FSAI_REFRESH_DRIFT_PCT` (default 10) and `LIS_OPENCL_FSAI_REFRESH_MAX_AGE` (default 4). The same retained inverse and idle-cache limits apply. Construction may dominate total runtime. Unset preserves existing behavior. No new public API/ABI, recycling, MPI, mixed-precision solver or physical GPU performance claim.

## Experimental serial FP64 resident recycling

Set `LIS_OPENCL=1` and `LIS_OPENCL_RECYCLE=1` to opt in to native GCRO-DR or FGCRO-DR; enable `-fgcrodr_intra 1` for flexible updates. Supported serial FP64/FP32/mixed, multi-device and MPI configurations, exact basis-cache ownership and MFAMG+ISAI composition are described in [OpenCL recycling](doc/opencl-recycling-stage6.md). These are optional trials with original-operator certification and CPU fallback, not performance guarantees.

The experimental recycling path rejects a conservative device-payload estimate above 1 GiB before allocating trial buffers. The estimate includes CSR, Krylov vectors, simultaneous old/new recycle bases and scratch; it excludes context/driver overhead and does not guarantee available device memory. Oversized trials use CPU. The FGCRO-DR host-side detached candidate is admitted against the same budget before allocating its workspace. A failed resident trial may disable OpenCL for that solve only: the next solve creates a fresh scope.

## Optional FP64 weighted multi-device CSR partition

The existing FP32 weighted nonzero partition helper is shared with FP64, preserving FP32 settings and default behavior. With the existing explicit device selection (for example `LIS_OPENCL_DEVICES=0,1`), set `LIS_OPENCL_FP64_MULTI_WEIGHTS=3,1` to target a 3:1 ratio of nonzeros in device ordinal order. Positive integer weights are bounded to 1..1000000. Alternatively `auto` uses compute units times clock frequency as a coarse metadata heuristic, not measured FP64 throughput; unavailable metadata retains equal rows. Unset preserves the existing equal-row policy. Contiguous CSR rows are never split; choose the nearest cumulative nonzero boundary, retain at least one row per device, and reject slices with no nonzeros. Weights are fixed for the solve-local multi-device state. Existing device error handling and staged output publication remain unchanged. This does not add dynamic load balancing, CPU/GPU cooperative execution, MPI partitioning or resident multi-device Krylov. Host tests cover skewed rows, tie boundaries, invalid inputs, INT_MAX scale and empty slices; the existing actual two-device test additionally checks weighted 8/2 nnz partition and reuse when compatible devices exist. PoCL without a second device cannot qualify physical multi-GPU performance.

## SpMV and fused vector tuning

`LIS_OPENCL_SPMV=scalar` assigns one work-item to each CSR row.
`LIS_OPENCL_SPMV=group` assigns a complete work-group to a row, with
strided nonzero traversal and a local-memory reduction. It requires at
least two work-items. `LIS_OPENCL_SPMV=auto` chooses the group kernel for
mean row length >=64 when supported, otherwise the scalar kernel.
These policies apply to the resident CSR matrix and the generic local
CSR path; MFAMG levels use scalar CSR or SELL only. The auto threshold
is provisional and not tuned on physical hardware.

Both SpMV and vector reductions query device work-item limits, kernel
work-group limits and available local memory before selecting a
power-of-two work-group size (up to 128). There are no mandatory
subgroup or vendor-specific extensions. A failed offload retains
the existing CPU fallback and certified-residual contract.

CG/PCG and BiCGSTAB use fused vector updates:
- XPAY (p=z+beta*p) replaces SCALE + AXPY.
- Simultaneous solution/residual update replaces two AXPY launches.
- BiCGSTAB direction (p=r+beta*(p-omega*q)) replaces three vector launches.
- GMRES restart residual uses XPAY (r=b-A*x).
- BiCGSTAB reduces dot(t,r) and dot(t,t) together with double2 partials,
  one blocking read of two scalars, and local-memory sizing for both values.

Fused arithmetic and cooperative reductions may change rounding order;
independent residual certification remains mandatory. No speedup is
assumed without measurements. LIS_OPENCL_VERBOSE=1 reports successful
CSR scalar/group enqueue counts, local width and CSR upload count at
scope teardown. A rejected trial discards its counters along with its
device state. These counts are not device execution times.

## Experimental adaptive resident policies (opt-in)

All options below leave the default solver and CPU certification unchanged.
They require no additional OpenCL extensions. GPU performance must be
qualified on the target hardware; the selections are not vendor profiles.

- `LIS_OPENCL_CONTEXT_CACHE=1`: retain one idle context and successful
  source programs across certified serial resident solves in one process.
  The loader/device/API/C version are revalidated on each acquisition.
  Ownership is exclusive; queues and kernels are recreated. Optional certified
  ISAI/FSAI and SELL snapshots may retain device buffers with exact keys.
  A shared 128 MiB accounted idle payload budget covers the inverse snapshots,
  recycle basis vectors and keys, tuning keys, adaptive decision keys and SELL mirror
  (not total VRAM). Whole snapshots are dropped before locking when needed, retaining
  inverse snapshots first, then recycling, tuning, adaptive decision keys, then SELL. Rejected solves are never cached. The idle entry is
  released at `lis_finalize` (no concurrent solves at finalization).
  The cache is disabled for MPI, trusted offline SPIR-V, and builds without
  C11 atomics. Contention falls back to private resources without waiting.
- `LIS_OPENCL_SPMV=vector`: multiple work-items per row, multiple rows per
  group, with local size and lanes derived from device/kernel limits and
  the nonempty-row distribution. `LIS_OPENCL_CG_SPMV_TUNE=1` with `auto`
  compares scalar, group, fused scalar/DOT (if enabled) and vector/DOT.
  Unavailable or equivalent geometries are pruned. Warm-up plus three
  rotated measurements use an immutable input. The existing choice wins
  unless another complete median is more than 5% faster. Probe counts are
  excluded from solver launch counters.
- `LIS_OPENCL_CG_SPMV_TUNE_MAX_SECONDS`: optional nonnegative elapsed-time
  budget (zero/unset = no time cap). It is checked between probes; a
  blocking compilation or driver call cannot be interrupted. Incomplete
  samples cannot win, and a missing baseline median retains the baseline.
- `LIS_OPENCL_TUNE_CACHE=1` together with the context cache: reuse a
  measured choice only for byte-identical CSR pointer/index/value arrays
  and the same fused/reduction policy on the same validated device.
  One snapshot of at most 128 MiB is retained; larger matrices are not
  cached. Availability is rechecked, and failed or rejected solves do
  not supply cached results. There is no disk cache or hash-only key.
  Alternatively `LIS_OPENCL_TUNE_CACHE=structure` retains only exact CSR
  row pointers and column indices plus array sizes. A change of values
  alone can reuse the performance choice; changing the sparsity pattern,
  key mode or fused/reduction policy invalidates it. All current values
  are still uploaded and used for every solve, with CPU certification.
  Reusing a performance choice does not guarantee unchanged performance.
- `LIS_OPENCL_ILU_BATCH_LEVELS=auto`: opt-in measured direct (0), full-batch
  (1), hybrid (2), and cooperative hybrid (3) selection on the first
  nonaliasing ILU apply. The cooperative candidate is eligible by default
  in auto mode; `LIS_OPENCL_ILU_COOPERATIVE=0` excludes it. In auto mode
  `1` enables it as a candidate, not as a forced choice. The ordinary
  hybrid and full-batch probes never use the cooperative kernel. Warm-up
  plus three rotated complete applies per available mode; original RHS
  is unchanged, and probe counts are excluded. Direct wins unless another
  complete median is more than 5% faster. Aliasing uses direct;
  command-buffer policy has precedence. A driver failure rejects the
  whole resident trial. Selection overhead is included in solve time.
- `LIS_OPENCL_ILU_TUNE_MAX_SECONDS`: optional elapsed-time budget for
  ILU auto probes (zero/unset = unlimited). Checked between complete
  applies, not an interrupt for a blocking driver call. Incomplete
  samples cannot win; missing baseline measurement retains direct.
- `LIS_OPENCL_ILU_COOPERATIVE=1`: for eligible batches use the optional
  cooperative row-dot kernel. Work-group and lane limits are queried,
  and lanes per row depend on factor density and dependency-level width.
  All work-items attend each barrier; no global spin-waits. FP64, packed
  FP32 and scaled binary16 storage use FP64 arithmetic. Reduction order
  can differ, so independent residual certification is mandatory. Direct
  wide levels and command buffers remain unchanged. The flag is not an
  assertion of speedup on deep/narrow triangular factors.
- `LIS_OPENCL_ADAPTIVE=1`: conservative experimental CPU preference pilot
  for serial, unpermuted FP64 ILU/ILUT only. After device factor setup it
  measures the same proxy on CPU and GPU: triangular apply, CSR SpMV and
  stable norm (warm-up then three samples each). If ILU auto is enabled,
  its measured selection is completed during the GPU warm-up. If the GPU
  proxy is more than twice as slow, the resident attempt is rejected and
  the unchanged CPU solver continues. Unknown/marginal results do not
  reject GPU. This is not a prediction of iteration count, full Krylov
  cost or total solve time; ordered/packed factors, other preconditioners
  and MPI are deliberately excluded. The pilot cost is included in the
  solve; its production apply/SpMV counters are restored. The actual CSR
  uploads are counted and may be reused by the resident trial.
- `LIS_OPENCL_GMRES_REUSE_NORM=1`: retain the true residual norm already
  read at the end of a restart for the next cycle, eliminating one
  duplicate blocking norm reduction per continued restart. No residual
  approximation or tolerance change.

For cache performance, the existing `benchmark_opencl.py` starts a fresh
process for each sample; use the new same-process harness instead:

```sh
python tools/benchmark_opencl_reuse.py ./bench_opencl_native.exe \
    poisson-1000000.mtx --repeats 5 --tune --out reuse-results
```

Each solve creates a fresh solver, resets the initial guess, verifies
unchanged matrix/RHS and independently certifies the result. It reports
cold and warm medians separately and requires actual context-cache hits.
The ordinary single-solve benchmark output is unchanged.

For physical GPU qualification (including the new paths):

```sh
python tools/qualify_opencl.py --test-dir . --half --optimized --out qualification-next
```

Omit `--half` if the build does not enable packed binary16. The qualifier
accepts Unix or `.exe` binaries and rejects CPU fallback as a GPU pass.
The adaptive CPU preference pilot is not enabled in the strict resident
suite, since CPU selection is an intended outcome of that policy.

## Resident OpenCL phase profiling (opt-in)

Set `LIS_OPENCL_PROFILE=1` to emit one `LIS OpenCL: profile` line on
stderr for each eligible serial resident CG, BiCGSTAB, GMRES or FGMRES
attempt, including rejected attempts. Profiling is off by default and
independent of `LIS_OPENCL_VERBOSE`. It uses the existing host elapsed-time
clock (Windows performance counter, POSIX monotonic clock where available,
otherwise C11 UTC clock), with no new OpenCL events or synchronization.
It does not change the selected kernels, tolerances, solver timing fields,
or certification/fallback policy. MPI and standalone/multi-device SpMV
are not instrumented by this option.

All durations are seconds. `total_s` covers the resident attempt through
state teardown, not the whole `lis_solve` call. `status=accepted` means the
resident candidate passed CPU certification; `rejected` means the attempt
was not accepted. The phases are:

| Field | Host elapsed interval |
| --- | --- |
| `discovery_s` | Loader and compatible device selection |
| `context_queue_s` | Context and queue creation |
| `base_program_s` | Source or trusted offline program preparation, including initial kernel creation |
| `optional_program_s` | On-demand optional source program creation/build |
| `gpu_precon_setup_s` | Device-side ILU/ILUT or MFAMG setup, including any nested initialization |
| `trial_s` | Resident solver trial, including validation, setup, iterations, certification and trial cleanup |
| `buffers_s` | Trial buffer allocation and initial data transfer |
| `optional_prepare_s` | Trial optional kernel and scratch preparation |
| `iterations_s` | Solver loop, including blocking reads, lazy setup and tuning |
| `tune_s` | CG SpMV tuning inside the solver loop |
| `readback_s` | Final event/coarse-status checks and solution readback |
| `cpu_certify_s` | Independent CPU residual check, acceptance and trial diagnostics |
| `trial_cleanup_s` | Existing trial completion and resource release |
| `destroy_s` | Existing state teardown, including queue completion |

These intervals are **inclusive** and can overlap: do not sum them.
In particular, program creation can occur inside preconditioner setup,
optional preparation or iterations. Asynchronous operations may complete
in a later phase; these are not device execution times. Zero means no
measured elapsed time (including phases not reached), and -1 indicates an
invalid clock interval. Native CPU factorization/hierarchy construction
before the resident attempt is outside these timers. Compare `total_s`
with the benchmark's `wall_s` for the overall cost. Existing
`solver->ptime` accounting is intentionally unchanged.

## Solver and preconditioner coverage

```sh
export LIS_OPENCL=1
export LIS_OPENCL_CG=1
export LIS_OPENCL_BICGSTAB=1
export LIS_OPENCL_GMRES=1
export LIS_OPENCL_VERBOSE=1
```

Use ordinary LIS options:
```text
-i cg       -p none   -scale none -print none -maxiter_noimp 0
-i cg       -p jacobi -scale none -print none -maxiter_noimp 0
-i bicgstab -p jacobi -scale none -print none -maxiter_noimp 0
-i gmres    -p ilut   -scale none -print none -maxiter_noimp 0
-i fgmres   -p mfamg  -scale none -print none -maxiter_noimp 0
-i cg       -p mfamg  -scale none -print none -maxiter_noimp 0
```

| Path | Implemented experimental subset |
| --- | --- |
| CG/PCG | Identity/Jacobi/supported MFAMG V-cycle (FP64 only), SPD assumed, positive reciprocal diagonal |
| BiCGSTAB | Identity/Jacobi/eligible ILU/ILUT(P), deterministic shadow residual |
| GMRES | Restarted Arnoldi basis, fixed native precon, restart <= 128 |
| FGMRES | Stored preconditioned basis, fixed native precon or supported MFAMG V-cycle; no application stop hook |
| Jacobi | Exact reciprocal diagonal from native LIS preconditioner |
| ILU(k)/ILUT | Native FP64 or row-scaled binary16 scalar factors built on CPU, GPU dependency-level forward/backward triangular solves |
| ILUTP | Ordered native FP64 or packed FP32 factors, eligible native scaled FP16 factors, row/column permutations and equilibration on GPU |
| MFAMG, smoothed aggregation | `-mfamg_smoothed_aggregation 1..4`: hierarchy built on CPU, complete V-cycle on GPU with block SELL operators (the finest one also serves the resident SpMV) and an explicit dense inverse of the last level; `LIS_OPENCL_MFAMG_STORAGE=fp32` applies; single device, serial, FP64 solvers |
| MFAMG | Scalar/multivector aggregate CSR hierarchy, weighted or block Jacobi, GPU restriction/prolongation and smoothing, native dense LU, sparse terminal smoother and eligible Star/Schur on GPU; singular dense fallback on CPU |
| MPI | Local CSR GPU SpMV and opt-in distributed resident Krylov, host-staged packed halos, global scalar reductions and per-rank device selection |

A near-nullspace set with `lis_solver_set_near_nullspace` keeps a solve on the
CPU. For MFAMG it is only the interpolation basis of the hierarchy, so the
device V-cycle can be requested with `LIS_OPENCL_MFAMG_NEAR_NULLSPACE=1`
(any other preconditioner and the balanced projected solve stay on the CPU).
The option is off by default: on a Quadro K1100M this V-cycle was 2-3 times
slower than the CPU on a 3-dof model problem with six rigid body modes. Time
both on your device. With `LIS_OPENCL_VERBOSE=1` a requested but unsupported
solve prints `not offloaded:` followed by the reason.

The resident paths require unsplit square CSR, real FP64, 32-bit indices,
one rank for the serial path, NRM2 convergence, no scaling, no output/history or stagnation
policy, no application monitor/convergence callbacks or nullspace handling.
CG must be used only with SPD matrices. ILU/ILUT(P) is restricted to
nonsymmetric Krylov methods and one OpenMP worker to preserve native
triangular semantics. Native packed FP32 and scaled binary16 factors are
supported when the native forward apply uses the corresponding packed
representation. RAS, Schur, FP16 with symbolic ILUTP, unsupported symbolic
state, non-CSR formats and other modes stay on CPU. MFAMG adapter
requires an assembled CSR hierarchy, scalar or multivector prolongation,
weighted or block Jacobi, and supported dense, sparse or Star/Schur terminal.
Native packed binary16 diagonal, prolongation and block LU coefficients
remain 16-bit in GPU memory. The kernels decode them exactly to FP64 using
integer loads and arithmetic (no cl_khr_fp16 required). This is compressed
storage, not reduced-precision arithmetic; uncompressed inputs stay FP64.
P and P^T are built on CPU in CSR form and remain resident on device.
Block Jacobi uses native pivoted LU (sizes 2..16), one work-item per block,
including a shortened final block and native scalar fallback for invalid
blocks. The setup checks valid-factor pivots and finite nonzero U diagonals.
Other unsupported contact-specific variants and SA-AMG remain CPU paths.
Grouped/vector MFAMG hierarchies with arbitrary row groups and packed,
variable-width block factors are not exported by the resident OpenCL
adapter. The native CPU preconditioner path remains available; this does
not disable independently eligible CSR SpMV acceleration.
MFAMG hierarchy and LU factor construction stay CPU. Nonsingular dense
terminal solves are resident on GPU by default; singular terminals preserve
the native rank-revealing CPU path.

Ordinary initial and final residual certification remain on CPU for
explicit resident solver modes. The verbose "resident METHOD certified"
message distinguishes actual OpenCL completion from a CPU fallback.
Passing a native integration test alone does not establish GPU execution.

## Optional MFAMG and ILU command buffers

Set `LIS_OPENCL_COMMAND_BUFFER=1` (or `auto`) to prefer recording a
device-only MFAMG V-cycle. The default is off. This path requires the
advertised final `cl_khr_command_buffer` version 1.0.0, an OpenCL 3.x
device and compatibility with the existing in-order queue. Older draft
extension ABIs are deliberately not called. The five entry points are
resolved per platform at runtime using the ABI subset from the pinned
Khronos cl_ext.h; no external extension header or link is required.

A single immutable plan records the full sequence of smoothing, SpMV,
restriction, dense/sparse/Star terminal and prolongation commands.
Each recorded command explicitly depends on the preceding sync point.
The plan owns two fixed FP64 staging vectors, so FGMRES can change its
input/output handles without mutable dispatch. Each replay uses two
device-to-device vector copies (no new host transfer) and one command
buffer enqueue instead of one enqueue per recorded kernel. A two-level
cycle with one smoothing pass on each side and a dense terminal records
seven kernels: after setup it uses three host submission calls instead
of seven, not counting argument setup or event queries. This is a
theoretical API-call reduction, not a measured speedup.

Recording, finalization or enqueue rejection falls back to the existing
ordinary queue. No simultaneous-use extension is required: if an event
is still pending, the next cycle uses ordinary in-order submissions.
A negative event status rejects the resident trial. Final certification
checks the outstanding event and the existing coarse failure flag.
Singular dense terminals requiring a host solve are never recorded.
Command buffers and staging buffers are released before the hierarchy.

The regression uses two distinct input/output buffer pairs, compares
against CPU arithmetic, checks one recording/two replays, and injects
an enqueue failure to test direct retry on capable runtimes. Otherwise
it verifies fallback and reports a skip for actual recording. A policy-only
mock test checks three chained sync points and pending/error/completed
event handling without an OpenCL runtime. CI
requests this path explicitly; an older software-runtime draft
extension does not establish support for the final 1.0 ABI.

### ILU / ILUT / ILUTP

The same preference enables an immutable command buffer for the native
ILU forward preconditioner application, including FP64, packed binary32
and row-scaled binary16 factors. It records all nonempty lower and upper
triangular dependency levels with explicit sync points, plus input/output
permutation and scaling kernels when present. The unmapped case performs
the recorded substitution in place on one fixed device staging vector;
the mapped case uses two staging vectors and the existing ordered work
buffer. Each replay makes two device-only copies and one command-buffer
enqueue. For example, three lower and three upper levels with ordering
require eight ordinary kernel submissions; replay reduces this to three
submission calls (one command buffer and two staging copies). These counts do not
measure speedup and the staging copies may dominate short solves.

The shared event helper guards against simultaneous replay; busy plans
use the ordinary queue, rejected recording/finalization/enqueue uses
the direct path, and a negative event status rejects the resident
trial. Both BiCGSTAB and (F)GMRES certify outstanding ILU events before
committing the candidate. A command buffer is released before its
factors. No adjoint, new factorization, or distributed ILU is added.

Regression tests exercise all six combinations of factor format and
ordering, compare two changing input/output buffer pairs against native
arithmetic, count the recorded levels and inject replay rejection when
supported. A runtime without final command-buffer 1.0 tests fallback
only. CI also runs the 23 solver/preconditioner cases with the preference
enabled. Verbose diagnostics report actual recording/replay/fallback
and busy counts. A no-runtime mock test checks that in-place staging
records the four expected dependency levels and argument setup without
an extra copy.

## Optional subgroup reductions

`LIS_OPENCL_REDUCE=portable` is the default (also used for invalid
policy strings). Set `LIS_OPENCL_REDUCE=subgroup` or `auto` to opt in
to subgroup DOT and paired DOT on selected OpenCL C 3.0/3.1 compilers.
Both opt-in names currently express the same preference, not a measured
autotuner or a strict subgroup requirement. The separate optional
program is built lazily once per solve, guarded by the standard
`__opencl_c_subgroups` feature, `cl_khr_subgroups` extension, or
OpenCL C 3.1. A failure to compile/create kernels or select legal local
sizes leaves the main program usable. A failed optional reduction
disables this program and restarts the reduction from its original
device input vectors using the portable kernel; a subsequent portable
failure retains the existing CPU fallback.

The kernels use FP64 subgroup sums, one local-memory partial per subgroup,
one work-group barrier and a leader sum of subgroup partials. They do
not hard-code subgroup width, number of subgroups, or vendor warp
size. Local memory is conservatively allocated for the full work-group;
multi-pass scratch and scalar readback remain unchanged. Stable NRM2
always uses the portable hypot reduction; subgroup reductions do not
replace it with an unsafe sum of squares. Floating-point addition order
can differ, so independent final residual certification still applies.

Verbose counters distinguish successful subgroup DOT/paired DOT and
fallbacks. The standalone runtime test compares both paths on 1027
elements and a single element, checks stable NRM2, and injects a missing
optional kernel to exercise retry when the feature is available.
CI also runs native solver cases with the subgroup preference enabled.
A software runtime lacking subgroup support tests fallback, not actual
subgroup execution. Hardware timings and validation remain necessary.
No additional SDK, extension library, or mandatory compiler is needed.

## ILU compressed factor storage

The existing native CPU factorization and compression policy remain
authoritative. The adapter borrows the half representation only during
setup and validates that its symbolic pattern matches the current L/U.
It never expands half or FP32 factors to FP64 in device memory. GPU
triangular kernels use integer IEEE decoding to FP64, including native
row-wise binary16 exponents and binary32 subnormal values, without
requiring half hardware or single-precision denormal arithmetic.
FP64 reciprocal diagonal, ordering and scaling remain unchanged.

```text
# Ordinary native ordered ILUTP packed binary32
-i fgmres -p ilut -ilutp 2 -ilutp_full 1 -ilutp_threshold 0
# Native binary16 storage (optional --enable-half build)
-i fgmres -p ilut -precon_half 1
```

The above are LIS solver option strings, used with the existing
LIS_OPENCL=1 and LIS_OPENCL_GMRES=1 environment variables and resident
path eligibility options. Half mode 1 retains the native quality probe;
mode 2 skips that probe only if explicitly requested. The GPU does not
choose a new compression policy or refactor the matrix. Off-diagonal
values occupy 8/4/2 bytes for FP64/FP32/FP16, respectively; FP16 also
requires 2 bytes per row per factor for its exponent. Index, level
scheduling and diagonal memory are not compressed. These are storage
savings, not measured speedup. Nonfinite restored coefficients, invalid
triangular dependencies or incomplete packed factors reject the trial.

Verbose diagnostics report the actual ILU format and L/U value-buffer
bytes. The standalone regression checks all three formats with and
without row/column permutations; CI integration exercises native FP32
ILUTP and FP16 ILUT explicitly. The code only implements forward
preconditioner apply, not a new adjoint, RAS, Schur or distributed solve.

## MFAMG resident dense terminal

The existing native LU factors and pivot sequence are uploaded once.
One work-item performs pivoting and forward/back substitution for up to
64 unknowns, with FP64 arithmetic. No coarse RHS/solution host transfer
is needed during a nonsingular V-cycle. The small serial kernel is a
latency-oriented baseline, not a claim of faster dense arithmetic.

`LIS_OPENCL_MFAMG_COARSE=auto` (default) uses GPU for finite nonsingular
LU and retains the native CPU rank-revealing path for zero U diagonals.
`cpu` forces the reference host solve, and `gpu` rejects any terminal
that cannot use device LU. An invalid policy/factor or allocation error
rejects the resident trial. For native sparse/Star terminals, auto and gpu select the supported device
path; cpu rejects the resident trial and uses the ordinary CPU solver.
A device numerical error poisons the coarse vector and sets a sticky
flag checked before final Krylov certification; no per-cycle flag read
is needed. Existing transactional fallback and true residual certification
remain mandatory. Verbose teardown reports GPU/CPU coarse launch counts.

For a nonsingular MFAMG hierarchy this removes two blocking coarse-vector
transfers per V-cycle, while the outer Krylov algorithm still uses CPU
scalar control and final residual certification.

## Sparse and Star/Schur terminals

A native sparse terminal is not an exact solve. Its already configured
1..32 weighted- or block-Jacobi passes are enqueued on the resident CSR
level, with no dense allocation, transfer or change in pass count.
LIS_MFAMG_SPARSE_TERMINAL and LIS_MFAMG_SPARSE_TERMINAL_PASSES retain their
native meaning; the OpenCL adapter reads the prepared state, not the
environment anew.

The native Star/Schur terminal is accepted for up to 8192 unknowns and
a nonsingular Schur core of at most 64 unknowns. Core/leaf maps, reciprocal
leaf partners (isolated 1x1 or 2x2 blocks), inverse leaf coefficients,
F/G coupling and the existing Schur LU are validated and uploaded once.
Independent work-items compute inverse leaf corrections, core RHS, leaf
RHS and scatter; the existing dense device LU solves the Schur core.
A separate CSR kernel evaluates the native componentwise backward-error
criterion (1e-9 times the row scale), setting a sticky failure flag via
integer atomics. Final Krylov certification rejects any trial with this
flag. No terminal vector is read to the host. This preserves the native
factorization and acceptance criterion, although floating-point ordering
can differ. Unsupported or failed trials fall back to the CPU solver.
Single-level hierarchies may use caller-owned device vectors directly.

Diagnostics report star/sparse application counts. Tests cover a
two-level sparse cycle with three passes, an invalid pass count, a
single-level nonsymmetric Star/Schur case with noncontiguous core and
paired/scalar leaves, and rejection against a deliberately altered CSR
operator. The AMD RX 9060 XT primitive tests and thermal1 sparse-terminal
FGMRES/MFAMG benchmark exercised device execution in earlier revisions;
this is not qualification of all MFAMG variants or physical MPI support.

## MFAMG compressed storage

For an already packed native coefficient array, GPU storage is 2 bytes
per value rather than 8, a 75% reduction in coefficient bytes. The device
loads uint16 values and decodes IEEE binary16 exactly in FP64. This applies
to D, P, P^T and block LU independently. Indices, pivots, CSR matrices,
Krylov vectors and FP64 scratch buffers are not compressed. This is not a
claim of 75% reduction in total memory or of faster kernels. Existing LIS
half-storage policy determines which native inputs are packed.

## MPI and multiple devices

```sh
./configure --enable-mpi --enable-opencl
make -j
LIS_OPENCL=1 LIS_OPENCL_MPI_CG=1 LIS_OPENCL_DEVICE=local-rank \
    mpirun -n 2 ./test/test_opencl_mpi --cg
```

The standalone ghost-column test without `--cg` now uses CPU in production
builds; the software-device CI build still exercises the standalone GPU
code using PoCL. For experimental host-staged MPI SpMV within a solve,
set `LIS_OPENCL_GENERIC_SPMV=1` in addition to the normal opt-in.

For two physical GPUs on one node, local rank 0/1 can use compatible
device 0/1 respectively. This is one GPU per MPI rank. A separate
non-MPI multi-device CSR path is described below.

### Experimental distributed resident Krylov

```sh
export LIS_OPENCL=1
export LIS_OPENCL_MPI_CG=1
export LIS_OPENCL_DEVICE=local-rank
export LIS_OPENCL_VERBOSE=1
mpirun -n 2 ./test/test_opencl_mpi --cg
```

Use ordinary LIS CG options (`-i cg -p none` or `-i cg -p jacobi`)
and the resident convergence/scale/output restrictions above. For nonsymmetric
matrices use `LIS_OPENCL_MPI_BICGSTAB=1` or `LIS_OPENCL_MPI_GMRES=1` with
BiCGSTAB, GMRES or FGMRES; all use identity or native Jacobi. GMRES/FGMRES
support restart sizes 1..128 and retain the small Hessenberg solve on CPU.
Requires a real FP64 unsplit CSR matrix (SPD for CG), 32-bit indices, nonempty local rows
and nonzero counts, unpadded contiguous native ghost imports, identical
iteration/tolerance/normalization settings on all ranks and eligible
devices on every rank. Unsupported cases collectively retain the
native solver. Distributed ILU/MFAMG, random-shadow BiCGSTAB, custom flexible
preconditioners and non-CSR remain unsupported. Existing MPI local SpMV
remains available.

Each rank uploads its local CSR once. X/R/P/Q/Z stay on the device;
P includes space for imported ghost values. GPU gather packs only native
export entries, reads them to the host, MPI_Alltoallv exchanges these
entries using the prepared LIS communication table, and GPU scatter
updates only imported positions. Counts are cross-checked before the
first exchange. No GPU-aware MPI, vendor interconnect SDK or extra
numerical library is required. The default uses blocking all-rank collectives. Set
`LIS_OPENCL_MPI_OVERLAP=1` to opt in on all ranks to MPI-3 Ialltoallv
and split CSR: enqueue local-column contribution, flush the device queue,
wait for MPI and then scatter ghosts and add the remote contribution.
A pending MPI request is completed even if local kernel submission fails.
Setup votes on availability and falls back to blocking exchange if the
optional path cannot be enabled on every rank. The two CSR traversals may
cost more than they save; actual MPI progress and overlap are unmeasured.
No sparse neighbor communicator or GPU-direct transport is implemented.

Local GPU dots are combined with MPI_Allreduce. Global NRM2 combines
local hypot norms via max scaling and a sum of normalized squares.
Rank-wide status votes precede communication and convergence decisions:
a missing runtime, invalid device, allocation or OpenCL operation failure
or exhausted trial triggers collective rejection without committing X.
MPI transport failures themselves follow the MPI error handler; this is
not MPI fault tolerance or process-loss recovery. Identical normal solver
invocation across ranks is required. An OpenCL-enabled MPI CG build
performs one eligibility vote for each supported Krylov invocation even
when opt-in is absent.

On candidate convergence, owned X is downloaded and its halo exchanged
once more for independent CPU CSR residual certification. All ranks
commit only after the global residual passes. No intermediate full
vector is read during successful iterations. Verbose diagnostics report
rank, iteration count, halo exchanges and export/import counts.
No measured distributed MPI speedup or physical MPI GPU qualification
is claimed. The separate single-process row-partitioned multi-device
primitive was exercised on two AMD GPUs in earlier revisions.

The MPI CI job compares ordinary CPU CG/PCG and six nonsymmetric
Krylov/preconditioner combinations with resident execution on two ranks,
including blocking and overlapped halo modes, checks actual per-rank certification and halo
counts, and tests collective fallback for mismatched opt-in, an invalid
device on one rank, and a CI-only injected failure after the first
iteration. Timeouts detect hangs. The software runtime is a test-only
dependency, not a production requirement.

### Single-process multi-device CSR SpMV

Set `LIS_OPENCL=1 LIS_OPENCL_DEVICES=0,1` in a non-MPI build and invoke
an ordinary LIS solve. This is an explicit opt-in to generic host-staged
SpMV; standalone matvec remains CPU. Two
to sixteen distinct compatible device ordinals are accepted. Each GPU
owns a contiguous balanced row slice with separately cached CSR and
a replicated full input vector. Kernels are submitted across queues
before readback; results are staged and copied to the caller only when
all slices succeed. Unchanged CSR slices are compared with exact snapshots
and not reuploaded; x is replicated and transferred each time. Invalid
selection or unavailable devices reject the offload. An empty slice rejects
only that matrix before modifying the device states or output; a later
matrix with nonempty slices can retry. This is not a full resident multi-GPU Krylov
solver: the native host solver controls vector operations, and no
peer-to-peer communication is assumed. The explicit list takes precedence
over resident serial Krylov options. The policy test checks balanced
partitions and malformed lists; the runtime test requires a second
compatible device for actual two-device execution and otherwise checks
rejection without modifying output.

## Optional offline SPIR-V

The default remains embedded OpenCL C. No SPIR-V translator or Python
is required for normal compilation or runtime. If desired, generate an
offline module from the exact current kernel source with a matched
Clang/llvm-spirv pair and spirv-val (optional developer tools):

```sh
python3 tools/build_opencl_spirv.py lis.lisspv --clang clang-18 --translator llvm-spirv-18
export LIS_OPENCL_SPIRV="$PWD/lis.lisspv"
```

The optional builder emits SPIR-V 1.0, spir64, and validates the module
for OpenCL before writing a source-fingerprinted envelope. The loader
requires OpenCL >=2.1, a 64-bit-address device advertising SPIR-V,
bounded little-endian module size, matching current source fingerprint
and all kernel names/argument counts. Build/ABI/capability rejection
falls back to embedded OpenCL C. The fingerprint detects stale source
revisions, not tampering; only use trusted locally generated modules.
Subgroup kernels remain a separate source-built optional program.
No precompiled binary is bundled. Actual SPIR-V generation and runtime
execution require the optional toolchain and compatible runtime; the
manual CI input `build_spirv=true` enables that separate job.

## Validation

```sh
cc -std=c11 -O2 -Isrc/matvec/opencl_headers test/test_opencl_csr.c -ldl -lm -o test_opencl_csr
./test_opencl_csr --policy-only
./test_opencl_csr
```

Omit -ldl where not needed. Exit 77 means no suitable device/runtime;
the no-device fallback contract is checked. Tests cover language selection,
matrix mutation/reuse/resize, ghost columns, vector BLAS, stable norms,
cooperative SpMV on irregular/empty rows, fused vector operations and alias rejection,
transactional resident CG/PCG/BiCGSTAB/GMRES, ILU level solve and ordered
factor mapping, paired DOT and scalar/multivector two-level MFAMG cycles
against CPU arithmetic, including packed inputs and invalid row rank.
Block smoothing tests cover all combinations of packed/unpacked diagonal
and LU, pivoting, singular-block scalar fallback, shortened final blocks,
invalid pivot rejection and coefficient-buffer byte accounting.
Dense terminal tests include sizes 1, 2 and 64, pivoting, singular factor
rejection, nonfinite RHS and a sticky device error after a subsequent
successful kernel. CPU/GPU V-cycle references and launch counters distinguish
actual device LU from the native callback.

```sh
OMP_NUM_THREADS=1 LIS_OPENCL=0 ./test/test_opencl_cg
OMP_NUM_THREADS=1 LIS_OPENCL=1 LIS_OPENCL_CG=1 LIS_OPENCL_BICGSTAB=1 \
  LIS_OPENCL_GMRES=1 LIS_OPENCL_VERBOSE=1 ./test/test_opencl_cg
```

The native integration test exercises 20 solver/preconditioner combinations
without half support, and 23 with the existing optional --enable-half
configure flag. Software-runtime CI requires successful resident solves
and actual FP16/FP32 format diagnostics in both CSR kernel modes.
The OpenCL native validation workflow includes CPU-only and no-SDK builds,
readelf dependency inspection, a software OpenCL runtime (PoCL) for actual
kernel execution, and two-rank MPI ghost-column and resident Krylov tests. PoCL and MPI
packages are CI-only for the relevant jobs, not production GPU dependencies.
LIS_OPENCL_TEST_CPU_DEVICE is an isolated CI build flag, never enabled in
production. Software execution is not a GPU performance benchmark.

## Benchmark on exported CalculiX matrices

The native benchmark accepts Matrix Market matrix and RHS files, or
"known" to construct b=A*ones. Use identical input and tolerances:

```sh
OMP_NUM_THREADS=1 LIS_OPENCL=0 \
  ./test/bench_opencl_native K.mtx f.mtx cg jacobi 1e-10 > cpu.csv
OMP_NUM_THREADS=1 LIS_OPENCL=1 LIS_OPENCL_CG=1 LIS_OPENCL_VERBOSE=1 \
  ./test/bench_opencl_native K.mtx f.mtx cg jacobi 1e-10 > gpu.csv 2> gpu.log
```

The CSV records requested mode, dimensions, actual solver status (not
just the API return code), iteration count, LIS residual, independent
CPU relative residual against a snapshot of the original CSR and RHS,
wall and LIS timing. Snapshot and verification are outside the timed
solve. Both residuals must meet tolerance. Check gpu.log for actual
resident completion. Run multiple independent samples, record GPU model,
driver, FP64 capability, thread count and matrix structure, and compare
against both single-worker and tuned OpenMP CPU baselines. Do not compare
fallback runs as GPU timing. Actual CalculiX integration and hardware
benchmark results are not supplied by this draft.

### Native CalculiX export conversion

The checked CalculiX fork's
[matrixstorage.c](https://github.com/3rav/CalculiX-1/blob/f3e61d3ccb531215e9e74c3330c2f7e20c8fabdc/matrixstorage.c)
writes one-based upper-triangle triplets sorted by column and then row
to .sti/.con, including diagonals. The optional stdlib-only converter
validates that layout and emits symmetric Matrix Market lower-triangle
storage without assuming positive definiteness or inventing an RHS.

```sh
python3 tools/calculix_matrixstorage_to_mtx.py model.sti K.mtx
python3 tools/benchmark_opencl.py ./test/bench_opencl_native K.mtx known \
  --solver cg --precon jacobi --repeats 5 --threads 1 --out ccx-run
```

For real applied loads replace `known` with an independently exported
compatible RHS vector. The benchmark runner alternates CPU and GPU
process order, records every raw sample and diagnostic log, hashes
input files and executable, and computes median speedup only when every
run converges and every GPU run has resident certification. It refuses
nonempty output directories. CPU fallback is never counted as a GPU
measurement. The CI fixture emulates the native triplet format; it is
not an actual CalculiX solve. The separate CalculiX repository is not
modified; direct linked solver integration and actual models are still
qualification work.

## Hardware qualification (real GPU, fail closed)

Build the current source normally with OpenCL enabled (optionally
`--enable-half`), then run the test binaries on a GPU-equipped system.
The following optional standard-library Python runner does not install
dependencies, change the build or submit anything to a server:

```sh
python3 tools/qualify_opencl.py --test-dir test --device 0 --out qualification-gpu0
# For a --enable-half build and an OpenCL 3.1 device with required capabilities:
python3 tools/qualify_opencl.py --test-dir test --device 0 --half \
  --require-cl31 --require-subgroups --require-command-buffer --out qualification-cl31
```

Add `--require-multigpu` on a machine with two compatible devices or
`--spirv /path/to/trusted.lisspv` to require actual offline IL selection.
Default qualification checks the no-runtime policy suite, native CPU
reference, actual device primitives, and every native solver/preconditioner
case with scalar and cooperative CSR kernels. A CPU test device, missing
GPU diagnostics, any fallback, nonzero process status or missing required
capability rejects the qualification. The expected case count is 20
without half and 23 with half. Logs include the selected GPU vendor,
device, driver and compiler version, and summary.json includes executable
SHA-256 digests, configuration and failure reasons. Use a fresh output
directory per device/driver combination. This runner does not cover MPI,
real CalculiX models, or distributed preconditioner qualification.

The runtime now checks binary64/int32 host representation and matching
device byte order before uploading raw buffer data. A failed solve-scope
allocation disables offload for that invocation and any nested invocation;
it cannot borrow the parent scope. CI includes a test-only injection of
this failure and policy-only UBSan tests. No production failure-injection
knob is exposed.

## Private implementation layout (upstream preparation)

`src/matvec/lis_matvec_opencl.h` is the single private include entry point.
The following implementation fragments are deliberately included in order
in the same translation unit, not compiled as separate objects or exposed
as public headers. This preserves static state ownership and inlining.

| Fragment (`src/matvec/`) | Responsibility |
| --- | --- |
| `lis_opencl_kernels.h` | Exact embedded base/optional/subgroup OpenCL C |
| `lis_opencl_device.h` | Runtime/device capabilities and host layout |
| `lis_opencl_state.h` | Private state, factor layouts and profiling |
| `lis_opencl_context.h` | Context/program lifetime, cache and buffer ownership |
| `lis_opencl_spmv.h` | CSR geometry, dispatch and host-staged SpMV |
| `lis_opencl_vector.h` | Vector operations and reductions |
| `lis_opencl_krylov_ops.h` | Fused operations, measured tuning and time budgets |
| `lis_opencl_ilu.h` | Triangular factors, dependency scheduling and application |
| `lis_opencl_cg_bicgstab.h` | Resident CG/BiCGSTAB and CPU certification |
| `lis_opencl_gmres.h` | Resident GMRES/FGMRES and CPU certification |

The existing MFAMG, MPI, multi-device and loader headers keep their roles.
`tools/build_opencl_spirv.py` extracts the same source from its new home.
This mechanical split does not change kernel text, solver recurrence,
public ABI, runtime policies or the default-disabled experimental status.
Regenerate the Autotools build files before rebuilding an existing checkout
(e.g. rerun `configure-opencl.sh` with the original configure options).

## Recorded hardware evidence (not a release qualification)

- Revision `0f863ffc5506de236e43382bf310fbbd3e6e9447` passed strict
  optimized qualification on Windows UCRT64, RX 9060 XT, OpenCL 2.0,
  FP64, half storage enabled: 10/10 test groups, 138/138 resident
  certifications. The same revision selected cooperative ILUT on sme3Da
  twice (30.5095 s median, independently certified, versus 9.178 s CPU
  in the same benchmark). The device-selection pilot chose CPU in that
  case (10.334 s including the rejected GPU preparation/pilot).
- Earlier revision `34cbf69a` measured combined context/tuning cache
  warm-solve speedups of 1.13x to 3.24x on four CG/Jacobi matrices on
  the same AMD device. These are repeated solves in one process, not
  single cold solves or a claim of universal acceleration.
- NVIDIA Quadro K1100M (OpenCL 1.2) measurements and resident tests
  were obtained on earlier revisions only. Intel and macOS have not
  been qualified. Latest review fixes require requalification; optional
  extensions, physical distributed MPI and release status remain open.

The optimized qualification also includes three fresh CG/Jacobi systems
in one process (unless offline SPIR-V is requested, which disables the
context cache). It requires a measured tuning miss, a cache hit with
changed coefficients, and a miss with changed column indices but equal
matrix dimensions/nnz. Each case must solve the current operator and RHS
with independent CPU residual verification. This test is added for the
review fixes and has not yet been run on a physical GPU.

## Open qualification gates

- Full checkout/build of the exact upstream target, current CI results,
  and physical qualification of the review-fix revision.
- Fresh NVIDIA and Intel hardware tests; OpenCL C 3.1 and optional
  capabilities where supported. No unmeasured speedup is claimed.
- Broader LIS semantics (history, custom convergence, scaling, nullspace,
  mixed precision, block formats and non-CSR paths).
- Complete MFAMG/AMG variants beyond the supported scalar/block and terminal subsets and additional parallel ILUTP modes; distributed preconditioners,
  neighbor-only halo exchange and fully resident single-process multi-GPU Krylov beyond the row-partitioned SpMV baseline.
- Benchmark and tune the provisional SpMV strategy on representative matrices.
- Qualify subgroup reductions, generated SPIR-V and command buffers on actual devices; no additional mandatory toolchain or library.
- Integration with actual CalculiX exports, realistic scale and repeatable
  performance/memory benchmarks, code review and release qualification.

## Reviewed LIS 2.1.27 FP64 stage

This integration reuses the historical advanced FP64 snapshot (`947ecb8c`) and the newer device-resident CGS2 kernels and tests (`1e779c68`). It intentionally supersedes the earlier scalar/Krylov smoke suite with the existing full native suite. MPI is now supported by the advanced FP64 implementation; the earlier scalar-only MPI restriction no longer applies. Host-staged CSR validates kernel completion and preserves diagnostics on failure. FP32/mixed modules remain in the full reference branch for the next stage. Physical GPU qualification and regenerated distribution files remain release gates.

## Reviewed FP32/mixed integration

The full FP32/mixed modules, adaptive precision selection, bounded CSR/work caches, weighted multi-device partition and qualification tools are reused from the performance reference 1e779c68. See [doc/opencl-fp32.md](doc/opencl-fp32.md) and [doc/opencl-upstream-review.md](doc/opencl-upstream-review.md). The reviewed FP64 host-staged event checks remain in place. No new hardware performance result is implied by integration.

## Explicit sparse and block factor policies

The following opt-in paths use serial real FP64 FGMRES with `LIS_OPENCL=1`, `LIS_OPENCL_GMRES=1`, `LIS_OPENCL_ADAPTIVE=0`. They do not automatically select a preconditioner.

- `LIS_OPENCL_ILU_TNS_DEGREE=0..16`: fixed polynomial triangular approximation to supported native ILUT factors. Ordered, equilibrated, symbolic and packed native factors are not admitted by this policy.
- `LIS_OPENCL_PARILUT_FILL=1..4`: bounded sparse ParILUT trial for `-p ilut`, with strictly sorted, duplicate-free input CSR, privately scaled values, bounded candidate growth and numeric sweeps. Unsorted or duplicate columns are rejected; the original CSR is not reordered. The experimental sparse path is limited to 8192 rows and a 16-entry cap per strictly lower and upper row (at most 33 entries including the diagonal; over-cap input rows are rejected); unsupported factors, numerical rejection or a failed certificate fall back to CPU.
- `LIS_OPENCL_PRECON_AUTO=block3|block6|block3-local|block6-local|block3-lu|block6-lu|block3-ilu0|block6-ilu0`: explicit selection (despite the historical option name) for `-p jacobi` and 3/6 consecutive DOF per block. Ordinary block Jacobi (`block3`/`block6`) requires a conservative sufficient SPD screen, not just SPD: exact symmetry, strict positive diagonal dominance, finite positive inverse diagonals, sorted unique CSR columns, at most 8192 rows and 262144 nonzeros. General SPD finite-element matrices may fail this screen; verbose mode reports the rejection reason and the original CPU preconditioner remains available. All block variants require one OpenMP thread; local variants check local factors, LU uses pivoting, sparse block ILU0 preserves the original block pattern. A matrix dimension not divisible by the block width or incompatible policies are rejected. `LIS_OPENCL_PRECON_AUTO=0` is equivalent to leaving the selector unset; unknown values are rejected with a verbose diagnostic. Explicitly disabled (`0`) command-buffer, recycle and ILU batching switches do not prevent block execution. FSAI-specific options remain incompatible. None of these modes changes the CPU preconditioner. The device trial must satisfy the original physical residual before publishing a solution.

ISAI LS and row-quality diagnostics (including `LIS_OPENCL_ISAI_DIAG=1`) require `LIS_OPENCL_VERBOSE=1`. Failed private ISAI candidates release only their own resources; the exact factor and its schedule remain owned by the active state. A release failure disables the device path.

Use the source kernel build or regenerate offline OpenCL modules for the changed kernel source fingerprint. Adaptive candidate selection, recycling-specific composition and distributed MPI support are outside these explicit extensions. No physical GPU speedup is implied by host or software OpenCL tests.


### Opt-in measured preconditioner selection (experimental)

`LIS_OPENCL_PRECON_AUTO=tns|tns-guarded|tns-cache|tns-revalidate|isai|isai-cache|parilut|parilut-cache` compares the existing exact FP64 ILUT with a bounded alternative before an eligible serial FGMRES trial. Use `LIS_OPENCL=1 LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_GMRES=1` and ordinary unscaled, unpermuted FP64 ILUT (one native factorization thread). The pilot accepts no packed or symbolic factors, incompatible explicit preconditioner options, MPI or multi-device execution. Candidate preparation and action-quality checks use private data. Bounds include 8192 rows, 262144 nonzeros, at most 512 levels per triangular schedule and at least eight available trial iterations. The comparison measures completed applications, independently checks `r-Az` on the original CSR, includes candidate setup cost and uses a 10% margin. The guarded variant can skip an unnecessary candidate for a sufficiently small exact-factor defect. These are heuristics, not convergence or speed guarantees; the final solution must still pass the original physical residual certificate.

`LIS_OPENCL_PRECON_AUTO=fsai|fsai-cache` compares Jacobi and FSAI (cap 3) using two Jacobi trials surrounding one FSAI trial. It requires the conservative exact-symmetry and strictly positive diagonal-dominance screen used by ordinary block Jacobi. `multi|multi-cache` compares exact ILUT, TNS degree 4, ISAI and ParILUT fill 1, bracketing the alternatives with exact trials. Each private trial has at most 64 iterations (or the original smaller trial budget); the total pilot work can be three or five times that per-trial budget plus setup, and is **not** a single 64-iteration or wall-clock cap. All full-solve trials must certify before a measured selection can be published or cached. If a later trial fails after the first baseline was synchronized and certified, the private first baseline is independently recertified on the original operator, the partial comparison is rejected, and further device use and decision retention are disabled for the solve. The separate `adaptive baseline recovered` diagnostic reports a certified result, not valid performance evidence. If no such baseline certifies (including rejection on a cache hit), native CPU recovery remains available. These explicit experiments may cost substantially more than an ordinary solve, especially on cold or changing inputs.

With context caching enabled, the cache variants retain only a bounded exact decision key (at most 8 MiB), not a solution or an alternative factor. Except for `tns-revalidate`, keys include the actual RHS, initial iterate and residual; the revalidation variant instead checks the new RHS against the existing action-quality rule. Keys include original CSR, relevant factors, tolerance, budget and execution policy. Decisions expire after eight uses, and only a certified solve with actual applications may retain a decision. A fresh solve always performs independent certification. Decision keys share the existing 128 MiB idle payload limit with inverse, recycle, tuning and persistent SELL snapshots. No cap here represents total process or driver memory.

`tools/benchmark_opencl_reuse.py` adds controlled inverse-cache, TNS/FSAI, adaptive TNS and block-factor comparisons plus a conservative same-measurement-group advisory. The SELL-cache comparison requires the preceding persistent SELL implementation. The advisory uses observed cold and warm times and verified residuals, not an automatic policy change. The native benchmark accepts an explicit equation-ordered Matrix Market interpolation basis for MFAMG (real general coordinate or array, maximum 16 columns); a synthetic constant basis is not a physical near-nullspace certificate. Keep the executable, matrix, RHS, hardware and measurement conditions fixed. A software OpenCL run is not physical GPU qualification. No new physical GPU speedup is claimed.
