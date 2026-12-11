# FP32 OpenCL foundation

This experimental private module adds native binary32 scalar CSR SpMV,
4-byte coefficient/vector storage, and precision-aware device discovery.
The original host LIS scalar type and FP64 solver dispatch are unchanged.
FP32 does not require the device to report FP64. The host still needs
the supported real binary64 / 32-bit index LIS layout.

The typed FP32 state shares the dynamic loader and resource lifetime
implementation, not a live FP64 context or buffers. The result is
published only after successful readback and a finite-value check.
Invalid indices, nonfinite data, conversion overflow and conversion
underflow to zero are rejected; original buffers remain untouched.
Devices may flush subnormals. FP32 error is not equivalent to FP64 error.

At the foundation stage there was deliberately no public precision switch. Directly replacing
SpMV in a native FP64 Krylov solver would contaminate its residual test.
The next stage must implement native FP32 vector operations and resident
trials with an independent FP64 CPU residual, and then iterative
refinement with bounded corrections and fallback.

No external numerical library, SDK or direct OpenCL linkage is required.
The hosted CI runtime is for tests only. A simulated missing-FP64 device
query verifies selection logic; actual single-precision-only hardware
qualification remains outstanding.

## Device-resident FP32 vector operations

COPY, SCALE, AXPY, DOT, NRM2 and identity/Jacobi use native float kernels.
Reduction partials and local scratch occupy four bytes per scalar. Every
reduction pass executes on the device; only the final scalar is promoted
to host double for control. Stable hypot avoids squaring large or tiny
values. Nonfinite reduction results and out-of-range scalar conversions
are rejected without publishing a host result. An enclosing trial must
abandon its device vectors on failure. The public solver remains FP64.

## Certified FP32 and mixed precision resident solvers

Use LIS_OPENCL=1 and the existing per-method switch, plus
LIS_OPENCL_PRECISION=fp32 or mixed. Default/unset is fp64. Unknown modes
use CPU; explicit auto is described below. Identity and fixed Jacobi
are supported for serial CG, BiCGSTAB, GMRES and FGMRES. Generic SpMV
remains CPU for non-FP64 modes. FP32 uses one normalized correction;
mixed uses at most eight, within the shared speculative iteration budget.
Every correction is solved with FP32 vectors and coefficients, then
applied to a private FP64 candidate. The original FP64 matrix and RHS
are used to recompute the residual on CPU. Insufficient convergence,
nonfinite values, invalid conversion or missing devices reject the entire
trial without publishing a partial iterate. ILU/MFAMG, MPI and multi-GPU were deferred to subsequent changes below. Physical GPU qualification is outstanding.

## FP32 preconditioner baseline

The FP32/mixed resident path now supports eligible serial ILU/ILUT and
ordered ILUTP with native FP32 triangular arithmetic, dependency levels,
permutation/equilibration and FP64 or packed FP32 host factors. Half,
RAS, active Schur and nonserial cases remain CPU. FGMRES can use a
weighted or fixed-block Jacobi MFAMG cycle with native transfers and
FP64 CPU coarse solve; grouped, star and sparse terminal cases reject to
native CPU. Physical qualification of the FP32 variants is required.

## MPI FP32 and mixed precision

Serial and MPI builds use the same local FP32 kernels. The MPI resident
identity/Jacobi trials exchange float halo entries through host MPI_FLOAT
buffers, reduce scalars in double, and recompute the original FP64 global
residual with MPI_DOUBLE halos before collectively accepting a solution.
Use LIS_OPENCL_MPI_CG/BICGSTAB/GMRES=1 (individual variables), LIS_OPENCL=1
and LIS_OPENCL_PRECISION=fp32 or mixed. Blocking halo only in this stage.
Rank-local setup and device failures vote collectively. Default FP64
retains the original optimized MPI backend. MPI FP32 preconditioners
beyond identity/Jacobi are not enabled.

## Single-process multi-GPU FP32

Set LIS_OPENCL_DEVICES=0,1 in an explicit serial FP32/mixed trial.
Contiguous CSR row slices have independent contexts and exact caches;
input is replicated and all finite slices are staged before publication.
The primary device retains vector recurrences; SpMV uses host staging,
not peer copies. Speedup is not guaranteed. Invalid selection, a failed
slice or failed original FP64 certification rejects the whole trial.
MPI with multiple devices per rank is described below. CI checks
absent-device fallback and two software devices when exposed.

Native integration tests require actual FP32/mixed ILU, ILUT and ordered
ILUTP certifications (12 cases). Native transfer metadata is accepted only after validating per-row
counts and coarse index bounds. MPI
regressions also cover rank-local failure during iteration and mismatched
precision requests, preserving collective fallback.

## Full integration

The FP32 module is isolated in its own compilation unit. Both paths use the
same loader, device declarations and discovery; the full optimized FP64
backend is retained for unset/fp64 precision. Unknown precision uses CPU.
MPI votes on precision before either resident path, and FP32/mixed trials
never invoke approximate generic SpMV for native certification. 

## Automatic precision selection

Explicit `LIS_OPENCL_PRECISION=auto` probes the selected compatible device
once per solve. For a single device it prefers FP64 when available; if
only FP32 is available it selects certified mixed precision. With an
explicit serial `LIS_OPENCL_DEVICES` list it selects mixed precision;
all requested slices must still be valid. No compatible runtime means CPU.
Device ordinals are relative to the compatible list for that precision.
MPI ranks must agree on the resolved mode or fall back collectively.
This policy does not predict speed or matrix conditioning and does not
try a second GPU mode after a rejected trial. The native CPU solver
remains the fallback. Unset precision remains FP64.

## Portable FP32 performance paths

Scalar CSR remains available. By default matrices averaging at least 32
entries per row may use one workgroup per row with a local-memory tree
reduction. `LIS_OPENCL_FP32_SPMV=scalar|group|tune` overrides selection;
`tune` warms both kernels and times three completed launches each, using
host wall-clock measurements, and keeps group only with a 10% margin.
Selection is cached until CSR bytes change. Optional fused CG/BiCGSTAB
updates reduce launches; `LIS_OPENCL_FP32_FUSE=0` restores separate
updates. Unsupported workgroup capability selects scalar. Numerical
certification remains independent. No performance gain is asserted until
physical-device measurements.

## Optional FP32 SELL-C-sigma

`LIS_OPENCL_FP32_SPMV=sell` requests a shared SELL-C-sigma layout with
binary32 coefficients. `LIS_OPENCL_SELL_C` accepts 16, 32 or 64;
`LIS_OPENCL_SELL_SIGMA` must be a multiple of C between C and 4096.
The default explicit SELL layout is C=32, sigma=256. CSR is authoritative;
layouts exceeding the padding or conservative 128 MiB packing/mirror
budget fall back to CSR. Execution errors reject the trial rather than
publish partial output. This option also works with mixed precision.

`LIS_OPENCL_SELL_CACHE=1` opts in to retention across solves when the
context and FP32 CSR caches are enabled. Exact CSR structure, device and
layout keys govern reuse, and changed coefficients refresh the retained
map. Rejected trials do not publish reusable SELL mirrors or output.
`LIS_OPENCL_FP32_SPMV=sell-tune` optionally measures qualified scalar,
group and SELL candidates in serial single-device solves, and
`LIS_OPENCL_SELL_TUNE_CACHE=1` retains the qualified selection when the
context and FP32 CSR caches are enabled. An uninformative scalar baseline
(e.g. zero output) is retried up to three times per uploaded matrix. The
16 MiB host scratch limit covers both comparison vectors; above it all
tuning candidates are skipped and scalar CSR is retained. The MPI build
and multi-device paths do not use this tuner. Verbose mode reports these
restrictions. Tuning is not a guarantee of
end-to-end acceleration. Set environment options before starting a solve;
do not mutate the process environment concurrently with LIS solves.

## Optional subgroup and offline IL

`LIS_OPENCL_FP32_REDUCE=subgroup` uses a separately compiled FP32 DOT
reduction when supported; NRM2 stays portable. Unsupported subgroup
compilers use the ordinary reduction. `tools/build_opencl_spirv.py
--precision fp32 OUTPUT` produces a trusted offline module; use
`LIS_OPENCL_FP32_SPIRV=PATH`. Fingerprint, IL support and kernel signatures
are checked before use. Incompatible modules use the embedded source. Modules produced before
FP32 SELL was added must be regenerated to use offline IL, even for CSR:
the source fingerprint and required kernel signatures have changed.
Rebuild with the command above; source fallback remains available.
Optional offline tools are not build dependencies.

## Optional FP32 command-buffer reductions

`LIS_OPENCL_FP32_COMMAND_BUFFER=1` records multi-pass portable reductions
with two bounded cached plans, explicit sync points and completion checks.
Unsupported extension ABI or recording failure uses ordinary kernels;
execution failure rejects the trial. Plans are cleared before vector
release and reduction reallocation. Actual extension use is distinguished
from portable fallback by counters. Offline FP32 compilation/validation
is included in the existing opt-in SPIR-V CI job.

## FP32 fixed-block MFAMG and transfers

Supports contiguous blocks of width 2–16, including a partial final
block, validated pivoted LU and scalar fallback for invalid blocks.
Multivector aggregate transfers follow native offsets/ranks; packed
binary16 host coefficients are decoded into FP32 without a device FP16
requirement. Dense terminal remains CPU FP64. Grouped arbitrary row maps,
star and sparse terminals remain CPU. Standalone numerical tests exercise
fixed blocks, rank-two transfers, packed FP16 coefficients and transactional
rejection of invalid pivots or transfer rows.

## MPI with explicit multiple devices per rank

FP32 and mixed MPI trials accept `LIS_OPENCL_DEVICES=0,1` (or another
valid list per rank). After the MPI_FLOAT halo exchange, the complete
local plus ghost vector is staged to each device. Row slices use
rectangular CSR, independent contexts and transactional output. Every
rank votes on local completion before continuing. Device assignment is
explicit; LIS does not reserve devices across ranks or predict speedup.
FP64 certification still exchanges original double candidates. Missing
or failed secondary devices cause collective CPU fallback. Software
CI may share devices across ranks; physical disjoint multi-GPU remains
unqualified.

## Hardware qualification and benchmarking

Build the opt-in serial OpenCL configuration without `LIS_OPENCL_TEST_CPU_DEVICE`.
The ordinary Automake test targets include the FP32 primitive and native
Krylov/preconditioner binaries. Run:

    make -C test test_opencl_fp32 test_opencl_fp32_krylov_native test_opencl_fp32_precon_native
    python3 tools/qualify_opencl_fp32.py --test-dir test --out qualification-fp32 --device 0

The optional `--require-subgroups`, `--require-command-buffer`, `--spirv`
and `--devices` flags require actual feature execution, not a fallback.
The qualification script refuses CPU runtime devices; logs and SHA256
hashes are retained. The existing FP64 qualification script is separate.
For representative Matrix Market systems, use the existing benchmark
with explicit `--precision fp64|fp32|mixed|auto --require-gpu` and a tolerance
appropriate to the numerical task. CPU and resident timings are comparable
only at the same tolerance and matrix/RHS. Physical GPU performance is not
inferred from PoCL CI. No external Python packages or numerical libraries.

## Adaptive inner tolerance and performance diagnostics

The FP32/mixed recurrence target is now `max(floor, min(0.1, 0.5*tol/relative))`,
where `relative` is the current original FP64 residual and floors are
1e-6 (FP32) and 1e-4 (mixed). Serial inner solves return finite private
corrections after recurrence convergence, even when the independently
computed rounded-operator residual is above the inner target. The original
FP64 residual and requested LIS tolerance remain the sole final acceptance
criterion; nonprogress and iteration budgets remain enforced. Verbose logs
show each correction's target, iteration count and original residual.
The benchmark CI includes a smaller shifted Poisson reproduction. This
change does not introduce persistent FP32 context caching, nor claim a
physical GPU speedup until hardware retesting.

## FP32 idle context and exact CSR reuse

`LIS_OPENCL_CONTEXT_CACHE=1` enables one exclusive idle FP32 context/program
entry in serial C11 builds with atomics. Only certified trials may store
an entry, and `lis_finalize` clears it. Device, loader and compiler version
must match. Queues, kernels, factors and work vectors are recreated.
`LIS_OPENCL_FP32_CSR_CACHE=1` additionally retains the three CSR buffers
and exact byte shadows, bounded to 64 MiB each for total device CSR and
host shadows (128 MiB combined). Changed values reupload only values;
changed indices or row pointers reupload their respective buffers. The
original FP64 matrix is always used in final certification. Offline IL,
MPI and explicit multi-device trials bypass idle caching. Both settings
are opt-in; no global public ABI or new dependencies. Timing gains must
be measured on physical devices.

## FP32 working storage and stable host norms

CG/BiCGSTAB/GMRES reuse private work allocations across corrections; set
`LIS_OPENCL_FP32_WORK_CACHE=0` to release them after each correction.
With context cache enabled, `LIS_OPENCL_FP32_WORK_CACHE=1` also retains up
to 64 MiB of work storage across accepted solves. Inputs are initialized
on every acquisition; no vector contents or factors are trusted across
solves. Host residual norms use scaled sum of squares in FP64, avoiding
per-row hypot calls without changing the original operator or tolerance.
Extreme norms and repeated native solves are checked in CI.

## Cooperative triangular FP32 solves

`LIS_OPENCL_FP32_ILU=coop` enables a portable single-workgroup kernel for
up to 64 consecutive exact dependency levels that fit the local width.
Lanes cooperate on row dot products; a local/global fence separates
levels. Larger levels keep the original scalar kernel. Default `auto`
tries batching for factors with combined average row length at least four;
`scalar` disables it. The original FP64 certificate is unchanged. The
optional offline kernel signature check includes the new kernel and fixes
the existing scalar triangular signature (8 arguments). CI forces actual
cooperative launches and native ILU/ILUT/ILUTP certification.

## Weighted FP32 multi-device partition

Default remains equal row counts. `LIS_OPENCL_FP32_MULTI_WEIGHTS=3,1`
assigns approximately three quarters of nonzeros to the first of two
explicit device ordinals; choose weights from hardware benchmarks.
`auto` uses compute units times reported clock as a rough heuristic,
not measured bandwidth. Missing properties restore equal partition.
Whole rows, at least one row per device and nonempty slices are required.
MPI may use distinct weights on each rank; collective certification
remains unchanged. The feature does not imply a performance gain on
heterogeneous devices because host staging and halo costs remain.

## Serial automatic performance profile

`LIS_OPENCL=auto` activates eligible resident CG/BiCGSTAB/GMRES/FGMRES
without separate method flags unless explicitly disabled. It leaves small
matrices (below 8192 rows or 65536 nonzeros) on CPU. Omitted precision or
`LIS_OPENCL_PRECISION=auto` selects mixed for identity/Jacobi at tolerance
at least 1e-8 when FP32 is available; otherwise capability-based FP64/mixed
selection applies. Explicit precision always wins. On identity/Jacobi the
warm CPU and selected GPU paths each run one warmup and three timed
preconditioner+SpMV+norm proxies; GPU must beat CPU by 20%. The CPU proxy
uses the current OpenMP team and original FP64 data. It is not a prediction
of complete solve time or iteration count, and includes neither setup cost
nor multi-device transfers. Invalid measurements select CPU. Existing FP64
ILU pilot is enabled by default; FP32 ILU/MFAMG and multi-device paths are
not timed by this proxy. Automatic mode enables bounded context, CSR and
work caches and structure tuning-cache policy unless explicitly overridden.
`LIS_OPENCL_ADAPTIVE=0` bypasses timing, `LIS_OPENCL=1` retains the previous
manual semantics. MPI remains explicitly enabled. All numerical acceptance
checks remain unchanged. The profile is opt-in and thresholds/heuristics
require physical hardware tuning; no performance gain is asserted.

## Performance audit and repeatable benchmarks

Host proxy normalization is outside the timed interval. Cache publication
holds no lock during driver resource release. MPI verifies final queue
completion collectively before committing the original FP64 iterate and
uses stable scaled FP64 host norms. CI adds a rank-local final-completion
failure test and address/undefined behavior sanitizers; the PoCL-backed
ASan test disables third-party leak reporting (not a full driver audit).
The existing `benchmark_opencl_reuse.py` accepts `--precision fp64|fp32|mixed`
and `--compare-cpu --threads N`; it requires every resident certification,
matching iteration counts and correct precision. `--allow-software` is for
CI only. The cold and warm medians and cache hit counts are separate.
The ordinary `benchmark_opencl.py` accepts explicit `--devices 0,1` and
`--weights 3,1` or `auto`; fallback cannot be counted as speedup.
Hardware retesting of this optimization branch is still required.

Audit note: LSan on the invalid numeric ordinal case with a loaded ICD
reported 85 bytes allocated inside an unloaded module, on the initial
`clGetPlatformIDs` call before LIS allocates platform arrays. This is not
proof of a driver leak, nor a clean leak audit. Leak checking remains on
for invalid policy before platform enumeration. Both runtime-backed
negative and positive cases retain ASan/UBSan with leak reporting off.
