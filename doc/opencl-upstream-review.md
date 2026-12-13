# OpenCL upstream review plan

## Scope and invariants

The combined development branch is `opencl-upstream-integration-fp32`.
The original `opencl-optimization`, `opencl-upstream-preparation`,
`opencl-upstream-integration` and independently tested
`opencl-upstream-pr3-fp32` branches remain separate. The combined branch
retains the optimized FP64 backend, with an isolated FP32/mixed module.
The default build, public scalar type and public headers remain unchanged.
No SDK, external numerical library, or direct OpenCL linkage is required.
MPI is still the existing optional LIS build configuration. Runtime OpenCL
is required only for offload. Software CI and optional offline toolchain
packages are test-only, not production dependencies.

## Review sequence

Use independently buildable commits and compare each proposed PR to its
actual intended base, not only to the whole development branch.

1. Private loader and API declarations: existing `opencl-upstream-pr1-loader`.
2. CSR SpMV, scope and exact cache: existing `opencl-upstream-pr2-spmv`.
3. Native resident Krylov and CPU certification: existing
   `opencl-upstream-pr3-krylov`.
4. Advanced native preconditioners (ILU/ILUTP/MFAMG).
5. Distributed CSR, MPI and multi-device paths.
6. Optional FP64 performance paths and offline tools.
7. Precision-aware discovery, isolated FP32/mixed module, FP32
   optimizations and qualification tools.

The last four review branches are not yet extracted from the combined
implementation. The existing first three review branches are historical
stages and must be retested after any rebase. No official upstream PR is
opened by this plan. The full integration branch is the reference for
behavioral equivalence, not proof that each proposed review slice is
independently ready.

## Release gates

- Complete full FP64 and FP32 CI on the exact candidate commit.
- Verify CPU-only and no-SDK builds, source distribution and no direct
  OpenCL import-library linkage.
- Verify native residual certification, unchanged-iterate rejection,
  rank-local collective fallback, and source/extension fallback.
- Run the existing FP64 qualification script and the new
  `tools/qualify_opencl_fp32.py` on actual GPU devices. Retain the logs,
  device and driver information, binary hashes and exact commit.
- Qualify FP32-only hardware, multiple physical GPUs, and disjoint
  per-rank device lists; record untested hardware explicitly.
- Require actual command-buffer replay or offline IL selection only
  on drivers reporting the relevant capability. Do not equate fallback
  success with feature execution. Subgroups and multi-device software
  execution do not establish physical-device performance.
- Use representative matrices and identical residual tolerances for
  CPU/FP64/FP32/mixed benchmark comparisons.
- Preserve unsupported native cases on CPU: arbitrary grouped MFAMG
  maps, star/sparse terminals in FP32, advanced distributed
  preconditioners, and unsupported layouts/precision.

Do not claim production hardware qualification or speedup from hosted
PoCL runs. Request review of the smallest validated slice first.

## Current review stack (r2)

Replayed on upstream `999e83655cf9efb9acfafc7ae8fb2badf6800bca`:

1. `opencl-review-r2-01-loader`
2. `opencl-review-r2-02-spmv`
3. `opencl-review-r2-03-krylov`
4. `opencl-review-r2-04-advanced-fp64` (consolidated preconditioners,
   MPI, multi-device and optional FP64 optimizations)
5. `opencl-review-r2-05-fp32` (complete FP32/mixed implementation)

Each branch is based on the previous stage. Stage 4 deliberately uses
an exact advanced FP64 snapshot rather than falsely claiming that coupled
modules are already independent. Stage 5 uses the validated combined
snapshot; only upstream distribution additions, CI triggers and this
review note differ. All stages require fresh CI. No official upstream
PR has been opened; physical GPU qualification remains a release gate.

## LIS 2.1.27 performance integration

The full performance branch is synchronized with upstream develop
`3fb08b52937b195887047086acbe1881fc630c8c` while preserving the previous
performance head `d05952e2f60053cd44d07125f9e95a84af39aa47` as a merge
parent. All OpenCL source, tests and tools are unchanged. The upstream
release files are retained, and the two OpenCL workflows run on this
branch. Git checkout builds still require regenerated Autotools files
for OpenCL (`sh configure-opencl.sh`). PR #301 is independent and is
not expanded by this integration. Prior physical hardware benchmarks
apply to the pre-merge head, not a new qualification of this merge.

## Reviewed LIS 2.1.27 stack

The active reviewed sequence is:

1. PR #301 scalar CSR: `opencl-pr301-review-fixes` (086b6876).
2. Resident FP64 Krylov: `opencl-upstream-v2.1.27-krylov-reviewed` (fcbccefd).
3. Advanced FP64: `opencl-upstream-v2.1.27-advanced-fp64-reviewed` (54e88816).
4. Full FP32/mixed: `opencl-upstream-v2.1.27-fp32-reviewed`.

The first three candidates passed their fork CI before the next stage was prepared. The official PR #301 remains independent and draft. Stage 4 reuses the full reference `1e779c68` FP32 modules, including the reduction-event optimization, and retains the reviewed FP64 host-staged SpMV completion checks and failure diagnostics. Both precision workflows must pass on this exact candidate. Tracked generated Autotools files still require synchronization before upstream review; regenerate with configure-opencl.sh. Physical qualification is outstanding for this revision.

## Distribution qualification

The separate `opencl-upstream-v2.1.27-dist-reviewed` candidate retains the numerically validated `6b78e965` backend. Its read-only OpenCL distribution workflow reports exact generated-file hashes, saves the regeneration patch, and checks whether tracked files already match. An independent job verifies the complete OpenCL source archive, builds it with its own configure script without an explicit autoreconf, checks absence of direct OpenCL linkage and requires resident execution in FP64, FP32 and mixed precision on the test-only software runtime. This is not a physical GPU performance qualification.

The regeneration gate now checks the project-specific Makefile and config-header templates against full autoreconf, and separately checks configure generated by autoconf using the repository's existing macro versions. The full toolchain refresh is retained as a diagnostic artifact, not silently folded into the OpenCL patch. Unexpected differences outside the explicit toolchain file list fail the job.

## Optional FP64 SELL retention and measured layout selection

`LIS_OPENCL_SPMV=sell` keeps the existing explicit FP64 SELL mode.
`LIS_OPENCL_SELL_CACHE=1` additionally enables retaining a certified SELL
mirror with the exclusive idle context (when context caching is available
and enabled). Exact CSR row pointers and column indices, device/runtime
identity and C/sigma are checked before reuse. Coefficient changes refresh
values; structural/layout changes rebuild. Failed or uncertified solves do
not publish a reusable mirror. The SELL payload has a 64 MiB retention cap;
combined SELL and tuning snapshots have a 128 MiB idle payload cap (not a
limit on total process or device memory).

`LIS_OPENCL_SPMV=sell-tune` is an explicit single-device, non-MPI policy.
It measures scalar/group/vector CSR and supported SELL layouts against a
finite nonzero scalar reference, using a relative infinity-norm test of
1e-12. Uninformative scalar results keep scalar CSR without caching a
choice, with at most three tuning attempts per uploaded matrix. The
16 MiB host scratch budget covers both comparison vectors; larger inputs
retain scalar CSR. Verbose mode reports this limit and unsupported MPI or
multi-device requests (which use the CPU fallback in FP64, unlike FP32,
which retains scalar device CSR in these unsupported tuning modes).
Explicit C/sigma
constrain the candidate layouts. `LIS_OPENCL_SELL_TUNE_CACHE=1`
retains an accepted exact-value decision with the idle context. CSR remains
a fallback; the selected layout is timing-dependent and does not imply a
whole-solve speedup. In FP64, candidates must beat the scalar baseline by
more than 10%, and the fastest qualifying candidate is selected. This
is different from the FP32 current-leader hysteresis policy. FP64
`sell-tune` also disables fused SpMV paths even when scalar CSR wins or
retuning is skipped. Its measurements cover SpMV, not the cost of lost
fusion or total solve time. Benchmark the complete solve on the target
physical device before enabling this policy for production workloads.
No default, solver tolerance or preconditioner policy is changed.

The distribution gate provisions Autoconf 2.72 and Automake 1.18.1 with pinned release SHA-256 digests, preserves the tracked aclocal and Libtool 2.4.6 macro bundle, and regenerates only project-owned outputs. Tracked changes and non-ignored untracked outputs fail the regeneration check; the tracked patch and full status are retained for review. The gate intentionally does not run aclocal: adding or changing macro dependencies requires a separate refresh and review of the tracked aclocal/Libtool bundle.

The archive is created with maintainer mode disabled and Autotools generator commands blocked. The archive job checks that tracked files remain unchanged, compares all distributed generated build templates byte-for-byte against Git HEAD, and verifies their checksums again after building the extracted source. It does not use autoreconf. Push validation runs on integration branches (develop, main and master); review branches are covered by pull requests or manual workflow dispatch.

