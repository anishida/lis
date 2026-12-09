# OpenCL audit follow-up

This follow-up addresses the static audit of the optimization branch through cbe76b5. All changes remain optional or preserve the baseline behavior. Independent CPU certification, FP64, and OpenCL 1.2 compatibility remain required.

- A1/A2: optional source is built separately and lazily. Preparation failure in optional Krylov fusions permits baseline fallback only before an enqueue attempt. After an attempted enqueue the transactional rejection rule remains in force.
- A3/A4: experimental `LIS_OPENCL_ILU_BATCH_LEVELS=hybrid` and `LIS_OPENCL_SPMV=vector` add alternatives. The existing automatic SpMV policy is unchanged until device measurements justify a change.
- A5: fused SpMV/DOT remains opt-in; the poisson3Db regression is not resolved by changing defaults.
- A6: prune unpromising tuning candidates and reuse a choice within the same state and matrix upload, not across unrelated solves.
- A7: benchmark timeout output is retained; report ILU scheduling before iteration. `LIS_OPENCL_TRIAL_MAX_SECONDS` is an optional cooperative time budget, not a way to interrupt a blocked driver call.
- A8: retain optional MFAMG smoothing fusion. Stage 9c thermal1 measured 5.114 s to 4.812 s (5.91% reduction).
- A9: the thermal1 hierarchy failure (status 5) also occurs on CPU. Existing sparse terminal mode allowed completion in stages 9b/9c; this is an approximate terminal strategy, not an OpenCL-only fix.
- A10/A11: shared GMRES restart limit and distinct internal ILU chunk name; existing environment variable names remain compatible.

Host compilation, kernel syntax checks, CPU emulation and mock tests are not physical GPU validation. The new alternatives need hardware correctness and performance measurements. The audit's additional optimization hypotheses remain open research items; no vendor-specific policy or automatic performance improvement is claimed.

## Follow-up on build dependencies and discovery

The OpenCL-enabled matvec libtool object explicitly depends on the internal
OpenCL headers and bundled API headers, even when Automake dependency tracking
is disabled. Regenerate the build files (the existing configure-opencl.sh does
this). Missing runtime or unsuccessful device discovery disables only the
current OpenCL state and releases its loader reference. Independent device
slots and new solve scopes still probe normally; there is no process-wide or
persistent negative cache. The existing CPU fallback and certification rules
are unchanged. No performance benefit across separate solves is claimed.

## Final pre-PR static review (base 0f863ffc)

The static review is not a full build, runtime test or complete review of
ILU/MFAMG/GMRES. Keep all resident and adaptive features experimental.

- Production standalone CSR matvec now remains CPU. Generic host-staged
  SpMV requires explicit opt-in inside a solve (or an explicit multi-GPU
  list). The software-device CI probe retains its original standalone path.
- Auto selection continues to require a compatible GPU and prefers
  compiler/API capability, then reported compute units on a tie. This is
  not a performance predictor. Explicit ordinal enumeration is unchanged.
- Fix literal backslash-n diagnostics in the SPIR-V path and reject the
  optional ILU device pilot on device buffer allocation failure.
- Multi-device CSR already retains exact per-device slices and uploads
  only changed arrays; the review's claim of unconditional matrix upload
  is not supported by the code. Empty slices now return to CPU without
  poisoning an existing device state or modifying the destination.
- Finalization requires all solves to be complete, as before. The idle
  cache's try-lock is uncontended under this contract; concurrent
  lis_finalize and active solves are not a supported lifecycle. No claim
  of safety for concurrent finalization is made.
- Added a strict hardware qualification case for structural-cache reuse
  and invalidation with different numeric values and column indices.
- The current CI workflow is intentionally untouched. The checkout action
  pinning and fresh Linux/MPI/PoCL run should be reviewed separately with
  upstream maintainers. PoCL does not establish physical GPU performance.
- The PR should be scoped/split and reviewed against the current upstream
  target. Do not equate older NVIDIA results or a static diff review with
  release qualification of the latest revision.
