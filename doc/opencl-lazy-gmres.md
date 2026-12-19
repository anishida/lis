# Experimental lazy FP64 OpenCL GMRES/FGMRES basis

Enable an ordinary single-device resident FP64 GMRES/FGMRES trial as before
(`LIS_OPENCL=1 LIS_OPENCL_GMRES=1`) and additionally set
`LIS_OPENCL_GMRES_LAZY=1`. Only the exact value `1` enables lazy mode.
Existing default allocation and numerical policies are unchanged.

For effective restart capacity m and n rows, the eager trial allocates
(2m+1) device vectors (V[0..m], Z[0..m-1]). The lazy trial starts with V[0],
then creates Z[j] and V[j+1] immediately before Arnoldi step j. Allocated
slots remain live across restart cycles and are freed on every exit.
If the trial converges before the first full restart, after k steps the
basis payload is (2k+1)*n*8 bytes instead of (2m+1)*n*8. If it fills a
restart, the peak basis payload is unchanged. Allocation overhead may
increase; no speedup is promised.

Optional `LIS_OPENCL_GMRES_LAZY_MAX_BYTES` is an unsigned decimal byte
limit on **V/Z payload only**, read once per eligible trial. Unset means
no additional limit; 0 rejects even the first vector. Invalid or
overflowing values reject the eligible device trial. This is not a
limit on total device memory or a query for free VRAM: matrix buffers,
preconditioners, work vectors, runtime overhead and host Krylov workspace
are excluded. Allocation and kernel failures still reject the device
trial; the existing CPU fallback starts from the original host guess,
not necessarily zero. A cap or allocation failure after some GPU
iterations therefore discards their work and repeats the solve on CPU.
Lazy mode does not silently reduce the restart capacity to fit the cap.
Host x is not published until independent original-CSR certification
succeeds.

`LIS_OPENCL_GMRES_BASIS_TRACE=1` reports basis vector counts, bytes,
effective capacity, acceptance and allocation/limit rejection in both
eager and lazy trials. Existing `LIS_OPENCL_GMRES_TRACE=1` and verbose
mode also report the lazy summary when lazy mode is enabled, without
adding an eager-basis line to the historical trace by default. The settings are experimental
process-environment controls; do not mutate them concurrently with solves.

The change applies to the shared non-recycling scalar FP64 kernel
(including eligible resident preconditioners). FP32/mixed precision,
MPI, multi-device, block Krylov and recycling/snapshot paths have their
own allocation policies and are not changed. OpenCL-enabled builds'
CPU-side work-vector allocation is also unchanged. There are no new
public API or ABI requirements.

Regression: `test/test_opencl_lazy.c` checks strict limit parsing,
idempotent allocation, a mock CL_MEM_OBJECT_ALLOCATION_FAILURE, real
device early convergence/restarts, rejection after partial growth and
a fault-injected driver allocation failure with release tracking.
`test_opencl_cg --lazy-basis` checks public solver certification with
none/Jacobi/ILU/ILUT/MFAMG, and correct CPU fallback on a zero basis limit.
CI asserts accepted lazy-basis summaries for all ten public solves,
qualifies eager and lazy native ISAI separately, exercises CGS2, batched
updates, fused AXPY/NRM2 and norm reuse, and verifies that GCRO-DR/FGCRO-DR
ignore the lazy payload limit and retain eager allocation. The driver
allocation fault is injected only in the test translation unit, directly
at the V/Z allocation seam, so unrelated scratch buffers cannot shift it.
CI uses the software OpenCL runtime (PoCL), not a physical GPU.
