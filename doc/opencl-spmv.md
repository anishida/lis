# Experimental scalar CSR SpMV

This stacked change adds only serial real FP64 / 32-bit-index scalar CSR
offload. Regenerate the configuration with `sh configure-opencl.sh`.
Use `LIS_OPENCL=1 LIS_OPENCL_GENERIC_SPMV=1` to opt in to host-staged SpMV
inside a solve. Default CPU builds remain unchanged. MPI and OpenCL cannot be enabled together in this baseline.
No external numerical libraries, installed SDK or OpenCL link dependency
are added. A system GPU OpenCL runtime is needed only for actual offload.

Each solve exclusively owns its queue, kernels and buffers. A bounded idle
cache retains one successfully used context, program and loader handle
across solves, keyed by runtime, selected device and language version.
`LIS_OPENCL_CONTEXT_CACHE=0` disables reuse; `lis_finalize()` releases the
idle entry after all solves have stopped. Exact byte comparisons invalidate
cached CSR arrays after in-place mutations; unchanged structural arrays
need not be validated again when their dimensions match. Input vectors
are uploaded for every call. Invalid CSR or unavailable resources reject
offload. The output is copied back only after successful blocking read and a completed kernel event. A runtime failure disables offload for the remainder of the solve; verbose diagnostics preserve successful launch and upload counts.
Nested scope failures suspend offload rather than borrowing a parent scope.

This is a scalar baseline. Resident Krylov, preconditioners, MPI offload,
multi-device execution and advanced optimizations are intentionally deferred.
The standalone and native tests check both fallback and actual kernel use.
PoCL in CI is not evidence of physical GPU performance.

This initial upstream proposal is based on LIS 2.1.27. For a Git checkout,
regenerate the tracked Autotools outputs with `autoreconf -fi` before
calling `./configure --enable-opencl`, or use `sh configure-opencl.sh`.
The ordinary CPU build remains the default. The baseline intentionally
contains only scalar FP64 CSR offload, not resident Krylov methods,
mixed precision, preconditioners or multi-device support.

The exact byte cache is intentionally conservative about in-place CSR changes. It adds host memory traffic on every SpMV. This baseline does not promise a speedup over CPU; cold-start and repeated-solve timings on physical GPUs are required before recommending it for performance.

The regression suite also exercises a deterministic irregular 1021-row CSR, empty rows, dimension changes and exact CPU reference products. The four-thread OpenMP native test requires a reported OpenCL launch, not merely CPU fallback.
