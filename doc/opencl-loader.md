# Optional OpenCL runtime infrastructure

This change introduces private runtime discovery and the bundled Khronos OpenCL API declarations, with their original Apache-2.0 license. The opt-in scalar CSR backend uses the loader; see [opencl-spmv.md](opencl-spmv.md). No public API or ABI changes. Default builds remain CPU-only.

No SDK, installed OpenCL headers, OpenCL link library, external numerical
library or vendor-specific toolkit is required to build LIS. The
opt-in GPU backend uses the system OpenCL runtime via dynamic loading;
the runtime is not a mandatory dependency. The platform dynamic loader
(`dlopen` on POSIX or `LoadLibraryExA` on Windows) is used instead of direct
OpenCL linkage. CPU execution must remain available when the runtime or
compatible FP64 GPU is absent. The bundled files are declarations, not a
third-party numerical implementation.

## Standalone verification

On POSIX, the private loader can be compiled without building or linking
LIS or OpenCL:

    cc -std=c11 -O2 -Isrc/matvec/opencl_headers test/test_opencl_loader.c -ldl -o /tmp/lis-opencl-loader
    /tmp/lis-opencl-loader

On systems where the dynamic loader is provided by libc, `-ldl` may not
be necessary; use the platform's standard linker flags. A compatible GPU
can be required with `--require-device`. The test-only build flag
`LIS_OPENCL_TEST_CPU_DEVICE` permits a CPU OpenCL implementation in CI.
PoCL and its loader are installed in the hosted CI runtime test only,
not by LIS or its build system.

The scalar backend may retain one idle context and compiled program between solves; mutable buffers, kernels and queues are never shared. The idle entry is cleared by `lis_finalize()`.
