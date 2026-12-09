/* Internal runtime loader. Uses the bundled unmodified Khronos declarations.
 * The only external requirement for actual GPU use is a working OpenCL runtime.
 * Each solve owns its own handle; no global dispatch table or OpenCL link.
 */
#ifndef LIS_OPENCL_LOADER_H
#define LIS_OPENCL_LOADER_H
#include <CL/cl_function_types.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#include <windows.h>
typedef HMODULE lis_cl_handle;
#else
#include <dlfcn.h>
typedef void *lis_cl_handle;
#endif

#define LIS_CL_REQUIRED(X) \
    X(clGetPlatformIDs) X(clGetDeviceIDs) X(clGetDeviceInfo) \
    X(clCreateContext) X(clReleaseContext) \
    X(clCreateCommandQueue) X(clReleaseCommandQueue) X(clFinish) \
    X(clCreateProgramWithSource) X(clBuildProgram) X(clGetProgramBuildInfo) \
    X(clReleaseProgram) X(clCreateKernel) X(clReleaseKernel) \
    X(clSetKernelArg) X(clGetEventInfo) X(clReleaseEvent) X(clGetKernelWorkGroupInfo) \
    X(clCreateBuffer) X(clReleaseMemObject) X(clEnqueueWriteBuffer) \
    X(clEnqueueReadBuffer) X(clEnqueueNDRangeKernel)

typedef struct {
    lis_cl_handle handle;
#define LIS_CL_MEMBER(name) name##_t *name;
    LIS_CL_REQUIRED(LIS_CL_MEMBER)
    LIS_CL_MEMBER(clCreateCommandQueueWithProperties)
#undef LIS_CL_MEMBER
} lis_cl_api;

static void lis_cl_unload(lis_cl_api *api)
{
    if (api->handle) {
#ifdef _WIN32
        FreeLibrary(api->handle);
#else
        dlclose(api->handle);
#endif
    }
    memset(api, 0, sizeof(*api));
}

static int lis_cl_load(lis_cl_api *api)
{
    if (api->handle) return 1;
#ifdef _WIN32
    api->handle = LoadLibraryExA("OpenCL.dll", NULL, LOAD_LIBRARY_SEARCH_SYSTEM32);
#else
    api->handle = dlopen("libOpenCL.so.1", RTLD_NOW | RTLD_LOCAL);
    if (!api->handle)
        api->handle = dlopen("libOpenCL.so", RTLD_NOW | RTLD_LOCAL);
#ifdef __APPLE__
    if (!api->handle)
        api->handle = dlopen("/System/Library/Frameworks/OpenCL.framework/OpenCL",
                             RTLD_NOW | RTLD_LOCAL);
#endif
#endif
    if (!api->handle) return 0;
#ifdef _WIN32
#define LIS_CL_SYMBOL(name) (name##_t *)GetProcAddress(api->handle, #name)
#else
    /* POSIX specifies that the dlsym result is convertible to a function pointer. */
#define LIS_CL_SYMBOL(name) (name##_t *)dlsym(api->handle, #name)
#endif
#define LIS_CL_LOAD(name) api->name = LIS_CL_SYMBOL(name); if (!api->name) goto fail;
    LIS_CL_REQUIRED(LIS_CL_LOAD)
#undef LIS_CL_LOAD
    /* Optional on a genuine OpenCL 1.2 loader. Never call it if absent. */
    api->clCreateCommandQueueWithProperties = LIS_CL_SYMBOL(clCreateCommandQueueWithProperties);
#undef LIS_CL_SYMBOL
    return 1;
fail:
    lis_cl_unload(api);
    return 0;
}
#undef LIS_CL_REQUIRED
#endif
