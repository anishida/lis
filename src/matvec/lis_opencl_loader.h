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
    X(clSetKernelArg) X(clGetKernelWorkGroupInfo) X(clGetEventInfo) X(clReleaseEvent) \
    X(clCreateBuffer) X(clReleaseMemObject) X(clEnqueueWriteBuffer) \
    X(clEnqueueReadBuffer) X(clEnqueueNDRangeKernel)

typedef struct {
    lis_cl_handle handle;
#define LIS_CL_MEMBER(name) name##_t *name;
    LIS_CL_REQUIRED(LIS_CL_MEMBER)
    LIS_CL_MEMBER(clCreateCommandQueueWithProperties)
    LIS_CL_MEMBER(clGetExtensionFunctionAddressForPlatform)
    LIS_CL_MEMBER(clWaitForEvents)
    LIS_CL_MEMBER(clEnqueueMapBuffer)
    LIS_CL_MEMBER(clEnqueueUnmapMemObject)
    LIS_CL_MEMBER(clEnqueueCopyBuffer)
    LIS_CL_MEMBER(clFlush)
    LIS_CL_MEMBER(clCreateProgramWithIL)
    LIS_CL_MEMBER(clGetKernelInfo)
#undef LIS_CL_MEMBER
} lis_cl_api;

/* Private ABI subset of cl_khr_command_buffer 1.0.0, matching the
 * bundled Khronos header revision. Older draft ABIs are not called.
 * No external extension header or direct linkage is needed. */
typedef struct _cl_command_buffer_khr *lis_cl_command_buffer;
typedef struct _cl_mutable_command_khr *lis_cl_mutable_command;
typedef cl_uint lis_cl_sync_point;
typedef struct {
    lis_cl_command_buffer (CL_API_CALL *create)(cl_uint,const cl_command_queue *,
                                                  const cl_properties *,cl_int *);
    cl_int (CL_API_CALL *finalize)(lis_cl_command_buffer);
    cl_int (CL_API_CALL *release)(lis_cl_command_buffer);
    cl_int (CL_API_CALL *enqueue)(cl_uint,cl_command_queue *,lis_cl_command_buffer,
                                  cl_uint,const cl_event *,cl_event *);
    cl_int (CL_API_CALL *ndrange)(lis_cl_command_buffer,cl_command_queue,
        const cl_properties *,cl_kernel,cl_uint,const size_t *,const size_t *,
        const size_t *,cl_uint,const lis_cl_sync_point *,lis_cl_sync_point *,
        lis_cl_mutable_command *);
} lis_cl_command_api;

static inline int lis_cl_command_load(const lis_cl_api *api,cl_device_id device,
                                      lis_cl_command_api *out)
{
    size_t bytes=0,i;
    cl_name_version *ext=NULL;
    cl_platform_id platform;
    cl_command_queue_properties required;
    int found=0;
    memset(out,0,sizeof(*out));
    if(!api->clGetExtensionFunctionAddressForPlatform || !api->clGetEventInfo ||
       !api->clReleaseEvent || !api->clWaitForEvents) return 0;
    if(api->clGetDeviceInfo(device,CL_DEVICE_EXTENSIONS_WITH_VERSION,0,NULL,&bytes)!=CL_SUCCESS ||
       !bytes || bytes%sizeof(*ext) || bytes>1024*1024) return 0;
    ext=malloc(bytes);
    if(!ext) return 0;
    if(api->clGetDeviceInfo(device,CL_DEVICE_EXTENSIONS_WITH_VERSION,bytes,ext,NULL)==CL_SUCCESS)
        for(i=0;i<bytes/sizeof(*ext);++i)
            if(ext[i].version==CL_MAKE_VERSION(1,0,0) &&
               !strncmp(ext[i].name,"cl_khr_command_buffer",sizeof(ext[i].name))) found=1;
    free(ext);
    if(!found || api->clGetDeviceInfo(device,CL_DEVICE_PLATFORM,sizeof(platform),&platform,NULL)!=CL_SUCCESS ||
       api->clGetDeviceInfo(device,0x12AA /* REQUIRED_QUEUE_PROPERTIES_KHR */,
                            sizeof(required),&required,NULL)!=CL_SUCCESS || required!=0) return 0;
#define LIS_CMD_LOAD(field,type,name) do { \
    out->field=(type)api->clGetExtensionFunctionAddressForPlatform(platform,name); \
    if(!out->field) goto fail; \
} while(0)
    LIS_CMD_LOAD(create,lis_cl_command_buffer (CL_API_CALL *)(cl_uint,const cl_command_queue *,const cl_properties *,cl_int *),"clCreateCommandBufferKHR");
    LIS_CMD_LOAD(finalize,cl_int (CL_API_CALL *)(lis_cl_command_buffer),"clFinalizeCommandBufferKHR");
    LIS_CMD_LOAD(release,cl_int (CL_API_CALL *)(lis_cl_command_buffer),"clReleaseCommandBufferKHR");
    LIS_CMD_LOAD(enqueue,cl_int (CL_API_CALL *)(cl_uint,cl_command_queue *,lis_cl_command_buffer,cl_uint,const cl_event *,cl_event *),"clEnqueueCommandBufferKHR");
    LIS_CMD_LOAD(ndrange,cl_int (CL_API_CALL *)(lis_cl_command_buffer,cl_command_queue,const cl_properties *,cl_kernel,cl_uint,const size_t *,const size_t *,const size_t *,cl_uint,const lis_cl_sync_point *,lis_cl_sync_point *,lis_cl_mutable_command *),"clCommandNDRangeKernelKHR");
#undef LIS_CMD_LOAD
    return 1;
fail:
    memset(out,0,sizeof(*out));
    return 0;
}

/* A non-simultaneous command buffer can only be replayed after its
 * previous event completes. A negative event status rejects the trial. */
static inline int lis_cl_command_event(const lis_cl_api *api,cl_event *event,int wait)
{
    cl_int status;
    if(!*event) return 1;
    if(wait && api->clWaitForEvents(1,event)!=CL_SUCCESS) return 0;
    if(api->clGetEventInfo(*event,CL_EVENT_COMMAND_EXECUTION_STATUS,
                           sizeof(status),&status,NULL)!=CL_SUCCESS || status<0) return 0;
    if(status!=CL_COMPLETE) return wait?0:2;
    if(api->clReleaseEvent(*event)!=CL_SUCCESS) return 0;
    *event=NULL;
    return 1;
}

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

/* A kernel launched without a work-group size gets one that the driver derives
 * from the global size, and it can only use divisors of it: NVIDIA runs a
 * prime number of rows in groups of one work-item, each occupying a whole
 * warp.  Launch the largest multiple of a fixed group size first and the
 * remainder after it.  The queues are in order and the kernels launched this
 * way index only by get_global_id(), so this is one of the schedules a single
 * launch may take.  Short launches are left alone.  LIS_OPENCL_LOCAL_SIZE=0
 * restores the driver's choice; another value (at most 256) replaces 64. */
#define LIS_CL_LOCAL_SIZE 64
static clEnqueueNDRangeKernel_t *lis_cl_ndrange_driver;
static size_t lis_cl_local_size;

static size_t lis_cl_parse_local_size(const char *text)
{
    char *end;
    unsigned long n;
    if(!text || !*text) return LIS_CL_LOCAL_SIZE;
    n=strtoul(text,&end,10);
    return *end || n>256 ? LIS_CL_LOCAL_SIZE : (size_t)n;
}

static cl_int CL_API_CALL lis_cl_ndrange(cl_command_queue queue,cl_kernel kernel,
    cl_uint dim,const size_t *offset,const size_t *global,const size_t *local,
    cl_uint nwait,const cl_event *wait,cl_event *event)
{
    size_t group=lis_cl_local_size;
    if(dim==1 && !local && global && group && *global>=4*group) {
        size_t start=offset?*offset:0;
        size_t tail=*global%group, head=*global-tail;
        cl_int err=lis_cl_ndrange_driver(queue,kernel,1,offset,&head,&group,
                                         nwait,wait,tail?NULL:event);
        /* A kernel limited to smaller groups keeps the driver's choice. */
        if(err!=CL_INVALID_WORK_GROUP_SIZE) {
            if(err!=CL_SUCCESS || !tail) return err;
            start+=head;
            return lis_cl_ndrange_driver(queue,kernel,1,&start,&tail,&tail,
                                         0,NULL,event);
        }
    }
    return lis_cl_ndrange_driver(queue,kernel,dim,offset,global,local,
                                 nwait,wait,event);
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
    api->clGetExtensionFunctionAddressForPlatform = LIS_CL_SYMBOL(clGetExtensionFunctionAddressForPlatform);
    api->clWaitForEvents = LIS_CL_SYMBOL(clWaitForEvents);
    api->clEnqueueMapBuffer = LIS_CL_SYMBOL(clEnqueueMapBuffer);
    api->clEnqueueUnmapMemObject = LIS_CL_SYMBOL(clEnqueueUnmapMemObject);
    api->clEnqueueCopyBuffer = LIS_CL_SYMBOL(clEnqueueCopyBuffer);
    api->clFlush = LIS_CL_SYMBOL(clFlush);
    api->clCreateProgramWithIL = LIS_CL_SYMBOL(clCreateProgramWithIL);
    api->clGetKernelInfo = LIS_CL_SYMBOL(clGetKernelInfo);
#undef LIS_CL_SYMBOL
    lis_cl_ndrange_driver = api->clEnqueueNDRangeKernel;
    lis_cl_local_size = lis_cl_parse_local_size(getenv("LIS_OPENCL_LOCAL_SIZE"));
    api->clEnqueueNDRangeKernel = lis_cl_ndrange;
    return 1;
fail:
    lis_cl_unload(api);
    return 0;
}
#undef LIS_CL_REQUIRED
#endif
