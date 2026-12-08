/* Private scalar CSR baseline; solve-scoped exact matrix byte cache. */
#ifndef LIS_MATVEC_OPENCL_H
#define LIS_MATVEC_OPENCL_H
#define CL_TARGET_OPENCL_VERSION 310
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#include <stdio.h>
#include <stdint.h>
#include <limits.h>
#include <float.h>
#include <errno.h>
#if !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#define LIS_OPENCL_IDLE_CACHE 1
#endif
#include "lis_opencl_loader.h"
#include "lis_opencl_device.h"
static const char lis_opencl_csr_source[] =
    "#ifdef cl_khr_fp64\n"
    "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
    "#elif defined(cl_amd_fp64)\n"
    "#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n"
    "#endif\n"
    "__kernel void csr_spmv(const int n, __global const int *ptr,\n"
    "  __global const int *idx, __global const double *val,\n"
    "  __global const double *x, __global double *y) {\n"
    "  size_t row = get_global_id(0);\n"
    "  if (row >= (size_t)n) return;\n"
    "  double sum = 0.0;\n"
    "  for (int j = ptr[row]; j < ptr[row+1]; ++j)\n"
    "    sum += val[j] * x[idx[j]];\n"
    "  y[row] = sum;\n"
    "}\n";

typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;
    cl_program program;
    cl_kernel kernel;
    cl_mem buffers[5];
    size_t sizes[5];
    unsigned char *shadow[3];
    int valid[3];
    double *result;
    int disabled;
    int api_version, c_version;
    size_t matrix_uploads, spmv_scalar_calls;
} lis_opencl_state;

/* One process-wide idle entry. No mutable buffers, kernels or queues are
 * retained. Ownership moves under a try-lock; driver calls run unlocked. */
#ifdef LIS_OPENCL_IDLE_CACHE
typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_program program;
    int api_version,c_version;
} lis_opencl_idle_context;
static lis_opencl_idle_context lis_opencl_idle;
static atomic_flag lis_opencl_idle_lock=ATOMIC_FLAG_INIT;

static int lis_opencl_cache_enabled(void)
{
    const char *p=getenv("LIS_OPENCL_CONTEXT_CACHE");
    return !p || !strcmp(p,"1");
}
static int lis_opencl_cache_lock(void)
{ return !atomic_flag_test_and_set_explicit(&lis_opencl_idle_lock,memory_order_acquire); }
static void lis_opencl_cache_unlock(void)
{ atomic_flag_clear_explicit(&lis_opencl_idle_lock,memory_order_release); }
static void lis_opencl_idle_release(lis_opencl_idle_context *c)
{
    if(c->program) c->cl.clReleaseProgram(c->program);
    if(c->context) c->cl.clReleaseContext(c->context);
    lis_cl_unload(&c->cl);
}
static void lis_opencl_cache_clear(void)
{
    lis_opencl_idle_context old;
    /* Finalization is called after all solves have stopped. */
    while(!lis_opencl_cache_lock()) {}
    old=lis_opencl_idle;memset(&lis_opencl_idle,0,sizeof(lis_opencl_idle));
    lis_opencl_cache_unlock();
    lis_opencl_idle_release(&old);
}
static int lis_opencl_cache_take(lis_opencl_state *s)
{
    lis_opencl_idle_context c;
    if(!lis_opencl_cache_enabled() || !lis_opencl_cache_lock())return 0;
    if(!lis_opencl_idle.context || lis_opencl_idle.device!=s->device ||
       lis_opencl_idle.cl.handle!=s->cl.handle ||
       lis_opencl_idle.api_version!=s->api_version ||
       lis_opencl_idle.c_version!=s->c_version){
        lis_opencl_cache_unlock();return 0;
    }
    c=lis_opencl_idle;memset(&lis_opencl_idle,0,sizeof(lis_opencl_idle));
    lis_opencl_cache_unlock();
    lis_cl_unload(&s->cl);s->cl=c.cl;s->context=c.context;s->program=c.program;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: context cache hit\n");
    return 1;
}
static void lis_opencl_cache_put(lis_opencl_state *s)
{
    lis_opencl_idle_context old,c;
    if(!lis_opencl_cache_enabled() || !s->context || !s->program ||
       !lis_opencl_cache_lock())return;
    c.cl=s->cl;c.device=s->device;c.context=s->context;c.program=s->program;
    c.api_version=s->api_version;c.c_version=s->c_version;
    old=lis_opencl_idle;lis_opencl_idle=c;
    memset(&s->cl,0,sizeof(s->cl));s->context=NULL;s->program=NULL;
    lis_opencl_cache_unlock();
    lis_opencl_idle_release(&old);
}
#else
static void lis_opencl_cache_clear(void) {}
static int lis_opencl_cache_take(lis_opencl_state *s) {(void)s;return 0;}
static void lis_opencl_cache_put(lis_opencl_state *s) {(void)s;}
#endif

static void lis_opencl_state_release(lis_opencl_state *s,int reuse)
{
    int i,healthy=!s->disabled && s->queue && s->spmv_scalar_calls;
    if(s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)healthy=0;
    for(i=0;i<5;++i)
        if(s->buffers[i] && s->cl.clReleaseMemObject(s->buffers[i])!=CL_SUCCESS)healthy=0;
    if(s->kernel && s->cl.clReleaseKernel(s->kernel)!=CL_SUCCESS)healthy=0;
    if(s->queue && s->cl.clReleaseCommandQueue(s->queue)!=CL_SUCCESS)healthy=0;
    if(reuse && healthy)lis_opencl_cache_put(s);
    if(s->program)s->cl.clReleaseProgram(s->program);
    if(s->context)s->cl.clReleaseContext(s->context);
    for(i=0;i<3;++i)free(s->shadow[i]);
    free(s->result);
    lis_cl_unload(&s->cl);
    memset(s,0,sizeof(*s));
}
static void lis_opencl_state_destroy(lis_opencl_state *s)
{ lis_opencl_state_release(s,0); }

static int lis_opencl_state_init(lis_opencl_state *s)
{
    lis_opencl_device selected;
    cl_device_id device;
    cl_int err;
    const char *source = lis_opencl_csr_source;
    const char *option;
    if (s->disabled) return 0;
    if (s->context) return s->queue && s->program && s->kernel;
    if (!lis_cl_load(&s->cl)) {
        if (lis_opencl_verbose()) fprintf(stderr, "LIS OpenCL: runtime unavailable\n");
        return 0;
    }
    selected = lis_opencl_select_gpu(&s->cl);
    device = selected.device;
    if (!device) return 0;
    s->device = device;
    s->api_version = selected.api_version;
    s->c_version = selected.c_version;
    option = lis_opencl_build_option(s->c_version);
    if (!option) return 0;
    if (lis_opencl_verbose())
        fprintf(stderr, "LIS OpenCL: API %d.%d, compiler %s, FP64\n",
                s->api_version / 100, (s->api_version % 100) / 10, option);
    if(!lis_opencl_cache_take(s)) {
        s->context = s->cl.clCreateContext(NULL, 1, &device, NULL, NULL, &err);
        if (err != CL_SUCCESS || !s->context) return 0;
    }
    if (s->api_version >= 200) {
        if (!s->cl.clCreateCommandQueueWithProperties) return 0;
        s->queue = s->cl.clCreateCommandQueueWithProperties(s->context, device,
                                                       NULL, &err);
    }
    else
        s->queue = s->cl.clCreateCommandQueue(s->context, device, 0, &err);
    if (err != CL_SUCCESS || !s->queue) return 0;
    if(!s->program) {
    s->program = s->cl.clCreateProgramWithSource(s->context, 1, &source, NULL, &err);
    if (err != CL_SUCCESS || !s->program) return 0;
    err = s->cl.clBuildProgram(s->program, 1, &device, option, NULL, NULL);
    if (err != CL_SUCCESS) {
        if (lis_opencl_verbose()) {
            size_t bytes = 0;
            fprintf(stderr, "LIS OpenCL: build failed (%d), %s\n", err, option);
            if (s->cl.clGetProgramBuildInfo(s->program, device, CL_PROGRAM_BUILD_LOG,
                                      0, NULL, &bytes) == CL_SUCCESS &&
                bytes && bytes <= 65536) {
                char *log = malloc(bytes);
                if (log) {
                    if (s->cl.clGetProgramBuildInfo(s->program, device, CL_PROGRAM_BUILD_LOG,
                                              bytes, log, NULL) == CL_SUCCESS) {
                        log[bytes-1] = '\0';
                        fprintf(stderr, "%s\n", log);
                    }
                    free(log);
                }
            }
        }
        return 0;
    }
    }
    s->kernel = s->cl.clCreateKernel(s->program, "csr_spmv", &err);
    return err == CL_SUCCESS && s->kernel != NULL;
}

static int lis_opencl_reserve(lis_opencl_state *s, int slot, size_t bytes)
{
    cl_int err;
    cl_mem buffer;
    void *host = NULL;
    if (s->buffers[slot] && s->sizes[slot] == bytes) return 1;
    if (slot < 3 || slot == 4) {
        host = malloc(bytes);
        if (!host) return 0;
    }
    buffer = s->cl.clCreateBuffer(s->context,
        slot == 4 ? CL_MEM_WRITE_ONLY : CL_MEM_READ_ONLY,
        bytes, NULL, &err);
    if (err != CL_SUCCESS || !buffer) {
        if (buffer) s->cl.clReleaseMemObject(buffer);
        free(host);
        return 0;
    }
    if (s->buffers[slot]) s->cl.clReleaseMemObject(s->buffers[slot]);
    s->buffers[slot] = buffer;
    s->sizes[slot] = bytes;
    if (slot < 3) {
        free(s->shadow[slot]);
        s->shadow[slot] = host;
        s->valid[slot] = 0;
    } else if (slot == 4) {
        free(s->result);
        s->result = host;
    }
    return 1;
}

static int lis_opencl_upload_matrix(lis_opencl_state *s, int slot,
                                    const void *host)
{
    size_t bytes = s->sizes[slot];
    if (slot==2 && s->valid[slot] && memcmp(s->shadow[slot], host, bytes) == 0)
        return 1;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[slot], CL_TRUE,
                            0, bytes, host, 0, NULL, NULL) != CL_SUCCESS)
        return 0;
    memcpy(s->shadow[slot], host, bytes);
    s->valid[slot] = 1;
    ++s->matrix_uploads;
    return 1;
}

/* Requires valid, unsplit, square CSR (zero-based indices).
 * The host int and double representations must match OpenCL int/double.
 * An OpenCL failure disables this state until destroyed, leaving y intact.
 */
static int lis_opencl_csr_spmv_cached(lis_opencl_state *s, int n, int nnz,
                                     const int *ptr, const int *idx,
                                     const double *val, const double *x,
                                     double *y)
{
    cl_int rows,status,release_status;
    cl_event event=NULL;
    size_t sizes[5], global;
    int i,ptr_same,idx_same;
    if (s->disabled || n <= 0 || nnz <= 0 ||
        !ptr || !idx || !val || !x || !y ||
        sizeof(int) != sizeof(cl_int) || sizeof(double) != sizeof(cl_double))
        return 0;
    if ((size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double))
        return 0;

    sizes[0] = ((size_t)n + 1) * sizeof(cl_int);
    sizes[1] = (size_t)nnz * sizeof(cl_int);
    sizes[2] = (size_t)nnz * sizeof(cl_double);
    sizes[3] = sizes[4] = (size_t)n * sizeof(cl_double);
    /* Equal bytes from a previously validated upload need not be scanned
     * again, provided the dependent dimension/nnz bounds are identical. */
    ptr_same=s->valid[0] && s->sizes[0]==sizes[0] && s->sizes[1]==sizes[1] &&
        memcmp(s->shadow[0],ptr,sizes[0])==0;
    idx_same=s->valid[1] && s->sizes[0]==sizes[0] && s->sizes[1]==sizes[1] &&
        memcmp(s->shadow[1],idx,sizes[1])==0;
    if(!ptr_same) {
        if(ptr[0]!=0 || ptr[n]!=nnz)return 0;
        for(i=0;i<n;++i)if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz)return 0;
    }
    if(!idx_same)
        for(i=0;i<nnz;++i)if(idx[i]<0 || idx[i]>=n)return 0;
    if (!lis_opencl_state_init(s)) goto fail;

    for (i = 0; i < 5; ++i)
        if (!lis_opencl_reserve(s, i, sizes[i])) goto fail;
    if ((!ptr_same && !lis_opencl_upload_matrix(s, 0, ptr)) ||
        (!idx_same && !lis_opencl_upload_matrix(s, 1, idx)) ||
        !lis_opencl_upload_matrix(s, 2, val))
        goto fail;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[3], CL_TRUE,
                            0, sizes[3], x, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    rows = (cl_int)n;
    if (s->cl.clSetKernelArg(s->kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        goto fail;
    for (i = 0; i < 5; ++i)
        if (s->cl.clSetKernelArg(s->kernel, (cl_uint)i + 1, sizeof(cl_mem),
                           &s->buffers[i]) != CL_SUCCESS)
            goto fail;
    global = (size_t)n;
    if (s->cl.clEnqueueNDRangeKernel(s->queue, s->kernel, 1, NULL, &global,
                               NULL, 0, NULL, &event) != CL_SUCCESS || !event)
        goto fail;
    if (s->cl.clEnqueueReadBuffer(s->queue, s->buffers[4], CL_TRUE, 0, sizes[4],
                            s->result, 1, &event, NULL) != CL_SUCCESS ||
        s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,
                           sizeof(status),&status,NULL)!=CL_SUCCESS ||
        status!=CL_COMPLETE)
        goto fail;
    release_status=s->cl.clReleaseEvent(event);
    event=NULL;
    if(release_status!=CL_SUCCESS) goto fail;
    memcpy(y, s->result, sizes[4]);
    ++s->spmv_scalar_calls;
    return 1;

fail:
    {
        size_t uploads=s->matrix_uploads,calls=s->spmv_scalar_calls;
        if(event) s->cl.clReleaseEvent(event);
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: scalar CSR offload failed; using CPU for the remainder of this solve\n");
        lis_opencl_state_destroy(s);
        s->matrix_uploads=uploads;
        s->spmv_scalar_calls=calls;
        s->disabled=1;
    }
    return 0;
}
#endif
