/* Private FP64 CSR and resident Krylov baseline; exact matrix byte cache. */
#ifndef LIS_MATVEC_OPENCL_H
#define LIS_MATVEC_OPENCL_H
#define CL_TARGET_OPENCL_VERSION 310
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#include <stdio.h>
#include <math.h>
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
    "}\n"
    "/* Native LIS FP64 BLAS primitives. All operands remain on the device. */\n"
    "__kernel void lis_vec_update(const int n, const int mode, const double a,\n"
    "                             __global const double *x, __global double *y) {\n"
    "    size_t i = get_global_id(0);\n"
    "    if (i >= (size_t)n) return;\n"
    "    if (mode == 0) y[i] = x[i];\n"
    "    else if (mode == 1) y[i] = a * y[i];\n"
    "    else y[i] += a * x[i];\n"
    "}\n"
    "/* mode 0: dot products; 1: norm inputs; 2: sum partials; 3: norm partials.\n"
    " * hypot avoids overflow/underflow from squaring large or tiny values.\n"
    " */\n"
    "__kernel void lis_vec_reduce(const int n, const int mode,\n"
    "                             __global const double *x,\n"
    "                             __global const double *y,\n"
    "                             __global double *out, __local double *tmp) {\n"
    "    size_t lid = get_local_id(0), width = get_local_size(0);\n"
    "    size_t i = get_group_id(0) * (2 * width) + lid;\n"
    "    double a = 0.0, b = 0.0;\n"
    "    if (i < (size_t)n) a = mode == 0 ? x[i]*y[i] : x[i];\n"
    "    i += width;\n"
    "    if (i < (size_t)n) b = mode == 0 ? x[i]*y[i] : x[i];\n"
    "    int norm = (mode & 1);\n"
    "    tmp[lid] = norm ? hypot(a,b) : a+b;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for (size_t step = width/2; step > 0; step /= 2) {\n"
    "        if (lid < step)\n"
    "            tmp[lid] = norm ? hypot(tmp[lid],tmp[lid+step])\n"
    "                            : tmp[lid]+tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if (lid == 0) out[get_group_id(0)] = tmp[0];\n"
    "}\n"
    "__kernel void lis_jacobi(const int n, __global const double *d,\n"
    "                         __global const double *r, __global double *z) {\n"
    "    size_t i = get_global_id(0);\n"
    "    if (i < (size_t)n) z[i] = d[i] * r[i];\n"
    "}\n";


static inline int lis_opencl_trial_budget(int native_max,const char *policy)
{
    int cap=256;
    const unsigned char *p;
    if(native_max<=0 || native_max==INT_MAX) return 0;
    if(policy) {
        cap=0;
        p=(const unsigned char *)policy;
        if(!*p) return 0;
        for(;*p;++p) {
            int digit;
            if(*p<'0' || *p>'9') return 0;
            digit=*p-'0';
            if(cap>(INT_MAX-digit)/10) return 0;
            cap=10*cap+digit;
        }
    }
    return cap && cap<native_max?cap:native_max;
}


typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;
    cl_program program;
    cl_kernel kernel;
    cl_kernel vec_update, vec_reduce, jacobi;
    cl_mem reduction[2];
    size_t reduction_bytes, reduction_local;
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
    for(i=0;i<2;++i)
        if(s->reduction[i] && s->cl.clReleaseMemObject(s->reduction[i])!=CL_SUCCESS)healthy=0;
    if(s->jacobi && s->cl.clReleaseKernel(s->jacobi)!=CL_SUCCESS)healthy=0;
    if(s->vec_update && s->cl.clReleaseKernel(s->vec_update)!=CL_SUCCESS)healthy=0;
    if(s->vec_reduce && s->cl.clReleaseKernel(s->vec_reduce)!=CL_SUCCESS)healthy=0;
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
    if (s->valid[slot] && memcmp(s->shadow[slot], host, bytes) == 0)
        return 1;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[slot], CL_TRUE,
                            0, bytes, host, 0, NULL, NULL) != CL_SUCCESS)
        return 0;
    memcpy(s->shadow[slot], host, bytes);
    s->valid[slot] = 1;
    ++s->matrix_uploads;
    return 1;
}

/* Enqueue SpMV directly between device vectors. The caller has already
 * uploaded a valid CSR matrix into slots 0..2. Vectors are distinct buffers
 * in this context, each containing at least n doubles. No host transfer.
 */
static inline int lis_opencl_spmv_device(lis_opencl_state *s, int n,
                                         cl_mem x, cl_mem y)
{
    cl_int rows = (cl_int)n;
    size_t global;
    int i;
    if (!s || s->disabled || n <= 0 || !x || !y || x == y ||
        !s->kernel || !s->queue ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        s->sizes[0] != ((size_t)n + 1) * sizeof(cl_int))
        return 0;
    for (i = 0; i < 3; ++i)
        if (!s->buffers[i] || !s->valid[i]) return 0;
    if (s->cl.clSetKernelArg(s->kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        return 0;
    for (i = 0; i < 3; ++i)
        if (s->cl.clSetKernelArg(s->kernel, (cl_uint)i + 1,
                                 sizeof(cl_mem), &s->buffers[i]) != CL_SUCCESS)
            return 0;
    if (s->cl.clSetKernelArg(s->kernel, 4, sizeof(x), &x) != CL_SUCCESS ||
        s->cl.clSetKernelArg(s->kernel, 5, sizeof(y), &y) != CL_SUCCESS)
        return 0;
    global = (size_t)n;
    if(s->cl.clEnqueueNDRangeKernel(s->queue, s->kernel, 1, NULL, &global,
                                        NULL, 0, NULL, NULL) != CL_SUCCESS) return 0;
    ++s->spmv_scalar_calls;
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
/* Internal device-resident BLAS API. A future GPU solver owns vector cl_mem
 * objects (CL_MEM_READ_WRITE, at least n doubles), releases them before
 * destroying the state, and abandons its GPU solve on any failed operation.
 * Host vectors are never modified by these routines.
 */
static inline int lis_opencl_vec_update(lis_opencl_state *s, int n, int mode,
                                        double alpha, cl_mem x, cl_mem y)
{
    cl_int err, rows = (cl_int)n, op = (cl_int)mode;
    cl_double a = alpha;
    size_t global;
    if (!s || s->disabled || n < 0 || mode < 0 || mode > 2) return 0;
    if (!n) return 1;
    if (!x || !y || !lis_opencl_state_init(s)) return 0;
    if (!s->vec_update) {
        s->vec_update = s->cl.clCreateKernel(s->program, "lis_vec_update", &err);
        if (err != CL_SUCCESS || !s->vec_update) return 0;
    }
    global = (size_t)n;
    return s->cl.clSetKernelArg(s->vec_update, 0, sizeof(rows), &rows) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 1, sizeof(op), &op) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 2, sizeof(a), &a) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 3, sizeof(x), &x) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 4, sizeof(y), &y) == CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue, s->vec_update, 1, NULL,
                                      &global, NULL, 0, NULL, NULL) == CL_SUCCESS;
}

static inline int lis_opencl_vec_copy(lis_opencl_state *s, int n, cl_mem x, cl_mem y)
{
    return lis_opencl_vec_update(s, n, 0, 0.0, x, y);
}

static inline int lis_opencl_vec_scale(lis_opencl_state *s, int n, double a, cl_mem y)
{
    return lis_opencl_vec_update(s, n, 1, a, y, y);
}

static inline int lis_opencl_vec_axpy(lis_opencl_state *s, int n, double a,
                                      cl_mem x, cl_mem y)
{
    return lis_opencl_vec_update(s, n, 2, a, x, y);
}

static inline int lis_opencl_reduction_init(lis_opencl_state *s)
{
    cl_int err;
    cl_uint dims;
    size_t maximum, local = 1, *items;
    if (s->reduction_local) return 1;
    if (!s->vec_reduce) {
        s->vec_reduce = s->cl.clCreateKernel(s->program, "lis_vec_reduce", &err);
        if (err != CL_SUCCESS || !s->vec_reduce) return 0;
    }
    if (s->cl.clGetKernelWorkGroupInfo(s->vec_reduce, s->device,
            CL_KERNEL_WORK_GROUP_SIZE, sizeof(maximum), &maximum, NULL) != CL_SUCCESS ||
        !maximum ||
        s->cl.clGetDeviceInfo(s->device, CL_DEVICE_MAX_WORK_ITEM_DIMENSIONS,
            sizeof(dims), &dims, NULL) != CL_SUCCESS ||
        !dims || (size_t)dims > (size_t)-1 / sizeof(*items)) return 0;
    items = malloc((size_t)dims * sizeof(*items));
    if (!items) return 0;
    err = s->cl.clGetDeviceInfo(s->device, CL_DEVICE_MAX_WORK_ITEM_SIZES,
                                (size_t)dims * sizeof(*items), items, NULL);
    if (err == CL_SUCCESS && items[0] < maximum) maximum = items[0];
    free(items);
    if (err != CL_SUCCESS || !maximum) return 0;
    while (local < 128 && local <= maximum / 2) local *= 2;
    s->reduction_local = local;
    return 1;
}

static inline int lis_opencl_reduction_reserve(lis_opencl_state *s, size_t groups)
{
    cl_mem a, b;
    cl_int err;
    size_t bytes;
    if (groups > (size_t)-1 / sizeof(cl_double)) return 0;
    bytes = groups * sizeof(cl_double);
    if (s->reduction_bytes >= bytes) return 1;
    a = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE, bytes, NULL, &err);
    if (err != CL_SUCCESS || !a) {
        if (a) s->cl.clReleaseMemObject(a);
        return 0;
    }
    b = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE, bytes, NULL, &err);
    if (err != CL_SUCCESS || !b) {
        if (b) s->cl.clReleaseMemObject(b);
        s->cl.clReleaseMemObject(a);
        return 0;
    }
    if (s->reduction[0]) s->cl.clReleaseMemObject(s->reduction[0]);
    if (s->reduction[1]) s->cl.clReleaseMemObject(s->reduction[1]);
    s->reduction[0] = a;
    s->reduction[1] = b;
    s->reduction_bytes = bytes;
    return 1;
}

/* Every reduction pass is queued on GPU; only one scalar is read to host. */
static inline int lis_opencl_vec_reduce(lis_opencl_state *s, int n, int norm,
                                        cl_mem x, cl_mem y, double *result)
{
    cl_int count, mode;
    cl_double scalar;
    cl_mem inx = x, iny = y, out;
    size_t local, groups, global, block;
    int slot = 0;
    if (!s || s->disabled || n < 0 || !result || (norm != 0 && norm != 1))
        return 0;
    if (!n) { *result = 0.0; return 1; }
    if (!x || !y || !lis_opencl_state_init(s) ||
        !lis_opencl_reduction_init(s)) return 0;
    local = s->reduction_local;
    block = 2 * local;
    groups = ((size_t)n + block - 1) / block;
    if (!lis_opencl_reduction_reserve(s, groups)) return 0;
    count = (cl_int)n;
    mode = (cl_int)norm;
    for (;;) {
        out = s->reduction[slot];
        global = groups * local;
        if (s->cl.clSetKernelArg(s->vec_reduce, 0, sizeof(count), &count) != CL_SUCCESS ||
            s->cl.clSetKernelArg(s->vec_reduce, 1, sizeof(mode), &mode) != CL_SUCCESS ||
            s->cl.clSetKernelArg(s->vec_reduce, 2, sizeof(inx), &inx) != CL_SUCCESS ||
            s->cl.clSetKernelArg(s->vec_reduce, 3, sizeof(iny), &iny) != CL_SUCCESS ||
            s->cl.clSetKernelArg(s->vec_reduce, 4, sizeof(out), &out) != CL_SUCCESS ||
            s->cl.clSetKernelArg(s->vec_reduce, 5, local * sizeof(cl_double), NULL) != CL_SUCCESS ||
            s->cl.clEnqueueNDRangeKernel(s->queue, s->vec_reduce, 1, NULL,
                                        &global, &local, 0, NULL, NULL) != CL_SUCCESS)
            return 0;
        if (groups == 1) break;
        count = (cl_int)groups;
        groups = (groups + block - 1) / block;
        inx = iny = out;
        mode = (cl_int)(norm ? 3 : 2);
        slot = 1 - slot;
    }
    if (s->cl.clEnqueueReadBuffer(s->queue, out, CL_TRUE, 0, sizeof(scalar),
                                 &scalar, 0, NULL, NULL) != CL_SUCCESS) return 0;
    *result = scalar;
    return 1;
}

static inline int lis_opencl_vec_dot(lis_opencl_state *s, int n, cl_mem x,
                                     cl_mem y, double *result)
{
    return lis_opencl_vec_reduce(s, n, 0, x, y, result);
}

static inline int lis_opencl_vec_nrm2(lis_opencl_state *s, int n, cl_mem x,
                                      double *result)
{
    return lis_opencl_vec_reduce(s, n, 1, x, x, result);
}
/* A NULL diagonal denotes identity; otherwise use the exact reciprocal
 * diagonal already owned by LIS, including a deliberately reused precon.
 */
static inline int lis_opencl_apply_diag(lis_opencl_state *s, int n,
    cl_mem d, cl_mem r, cl_mem z)
{
    cl_int rows = n, err;
    size_t global = (size_t)n;
    if (!d) return lis_opencl_vec_copy(s,n,r,z);
    if (!s->jacobi) {
        s->jacobi = s->cl.clCreateKernel(s->program,"lis_jacobi",&err);
        if (err != CL_SUCCESS || !s->jacobi) return 0;
    }
    return s->cl.clSetKernelArg(s->jacobi,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,1,sizeof(d),&d)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,2,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,3,sizeof(z),&z)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->jacobi,1,NULL,&global,
                                      NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Transactional PCG / right-preconditioned BiCGSTAB.
 * All vector recurrences reside on device; the CPU owns scalar control.
 * No host output is changed unless independent CSR certification succeeds.
 * Caller discards the state on a rejected attempt.
 */
static inline int lis_opencl_krylov_trial(lis_opencl_state *s, int bicgstab,
    int n, int nnz, const int *ptr, const int *idx, const double *val,
    const double *b, const double *r0, const double *diagonal, double *x,
    double bnrm, double tol, int maxiter, int *iterations, double *residual)
{
    enum { X,R,P,Q,Z,SHADOW,H,T,NV };
    cl_mem v[NV] = {0}, d = NULL;
    double *candidate = NULL;
    double rho = 0, old = 1, pq, alpha = 1, beta, omega = 1;
    double norm, certified, ts, tt;
    size_t sizes[3], bytes;
    cl_int err;
    int i,j,iter,ok=0, count=bicgstab ? NV : Z+1;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || !ptr || !idx || !val || !b || !r0 || !x ||
        !iterations || !residual || !isfinite(bnrm) || bnrm<=0 ||
        !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0 ||
                          (!bicgstab && diagonal[i]<0)))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    if (!lis_opencl_state_init(s)) goto done;
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    bytes=(size_t)n*sizeof(cl_double);
    candidate=malloc(bytes);
    if (!candidate) goto done;
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    for (i=0;i<count;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
    }
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,x,0,NULL,NULL)!=CL_SUCCESS ||
        s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    if (bicgstab && !lis_opencl_vec_copy(s,n,v[R],v[SHADOW])) goto done;

    for (iter=1;iter<=maxiter;++iter) {
        if (!bicgstab) {
            if (!lis_opencl_apply_diag(s,n,d,v[R],v[Z]) ||
                !lis_opencl_vec_dot(s,n,v[R],v[Z],&rho) ||
                !isfinite(rho) || rho<=0) goto done;
            if (iter==1) {
                if (!lis_opencl_vec_copy(s,n,v[Z],v[P])) goto done;
            } else {
                beta=rho/old;
                if (!isfinite(beta) || !lis_opencl_vec_scale(s,n,beta,v[P]) ||
                    !lis_opencl_vec_axpy(s,n,1,v[Z],v[P])) goto done;
            }
            if (!lis_opencl_spmv_device(s,n,v[P],v[Q]) ||
                !lis_opencl_vec_dot(s,n,v[P],v[Q],&pq) ||
                !isfinite(pq) || pq<=0) goto done;
            alpha=rho/pq;
            if (!isfinite(alpha) ||
                !lis_opencl_vec_axpy(s,n,alpha,v[P],v[X]) ||
                !lis_opencl_vec_axpy(s,n,-alpha,v[Q],v[R])) goto done;
        } else {
            if (!lis_opencl_vec_dot(s,n,v[SHADOW],v[R],&rho) ||
                !isfinite(rho) || rho==0) goto done;
            if (iter==1) {
                if (!lis_opencl_vec_copy(s,n,v[R],v[P])) goto done;
            } else {
                beta=(rho/old)*(alpha/omega);
                if (!isfinite(beta) ||
                    !lis_opencl_vec_axpy(s,n,-omega,v[Q],v[P]) ||
                    !lis_opencl_vec_scale(s,n,beta,v[P]) ||
                    !lis_opencl_vec_axpy(s,n,1,v[R],v[P])) goto done;
            }
            if (!lis_opencl_apply_diag(s,n,d,v[P],v[Z]) ||
                !lis_opencl_spmv_device(s,n,v[Z],v[Q]) ||
                !lis_opencl_vec_dot(s,n,v[SHADOW],v[Q],&pq) ||
                !isfinite(pq) || pq==0) goto done;
            alpha=rho/pq;
            if (!isfinite(alpha) ||
                !lis_opencl_vec_axpy(s,n,-alpha,v[Q],v[R]) ||
                !lis_opencl_vec_axpy(s,n,alpha,v[Z],v[X]) ||
                !lis_opencl_vec_nrm2(s,n,v[R],&norm) ||
                !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
            if (norm*bnrm<=tol) goto certify;
            if (!lis_opencl_apply_diag(s,n,d,v[R],v[H]) ||
                !lis_opencl_spmv_device(s,n,v[H],v[T]) ||
                !lis_opencl_vec_dot(s,n,v[T],v[R],&ts) ||
                !lis_opencl_vec_dot(s,n,v[T],v[T],&tt) ||
                !isfinite(ts) || !isfinite(tt) || ts==0 || tt<=0) goto done;
            omega=ts/tt;
            if (!isfinite(omega) || omega==0 ||
                !lis_opencl_vec_axpy(s,n,omega,v[H],v[X]) ||
                !lis_opencl_vec_axpy(s,n,-omega,v[T],v[R])) goto done;
        }
        if (!lis_opencl_vec_nrm2(s,n,v[R],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        old=rho;
    }
    goto done;

certify:
    if (s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,
                                  candidate,0,NULL,NULL)!=CL_SUCCESS) goto done;
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified) || certified>tol) goto done;
    memcpy(x,candidate,bytes);
    *iterations=iter;
    *residual=certified;
    ok=1;
done:
    if (s->queue) s->cl.clFinish(s->queue);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<NV;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    free(candidate);
    return ok;
}

static inline int lis_opencl_cg_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,double *x,double bnrm,double tol,int maxiter,
    int *iterations,double *residual)
{
    return lis_opencl_krylov_trial(s,0,n,nnz,ptr,idx,val,b,r0,NULL,x,
                                   bnrm,tol,maxiter,iterations,residual);
}
/* Restarted right-preconditioned GMRES / FGMRES with a fixed identity or
 * Jacobi preconditioner. Arnoldi V and preconditioned Z stay on device.
 * CPU handles the small Hessenberg least-squares problem and control.
 * Limit restart to keep an experimental trial's allocations bounded.
 */
static inline int lis_opencl_gmres_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual)
{
    enum { LIMIT=128 };
    cl_mem v[LIMIT+1]={0}, z[LIMIT]={0}, dx=NULL, db=NULL, d=NULL;
    double *h=NULL,*g=NULL,*c=NULL,*sn=NULL,*candidate=NULL;
    size_t sizes[3],bytes,ld;
    int i,j,k,m,iter=0,used,ok=0;
    cl_int err;
    double norm,t,a,f,rot,certified;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || restart<=0 || restart>LIMIT ||
        !ptr || !idx || !val || !b || !r0 || !x || !iterations || !residual ||
        !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    m=restart<maxiter?restart:maxiter;
    if (m>n) m=n;
    ld=(size_t)m+1;
    bytes=(size_t)n*sizeof(cl_double);
    h=malloc(ld*(size_t)m*sizeof(*h));
    g=malloc(ld*sizeof(*g));
    c=malloc((size_t)m*sizeof(*c));
    sn=malloc((size_t)m*sizeof(*sn));
    candidate=malloc(bytes);
    if (!h || !g || !c || !sn || !candidate ||
        !lis_opencl_state_init(s)) goto done;
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,x,&err);
    if (err!=CL_SUCCESS || !dx) goto done;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)b,&err);
    if (err!=CL_SUCCESS || !db) goto done;
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    for (i=0;i<=m;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
        if (i<m) {
            z[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if (err!=CL_SUCCESS || !z[i]) goto done;
        }
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    while (iter<maxiter) {
        if (!lis_opencl_vec_nrm2(s,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        if (norm<=0 || !isfinite(1.0/norm) ||
            !lis_opencl_vec_scale(s,n,1.0/norm,v[0])) goto done;
        memset(g,0,ld*sizeof(*g));
        g[0]=norm;
        used=0;
        for (j=0;j<m && iter<maxiter;++j) {
            double *col=h+(size_t)j*ld;
            if (!lis_opencl_apply_diag(s,n,d,v[j],z[j]) ||
                !lis_opencl_spmv_device(s,n,z[j],v[j+1])) goto done;
            for (k=0;k<=j;++k) {
                if (!lis_opencl_vec_dot(s,n,v[k],v[j+1],&t) ||
                    !isfinite(t) || !lis_opencl_vec_axpy(s,n,-t,v[k],v[j+1]))
                    goto done;
                col[k]=t;
            }
            if (!lis_opencl_vec_nrm2(s,n,v[j+1],&norm) || !isfinite(norm))
                goto done;
            col[j+1]=norm;
            if (norm>0 && (!isfinite(1.0/norm) ||
                !lis_opencl_vec_scale(s,n,1.0/norm,v[j+1]))) goto done;
            for (k=0;k<j;++k) {
                a=col[k]; f=col[k+1];
                col[k]=c[k]*a+sn[k]*f;
                col[k+1]=-sn[k]*a+c[k]*f;
            }
            rot=hypot(col[j],col[j+1]);
            if (!isfinite(rot) || rot==0) goto done;
            c[j]=col[j]/rot; sn[j]=col[j+1]/rot;
            col[j]=rot; col[j+1]=0;
            g[j+1]=-sn[j]*g[j]; g[j]*=c[j];
            ++iter; used=j+1;
            if (!isfinite(g[j+1])) goto done;
            if (fabs(g[j+1])*bnrm<=tol || norm==0) break;
        }
        if (!used) goto done;
        for (i=used-1;i>=0;--i) {
            t=g[i];
            for (j=i+1;j<used;++j) t-=h[i+(size_t)j*ld]*g[j];
            a=h[i+(size_t)i*ld];
            if (!isfinite(a) || a==0) goto done;
            g[i]=t/a;
            if (!isfinite(g[i])) goto done;
        }
        for (i=0;i<used;++i)
            if (!lis_opencl_vec_axpy(s,n,g[i],z[i],dx)) goto done;
        /* Recompute true residual on GPU after every restart. */
        if (!lis_opencl_spmv_device(s,n,dx,v[0]) ||
            !lis_opencl_vec_scale(s,n,-1,v[0]) ||
            !lis_opencl_vec_axpy(s,n,1,db,v[0]) ||
            !lis_opencl_vec_nrm2(s,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
    }
    goto done;
certify:
    if (s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,candidate,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified) || certified>tol) goto done;
    memcpy(x,candidate,bytes);
    *iterations=iter; *residual=certified; ok=1;
done:
    if (s->queue) s->cl.clFinish(s->queue);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (db) s->cl.clReleaseMemObject(db);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<=LIMIT;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    for (i=0;i<LIMIT;++i) if (z[i]) s->cl.clReleaseMemObject(z[i]);
    free(candidate); free(h); free(g); free(c); free(sn);
    return ok;
}
#endif
