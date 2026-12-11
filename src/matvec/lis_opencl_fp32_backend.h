/* Private FP32 backend: isolated state and shared loader/device discovery. */
#ifndef LIS_OPENCL_FP32_BACKEND_H
#define LIS_OPENCL_FP32_BACKEND_H

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 310
#endif
/* Legacy queue creation is used only for a 1.2 runtime. */
#ifndef CL_USE_DEPRECATED_OPENCL_1_2_APIS
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#endif
#include <CL/cl.h>
#if !defined(CL_VERSION_3_1) || CL_TARGET_OPENCL_VERSION < 310
#error "LIS requires Khronos OpenCL 3.1 headers"
#endif
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <limits.h>
#include "lis_opencl_loader.h"

#include <stdint.h>
#include <float.h>
#include <errno.h>
#include <time.h>
#include "lis_opencl_device.h"
#include "lis_opencl_sell.h"
#if !defined(USE_MPI) && defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#define LIS_FP32_CONTEXT_CACHE 1
#endif
typedef struct {
    lis_cl_command_buffer cmd;
    cl_mem x,y,out;
    int n;
    size_t local;
} lis_fp32_reduce_plan;
#define LIS_FP32_WORK_LIMIT 260
typedef struct {
    cl_mem mem[LIS_FP32_WORK_LIMIT];
    size_t size[LIS_FP32_WORK_LIMIT];
} lis_fp32_work_pool;
typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;
    cl_program program;
    cl_kernel kernel, row_group, fused, subgroup;
    cl_program subgroup_program;
    int subgroup_checked,command_checked,command_ready;
    lis_cl_command_api command_api;
    lis_fp32_reduce_plan plans[2];
    size_t command_records,command_replays;
    size_t subgroup_width,subgroup_calls;
    int spmv_choice, group_checked;
    cl_kernel sell_kernel;
    cl_mem sell_buffers[4];
    int *sell_map;
    float *sell_values;
    int sell_c,sell_sigma,sell_slots,sell_attempted,sell_dirty;
    size_t sell_builds,sell_refreshes,sell_calls,sell_fallbacks,sell_cache_hits;
    int sell_cache_pending;
    int sell_tune_done,sell_tune_choice,sell_tune_c,sell_tune_sigma;
    unsigned int sell_tune_attempts; /* bounded per uploaded matrix */
    int sell_tune_unavailable_reported;
    size_t sell_tune_runs,sell_tune_candidates,sell_tune_hits;
    int sell_tune_valid,sell_tune_pending,sell_tune_request_c,sell_tune_request_sigma;
    size_t group_width, group_calls, fused_calls, tuning_runs;
    cl_kernel vec_update, vec_reduce, jacobi;
    cl_mem reduction[2];
    size_t reduction_bytes, reduction_local;
    cl_mem buffers[5];
    size_t sizes[5];
    unsigned char *shadow[3];
    int valid[3];
    void *result; /* typed by the precision of the owning context */
    int disabled, cache_allowed, cache_accepted;
    lis_fp32_work_pool work;
    int work_cursor;
    size_t work_allocations,work_reuses,ilu_cooperative_launches,ilu_batched_levels;
    int api_version, c_version, fp32;
    size_t matrix_uploads, spmv_scalar_calls;
} lis_opencl_state;

static inline void lis_fp32_command_clear(lis_opencl_state *s)
{
    int i;
    for(i=0;i<2;++i){
        if(s->plans[i].cmd)s->command_api.release(s->plans[i].cmd);
        memset(&s->plans[i],0,sizeof(s->plans[i]));
    }
}
static inline void lis_fp32_work_release(const lis_cl_api *cl,lis_fp32_work_pool *p)
{
    int i;
    for(i=0;i<LIS_FP32_WORK_LIMIT;++i)if(p->mem[i])cl->clReleaseMemObject(p->mem[i]);
    memset(p,0,sizeof(*p));
}
/* Every acquisition is private to the current correction. Callers must
 * initialize all inputs, exactly as with freshly allocated buffers. */
static inline cl_mem lis_fp32_work_get(lis_opencl_state *s,size_t bytes,const void *data)
{
    int i=s->work_cursor;cl_int err;cl_mem m;
    if(i<0 || i>=LIS_FP32_WORK_LIMIT || !bytes || !s->context)return NULL;
    ++s->work_cursor;
    if(s->work.mem[i] && s->work.size[i]!=bytes){
        s->cl.clReleaseMemObject(s->work.mem[i]);s->work.mem[i]=NULL;s->work.size[i]=0;
    }
    m=s->work.mem[i];
    if(!m){
        m=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !m){if(m)s->cl.clReleaseMemObject(m);return NULL;}
        s->work.mem[i]=m;s->work.size[i]=bytes;++s->work_allocations;
    }else ++s->work_reuses;
    if(data && s->cl.clEnqueueWriteBuffer(s->queue,m,CL_TRUE,0,bytes,data,0,NULL,NULL)!=CL_SUCCESS)return NULL;
    return m;
}
static inline void lis_fp32_work_end(lis_opencl_state *s,int ok)
{
    const char *on=getenv("LIS_OPENCL_FP32_WORK_CACHE");
    s->work_cursor=0;
    if(!ok || (on && !strcmp(on,"0")))lis_fp32_work_release(&s->cl,&s->work);
}
static inline void lis_fp32_sell_reset(lis_opencl_state *s)
{
    int i;
    for(i=0;i<4;++i){
        if(s->sell_buffers[i])s->cl.clReleaseMemObject(s->sell_buffers[i]);
        s->sell_buffers[i]=NULL;
    }
    free(s->sell_map);s->sell_map=NULL;
    free(s->sell_values);s->sell_values=NULL;
    s->sell_slots=s->sell_attempted=s->sell_dirty=s->sell_cache_pending=0;
}
/* Exclusive idle ownership. No queues, kernels or factors are retained.
 * Optional CSR shadows and uninitialized work storage are bounded. */
#ifdef LIS_FP32_CONTEXT_CACHE
typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_program program;
    int api_version,c_version;
    cl_mem buffers[3];
    size_t sizes[3];
    unsigned char *shadow[3];
    lis_fp32_work_pool work;
    /* SELL borrows the exact retained CSR structure key, not its storage.
     * All four buffers and the mapping remain exclusively owned. */
    cl_mem sell_buffers[4];
    int *sell_map;
    float *sell_values;
    int sell_c,sell_sigma,sell_slots;
    int tune_valid,tune_choice,tune_c,tune_sigma,tune_request_c,tune_request_sigma;
} lis_fp32_idle_entry;
static lis_fp32_idle_entry lis_fp32_idle;
static atomic_flag lis_fp32_idle_lock=ATOMIC_FLAG_INIT;
static inline int lis_fp32_lock(void)
{ return !atomic_flag_test_and_set_explicit(&lis_fp32_idle_lock,memory_order_acquire); }
static inline void lis_fp32_unlock(void)
{ atomic_flag_clear_explicit(&lis_fp32_idle_lock,memory_order_release); }
static inline int lis_fp32_env_on(const char *name)
{ return lis_opencl_policy_on(name,1); }
static inline int lis_fp32_cache_enabled(const lis_opencl_state *s)
{
    const char *il=getenv("LIS_OPENCL_FP32_SPIRV");
    return s->cache_allowed && s->fp32 && lis_fp32_env_on("LIS_OPENCL_CONTEXT_CACHE") &&
        !getenv("LIS_OPENCL_DEVICES") && !il;
}
/* Auto-layout request is (0,0), distinct from an explicit pair. */
static inline int lis_fp32_sell_layout(int *c,int *sigma);
static inline int lis_fp32_tune_request(int *c,int *sigma)
{
    *c=*sigma=0;
    if(!getenv("LIS_OPENCL_SELL_C") && !getenv("LIS_OPENCL_SELL_SIGMA"))return 1;
    return lis_fp32_sell_layout(c,sigma);
}
static inline int lis_fp32_tune_cache_requested(void)
{
    const char *on=getenv("LIS_OPENCL_SELL_TUNE_CACHE"),*policy=getenv("LIS_OPENCL_FP32_SPMV");
    return on && !strcmp(on,"1") && policy && !strcmp(policy,"sell-tune") &&
        !getenv("LIS_OPENCL_DEVICES") && lis_fp32_env_on("LIS_OPENCL_FP32_CSR_CACHE");
}
static inline int lis_fp32_sell_cache_requested(void)
{
    const char *on=getenv("LIS_OPENCL_SELL_CACHE"),*policy=getenv("LIS_OPENCL_FP32_SPMV");
    return on && !strcmp(on,"1") && policy && !strcmp(policy,"sell") &&
           lis_fp32_env_on("LIS_OPENCL_FP32_CSR_CACHE");
}
static inline void lis_fp32_idle_sell_release(lis_fp32_idle_entry *e)
{
    int i;
    for(i=0;i<4;++i)if(e->sell_buffers[i])e->cl.clReleaseMemObject(e->sell_buffers[i]);
    free(e->sell_map);free(e->sell_values);
}
static inline void lis_fp32_idle_release(lis_fp32_idle_entry *e)
{
    int i;
    for(i=0;i<3;++i){
        if(e->buffers[i])e->cl.clReleaseMemObject(e->buffers[i]);
        free(e->shadow[i]);
    }
    lis_fp32_idle_sell_release(e);
    lis_fp32_work_release(&e->cl,&e->work);
    if(e->program)e->cl.clReleaseProgram(e->program);
    if(e->context)e->cl.clReleaseContext(e->context);
    lis_cl_unload(&e->cl);
    memset(e,0,sizeof(*e));
}
static inline void lis_fp32_cache_clear(void)
{
    lis_fp32_idle_entry e;
    if(!lis_fp32_lock())return;
    e=lis_fp32_idle;memset(&lis_fp32_idle,0,sizeof(lis_fp32_idle));
    lis_fp32_unlock();lis_fp32_idle_release(&e);
}
static inline int lis_fp32_cache_take(lis_opencl_state *s)
{
    lis_fp32_idle_entry e;int i,csr;
    if(!lis_fp32_cache_enabled(s) || !lis_fp32_lock())return 0;
    if(!lis_fp32_idle.context || lis_fp32_idle.device!=s->device ||
       lis_fp32_idle.cl.handle!=s->cl.handle || lis_fp32_idle.api_version!=s->api_version ||
       lis_fp32_idle.c_version!=s->c_version){
        lis_fp32_unlock();return 0;
    }
    e=lis_fp32_idle;memset(&lis_fp32_idle,0,sizeof(lis_fp32_idle));lis_fp32_unlock();
    lis_cl_unload(&s->cl);s->cl=e.cl;s->context=e.context;s->program=e.program;
    csr=lis_fp32_env_on("LIS_OPENCL_FP32_CSR_CACHE");
    for(i=0;i<3;++i){
        if(csr && e.buffers[i] && e.shadow[i]){
            s->buffers[i]=e.buffers[i];s->sizes[i]=e.sizes[i];s->shadow[i]=e.shadow[i];s->valid[i]=1;
        }else{
            if(e.buffers[i])s->cl.clReleaseMemObject(e.buffers[i]);
            free(e.shadow[i]);
        }
    }
    if(lis_fp32_tune_cache_requested() && e.tune_valid && s->valid[0] && s->valid[1] && s->valid[2]){
        int c,sigma;
        if(lis_fp32_tune_request(&c,&sigma) && c==e.tune_request_c && sigma==e.tune_request_sigma){
            s->sell_tune_done=s->sell_tune_valid=s->sell_tune_pending=1;
            s->sell_tune_choice=e.tune_choice;s->sell_tune_c=e.tune_c;s->sell_tune_sigma=e.tune_sigma;
            s->sell_tune_request_c=c;s->sell_tune_request_sigma=sigma;
        }
    }
    if(lis_fp32_sell_cache_requested() && s->valid[0] && s->valid[1] && s->valid[2] &&
       e.sell_buffers[0] && e.sell_buffers[1] && e.sell_buffers[2] && e.sell_buffers[3] &&
       e.sell_map && e.sell_values && e.sell_slots>0){
        memcpy(s->sell_buffers,e.sell_buffers,sizeof(s->sell_buffers));
        s->sell_map=e.sell_map;s->sell_values=e.sell_values;
        s->sell_c=e.sell_c;s->sell_sigma=e.sell_sigma;s->sell_slots=e.sell_slots;
        s->sell_attempted=s->sell_cache_pending=1;
    }else lis_fp32_idle_sell_release(&e);
    if(lis_fp32_env_on("LIS_OPENCL_FP32_WORK_CACHE"))s->work=e.work;
    else lis_fp32_work_release(&s->cl,&e.work);
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 context cache hit (CSR retained=%d)\n",s->valid[0] && s->valid[1] && s->valid[2]);
    return 1;
}
static inline int lis_fp32_sell_retention_fits(uint64_t sell,uint64_t csr,uint64_t work)
{
    const uint64_t cap=UINT64_C(64)*1024*1024;
    return sell<=cap && csr<=cap && work<=cap && sell+2*csr+work<=2*cap;
}
static inline void lis_fp32_cache_put(lis_opencl_state *s,int finished)
{
    lis_fp32_idle_entry old,e={0};size_t bytes=0,workbytes=0;int i,csr,work,sell=0;
    uint64_t sellbytes=0;
    if(!finished || !s->cache_accepted || !lis_fp32_cache_enabled(s) || !s->context || !s->program)return;
    csr=lis_fp32_env_on("LIS_OPENCL_FP32_CSR_CACHE");
    for(i=0;i<3 && csr;++i){
        if(!s->valid[i] || !s->buffers[i] || !s->shadow[i] ||
           s->sizes[i]>64u*1024u*1024u-bytes)csr=0;
        else bytes+=s->sizes[i];
    }
    work=lis_fp32_env_on("LIS_OPENCL_FP32_WORK_CACHE");
    for(i=0;i<LIS_FP32_WORK_LIMIT && work;++i){
        if(s->work.size[i]>64u*1024u*1024u-workbytes)work=0;
        else workbytes+=s->work.size[i];
    }
    if(csr && lis_fp32_sell_cache_requested() && !s->disabled &&
       s->sell_calls && !s->sell_dirty && s->sell_c>0 && s->sell_slots>0 &&
       s->sell_map && s->sell_values && s->sizes[0]>=2*sizeof(int) &&
       s->sizes[0]%sizeof(int)==0 && s->sizes[1]%sizeof(int)==0 &&
       s->sizes[2]/sizeof(float)==s->sizes[1]/sizeof(int) &&
       s->sizes[2]%sizeof(float)==0){
        uint64_t rows=s->sizes[0]/sizeof(int)-1,nnz=s->sizes[1]/sizeof(int);
        uint64_t slices=(rows+(uint64_t)s->sell_c-1)/(uint64_t)s->sell_c;
        sellbytes=(slices+1+rows+(uint64_t)s->sell_slots+nnz)*sizeof(int)+
            2*(uint64_t)s->sell_slots*sizeof(float);
        sell=lis_fp32_sell_retention_fits(sellbytes,bytes,work?workbytes:0);
        for(i=0;i<4;++i)if(!s->sell_buffers[i])sell=0;
    }
    if(!sell)lis_fp32_sell_reset(s);
    if(!work)lis_fp32_work_release(&s->cl,&s->work);
    if(!csr)for(i=0;i<3;++i)if(s->buffers[i]){
        s->cl.clReleaseMemObject(s->buffers[i]);s->buffers[i]=NULL;
    }
    if(!lis_fp32_lock())return; /* normal destructor retains ownership */
    e.cl=s->cl;e.context=s->context;e.program=s->program;e.device=s->device;
    e.api_version=s->api_version;e.c_version=s->c_version;
    if(csr)for(i=0;i<3;++i){
        e.buffers[i]=s->buffers[i];e.sizes[i]=s->sizes[i];e.shadow[i]=s->shadow[i];
        s->buffers[i]=NULL;s->shadow[i]=NULL;
    }
    if(csr && lis_fp32_tune_cache_requested() && s->sell_tune_valid &&
       s->sell_tune_done && !s->sell_tune_pending && !s->disabled &&
       (s->sell_tune_choice==0 || s->sell_tune_choice==1 || s->sell_tune_choice==2)){
        int c,sigma;
        if(lis_fp32_tune_request(&c,&sigma) && c==s->sell_tune_request_c && sigma==s->sell_tune_request_sigma){
            e.tune_valid=1;e.tune_choice=s->sell_tune_choice;
            e.tune_c=s->sell_tune_c;e.tune_sigma=s->sell_tune_sigma;
            e.tune_request_c=c;e.tune_request_sigma=sigma;
        }
    }
    if(work){e.work=s->work;memset(&s->work,0,sizeof(s->work));}
    if(sell){
        memcpy(e.sell_buffers,s->sell_buffers,sizeof(e.sell_buffers));
        memset(s->sell_buffers,0,sizeof(s->sell_buffers));
        e.sell_map=s->sell_map;e.sell_values=s->sell_values;
        e.sell_c=s->sell_c;e.sell_sigma=s->sell_sigma;e.sell_slots=s->sell_slots;
        s->sell_map=NULL;s->sell_values=NULL;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 SELL cache candidate bytes=%llu\n",(unsigned long long)sellbytes);
    }
    old=lis_fp32_idle;lis_fp32_idle=e;
    memset(&s->cl,0,sizeof(s->cl));s->context=NULL;s->program=NULL;
    lis_fp32_unlock();lis_fp32_idle_release(&old);
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 context cache stored (CSR retained=%d)\n",csr);
}
#else
static inline void lis_fp32_cache_clear(void) {}
static inline int lis_fp32_cache_take(lis_opencl_state *s) {(void)s;return 0;}
static inline void lis_fp32_cache_put(lis_opencl_state *s,int finished) {(void)s;(void)finished;}
#endif
static void lis_opencl_state_destroy(lis_opencl_state *s)
{
    int i,finished=s->queue && s->cl.clFinish(s->queue)==CL_SUCCESS;
    lis_fp32_command_clear(s);
    if(lis_opencl_verbose() && (s->sell_calls || s->sell_fallbacks))
        fprintf(stderr,"LIS OpenCL: FP32 SELL launches=%zu builds=%zu refreshes=%zu fallback=%zu cache_hits=%zu\n",
            s->sell_calls,s->sell_builds,s->sell_refreshes,s->sell_fallbacks,s->sell_cache_hits);
    if(s->sell_kernel)s->cl.clReleaseKernel(s->sell_kernel);
    for (i = 3; i < 5; ++i)
        if (s->buffers[i]) s->cl.clReleaseMemObject(s->buffers[i]);
    for (i = 0; i < 2; ++i)
        if (s->reduction[i]) s->cl.clReleaseMemObject(s->reduction[i]);
    if (s->jacobi) s->cl.clReleaseKernel(s->jacobi);
    if (s->vec_update) s->cl.clReleaseKernel(s->vec_update);
    if (s->vec_reduce) s->cl.clReleaseKernel(s->vec_reduce);
    if(s->row_group)s->cl.clReleaseKernel(s->row_group);
    if(s->fused)s->cl.clReleaseKernel(s->fused);
    if(s->subgroup)s->cl.clReleaseKernel(s->subgroup);
    if(s->subgroup_program)s->cl.clReleaseProgram(s->subgroup_program);
    if (s->kernel) s->cl.clReleaseKernel(s->kernel);
    if (s->queue) s->cl.clReleaseCommandQueue(s->queue);
    lis_fp32_cache_put(s,finished);
    lis_fp32_sell_reset(s);
    lis_fp32_work_release(&s->cl,&s->work);
    for(i=0;i<3;++i)if(s->buffers[i])s->cl.clReleaseMemObject(s->buffers[i]);
    if (s->program) s->cl.clReleaseProgram(s->program);
    if (s->context) s->cl.clReleaseContext(s->context);
    for (i = 0; i < 3; ++i) free(s->shadow[i]);
    free(s->result);
    lis_cl_unload(&s->cl);
    memset(s, 0, sizeof(*s));
}

/* Optional trusted source-fingerprinted IL; no direct OpenCL linkage. */
static inline cl_program lis_fp32_offline_program(lis_opencl_state *s,const char *path,const char *source)
{
    static const struct {const char *name;cl_uint args;} required[]={
        {"csr_spmv",6},{"csr_spmv_group32",7},{"lis_sell_spmv32",8},{"lis_fused32",8},{"lis_vec_update",5},
        {"lis_vec_reduce",6},{"lis_jacobi",4},{"lis_ilu_level32",8},{"lis_ilu_batch32",11},{"lis_ilu_map32",6},
        {"lis_amg_smooth32",7},{"lis_amg_block32",11},{"lis_halo_gather32",4},{"lis_halo_scatter32",4}
    };
    FILE *f=NULL;unsigned char *data=NULL;long length;cl_uint bits=0,args;
    char versions[4096]={0};uint32_t hash=UINT32_C(2166136261),stored;
    cl_program program=NULL;cl_kernel k=NULL;cl_int err;size_t i;
    if(!path || !*path || !source || s->api_version<210 || !s->cl.clCreateProgramWithIL || !s->cl.clGetKernelInfo ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_ADDRESS_BITS,sizeof(bits),&bits,NULL)!=CL_SUCCESS || bits!=64 ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_IL_VERSION,sizeof(versions)-1,versions,NULL)!=CL_SUCCESS ||
       !strstr(versions,"SPIR-V_1."))return NULL;
    for(i=0;source[i];++i)hash=(hash^(unsigned char)source[i])*UINT32_C(16777619);
    f=fopen(path,"rb");if(!f)goto fail;
    if(fseek(f,0,SEEK_END) || (length=ftell(f))<32 || length>16*1024*1024 ||
       (length-12)%4 || fseek(f,0,SEEK_SET))goto fail;
    data=malloc((size_t)length);if(!data || fread(data,1,(size_t)length,f)!=(size_t)length)goto fail;
    if(memcmp(data,"LISSPV1",8) || memcmp(data+12,"\x03\x02\x23\x07",4))goto fail;
    stored=(uint32_t)data[8]|((uint32_t)data[9]<<8)|((uint32_t)data[10]<<16)|((uint32_t)data[11]<<24);
    if(hash!=stored)goto fail;
    program=s->cl.clCreateProgramWithIL(s->context,data+12,(size_t)length-12,&err);
    if(err!=CL_SUCCESS || !program || s->cl.clBuildProgram(program,1,&s->device,NULL,NULL,NULL)!=CL_SUCCESS)goto fail;
    for(i=0;i<sizeof(required)/sizeof(*required);++i){
        k=s->cl.clCreateKernel(program,required[i].name,&err);
        if(err!=CL_SUCCESS || !k || s->cl.clGetKernelInfo(k,CL_KERNEL_NUM_ARGS,sizeof(args),&args,NULL)!=CL_SUCCESS ||
           args!=required[i].args)goto fail;
        s->cl.clReleaseKernel(k);k=NULL;
    }
    fclose(f);free(data);return program;
fail:
    if(k)s->cl.clReleaseKernel(k);
    if(program)s->cl.clReleaseProgram(program);
    if(f)fclose(f);
    free(data);return NULL;
}
static inline void lis_fp32_device_text(lis_opencl_state *s,cl_device_info param,char *out,size_t cap)
{
    size_t i;
    memset(out,0,cap);
    if(s->cl.clGetDeviceInfo(s->device,param,cap-1,out,NULL)!=CL_SUCCESS || !out[0])snprintf(out,cap,"unknown");
    out[cap-1]=0;
    for(i=0;out[i];++i)if((unsigned char)out[i]<32 || (unsigned char)out[i]==127)out[i]=' ';
}
static inline void lis_fp32_report_device(lis_opencl_state *s)
{
    cl_device_type type=0;char vendor[256],name[256],driver[256];
    if(s->cl.clGetDeviceInfo(s->device,CL_DEVICE_TYPE,sizeof(type),&type,NULL)!=CL_SUCCESS)type=0;
    lis_fp32_device_text(s,CL_DEVICE_VENDOR,vendor,sizeof(vendor));
    lis_fp32_device_text(s,CL_DEVICE_NAME,name,sizeof(name));
    lis_fp32_device_text(s,CL_DRIVER_VERSION,driver,sizeof(driver));
    fprintf(stderr,"LIS OpenCL: device type=%s vendor=%s name=%s driver=%s\n",
        (type&CL_DEVICE_TYPE_GPU)?"GPU":(type&CL_DEVICE_TYPE_CPU)?"CPU":"other",vendor,name,driver);
}
static int lis_opencl_state_init_precision_ordinal(lis_opencl_state *s,int fp32,const char *source,long ordinal)
{
    lis_opencl_device selected;
    cl_device_id device;
    cl_int err;
    const char *option;
    if (s->disabled) return 0;
    if (s->context) return s->fp32==fp32 && s->queue && s->program && s->kernel;
    if (!lis_cl_load(&s->cl)) {
        if (lis_opencl_verbose()) fprintf(stderr, "LIS OpenCL: runtime unavailable\n");
        return 0;
    }
    selected = fp32?lis_opencl_select_gpu_precision(&s->cl,ordinal,1):lis_opencl_select_gpu_ordinal(&s->cl,ordinal);
    device = selected.device;
    if (!device) return 0;
    s->device = device;
    s->fp32 = fp32;
    s->api_version = selected.api_version;
    s->c_version = selected.c_version;
    option = lis_opencl_build_option(s->c_version);
    if (!option) return 0;
    if(lis_opencl_verbose())lis_fp32_report_device(s);
    if (lis_opencl_verbose())
        fprintf(stderr, "LIS OpenCL: API %d.%d, compiler %s, %s\n",
                s->api_version / 100, (s->api_version % 100) / 10, option,fp32?"FP32":"FP64");
    if(!lis_fp32_cache_take(s)){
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
    if(s->program){
        s->kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
        return err==CL_SUCCESS && s->kernel!=NULL;
    }
    if(fp32 && getenv("LIS_OPENCL_FP32_SPIRV")){
        s->program=lis_fp32_offline_program(s,getenv("LIS_OPENCL_FP32_SPIRV"),source);
        if(s->program){
            s->kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
            if(err==CL_SUCCESS && s->kernel){
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 trusted offline SPIR-V selected\n");
                return 1;
            }
            if(s->kernel)s->cl.clReleaseKernel(s->kernel);
            s->kernel=NULL;s->cl.clReleaseProgram(s->program);s->program=NULL;
        }
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 SPIR-V unavailable or rejected; building source\n");
    }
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
    s->kernel = s->cl.clCreateKernel(s->program, "csr_spmv", &err);
    return err == CL_SUCCESS && s->kernel != NULL;
}

static inline int lis_opencl_state_init_precision(lis_opencl_state *s,int fp32,const char *source)
{ return lis_opencl_state_init_precision_ordinal(s,fp32,source,-2); }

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
        lis_fp32_sell_reset(s);
        free(s->shadow[slot]);
        s->shadow[slot] = host;
        s->valid[slot] = 0;
        s->spmv_choice=0;s->sell_tune_done=s->sell_tune_valid=s->sell_tune_pending=0;
        s->sell_tune_attempts=0;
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
    if(slot<2)lis_fp32_sell_reset(s);
    else if(s->sell_buffers[3])s->sell_dirty=1;
    memcpy(s->shadow[slot], host, bytes);
    s->valid[slot] = 1;
    ++s->matrix_uploads;
    s->spmv_choice=0;s->sell_tune_done=s->sell_tune_valid=s->sell_tune_pending=0;
    s->sell_tune_attempts=0;
    return 1;
}

/* Enqueue SpMV directly between device vectors. The caller has already
 * uploaded a valid CSR matrix into slots 0..2. Vectors are distinct buffers
 * in this context, each containing at least n doubles. No host transfer.
 */
static inline int lis_fp32_scalar_spmv(lis_opencl_state *s, int n,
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

/* One workgroup per row: a portable tree reduction, independent of subgroups. */
static inline int lis_fp32_group_ready(lis_opencl_state *s)
{
    cl_int err;size_t max=0,*dimsizes=NULL,bytes;cl_uint dims=0;
    cl_ulong local=0,used=0;
    if(s->group_checked)return s->group_width!=0;
    s->group_checked=1;
    s->row_group=s->cl.clCreateKernel(s->program,"csr_spmv_group32",&err);
    if(err!=CL_SUCCESS || !s->row_group)return 0;
    if(s->cl.clGetKernelWorkGroupInfo(s->row_group,s->device,CL_KERNEL_WORK_GROUP_SIZE,sizeof(max),&max,NULL)!=CL_SUCCESS ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_DIMENSIONS,sizeof(dims),&dims,NULL)!=CL_SUCCESS ||
       !dims || !lis_opencl_size_mul(dims,sizeof(size_t),&bytes) || !(dimsizes=malloc(bytes)))return 0;
    err=s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_SIZES,bytes,dimsizes,NULL);
    if(err==CL_SUCCESS && dimsizes[0]<max)max=dimsizes[0];
    free(dimsizes);
    if(err!=CL_SUCCESS ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,sizeof(local),&local,NULL)!=CL_SUCCESS ||
       s->cl.clGetKernelWorkGroupInfo(s->row_group,s->device,CL_KERNEL_LOCAL_MEM_SIZE,sizeof(used),&used,NULL)!=CL_SUCCESS || used>=local)return 0;
    if((local-used)/sizeof(float)<max)max=(size_t)((local-used)/sizeof(float));
    if(max<2)return 0;
    s->group_width=2;while(s->group_width<32 && s->group_width<=max/2)s->group_width*=2;
    return 1;
}
static inline int lis_fp32_group_spmv(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{
    cl_kernel k=s->row_group;cl_int rows=n;size_t global,local=s->group_width;int i;
    if(!k || !local || !lis_opencl_size_mul(n,local,&global))return 0;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS)return 0;
    for(i=0;i<3;++i)if(s->cl.clSetKernelArg(k,(cl_uint)i+1,sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS)return 0;
    if(s->cl.clSetKernelArg(k,4,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,5,sizeof(y),&y)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,local*sizeof(float),NULL)!=CL_SUCCESS ||
       s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,&local,0,NULL,NULL)!=CL_SUCCESS)return 0;
    ++s->group_calls;return 1;
}
/* Explicit opt-in, including local CSR slices after halo exchange.
 * Invalid layout settings retain the existing scalar CSR fallback. */
static inline int lis_fp32_sell_layout(int *c,int *sigma)
{
    const char *opt=getenv("LIS_OPENCL_SELL_C"),*sig=getenv("LIS_OPENCL_SELL_SIGMA");
    char *end;long v;
    *c=32;*sigma=256;
    if(opt){errno=0;v=strtol(opt,&end,10);
        if(errno || end==opt || *end || (v!=16 && v!=32 && v!=64))return 0;
        *c=(int)v;}
    if(sig){errno=0;v=strtol(sig,&end,10);
        if(errno || end==sig || *end || v<*c || v>4096 || v%*c)return 0;
        *sigma=(int)v;}
    return 1;
}
static inline int lis_fp32_sell_kernel_ready(lis_opencl_state *s)
{
    cl_int err;
    if(s->sell_kernel)return 1;
    s->sell_kernel=s->cl.clCreateKernel(s->program,"lis_sell_spmv32",&err);
    if(err==CL_SUCCESS && s->sell_kernel)return 1;
    if(s->sell_kernel)s->cl.clReleaseKernel(s->sell_kernel);
    s->sell_kernel=NULL;return 0;
}
static inline int lis_fp32_sell_prepare_layout(lis_opencl_state *s,int n,int c,int sigma)
{
    lis_sell m={0};size_t nnz=s->sizes[1]/sizeof(int),bytes[4];
    const void *host[4];float *values=NULL;cl_int err;int i;
    size_t j;
    if(!s->fp32 ||
       s->sizes[1]%sizeof(int) || nnz>INT_MAX || nnz>SIZE_MAX/sizeof(float) ||
       s->sizes[2]!=nnz*sizeof(float) || !s->shadow[0] || !s->shadow[1] || !s->shadow[2])
        return 0;
    if(s->sell_c!=c || s->sell_sigma!=sigma){
        lis_fp32_sell_reset(s);s->sell_c=c;s->sell_sigma=sigma;
    }
    if(s->sell_attempted){
        if(!s->sell_buffers[3])return 0;
        if(!lis_fp32_sell_kernel_ready(s))goto fail;
        if(s->sell_cache_pending){++s->sell_cache_hits;s->sell_cache_pending=0;}
        if(!s->sell_dirty)return 1;
        for(j=0;j<nnz;++j)
            s->sell_values[s->sell_map[j]]=((const float *)s->shadow[2])[j];
        if(s->cl.clEnqueueWriteBuffer(s->queue,s->sell_buffers[3],CL_TRUE,0,
              (size_t)s->sell_slots*sizeof(float),s->sell_values,0,NULL,NULL)!=CL_SUCCESS)goto fail;
        s->sell_dirty=0;++s->sell_refreshes;return 1;
    }
    s->sell_attempted=1;
    if(!lis_sell_pack_layout(&m,n,(int)nnz,(const int *)s->shadow[0],
            (const int *)s->shadow[1],c,sigma))return 0;
    values=calloc((size_t)m.slots,sizeof(float));if(!values)goto fail;
    for(j=0;j<nnz;++j)values[m.csr_to_sell[j]]=((const float *)s->shadow[2])[j];
    if(!lis_fp32_sell_kernel_ready(s))goto fail;
    bytes[0]=((size_t)m.nslices+1)*sizeof(int);
    bytes[1]=(size_t)n*sizeof(int);bytes[2]=(size_t)m.slots*sizeof(int);
    bytes[3]=(size_t)m.slots*sizeof(float);
    host[0]=m.offset;host[1]=m.row;host[2]=m.col;host[3]=values;
    for(i=0;i<4;++i){
        s->sell_buffers[i]=s->cl.clCreateBuffer(s->context,
            CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes[i],(void *)host[i],&err);
        if(err!=CL_SUCCESS || !s->sell_buffers[i])goto fail;
    }
    s->sell_slots=m.slots;s->sell_map=m.csr_to_sell;m.csr_to_sell=NULL;
    s->sell_values=values;values=NULL;s->sell_dirty=0;++s->sell_builds;
    lis_sell_free(&m);return 1;
fail:
    free(values);lis_sell_free(&m);lis_fp32_sell_reset(s);s->sell_attempted=1;return 0;
}
/* Preparation failure can use CSR. Once enqueue is attempted, reject
 * the trial on failure, rather than overwriting a potentially partial y. */
static inline int lis_fp32_sell_spmv_layout(lis_opencl_state *s,int n,cl_mem x,cl_mem y,int c,int sigma)
{
    cl_int rows=n,width=c;size_t global=(size_t)n;int i;cl_kernel k;
    if(!lis_fp32_sell_prepare_layout(s,n,c,sigma))return 0;
    k=s->sell_kernel;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(width),&width)!=CL_SUCCESS)goto fail;
    for(i=0;i<4;++i)if(s->cl.clSetKernelArg(k,(cl_uint)i+2,sizeof(cl_mem),&s->sell_buffers[i])!=CL_SUCCESS)goto fail;
    if(s->cl.clSetKernelArg(k,6,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,7,sizeof(y),&y)!=CL_SUCCESS)goto fail;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)return -1;
    ++s->sell_calls;return 1;
fail:
    lis_fp32_sell_reset(s);s->sell_attempted=1;return 0;
}
static inline int lis_fp32_sell_spmv(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{
    int c,sigma;
    return lis_fp32_sell_layout(&c,&sigma)?lis_fp32_sell_spmv_layout(s,n,x,y,c,sigma):0;
}
static inline double lis_fp32_clock(void)
{
    struct timespec t;
    if(timespec_get(&t,TIME_UTC)!=TIME_UTC)return -1;
    return (double)t.tv_sec+1e-9*(double)t.tv_nsec;
}
/* Explicit experimental tuning. Compare actual completed warm launches,
 * not device claims. Three samples per candidate; include preparation
 * cost amortized over a conservative assumed 64 operator calls. The
 * selected layout is solve-local and invalidated by any matrix upload.
 * Probes use only private output and never modify the input vector. */
#if !defined(USE_MPI)
static inline double lis_fp32_sell_median(double a,double b,double c)
{
    if(a>b){double t=a;a=b;b=t;}
    if(b>c){double t=b;b=c;c=t;}
    return a>b?a:b;
}
/* Match the FP64 evidence policy, using the existing FP32 relative
 * tolerance. Compare in double to avoid binary32 overflow/underflow. */
static inline int lis_fp32_sell_tune_evidence(int n,const float *ref,const float *got)
{
    int i;double scale=0.,err=0.;
    if(n<=0 || !ref)return -1;
    for(i=0;i<n;++i){
        if(!isfinite(ref[i]))return -1;
        scale=fmax(scale,fabs((double)ref[i]));
    }
    if(!(scale>0.))return 0;
    if(!got)return 1;
    for(i=0;i<n;++i){
        if(!isfinite(got[i]))return 0;
        err=fmax(err,fabs((double)got[i]-ref[i]));
    }
    return isfinite(err) && err/scale<=1e-5;
}
static inline int lis_fp32_sell_probe(lis_opencl_state *s,int n,cl_mem x,cl_mem y,
    int kind,int c,int sigma,double *score,float *ref,float *got)
{
    int r,i,rep;size_t bytes=(size_t)n*sizeof(float);
    double start,end,prep,t[3];
    start=lis_fp32_clock();
    if(kind==2)r=lis_fp32_sell_spmv_layout(s,n,x,y,c,sigma);
    else if(kind==1){
        if(!lis_fp32_group_ready(s))return 0;
        r=lis_fp32_group_spmv(s,n,x,y)?1:-1;
    }else r=lis_fp32_scalar_spmv(s,n,x,y)?1:-1;
    if(r<=0)return r;
    if(s->cl.clFinish(s->queue)!=CL_SUCCESS)return -1;
    end=lis_fp32_clock();prep=end-start;
    if(start<0. || !isfinite(prep) || prep<=0.)return 0;
    for(rep=0;rep<3;++rep){
        start=lis_fp32_clock();
        for(i=0;i<3;++i){
            if(kind==2)r=lis_fp32_sell_spmv_layout(s,n,x,y,c,sigma);
            else if(kind==1)r=lis_fp32_group_spmv(s,n,x,y)?1:-1;
            else r=lis_fp32_scalar_spmv(s,n,x,y)?1:-1;
            if(r<=0)return -1;
        }
        if(s->cl.clFinish(s->queue)!=CL_SUCCESS)return -1;
        end=lis_fp32_clock();t[rep]=(end-start)/3.;
        if(start<0. || !isfinite(t[rep]) || t[rep]<=0.)return 0;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,y,CL_TRUE,0,bytes,kind?got:ref,
              0,NULL,NULL)!=CL_SUCCESS)return -1;
    r=lis_fp32_sell_tune_evidence(n,ref,kind?got:NULL);
    if(r!=1)return r;
    *score=lis_fp32_sell_median(t[0],t[1],t[2])+prep/64.;
    return isfinite(*score) && *score>0.;
}
/* An uninformative scalar baseline (e.g. zero output) may become useful
 * on a later vector. Retry at most three times for one uploaded matrix. */
#define LIS_FP32_SELL_TUNE_MAX_ATTEMPTS 3u
static inline void lis_fp32_sell_tune_no_evidence(lis_opencl_state *s)
{
    s->sell_tune_choice=s->sell_tune_valid=s->sell_tune_pending=0;
    s->sell_tune_done=s->sell_tune_attempts>=LIS_FP32_SELL_TUNE_MAX_ATTEMPTS;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 SELL tune baseline unavailable attempt=%u/%u retry=%d\n",
        s->sell_tune_attempts,LIS_FP32_SELL_TUNE_MAX_ATTEMPTS,!s->sell_tune_done);
}
static inline int lis_fp32_sell_tune(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{
    static const int cs[]={16,32,64,32},sigmas[]={64,256,256,1024};
    int i,r,c,sigma,explicit_layout=getenv("LIS_OPENCL_SELL_C") || getenv("LIS_OPENCL_SELL_SIGMA");
    float *ref=NULL,*got=NULL;double baseline=0.,best=0.,score;
    s->sell_tune_done=1;s->sell_tune_choice=0;s->sell_tune_valid=s->sell_tune_pending=0;
    s->sell_tune_request_c=s->sell_tune_request_sigma=0;
    /* Bound extra host storage to 16 MiB and limit probes to five
     * candidates plus scalar. Invalid explicit settings keep CSR. */
    if((uint64_t)n*2*sizeof(float)>UINT64_C(16)*1024*1024){
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 SELL tune skipped: 16 MiB host scratch limit (rows=%d); scalar CSR retained\n",n);
        return 1;
    }
    if(explicit_layout){
        if(!lis_fp32_sell_layout(&c,&sigma))return 1;
        s->sell_tune_request_c=c;s->sell_tune_request_sigma=sigma;
    }
    ref=malloc((size_t)n*sizeof(float));got=malloc((size_t)n*sizeof(float));
    if(!ref || !got)goto done;
    ++s->sell_tune_runs;++s->sell_tune_attempts;
    r=lis_fp32_sell_probe(s,n,x,y,0,0,0,&baseline,ref,got);
    if(r<0)goto fail;
    if(!r){lis_fp32_sell_tune_no_evidence(s);goto done;}
    best=baseline;
    r=lis_fp32_sell_probe(s,n,x,y,1,0,0,&score,ref,got);
    if(r<0)goto fail;
    /* Intentional hysteresis: each new leader must beat the current
     * leader by 10%; stable candidate order is part of this policy. */
    if(r){++s->sell_tune_candidates;
        if(score<.9*best){best=score;s->sell_tune_choice=1;}}
    for(i=0;i<(explicit_layout?1:4);++i){
        if(!explicit_layout){c=cs[i];sigma=sigmas[i];}
        lis_fp32_sell_reset(s);
        r=lis_fp32_sell_probe(s,n,x,y,2,c,sigma,&score,ref,got);
        if(r<0)goto fail;
        if(r){
            ++s->sell_tune_candidates;
            if(score<.9*best){
                best=score;s->sell_tune_choice=2;s->sell_tune_c=c;s->sell_tune_sigma=sigma;
            }
        }
    }
done:
    s->sell_tune_valid=baseline>0. && best>0. && isfinite(best);
    if(s->sell_tune_choice!=2 || s->sell_c!=s->sell_tune_c ||
       s->sell_sigma!=s->sell_tune_sigma)lis_fp32_sell_reset(s);
    if(lis_opencl_verbose() && baseline>0.)
        fprintf(stderr,"LIS OpenCL: FP32 SELL tune baseline_s=%.9g selected_s=%.9g choice=%d C=%d sigma=%d candidates=%zu\n",
                baseline,best,s->sell_tune_choice,s->sell_tune_choice==2?s->sell_tune_c:0,
                s->sell_tune_choice==2?s->sell_tune_sigma:0,s->sell_tune_candidates);
    free(ref);free(got);return 1;
fail:
    /* An execution failure is not tuning evidence. Reject this trial and
     * leave no partially selected layout or reusable decision. */
    s->sell_tune_choice=s->sell_tune_valid=s->sell_tune_pending=0;
    s->sell_tune_c=s->sell_tune_sigma=0;
    lis_fp32_sell_reset(s);
    free(ref);free(got);return 0;
}
#endif
static inline int lis_opencl_spmv_device(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{
    const char *policy=getenv("LIS_OPENCL_FP32_SPMV");
    int i;size_t ptrbytes;
    if(!s || s->disabled || n<=0 || !x || !y || x==y || !s->kernel ||
       !lis_opencl_size_mul((uintmax_t)n+1,sizeof(cl_int),&ptrbytes) || s->sizes[0]!=ptrbytes)return 0;
    for(i=0;i<3;++i)if(!s->buffers[i] || !s->valid[i])return 0;
#if !defined(USE_MPI)
    if(s->fp32 && policy && !strcmp(policy,"sell-tune") && !getenv("LIS_OPENCL_DEVICES")){
        int r,pending;
        if(!s->sell_tune_done && !lis_fp32_sell_tune(s,n,x,y))return 0;
        pending=s->sell_tune_pending;s->sell_tune_pending=0;
        if(s->sell_tune_choice==2){
            r=lis_fp32_sell_spmv_layout(s,n,x,y,s->sell_tune_c,s->sell_tune_sigma);
            if(r<0){s->sell_tune_valid=0;return 0;}
            if(!r){
                ++s->sell_fallbacks;s->sell_tune_choice=0;s->sell_tune_valid=0;pending=0;
                r=lis_fp32_scalar_spmv(s,n,x,y);
            }
        }else if(s->sell_tune_choice==1){
            if(!lis_fp32_group_ready(s)){
                s->sell_tune_valid=0;s->sell_tune_choice=0;pending=0;
                r=lis_fp32_scalar_spmv(s,n,x,y);
            }else r=lis_fp32_group_spmv(s,n,x,y);
        }
        else r=lis_fp32_scalar_spmv(s,n,x,y);
        if(!r)s->sell_tune_valid=0;
        if(r && pending){
            ++s->sell_tune_hits;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 SELL tune cache hit choice=%d C=%d sigma=%d\n",
                s->sell_tune_choice,s->sell_tune_choice==2?s->sell_tune_c:0,
                s->sell_tune_choice==2?s->sell_tune_sigma:0);
        }
        return r;
    }
#endif
    if(s->fp32 && policy && !strcmp(policy,"sell-tune") && !s->sell_tune_unavailable_reported){
        s->sell_tune_unavailable_reported=1;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 SELL tune requires serial single-device execution; scalar CSR retained\n");
    }
    if(s->fp32 && policy && !strcmp(policy,"sell")){
        int result=lis_fp32_sell_spmv(s,n,x,y);
        if(result)return result>0;
        ++s->sell_fallbacks;return lis_fp32_scalar_spmv(s,n,x,y);
    }
    if(!s->spmv_choice) {
        s->spmv_choice=1;
        if(policy && !strcmp(policy,"scalar"))return lis_fp32_scalar_spmv(s,n,x,y);
        if(policy && strcmp(policy,"group") && strcmp(policy,"tune"))return lis_fp32_scalar_spmv(s,n,x,y);
        if((policy || s->sizes[1]/sizeof(cl_int)/(size_t)n>=32) && lis_fp32_group_ready(s)){
            if(policy && !strcmp(policy,"tune")) {
                double a,b,scalar,group;
                /* Warm both kernels, then time three completed launches each.
                 * All writes are to the same private output, not host x. */
                if(!lis_fp32_scalar_spmv(s,n,x,y) || !lis_fp32_group_spmv(s,n,x,y) ||
                   s->cl.clFinish(s->queue)!=CL_SUCCESS)return 0;
                a=lis_fp32_clock();
                for(i=0;i<3;++i)if(!lis_fp32_scalar_spmv(s,n,x,y))return 0;
                if(s->cl.clFinish(s->queue)!=CL_SUCCESS)return 0;
                b=lis_fp32_clock();scalar=b-a;
                a=lis_fp32_clock();
                for(i=0;i<3;++i)if(!lis_fp32_group_spmv(s,n,x,y))return 0;
                if(s->cl.clFinish(s->queue)!=CL_SUCCESS)return 0;
                b=lis_fp32_clock();group=b-a;++s->tuning_runs;
                if(a>=0 && b>=0 && scalar>0 && group>0 && group<0.9*scalar)s->spmv_choice=2;
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 autotune scalar=%g group=%g choice=%s\n",scalar,group,s->spmv_choice==2?"group":"scalar");
            } else s->spmv_choice=2;
        }
    }
    return s->spmv_choice==2?lis_fp32_group_spmv(s,n,x,y):lis_fp32_scalar_spmv(s,n,x,y);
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
    if(s->fp32) {
        cl_ulong device_bytes=0,kernel_bytes=0;
        if(s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,
              sizeof(device_bytes),&device_bytes,NULL)!=CL_SUCCESS ||
           s->cl.clGetKernelWorkGroupInfo(s->vec_reduce,s->device,CL_KERNEL_LOCAL_MEM_SIZE,
              sizeof(kernel_bytes),&kernel_bytes,NULL)!=CL_SUCCESS ||
           kernel_bytes>=device_bytes) return 0;
        device_bytes=(device_bytes-kernel_bytes)/sizeof(cl_float);
        if(device_bytes<maximum) maximum=(size_t)device_bytes;
        if(!maximum) return 0;
    }
    while (local < 128 && local <= maximum / 2) local *= 2;
    s->reduction_local = local;
    return 1;
}

static inline int lis_opencl_reduction_reserve(lis_opencl_state *s, size_t groups)
{
    cl_mem a, b;
    cl_int err;
    size_t bytes;
    if (!lis_opencl_size_mul(groups,s->fp32?sizeof(cl_float):sizeof(cl_double),&bytes)) return 0;
    if (s->reduction_bytes >= bytes) return 1;
    lis_fp32_command_clear(s);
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

#include "lis_opencl_fp32.h"
#endif
