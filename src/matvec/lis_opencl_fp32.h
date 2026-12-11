/* Private FP32 baseline. Included after shared runtime/state helpers.
 * Separate typed ownership prevents accidental FP32/FP64 buffer mixing.
 * No public solver dispatch until a CPU-FP64-certified trial is available.
 */
#ifndef LIS_OPENCL_FP32_H
#define LIS_OPENCL_FP32_H

static const char lis_opencl_fp32_source[] =
    "__kernel void csr_spmv(const int n, __global const int *ptr,\n"
    "  __global const int *idx, __global const float *val,\n"
    "  __global const float *x, __global float *y) {\n"
    "  size_t row = get_global_id(0);\n"
    "  if (row >= (size_t)n) return;\n"
    "  float sum = 0.0f;\n"
    "  for (int j = ptr[row]; j < ptr[row+1]; ++j)\n"
    "    sum += val[j] * x[idx[j]];\n"
    "  y[row] = sum;\n"
    "}\n"
    "__kernel void lis_sell_spmv32(const int n,const int c,\n"
    " __global const int *offset,__global const int *row,__global const int *col,\n"
    " __global const float *val,__global const float *x,__global float *y) {\n"
    " size_t i=get_global_id(0);if(i>=(size_t)n)return;\n"
    " size_t slice=i/(size_t)c,k=(size_t)offset[slice]+i%(size_t)c;\n"
    " float sum=0.0f;for(;k<(size_t)offset[slice+1];k+=(size_t)c){\n"
    "  int j=col[k];if(j<0)break;sum+=val[k]*x[j];}\n"
    " y[row[i]]=sum; }\n"
    "__kernel void csr_spmv_group32(const int n,__global const int *ptr,__global const int *idx,\n"
    " __global const float *val,__global const float *x,__global float *y,__local float *tmp) {\n"
    " size_t row=get_group_id(0), lane=get_local_id(0), width=get_local_size(0);\n"
    " float sum=0.0f; for(size_t j=(size_t)ptr[row]+lane;j<(size_t)ptr[row+1];j+=width)sum+=val[j]*x[idx[j]];\n"
    " tmp[lane]=sum; barrier(CLK_LOCAL_MEM_FENCE);\n"
    " for(size_t step=width/2;step;step/=2){if(lane<step)tmp[lane]+=tmp[lane+step];barrier(CLK_LOCAL_MEM_FENCE);}\n"
    " if(!lane && row<(size_t)n)y[row]=tmp[0]; }\n"
    "__kernel void lis_fused32(const int n,const int mode,const float a,const float b,\n"
    " __global const float *p,__global const float *q,__global float *x,__global float *y) {\n"
    " size_t i=get_global_id(0);if(i>=(size_t)n)return;\n"
    " if(mode==0)y[i]=a*y[i]+p[i];\n"
    " else if(mode==1){x[i]+=a*p[i];y[i]-=a*q[i];}\n"
    " else {float t=y[i]-b*q[i];y[i]=a*t+p[i];} }\n"
    "/* Native LIS FP32 BLAS primitives. All operands remain on the device. */\n"
    "__kernel void lis_vec_update(const int n, const int mode, const float a,\n"
    "                             __global const float *x, __global float *y) {\n"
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
    "                             __global const float *x,\n"
    "                             __global const float *y,\n"
    "                             __global float *out, __local float *tmp) {\n"
    "    size_t lid = get_local_id(0), width = get_local_size(0);\n"
    "    size_t i = get_group_id(0) * (2 * width) + lid;\n"
    "    float a = 0.0f, b = 0.0f;\n"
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
    "__kernel void lis_jacobi(const int n, __global const float *d,\n"
    "                         __global const float *r, __global float *z) {\n"
    "    size_t i = get_global_id(0);\n"
    "    if (i < (size_t)n) z[i] = d[i] * r[i];\n"
    "}\n"
    "__kernel void lis_ilu_level32(const int first,const int upper,__global const int *order,\n"
    " __global const int *ptr,__global const int *idx,__global const float *val,\n"
    " __global const float *d,__global float *x) {\n"
    " int i=order[(size_t)first+get_global_id(0)]; float t=x[i];\n"
    " for(int j=ptr[i];j<ptr[i+1];++j) t-=val[j]*x[idx[j]];\n"
    " x[i]=upper?d[i]*t:t; }\n"
    "/* One workgroup handles a bounded sequence of exact levels. */\n"
    "__kernel void lis_ilu_batch32(const int first,const int end,const int upper,\n"
    " __global const int *order,__global const int *ptr,__global const int *idx,\n"
    " __global const float *val,__global const float *d,__global float *x,\n"
    " __global const int *offset,__local float *scratch) {\n"
    " size_t lane=get_local_id(0),width=get_local_size(0);\n"
    " for(int l=first;l<end;++l){\n"
    "  size_t rows=(size_t)(offset[l+1]-offset[l]),lanes=1;\n"
    "  while(rows && lanes<8 && lanes<=width/2 && rows<=width/(2*lanes))lanes*=2;\n"
    "  size_t pos=(size_t)offset[l]+lane/lanes,sub=lane%lanes;\n"
    "  int active=pos<(size_t)offset[l+1],i=active?order[pos]:0;\n"
    "  float v=0.0f;\n"
    "  if(active)for(size_t j=(size_t)ptr[i]+sub;j<(size_t)ptr[i+1];j+=lanes)v-=val[j]*x[idx[j]];\n"
    "  scratch[lane]=v;barrier(CLK_LOCAL_MEM_FENCE);\n"
    "  for(size_t step=lanes/2;step;step/=2){if(sub<step)scratch[lane]+=scratch[lane+step];barrier(CLK_LOCAL_MEM_FENCE);}\n"
    "  if(active && !sub){float t=x[i]+scratch[lane];x[i]=upper?d[i]*t:t;}\n"
    "  barrier(CLK_LOCAL_MEM_FENCE|CLK_GLOBAL_MEM_FENCE);\n"
    " } }\n"
    "__kernel void lis_ilu_map32(const int n,const int scatter,__global const int *map,\n"
    " __global const float *scale,__global const float *x,__global float *y) {\n"
    " size_t i=get_global_id(0); if(i>=(size_t)n) return;\n"
    " if(scatter) y[map[i]]=scale[i]*x[i]; else y[i]=scale[i]*x[map[i]]; }\n"
    "__kernel void lis_amg_smooth32(const int n,const int initial,const float w,\n"
    " __global const float *d,__global const float *b,__global const float *ax,__global float *x) {\n"
    " size_t i=get_global_id(0); if(i>=(size_t)n) return;\n"
    " if(initial) x[i]=w*b[i]/d[i]; else x[i]+=w*(b[i]-ax[i])/d[i]; }\n"
    "__kernel void lis_amg_block32(const int n,const int bs,const int initial,\n"
    "    const float w,__global const float *d,__global const float *b,\n"
    "    __global const float *ax,__global float *x,\n"
    "    __global const float *lu,__global const int *piv,__global const int *valid) {\n"
    "    size_t block=get_global_id(0),start=block*(size_t)bs;\n"
    "    if(start>=(size_t)n) return;\n"
    "    int width=(int)min((size_t)bs,(size_t)n-start);\n"
    "    size_t base=block*(size_t)bs*(size_t)bs, pb=block*(size_t)bs;\n"
    "    float work[16];\n"
    "    for(int i=0;i<width;++i) work[i]=initial?b[start+i]:b[start+i]-ax[start+i];\n"
    "    if(valid[block]) {\n"
    "        for(int i=0;i<width;++i) {\n"
    "            int p=piv[pb+i];float t=work[i];work[i]=work[p];work[p]=t;\n"
    "        }\n"
    "        for(int i=1;i<width;++i)\n"
    "            for(int j=0;j<i;++j) work[i]-=lu[base+i*bs+j]*work[j];\n"
    "        for(int i=width-1;i>=0;--i) {\n"
    "            for(int j=i+1;j<width;++j) work[i]-=lu[base+i*bs+j]*work[j];\n"
    "            work[i]/=lu[base+i*bs+i];\n"
    "        }\n"
    "    }\n"
    "    for(int i=0;i<width;++i) {\n"
    "        float c=w*work[i];\n"
    "        if(!valid[block]) c/=d[start+i];\n"
    "        if(initial) x[start+i]=c; else x[start+i]+=c;\n"
    "    }\n"
    "}\n"
    "__kernel void lis_halo_gather32(const int n,__global const int *map,__global const float *x,__global float *y) {\n"
    " size_t i=get_global_id(0); if(i<(size_t)n)y[i]=x[map[i]]; }\n"
    "__kernel void lis_halo_scatter32(const int n,__global const int *map,__global const float *x,__global float *y) {\n"
    " size_t i=get_global_id(0); if(i<(size_t)n)y[map[i]]=x[i]; }\n";

typedef struct lis_opencl_fp32_state lis_opencl_fp32_state;
typedef int (*lis_opencl_fp32_apply_fn)(void *,lis_opencl_fp32_state *,int,cl_mem,cl_mem);
typedef int (*lis_opencl_fp32_setup_fn)(void *,lis_opencl_fp32_state *);
typedef void (*lis_opencl_fp32_drop_fn)(void *,lis_opencl_fp32_state *);
struct lis_opencl_fp32_state {
    lis_opencl_state inner;
    void *precon;
    lis_opencl_fp32_apply_fn apply;
    void *multiply_ctx;
    lis_opencl_fp32_apply_fn multiply;
};

static inline void lis_opencl_fp32_destroy(lis_opencl_fp32_state *s)
{
    lis_opencl_state_destroy(&s->inner);
}

/* Check all input before conversion. Reject underflow to zero, overflow
 * and nonfinite data. Subnormals are not guaranteed on every device;
 * a future solver must independently certify the FP64 residual.
 * Caller supplies distinct input/output arrays. */
static inline int lis_opencl_fp32_convert(const double *src,float *dst,size_t n)
{
    size_t i;
    if(!src || !dst) return 0;
    for(i=0;i<n;++i) {
        float v;
        if(!isfinite(src[i]) || fabs(src[i])>FLT_MAX) return 0;
        v=(float)src[i];
        if(!isfinite(v) || (src[i]!=0.0 && v==0.0f)) return 0;
    }
    for(i=0;i<n;++i) dst[i]=(float)src[i];
    return 1;
}

/* Raw binary32 SpMV. Reject invalid CSR and nonfinite input/output;
 * result publication is transactional. Exact byte shadows detect mutations.
 * This is not a double-precision replacement for native solver SpMV. */
static inline int lis_opencl_fp32_spmv_cached(lis_opencl_fp32_state *owner,
    int n,int nnz,const int *ptr,const int *idx,const float *val,
    const float *x,float *y)
{
    lis_opencl_state *s;
    size_t sizes[5];
    int i;
    if(!owner || n<=0 || nnz<=0 || !ptr || !idx || !val || !x || !y) return 0;
    s=&owner->inner;
    if(s->disabled || !lis_opencl_size_mul((uintmax_t)n+1,sizeof(cl_int),&sizes[0]) ||
       !lis_opencl_size_mul((uintmax_t)nnz,sizeof(cl_int),&sizes[1]) ||
       !lis_opencl_size_mul((uintmax_t)nnz,sizeof(cl_float),&sizes[2]) ||
       !lis_opencl_size_mul((uintmax_t)n,sizeof(cl_float),&sizes[3])) return 0;
    sizes[4]=sizes[3];
    if(ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for(i=0;i<n;++i)
        if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz || !isfinite(x[i])) return 0;
    for(i=0;i<nnz;++i)
        if(idx[i]<0 || idx[i]>=n || !isfinite(val[i])) return 0;
    if(!lis_opencl_state_init_precision(s,1,lis_opencl_fp32_source)) goto fail;
    for(i=0;i<5;++i) if(!lis_opencl_reserve(s,i,sizes[i])) goto fail;
    if(!lis_opencl_upload_matrix(s,0,ptr) || !lis_opencl_upload_matrix(s,1,idx) ||
       !lis_opencl_upload_matrix(s,2,val)) goto fail;
    if(s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[3],CL_TRUE,
        0,sizes[3],x,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_spmv_device(s,n,s->buffers[3],s->buffers[4]) ||
       s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,
        0,sizes[4],s->result,0,NULL,NULL)!=CL_SUCCESS) goto fail;
    for(i=0;i<n;++i) if(!isfinite(((const float *)s->result)[i])) goto fail;
    memcpy(y,s->result,sizes[4]);
    return 1;
fail:
    lis_opencl_fp32_destroy(owner);
    s->disabled=1;
    return 0;
}

/* FP32 device vectors: caller owns buffers in this context, each containing
 * at least n floats. Updates are enqueued, not certified. A rejected
 * operation invalidates the enclosing trial; no host iterate is published. */
static inline int lis_opencl_fp32_init(lis_opencl_fp32_state *owner)
{
    return owner && lis_opencl_state_init_precision(&owner->inner,1,lis_opencl_fp32_source);
}

static inline int lis_opencl_fp32_update(lis_opencl_fp32_state *owner,int n,int mode,
    double alpha,cl_mem x,cl_mem y)
{
    lis_opencl_state *s;
    cl_int err,rows=n,op=mode;
    float a=0;
    size_t global;
    if(!owner || owner->inner.disabled || n<0 || mode<0 || mode>2) return 0;
    if(!n) return 1;
    if(!x || !y || !lis_opencl_fp32_convert(&alpha,&a,1) || !lis_opencl_fp32_init(owner)) return 0;
    s=&owner->inner;
    if(!s->vec_update) {
        s->vec_update=s->cl.clCreateKernel(s->program,"lis_vec_update",&err);
        if(err!=CL_SUCCESS || !s->vec_update) return 0;
    }
    global=(size_t)n;
    return s->cl.clSetKernelArg(s->vec_update,0,sizeof(rows),&rows)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->vec_update,1,sizeof(op),&op)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->vec_update,2,sizeof(a),&a)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->vec_update,3,sizeof(x),&x)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->vec_update,4,sizeof(y),&y)==CL_SUCCESS &&
           s->cl.clEnqueueNDRangeKernel(s->queue,s->vec_update,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_fp32_copy(lis_opencl_fp32_state *s,int n,cl_mem x,cl_mem y)
{ return lis_opencl_fp32_update(s,n,0,0,x,y); }

static inline int lis_opencl_fp32_scale(lis_opencl_fp32_state *s,int n,double a,cl_mem y)
{ return lis_opencl_fp32_update(s,n,1,a,y,y); }

static inline int lis_opencl_fp32_axpy(lis_opencl_fp32_state *s,int n,double a,cl_mem x,cl_mem y)
{ return lis_opencl_fp32_update(s,n,2,a,x,y); }

/* Fused updates are used only on distinct recurrence buffers. */
static inline int lis_fp32_fuse(lis_opencl_fp32_state *o,int n,int mode,double a,double b,cl_mem p,cl_mem q,cl_mem x,cl_mem y)
{
    lis_opencl_state *s=&o->inner;cl_int err,rows=n,op=mode;float af,bf;size_t global=n;cl_kernel k;
    const char *policy=getenv("LIS_OPENCL_FP32_FUSE");
    if(n<=0 || !p || !q || !x || !y || !lis_opencl_fp32_convert(&a,&af,1) || !lis_opencl_fp32_convert(&b,&bf,1))return 0;
    if(!policy || strcmp(policy,"0")) {
        if(!s->fused) {
            k=s->cl.clCreateKernel(s->program,"lis_fused32",&err);
            if(err==CL_SUCCESS && k)s->fused=k;else if(k)s->cl.clReleaseKernel(k);
        }
        k=s->fused;
        if(k) {
            if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,1,sizeof(op),&op)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,2,sizeof(af),&af)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,3,sizeof(bf),&bf)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,4,sizeof(p),&p)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,5,sizeof(q),&q)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,6,sizeof(x),&x)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,7,sizeof(y),&y)!=CL_SUCCESS ||
               s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)return 0;
            ++s->fused_calls;return 1;
        }
    }
    if(mode==0)return lis_opencl_fp32_scale(o,n,a,y) && lis_opencl_fp32_axpy(o,n,1,p,y);
    if(mode==1)return lis_opencl_fp32_axpy(o,n,a,p,x) && lis_opencl_fp32_axpy(o,n,-a,q,y);
    return lis_opencl_fp32_axpy(o,n,-b,q,y) && lis_opencl_fp32_scale(o,n,a,y) && lis_opencl_fp32_axpy(o,n,1,p,y);
}
static inline int lis_fp32_xpay(lis_opencl_fp32_state *o,int n,double a,cl_mem p,cl_mem y)
{return lis_fp32_fuse(o,n,0,a,0,p,p,y,y);}
static inline int lis_fp32_pair(lis_opencl_fp32_state *o,int n,double a,cl_mem p,cl_mem q,cl_mem x,cl_mem y)
{return lis_fp32_fuse(o,n,1,a,0,p,q,x,y);}
static inline int lis_fp32_direction(lis_opencl_fp32_state *o,int n,double a,double b,cl_mem p,cl_mem q,cl_mem y)
{return lis_fp32_fuse(o,n,2,a,b,p,q,y,y);}

static const char lis_fp32_subgroup_source[] =
    "#if defined(cl_khr_subgroups)\n"
    "#pragma OPENCL EXTENSION cl_khr_subgroups : enable\n"
    "#elif !defined(__opencl_c_subgroups) && __OPENCL_C_VERSION__ < 310\n"
    "#error Subgroups unavailable\n"
    "#endif\n"
    "/* Every lane participates, even when its input index is outside n.\n"
    " * The leader sums subgroup partials in local memory without assuming\n"
    " * a subgroup size, subgroup count or vendor-specific warp layout. */\n"
    "__kernel void lis_dot_subgroup32(const int n,const int mode,\n"
    "    __global const float *x,__global const float *y,\n"
    "    __global float *out,__local float *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    float a=0,b=0;\n"
    "    if(i<(size_t)n) a=mode==0?x[i]*y[i]:x[i];\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=mode==0?x[i]*y[i]:x[i];\n"
    "    float v=sub_group_reduce_add(a+b);\n"
    "    if(get_sub_group_local_id()==0) tmp[get_sub_group_id()]=v;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    if(lid==0) {\n"
    "        float sum=0;\n"
    "        for(uint j=0;j<get_num_sub_groups();++j) sum+=tmp[j];\n"
    "        out[get_group_id(0)]=sum;\n"
    "    }\n"
    "}\n";
static inline int lis_fp32_subgroup_ready(lis_opencl_state *s)
{
    const char *p=getenv("LIS_OPENCL_FP32_REDUCE"),*src=lis_fp32_subgroup_source;
    size_t max=0;cl_int err;cl_ulong local=0,used=0;
    if(!p || strcmp(p,"subgroup"))return 0;
    if(s->subgroup_checked)return s->subgroup_width!=0;
    s->subgroup_checked=1;
    if(s->c_version<300)goto fail;
    s->subgroup_program=s->cl.clCreateProgramWithSource(s->context,1,&src,NULL,&err);
    if(err!=CL_SUCCESS || !s->subgroup_program ||
       s->cl.clBuildProgram(s->subgroup_program,1,&s->device,lis_opencl_build_option(s->c_version),NULL,NULL)!=CL_SUCCESS)goto fail;
    s->subgroup=s->cl.clCreateKernel(s->subgroup_program,"lis_dot_subgroup32",&err);
    if(err!=CL_SUCCESS || !s->subgroup ||
       s->cl.clGetKernelWorkGroupInfo(s->subgroup,s->device,CL_KERNEL_WORK_GROUP_SIZE,sizeof(max),&max,NULL)!=CL_SUCCESS ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,sizeof(local),&local,NULL)!=CL_SUCCESS ||
       s->cl.clGetKernelWorkGroupInfo(s->subgroup,s->device,CL_KERNEL_LOCAL_MEM_SIZE,sizeof(used),&used,NULL)!=CL_SUCCESS || used>=local)goto fail;
    if((local-used)/sizeof(float)<max)max=(size_t)((local-used)/sizeof(float));
    s->subgroup_width=s->reduction_local;
    while(s->subgroup_width>max)s->subgroup_width/=2;
    if(!s->subgroup_width)goto fail;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 subgroup reductions enabled\n");
    return 1;
fail:
    s->subgroup_width=0;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 subgroup unavailable; using portable\n");
    return 0;
}
static inline int lis_fp32_reduction_passes(lis_opencl_state *s,int n,int norm,cl_mem x,cl_mem y,
    cl_kernel kernel,size_t local,lis_cl_command_buffer cmd,cl_mem *output)
{
    size_t block=2*local,groups=((size_t)n+block-1)/block,global;
    cl_int count=n,mode=norm;cl_mem inx=x,iny=y,out;int slot=0,recorded=0;
    lis_cl_sync_point previous=0,next=0;
    for(;;){
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(kernel,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,1,sizeof(mode),&mode)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,2,sizeof(inx),&inx)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,3,sizeof(iny),&iny)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,4,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,5,local*sizeof(float),NULL)!=CL_SUCCESS)return 0;
        if(cmd){
            if(s->command_api.ndrange(cmd,NULL,NULL,kernel,1,NULL,&global,&local,recorded?1:0,
                recorded?&previous:NULL,&next,NULL)!=CL_SUCCESS)return 0;
            previous=next;recorded=1;
        }else if(s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,&local,0,NULL,NULL)!=CL_SUCCESS)return 0;
        if(groups==1)break;
        count=(cl_int)groups;groups=(groups+block-1)/block;inx=iny=out;mode=norm?3:2;slot=1-slot;
    }
    *output=out;return 1;
}
/* Returns 1 submitted, 0 ordinary portable fallback, -1 execution error. */
static inline int lis_fp32_command_reduce(lis_opencl_state *s,int n,int norm,cl_mem x,cl_mem y,size_t local,cl_mem *out,cl_event *completion)
{
    const char *p=getenv("LIS_OPENCL_FP32_COMMAND_BUFFER");lis_fp32_reduce_plan *plan=&s->plans[norm];
    cl_int err;cl_event event=NULL;int replay;
    if(!p || strcmp(p,"1") || (size_t)n<=2*local)return 0;
    if(!s->command_checked){
        s->command_checked=1;s->command_ready=s->api_version>=300 && lis_cl_command_load(&s->cl,s->device,&s->command_api);
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 command buffer %s\n",s->command_ready?"available":"unavailable; using portable");
    }
    if(!s->command_ready)return 0;
    replay=plan->cmd && plan->n==n && plan->local==local && plan->x==x && plan->y==y;
    if(!replay){
        if(plan->cmd)s->command_api.release(plan->cmd);
        memset(plan,0,sizeof(*plan));
        plan->cmd=s->command_api.create(1,&s->queue,NULL,&err);
        if(err!=CL_SUCCESS || !plan->cmd ||
           !lis_fp32_reduction_passes(s,n,norm,x,y,s->vec_reduce,local,plan->cmd,&plan->out) ||
           s->command_api.finalize(plan->cmd)!=CL_SUCCESS){
            lis_fp32_command_clear(s);s->command_ready=0;return 0;
        }
        plan->n=n;plan->local=local;plan->x=x;plan->y=y;++s->command_records;
    }
    if(s->command_api.enqueue(0,NULL,plan->cmd,0,NULL,&event)!=CL_SUCCESS){
        if(event)s->cl.clReleaseEvent(event);
        lis_fp32_command_clear(s);s->command_ready=0;return 0;
    }
    if(!event)return -1;
    *completion=event;*out=plan->out;return 1;
}

/* The blocking scalar read is also the command-buffer completion wait.
 * Retain the explicit dependency and reject failed events before publishing
 * a result. The caller transfers ownership of completion to this helper. */
static inline int lis_fp32_read_reduction(lis_opencl_state *s,cl_mem out,
    cl_event completion,cl_float *result)
{
    cl_float scalar;
    cl_int err=s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),
        &scalar,completion?1:0,completion?&completion:NULL,NULL);
    int ok=err==CL_SUCCESS;
    if(completion){
        if(!ok || lis_cl_command_event(&s->cl,&completion,0)!=1)ok=0;
        if(completion)s->cl.clReleaseEvent(completion);
    }
    if(!ok || !isfinite(scalar))return 0;
    *result=scalar;return 1;
}
static inline int lis_opencl_fp32_reduce(lis_opencl_fp32_state *owner,int n,int norm,
    cl_mem x,cl_mem y,double *result)
{
    lis_opencl_state *s;cl_float scalar;cl_mem out=NULL;cl_kernel kernel;
    size_t local,groups;int cmd=0;cl_event completion=NULL;
    if(!owner || owner->inner.disabled || n<0 || !result || (norm!=0 && norm!=1))return 0;
    if(!n){*result=0;return 1;}
    if(!x || !y || !lis_opencl_fp32_init(owner))return 0;
    s=&owner->inner;
    if(!lis_opencl_reduction_init(s))return 0;
    local=s->reduction_local;kernel=s->vec_reduce;
    if(!norm && !getenv("LIS_OPENCL_FP32_COMMAND_BUFFER") && lis_fp32_subgroup_ready(s)){
        local=s->subgroup_width;kernel=s->subgroup;
    }
    groups=((size_t)n+2*local-1)/(2*local);
    if(!lis_opencl_reduction_reserve(s,groups))return 0;
    if(kernel==s->vec_reduce)cmd=lis_fp32_command_reduce(s,n,norm,x,y,local,&out,&completion);
    if(cmd<0 || (!cmd && !lis_fp32_reduction_passes(s,n,norm,x,y,kernel,local,NULL,&out)))return 0;
    if(!lis_fp32_read_reduction(s,out,completion,&scalar))return 0;
    if(cmd)++s->command_replays;
    if(kernel==s->subgroup)++s->subgroup_calls;
    *result=(double)scalar;return 1;
}

static inline int lis_opencl_fp32_dot(lis_opencl_fp32_state *s,int n,cl_mem x,cl_mem y,double *r)
{ return lis_opencl_fp32_reduce(s,n,0,x,y,r); }

static inline int lis_opencl_fp32_nrm2(lis_opencl_fp32_state *s,int n,cl_mem x,double *r)
{ return lis_opencl_fp32_reduce(s,n,1,x,x,r); }

static inline int lis_opencl_fp32_apply_diag(lis_opencl_fp32_state *owner,int n,
    cl_mem d,cl_mem r,cl_mem z)
{
    lis_opencl_state *s;
    cl_int rows=n,err;
    size_t global;
    if(!owner || owner->inner.disabled || n<0) return 0;
    if(!n) return 1;
    if(owner->apply) return owner->apply(owner->precon,owner,n,r,z);
    if(!d) return lis_opencl_fp32_copy(owner,n,r,z);
    if(!r || !z || !lis_opencl_fp32_init(owner)) return 0;
    s=&owner->inner;
    if(!s->jacobi) {
        s->jacobi=s->cl.clCreateKernel(s->program,"lis_jacobi",&err);
        if(err!=CL_SUCCESS || !s->jacobi) return 0;
    }
    global=(size_t)n;
    return s->cl.clSetKernelArg(s->jacobi,0,sizeof(rows),&rows)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->jacobi,1,sizeof(d),&d)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->jacobi,2,sizeof(r),&r)==CL_SUCCESS &&
           s->cl.clSetKernelArg(s->jacobi,3,sizeof(z),&z)==CL_SUCCESS &&
           s->cl.clEnqueueNDRangeKernel(s->queue,s->jacobi,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}
static inline int lis_opencl_fp32_multiply(lis_opencl_fp32_state *owner,int n,cl_mem x,cl_mem y)
{
    if(!owner || !owner->inner.fp32)return 0;
    if(owner->multiply)return owner->multiply(owner->multiply_ctx,owner,n,x,y);
    return lis_opencl_spmv_device(&owner->inner,n,x,y);
}
#include "lis_opencl_fp32_precon.h"
#include "lis_opencl_fp32_multigpu.h"
#include "lis_opencl_fp32_krylov.h"
#endif
