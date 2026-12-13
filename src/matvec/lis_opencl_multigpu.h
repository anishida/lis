/* Experimental single-process multi-device CSR SpMV. Each device owns
 * a contiguous row slice; the full input is replicated. Ordinary host
 * Krylov control is retained. No shared context or peer-copy assumption. */
#ifndef LIS_OPENCL_MULTIGPU_H
#define LIS_OPENCL_MULTIGPU_H
#define LIS_OPENCL_MULTI_LIMIT 16
typedef struct {
    int count,disabled;
    long ordinal[LIS_OPENCL_MULTI_LIMIT];
    unsigned weights[LIS_OPENCL_MULTI_LIMIT];
    int weighted;
    lis_opencl_state *device;
} lis_opencl_multi;

static int lis_opencl_multi_parse(const char *p,long *ord)
{
    int n=0,i;
    char *end;
    long v;
    if(!p || !*p) return 0;
    for(;;) {
        if(n==LIS_OPENCL_MULTI_LIMIT || *p<'0' || *p>'9') return 0;
        errno=0;v=strtol(p,&end,10);
        if(errno || v<0 || end==p) return 0;
        for(i=0;i<n;++i) if(ord[i]==v) return 0;
        ord[n++]=v;
        if(!*end) break;
        if(*end!=',') return 0;
        p=end+1;
    }
    return n>=2?n:0;
}

static void lis_opencl_multi_destroy(lis_opencl_multi *p)
{
    int i;
    if(p->device)
        for(i=0;i<p->count;++i) lis_opencl_state_destroy(&p->device[i]);
    free(p->device);
    memset(p,0,sizeof(*p));
}

/* Quotient/remainder partition avoids signed multiplication overflow. */
static int lis_opencl_multi_boundary(int n,int count,int k)
{
    return (n/count)*k+(k<n%count?k:n%count);
}

/* A zero score means unavailable metadata, never a zero partition weight. */
static unsigned lis_opencl_multi_auto_weight(const lis_opencl_state *s)
{
    cl_uint cu=0,mhz=0;uint64_t score;
    if(!s || !s->device || !s->cl.clGetDeviceInfo ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_COMPUTE_UNITS,sizeof(cu),&cu,NULL)!=CL_SUCCESS ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_CLOCK_FREQUENCY,sizeof(mhz),&mhz,NULL)!=CL_SUCCESS ||
       !cu || !mhz)return 0;
    score=(uint64_t)cu*mhz;
    return (unsigned)(score>1000000u?1000000u:score);
}

/* All readbacks are staged privately. Check every slice before publishing
 * even the first row: a late nonfinite result must not alter caller output. */
static int lis_opencl_multi_publish(lis_opencl_multi *p,const int *bounds,double *y)
{
    int i;size_t j;
    for(i=0;i<p->count;++i) {
        const lis_opencl_state *s=&p->device[i];
        for(j=0;j<s->sizes[4]/sizeof(double);++j)
            if(!isfinite(s->result[j]))return 0;
    }
    /* Also safe for x==y: all input uploads and readbacks have finished. */
    for(i=0;i<p->count;++i)
        memcpy(y+bounds[i],p->device[i].result,p->device[i].sizes[4]);
    return 1;
}

static int lis_opencl_multi_spmv(lis_opencl_multi *p,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *x,double *y,
    const char *selection)
{
    long ord[LIS_OPENCL_MULTI_LIMIT];
    int count=lis_opencl_multi_parse(selection,ord),i,j,lo,hi,first,last,k;
    int *row=NULL,bounds[LIS_OPENCL_MULTI_LIMIT+1],new_devices=!p->device;
    const char *weight_policy=new_devices?getenv("LIS_OPENCL_FP64_MULTI_WEIGHTS"):NULL;
    size_t sizes[5],width=0;
    if(p->disabled || count<2 || n<count || n==INT_MAX || nnz<count || !ptr || !idx || !val || !x || !y ||
       (size_t)n>=SIZE_MAX/sizeof(int) || (size_t)n>SIZE_MAX/sizeof(double) ||
       (size_t)nnz>SIZE_MAX/sizeof(double) || ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for(i=0;i<n;++i) if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
    for(i=0;i<nnz;++i) if(idx[i]<0 || idx[i]>=n) return 0;
    /* Manual weights are validated before device discovery. Default
     * equal-row policy preserves the early empty-slice rejection. */
    if(!p->device && weight_policy && strcmp(weight_policy,"auto")) {
        unsigned w[LIS_OPENCL_MULTI_LIMIT];
        if(!lis_opencl_partition_weights(weight_policy,count,w)) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid FP64 multi-device weights\n");
            return 0;
        }
        if(!lis_opencl_partition_nnz(n,nnz,ptr,count,w,bounds))return 0;
    }
    if(!p->device && !weight_policy) {
        for(i=0;i<=count;++i)bounds[i]=lis_opencl_multi_boundary(n,count,i);
        for(i=0;i<count;++i)if(ptr[bounds[i]]==ptr[bounds[i+1]])return 0;
    }
    if(!p->device) {
        p->device=calloc((size_t)count,sizeof(*p->device));
        if(!p->device) goto fail;
        p->count=count;memcpy(p->ordinal,ord,(size_t)count*sizeof(long));
        if(weight_policy) {
            p->weighted=1;
            if(strcmp(weight_policy,"auto") && !lis_opencl_partition_weights(weight_policy,count,p->weights))goto fail;
        }
        if(weight_policy && !strcmp(weight_policy,"auto")) {
            for(i=0;i<count;++i) {
                lis_opencl_state *s=&p->device[i];
                if(!lis_opencl_state_init_ordinal(s,ord[i]))goto fail;
                for(j=0;j<i;++j)if(p->device[j].device==s->device)goto fail;
                p->weights[i]=lis_opencl_multi_auto_weight(s);
                if(!p->weights[i]) {
                    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP64 auto weights unavailable; using equal rows\n");
                    p->weighted=0;memset(p->weights,0,sizeof(p->weights));break;
                }
            }
        }
    } else if(p->count!=count || memcmp(p->ordinal,ord,(size_t)count*sizeof(long))) goto fail;
    if(p->weighted) {
        if(!lis_opencl_partition_nnz(n,nnz,ptr,count,p->weights,bounds)) {
            if(new_devices)lis_opencl_multi_destroy(p);
            return 0;
        }
    }else{
        for(i=0;i<=count;++i)bounds[i]=lis_opencl_multi_boundary(n,count,i);
        for(i=0;i<count;++i)if(ptr[bounds[i]]==ptr[bounds[i+1]]) {
            if(new_devices)lis_opencl_multi_destroy(p);
            return 0;
        }
    }
    for(i=0;i<count;++i) {
        size_t rows=(size_t)(bounds[i+1]-bounds[i]);if(rows>width)width=rows;
        if(new_devices && p->weighted && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: FP64 partition device=%ld rows=%d nnz=%d weight=%u\n",ord[i],
                bounds[i+1]-bounds[i],ptr[bounds[i+1]]-ptr[bounds[i]],p->weights[i]);
    }
    row=malloc((width+1)*sizeof(int));
    if(!row) goto fail;
    /* Submit each slice before the readback phase. Uploads are blocking
     * per device, while previously submitted kernels may run in parallel. */
    for(i=0;i<count;++i) {
        lis_opencl_state *s=&p->device[i];
        lo=bounds[i];hi=bounds[i+1];
        first=ptr[lo];last=ptr[hi];
        if(!lis_opencl_state_init_ordinal(s,ord[i])) goto fail;
        for(j=0;j<i;++j) if(p->device[j].device==s->device) goto fail;
        for(j=lo;j<=hi;++j) row[j-lo]=ptr[j]-first;
        sizes[0]=((size_t)(hi-lo)+1)*sizeof(int);
        sizes[1]=(size_t)(last-first)*sizeof(int);
        sizes[2]=(size_t)(last-first)*sizeof(double);
        sizes[3]=(size_t)n*sizeof(double);
        sizes[4]=(size_t)(hi-lo)*sizeof(double);
        for(k=0;k<5;++k) if(!lis_opencl_reserve(s,k,sizes[k])) goto fail;
        if(!lis_opencl_upload_matrix(s,0,row) ||
           !lis_opencl_upload_matrix(s,1,idx+first) ||
           !lis_opencl_upload_matrix(s,2,val+first) ||
           s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[3],CL_TRUE,0,sizes[3],x,0,NULL,NULL)!=CL_SUCCESS ||
           !lis_opencl_spmv_device(s,hi-lo,s->buffers[3],s->buffers[4])) goto fail;
        if(s->cl.clFlush && s->cl.clFlush(s->queue)!=CL_SUCCESS) goto fail;
    }
    for(i=0;i<count;++i) {
        lis_opencl_state *s=&p->device[i];
        if(s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,s->sizes[4],
            s->result,0,NULL,NULL)!=CL_SUCCESS) goto fail;
    }
    if(!lis_opencl_multi_publish(p,bounds,y)) {
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: multi-device CSR SpMV rejected nonfinite result; CPU fallback for current solve\n");
        /* Avoid repeated offloads after numerical failure in this solve.
         * The caller owns a fresh multi-device state for each new solve. */
        goto fail;
    }
    free(row);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: multi-device CSR SpMV completed devices=%d rows=%d\n",count,n);
    return 1;
fail:
    free(row);
    lis_opencl_multi_destroy(p);p->disabled=1;
    return 0;
}
/* Host-staged FP64 operator for a resident augmented Krylov trial.
 * The primary context owns vector operations; selected devices own
 * row slices. Staging arrays and partition state are solve-local. */
typedef struct {
    lis_opencl_multi *multi;
    int n,nnz;
    const int *ptr,*idx;
    const double *val;
    const char *selection;
    double *x,*y;
} lis_opencl_multi_adapter;
static inline int lis_opencl_multi_multiply(void *ctx,lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{
    lis_opencl_multi_adapter *a=ctx;
    size_t bytes;
    int i;
    if(!a || !a->multi || n<=0 || n!=a->n || !x || !y || x==y ||
       (size_t)n>SIZE_MAX/sizeof(double))return 0;
    bytes=(size_t)n*sizeof(double);
    if(!a->x) a->x=malloc(bytes);
    if(!a->y) a->y=malloc(bytes);
    if(!a->x || !a->y ||
       s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,bytes,a->x,0,NULL,NULL)!=CL_SUCCESS)return 0;
    for(i=0;i<n;++i)if(!isfinite(a->x[i]))return 0;
    if(!lis_opencl_multi_spmv(a->multi,n,a->nnz,a->ptr,a->idx,a->val,a->x,a->y,a->selection))return 0;
    for(i=0;i<n;++i)if(!isfinite(a->y[i]))return 0;
    return s->cl.clEnqueueWriteBuffer(s->queue,y,CL_TRUE,0,bytes,a->y,0,NULL,NULL)==CL_SUCCESS;
}
static inline void lis_opencl_multi_adapter_drop(lis_opencl_multi_adapter *a)
{
    free(a->x);free(a->y);a->x=a->y=NULL;
}
#endif
