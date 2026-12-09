/* Experimental single-process multi-device CSR SpMV. Each device owns
 * a contiguous row slice; the full input is replicated. Ordinary host
 * Krylov control is retained. No shared context or peer-copy assumption. */
#ifndef LIS_OPENCL_FP32_MULTIGPU_H
#define LIS_OPENCL_FP32_MULTIGPU_H
#define LIS_OPENCL_MULTI_LIMIT 16
typedef struct {
    int count,disabled;
    long ordinal[LIS_OPENCL_MULTI_LIMIT];
    unsigned weights[LIS_OPENCL_MULTI_LIMIT];
    int weighted;
    lis_opencl_state *device;
} lis_opencl_fp32_multi;

static int lis_opencl_fp32_multi_parse(const char *p,long *ord)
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

static void lis_opencl_fp32_multi_destroy(lis_opencl_fp32_multi *p)
{
    int i;
    if(p->device)
        for(i=0;i<p->count;++i) lis_opencl_state_destroy(&p->device[i]);
    free(p->device);
    memset(p,0,sizeof(*p));
}

/* Quotient/remainder partition avoids signed multiplication overflow. */
static int lis_opencl_fp32_multi_boundary(int n,int count,int k)
{
    return (n/count)*k+(k<n%count?k:n%count);
}

/* Parse positive bounded integer weights (not device IDs). */
static inline int lis_fp32_multi_weights(const char *text,int count,unsigned *weights)
{
    int i;char *end;unsigned long v;
    if(!text)return 0;
    for(i=0;i<count;++i){
        if(*text<'0' || *text>'9')return 0;
        errno=0;v=strtoul(text,&end,10);
        if(errno || v<1 || v>1000000ul || (i+1<count?*end!=',':*end!=0))return 0;
        weights[i]=(unsigned)v;
        text=end+(i+1<count);
    }
    return 1;
}
/* Split by cumulative nonzeros, retaining at least one row per device.
 * Tie chooses the lower row boundary. Never split a CSR row. */
static inline int lis_fp32_multi_partition(int n,int nnz,const int *ptr,int count,const unsigned *weights,int *bounds)
{
    uint64_t total=0,cum=0;int i,lo,hi,mid,min,max;
    if(n<count || count<2 || count>LIS_OPENCL_MULTI_LIMIT || nnz<=0)return 0;
    for(i=0;i<count;++i){if(!weights[i] || weights[i]>1000000u)return 0;total+=weights[i];}
    bounds[0]=0;bounds[count]=n;
    for(i=1;i<count;++i){
        uint64_t target,lower,upper;
        cum+=weights[i-1];target=((uint64_t)nnz*cum+total/2)/total;
        min=bounds[i-1]+1;max=n-(count-i);lo=min;hi=max;
        while(lo<hi){mid=lo+(hi-lo)/2;if((uint64_t)ptr[mid]<target)lo=mid+1;else hi=mid;}
        if(lo>min && (uint64_t)ptr[lo]>=target){
            lower=(uint64_t)ptr[lo-1];upper=(uint64_t)ptr[lo];
            if(lower>=target || target-lower<=upper-target)--lo;
        }
        bounds[i]=lo;
    }
    for(i=0;i<count;++i)if(ptr[bounds[i]]==ptr[bounds[i+1]])return 0;
    return 1;
}
static int lis_opencl_fp32_multi_spmv_local(lis_opencl_fp32_multi *p,int n,int np,int nnz,
    const int *ptr,const int *idx,const float *val,const float *x,float *y,
    const char *selection)
{
    long ord[LIS_OPENCL_MULTI_LIMIT];
    int count=lis_opencl_fp32_multi_parse(selection,ord),i,j,lo,hi,first,last,k;
    int *row=NULL,bounds[LIS_OPENCL_MULTI_LIMIT+1],new_devices=!p->device;
    const char *weight_policy=getenv("LIS_OPENCL_FP32_MULTI_WEIGHTS");
    size_t sizes[5],width=0;
    if(p->disabled || count<2 || n<count || np<n || n==INT_MAX || nnz<=0 || !ptr || !idx || !val || !x || !y ||
       (size_t)n>=SIZE_MAX/sizeof(int) || (size_t)np>SIZE_MAX/sizeof(float) ||
       (size_t)nnz>SIZE_MAX/sizeof(float) || ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for(i=0;i<n;++i) if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
    for(i=0;i<nnz;++i) if(idx[i]<0 || idx[i]>=np || !isfinite(val[i])) return 0;
    for(i=0;i<np;++i) if(!isfinite(x[i])) return 0;
    if(!p->device) {
        p->device=calloc((size_t)count,sizeof(*p->device));
        if(!p->device) goto fail;
        p->count=count;memcpy(p->ordinal,ord,(size_t)count*sizeof(long));
        if(weight_policy){
            p->weighted=1;
            if(strcmp(weight_policy,"auto") && !lis_fp32_multi_weights(weight_policy,count,p->weights))goto fail;
        }
        for(i=0;i<count;++i){
            lis_opencl_state *s=&p->device[i];
            if(!lis_opencl_state_init_precision_ordinal(s,1,lis_opencl_fp32_source,ord[i]))goto fail;
            for(j=0;j<i;++j)if(p->device[j].device==s->device)goto fail;
            if(weight_policy && !strcmp(weight_policy,"auto")){
                cl_uint cu=0,mhz=0;uint64_t score;
                if(s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_COMPUTE_UNITS,sizeof(cu),&cu,NULL)!=CL_SUCCESS ||
                   s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_CLOCK_FREQUENCY,sizeof(mhz),&mhz,NULL)!=CL_SUCCESS || !cu || !mhz)
                    {p->weighted=0;continue;}
                score=(uint64_t)cu*mhz;p->weights[i]=(unsigned)(score>1000000u?1000000u:score);
            }
        }
    } else if(p->count!=count || memcmp(p->ordinal,ord,(size_t)count*sizeof(long))) goto fail;
    if(p->weighted){
        if(!lis_fp32_multi_partition(n,nnz,ptr,count,p->weights,bounds))return 0;
    }else{
        for(i=0;i<=count;++i)bounds[i]=lis_opencl_fp32_multi_boundary(n,count,i);
        for(i=0;i<count;++i)if(ptr[bounds[i]]==ptr[bounds[i+1]])return 0;
    }
    for(i=0;i<count;++i){
        size_t rows=(size_t)(bounds[i+1]-bounds[i]);if(rows>width)width=rows;
        if(new_devices && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: FP32 partition device=%ld rows=%d nnz=%d weight=%u\n",ord[i],
                bounds[i+1]-bounds[i],ptr[bounds[i+1]]-ptr[bounds[i]],p->weighted?p->weights[i]:1);
    }
    row=malloc((width+1)*sizeof(int));if(!row)goto fail;
    /* Submit each slice before the readback phase. */
    for(i=0;i<count;++i) {
        lis_opencl_state *s=&p->device[i];
        lo=bounds[i];hi=bounds[i+1];first=ptr[lo];last=ptr[hi];
        for(j=lo;j<=hi;++j) row[j-lo]=ptr[j]-first;
        sizes[0]=((size_t)(hi-lo)+1)*sizeof(int);
        sizes[1]=(size_t)(last-first)*sizeof(int);
        sizes[2]=(size_t)(last-first)*sizeof(float);
        sizes[3]=(size_t)np*sizeof(float);
        sizes[4]=(size_t)(hi-lo)*sizeof(float);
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
        for(j=0;j<(int)(s->sizes[4]/sizeof(float));++j)
            if(!isfinite(((const float *)s->result)[j])) goto fail;
    }
    /* Commit only when every device succeeded, including x==y callers. */
    for(i=0;i<count;++i) {
        lis_opencl_state *s=&p->device[i];
        lo=bounds[i];
        memcpy(y+lo,s->result,s->sizes[4]);
    }
    free(row);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: FP32 multi-device CSR SpMV completed devices=%d rows=%d\n",count,n);
    return 1;
fail:
    free(row);
    lis_opencl_fp32_multi_destroy(p);p->disabled=1;
    return 0;
}

static inline int lis_opencl_fp32_multi_spmv(lis_opencl_fp32_multi *p,int n,int nnz,
    const int *ptr,const int *idx,const float *val,const float *x,float *y,const char *selection)
{ return lis_opencl_fp32_multi_spmv_local(p,n,n,nnz,ptr,idx,val,x,y,selection); }

/* Host-staged adapter for resident vector recurrences. No peer copies. */
typedef struct {
    lis_opencl_fp32_multi multi;
    int n,nnz;const int *ptr,*idx;const float *val;
    float *x,*y;const char *selection;
} lis_opencl_fp32_multi_adapter;
static inline int lis_opencl_fp32_multi_multiply(void *ctx,lis_opencl_fp32_state *owner,int n,cl_mem x,cl_mem y)
{
    lis_opencl_fp32_multi_adapter *a=ctx;lis_opencl_state *s=&owner->inner;size_t bytes;
    if(!a || n!=a->n || !x || !y || x==y || !lis_opencl_size_mul(n,sizeof(float),&bytes))return 0;
    if(!a->x){a->x=malloc(bytes);a->y=malloc(bytes);}
    if(!a->x || !a->y)return 0;
    if(s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,bytes,a->x,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_fp32_multi_spmv(&a->multi,n,a->nnz,a->ptr,a->idx,a->val,a->x,a->y,a->selection))return 0;
    return s->cl.clEnqueueWriteBuffer(s->queue,y,CL_TRUE,0,bytes,a->y,0,NULL,NULL)==CL_SUCCESS;
}
static inline void lis_opencl_fp32_multi_adapter_drop(lis_opencl_fp32_multi_adapter *a)
{
    lis_opencl_fp32_multi_destroy(&a->multi);free(a->x);free(a->y);a->x=a->y=NULL;
}
#endif
