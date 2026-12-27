/* CSR kernel geometry, dispatch and host-staged SpMV.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Enqueue SpMV directly between device vectors. The caller has already
 * uploaded a valid CSR matrix into slots 0..2. Vectors are distinct buffers
 * in this context, each containing at least n doubles. No host transfer.
 */
/* Pick a power-of-two local size within the kernel, dimension and
 * local-memory limits. No vendor-specific subgroup assumption. */
static inline size_t lis_opencl_local_width(lis_opencl_state *s,cl_kernel kernel,size_t cap,size_t item_bytes)
{
    size_t maximum,local=1,*items=NULL,bytes;
    cl_uint dims;
    cl_ulong memory,used;
    cl_int err;
    if(s->cl.clGetKernelWorkGroupInfo(kernel,s->device,CL_KERNEL_WORK_GROUP_SIZE,
          sizeof(maximum),&maximum,NULL)!=CL_SUCCESS || !maximum ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_DIMENSIONS,
          sizeof(dims),&dims,NULL)!=CL_SUCCESS || !dims ||
       !lis_opencl_size_mul(dims,sizeof(*items),&bytes) ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,
          sizeof(memory),&memory,NULL)!=CL_SUCCESS ||
       s->cl.clGetKernelWorkGroupInfo(kernel,s->device,CL_KERNEL_LOCAL_MEM_SIZE,
          sizeof(used),&used,NULL)!=CL_SUCCESS || used>=memory)
        return 0;
    items=malloc(bytes);
    if(!items) return 0;
    err=s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_SIZES,
                                bytes,items,NULL);
    if(err==CL_SUCCESS && items[0]<maximum) maximum=items[0];
    free(items);
    if(err!=CL_SUCCESS || !maximum || !item_bytes || memory-used<item_bytes) return 0;
    if((memory-used)/item_bytes<maximum)
        maximum=(size_t)((memory-used)/item_bytes);
    while(local<=cap/2 && local<=maximum/2) local*=2;
    return local;
}

static inline int lis_opencl_spmv_group_init(lis_opencl_state *s)
{
    cl_int err;
    if(s->spmv_group_checked) return s->spmv_local>=2;
    s->spmv_group_checked=1;
    s->spmv_group=s->cl.clCreateKernel(s->program,"csr_spmv_group",&err);
    if(err!=CL_SUCCESS || !s->spmv_group) return 0;
    s->spmv_local=lis_opencl_local_width(s,s->spmv_group,128,sizeof(cl_double));
    return s->spmv_local>=2;
}

/* Single policy decision shared by the standalone SpMV and fused CG path.
 * Auto retains the existing conservative mean-row-length threshold. */
static inline int lis_opencl_spmv_wants_group(const lis_opencl_state *s,int n)
{
    return s && n>0 && (s->spmv_policy==1 || (s->spmv_policy==2 &&
           s->sizes[1]/sizeof(cl_int)/(size_t)n>=64));
}

/* Select a power-of-two lane count from the row-length distribution.
 * Median nonempty row length limits wasted lanes for highly skewed CSR.
 * Long rows are still handled by a strided loop. This is a conservative
 * candidate heuristic, not a measured performance guarantee. */
static inline size_t lis_opencl_spmv_vector_width(const int *ptr,int n,size_t local)
{
    size_t hist[sizeof(size_t)*CHAR_BIT]={0},seen=0,cumulative=0,width=1;
    int i;
    unsigned b;
    if(!ptr || n<=0 || !local) return 1;
    for(i=0;i<n;++i) {
        size_t count;
        if(ptr[i]<0 || ptr[i+1]<ptr[i]) return 1;
        count=(size_t)(ptr[i+1]-ptr[i]);
        if(!count) continue;
        b=0;
        while(count>1) { count>>=1; ++b; }
        ++hist[b]; ++seen;
    }
    if(!seen) return 1;
    for(b=0;b<sizeof(hist)/sizeof(hist[0]);++b) {
        cumulative+=hist[b];
        if(cumulative>=seen/2+seen%2) break;
        if(width<=local/2) width*=2;
    }
    return width;
}

static inline int lis_opencl_spmv_vector_init(lis_opencl_state *s,int n)
{
    cl_int err;
    size_t preferred=0,cap=128;
    if(!s->spmv_vector_checked) {
        s->spmv_vector_checked=1;
        s->spmv_vector=lis_opencl_optional_kernel(s,"csr_spmv_vector",&err);
        if(!s->spmv_vector) return 0;
        if(s->cl.clGetKernelWorkGroupInfo(s->spmv_vector,s->device,
           CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,sizeof(preferred),&preferred,NULL)==CL_SUCCESS &&
           preferred && preferred<=SIZE_MAX/4) cap=4*preferred;
        s->spmv_vector_local=lis_opencl_local_width(s,s->spmv_vector,cap,sizeof(cl_double));
    }
    if(s->spmv_vector_local<2) return 0;
    if(s->spmv_vector_rows!=n) {
        s->spmv_vector_lanes=lis_opencl_spmv_vector_width((const int *)s->shadow[0],n,s->spmv_vector_local);
        s->spmv_vector_rows=n;
    }
    return s->spmv_vector_lanes>=2;
}

static inline int lis_opencl_spmv_allows_fusion(const lis_opencl_state *s,int n)
{
    return s && s->spmv_policy!=3 && s->spmv_policy!=4 && s->spmv_policy!=5 && !lis_opencl_spmv_wants_group(s,n);
}

static int lis_opencl_sell_kernel_prepare(lis_opencl_state *s)
{
    cl_int err;
    if(!s->sell_kernel) {
        s->sell_kernel=lis_opencl_optional_kernel(s,"lis_sell_spmv",&err);
        if(err!=CL_SUCCESS || !s->sell_kernel) {
            if(s->sell_kernel) s->cl.clReleaseKernel(s->sell_kernel);
            s->sell_kernel=NULL; return 0;
        }
        /* Prefer a bounded power-of-two local width so work-groups
         * align with the power-of-two slice width when supported. */
        s->sell_local=lis_opencl_local_width(s,s->sell_kernel,128,1);
    }
    return 1;
}

/* The CSR buffers are uploaded normally before this check. Pending cache
 * ownership is deliberately independent of solve-local reserve/invalidate. */
static inline int lis_opencl_sell_cache_restore(lis_opencl_state *s,int n,size_t nnz)
{
    lis_opencl_sell_cache *c=&s->sell_cache;
    size_t j;int i;
    if(!c->bytes)return 0;
    if(!lis_opencl_sell_cache_requested(s) || c->n!=n || c->c!=s->sell_c ||
       c->sigma!=s->sell_sigma || !c->map || !c->values || c->slots<=0)goto miss;
    for(i=0;i<2;++i)if(!c->key[i] || c->sizes[i]!=s->sizes[i] ||
       memcmp(c->key[i],s->shadow[i],c->sizes[i]))goto miss;
    for(i=0;i<4;++i)if(!c->buffers[i])goto miss;
    if(!lis_opencl_sell_kernel_prepare(s))goto miss;
    s->sell_values_dirty=0;
    for(j=0;j<nnz;++j)if(memcmp(&c->values[c->map[j]],s->shadow[2]+j*sizeof(double),sizeof(double))){
        s->sell_values_dirty=1;break;
    }
    for(i=0;i<4;++i){s->sell_buffers[i]=c->buffers[i];c->buffers[i]=NULL;}
    s->sell_csr_to_slot=c->map;c->map=NULL;
    s->sell_host_values=c->values;c->values=NULL;
    s->sell_slots=c->slots;
    lis_opencl_sell_cache_release(&s->cl,c);
    ++s->sell_cache_hits;
    return 1;
miss:
    lis_opencl_sell_cache_release(&s->cl,c);return 0;
}

static inline int lis_opencl_sa_product(lis_opencl_state *s,const lis_opencl_sa_op *op,
    double cu,cl_mem u,double sign,cl_mem x,cl_mem y);
/* The finest level can stand in for the system matrix in block SELL form. */
static inline int lis_opencl_sa_serves(const lis_opencl_state *s,int n)
{ return s->spmv_policy==4 && s->amg.sa_outer && s->amg.sa_level[0].n==n; }

/* Bound on the SELL packing and mirror estimate: LIS_OPENCL_SELL_MAX_MB, else
 * half of the device memory but never below the former 128 MiB. The estimate
 * counts the host copy as well, so the device mirror itself stays near a
 * quarter of the memory. A buffer that still cannot be created leaves the CSR path in place. */
static inline uint64_t lis_opencl_sell_limit_bytes(const char *text,uint64_t memory)
{
    uint64_t bytes=LIS_SELL_DEFAULT_BYTES;
    if(text && *text) {
        char *end;long mib;
        errno=0;mib=strtol(text,&end,10);
        if(!errno && end!=text && !*end && mib>0 && mib<=1048576)
            return (uint64_t)mib*1024*1024;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: invalid SELL_MAX_MB; using the default\n");
    }
    if(memory/2>bytes) bytes=memory/2;
    return bytes;
}
static inline uint64_t lis_opencl_sell_limit(const lis_opencl_state *s)
{
    cl_ulong memory=0;
    if(s->cl.clGetDeviceInfo(s->device,CL_DEVICE_GLOBAL_MEM_SIZE,sizeof(memory),&memory,NULL)!=CL_SUCCESS)
        memory=0;
    return lis_opencl_sell_limit_bytes(getenv("LIS_OPENCL_SELL_MAX_MB"),memory);
}

static int lis_opencl_sell_prepare(lis_opencl_state *s,int n)
{
    lis_sell m={0};
    int *rows=NULL;
    size_t nnz=s->sizes[1]/sizeof(int);
    size_t bytes[4];
    void *host[4];
    cl_int err;
    int i;
    if(n<=0 || !s->valid[0] || !s->valid[1] || !s->valid[2] ||
       !s->shadow[0] || !s->shadow[1] || !s->shadow[2] ||
       s->sizes[0]!=((size_t)n+1)*sizeof(int) ||
       nnz>INT_MAX || s->sizes[1]%sizeof(int) ||
       nnz>SIZE_MAX/sizeof(double) || s->sizes[2]!=nnz*sizeof(double))return 0;
    if(!s->sell_attempted && lis_opencl_sell_cache_restore(s,n,nnz))s->sell_attempted=1;
    if(s->sell_attempted) {
        if(!s->sell_buffers[3]) return 0;
        if(!s->sell_values_dirty) return 1;
        lis_sell_refresh_values((int)nnz,s->sell_csr_to_slot,
                                (const double *)s->shadow[2],s->sell_host_values);
        if(s->cl.clEnqueueWriteBuffer(s->queue,s->sell_buffers[3],CL_TRUE,0,
               (size_t)s->sell_slots*sizeof(double),s->sell_host_values,
               0,NULL,NULL)!=CL_SUCCESS) goto fail;
        s->sell_values_dirty=0;
        ++s->sell_refreshes;
        return 1;
    }
    s->sell_attempted=1;
    if(!lis_sell_pack_bounded(&m,n,(int)nnz,(const int *)s->shadow[0],
                      (const int *)s->shadow[1],(const double *)s->shadow[2],
                      s->sell_c,s->sell_sigma,lis_opencl_sell_limit(s))) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: SELL not built (size or padding limit, rows=%d nnz=%zu); CSR retained\n",n,nnz);
        return 0;
    }
    if(!lis_opencl_sell_kernel_prepare(s))goto fail;
    /* device row map: (original row, stored entries) */
    if((size_t)n>SIZE_MAX/(2*sizeof(int)))goto fail;
    rows=malloc((size_t)n*2*sizeof(int));
    if(!rows)goto fail;
    for(i=0;i<n;++i) {
        const int *ptr=(const int *)s->shadow[0];
        rows[2*i]=m.row[i]; rows[2*i+1]=ptr[m.row[i]+1]-ptr[m.row[i]];
    }
    bytes[0]=((size_t)m.nslices+1)*sizeof(int);
    bytes[1]=(size_t)n*2*sizeof(int);
    bytes[2]=(size_t)m.slots*sizeof(int);
    bytes[3]=(size_t)m.slots*sizeof(double);
    host[0]=m.offset; host[1]=rows; host[2]=m.col; host[3]=m.value;
    for(i=0;i<4;++i) {
        s->sell_buffers[i]=s->cl.clCreateBuffer(s->context,
            CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes[i],host[i],&err);
        if(err!=CL_SUCCESS || !s->sell_buffers[i]) goto fail;
    }
    s->sell_slots=m.slots;
    /* Transfer host ownership only after all four device buffers succeed. */
    s->sell_csr_to_slot=m.csr_to_sell; m.csr_to_sell=NULL;
    s->sell_host_values=m.value; m.value=NULL;
    s->sell_values_dirty=0;
    ++s->sell_builds;
    free(rows);
    lis_sell_free(&m);
    return 1;
fail:
    free(rows);
    lis_sell_free(&m);
    lis_opencl_sell_invalidate(s);
    s->sell_attempted=1;
    return 0;
}

/* Return 0 only for preparation failure; -1 after an attempted enqueue. */
static int lis_opencl_sell_device(lis_opencl_state *s,int n,cl_mem x,cl_mem y,cl_event *completion)
{
    cl_int rows=n,c=s->sell_c;
    size_t global=(size_t)n;
    int i;
    cl_kernel k;
    if(!lis_opencl_sell_prepare(s,n)) return 0;
    k=s->sell_kernel;
    if(s->sell_local)
        global=((global+s->sell_local-1)/s->sell_local)*s->sell_local;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(c),&c)!=CL_SUCCESS) goto fail;
    for(i=0;i<4;++i)
        if(s->cl.clSetKernelArg(k,(cl_uint)i+2,sizeof(cl_mem),&s->sell_buffers[i])
           !=CL_SUCCESS) goto fail;
    if(s->cl.clSetKernelArg(k,6,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,7,sizeof(y),&y)!=CL_SUCCESS) goto fail;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,
           s->sell_local?&s->sell_local:NULL,0,NULL,completion)!=CL_SUCCESS) return -1;
    ++s->sell_calls;
    return 1;
fail:
    lis_opencl_sell_invalidate(s);
    s->sell_attempted=1;
    return 0;
}

static inline int lis_opencl_spmv_device_raw(lis_opencl_state *s, int n,
                                         cl_mem x, cl_mem y,cl_event *completion)
{
    cl_int rows = (cl_int)n;
    size_t global, local=0;
    cl_kernel kernel;
    int i, group=0,vector=0;
    size_t lanes=1;
    if (!s || s->disabled || n <= 0 || !x || !y || x == y ||
        !s->kernel || !s->queue ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int)) return 0;
    /* The finest smoothed-aggregation level is the same matrix in block SELL
     * form. Resident solves then do not upload the CSR form at all. */
    if(!completion && lis_opencl_sa_serves(s,n)) {
        lis_opencl_sa_op a=s->amg.sa_level[0].A;
        if(a.fp32) { a.fp32=0;a.mem[3]=s->amg.sa_level[0].wide; }
        if(lis_opencl_sa_product(s,&a,0.,NULL,1.,x,y)) {
            ++s->amg.sa_outer_calls;
            return 1;
        }
    }
    if(s->sizes[0] != ((size_t)n + 1) * sizeof(cl_int)) return 0;
    for (i = 0; i < 3; ++i)
        if (!s->buffers[i] || !s->valid[i]) return 0;
    if(s->spmv_policy==4){
        int result=lis_opencl_sell_device(s,n,x,y,completion);
        if(result)return result>0;
        ++s->sell_fallbacks;
    }
    /* In auto mode use a conservative mean-row-length threshold; no speedup is assumed. */
    if(lis_opencl_spmv_wants_group(s,n)) {
        if(lis_opencl_spmv_group_init(s) && (size_t)n<=(size_t)-1/s->spmv_local) {
            group=1; local=s->spmv_local;
        } else if(s->spmv_policy==1) return 0;
    }
    if(s->spmv_policy==3 && lis_opencl_spmv_vector_init(s,n)) {
        lanes=s->spmv_vector_lanes;local=s->spmv_vector_local;
        if((size_t)n<=(SIZE_MAX-(local-1))/lanes) vector=1;
    }
    kernel=vector?s->spmv_vector:group?s->spmv_group:s->kernel;
    if (s->cl.clSetKernelArg(kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        return 0;
    for (i = 0; i < 3; ++i)
        if (s->cl.clSetKernelArg(kernel, (cl_uint)i + 1,
                                 sizeof(cl_mem), &s->buffers[i]) != CL_SUCCESS)
            return 0;
    if (s->cl.clSetKernelArg(kernel, 4, sizeof(x), &x) != CL_SUCCESS ||
        s->cl.clSetKernelArg(kernel, 5, sizeof(y), &y) != CL_SUCCESS)
        return 0;
    global=(size_t)n*(group?local:1);
    if(vector) {
        cl_int width=(cl_int)lanes;
        global=(((size_t)n*lanes+local-1)/local)*local;
        if(s->cl.clSetKernelArg(kernel,6,sizeof(width),&width)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,7,local*sizeof(cl_double),NULL)!=CL_SUCCESS) return 0;
    } else if(group && s->cl.clSetKernelArg(kernel,6,local*sizeof(cl_double),NULL)!=CL_SUCCESS)
        return 0;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,
                      (group || vector)?&local:NULL,0,NULL,completion)!=CL_SUCCESS) return 0;
    if(vector) ++s->spmv_vector_calls;
    else if(group) ++s->spmv_group_calls;
    else ++s->spmv_scalar_calls;
    return 1;
}

/* Measured FP64 SELL layout policy, distinct from the existing CG
 * fused-path tuner. All samples use the same device input and private
 * output; selected choice is solve-local, keyed by exact CSR uploads.
 * No speculative SELL mirror is published by this policy. */
static inline int lis_opencl_sell_tune_launch(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,int mode,cl_event *event)
{
    int saved=s->spmv_policy,ok;
    if(mode==4)return lis_opencl_sell_device(s,n,x,y,event);
    s->spmv_policy=mode;
    ok=lis_opencl_spmv_device_raw(s,n,x,y,event);
    s->spmv_policy=saved;
    return ok?1:-1;
}
/* Compare the complete candidate with the scalar reference in the infinity
 * norm, without a unit-dependent absolute floor. A zero reference cannot
 * discriminate between candidates: retain scalar CSR and do not cache it.
 * Divide by the scale rather than multiplying the tolerance, which can
 * underflow for tiny nonzero results. Nonfinite reference = failed trial. */
static inline int lis_opencl_sell_tune_evidence(int n,const double *ref,const double *got)
{
    int i;double scale=0.,err=0.;
    if(n<=0 || !ref)return -1;
    for(i=0;i<n;++i){
        if(!isfinite(ref[i]))return -1;
        scale=fmax(scale,fabs(ref[i]));
    }
    if(!(scale>0.))return 0;
    if(!got)return 1;
    for(i=0;i<n;++i){
        if(!isfinite(got[i]))return 0;
        err=fmax(err,fabs(got[i]-ref[i]));
    }
    return isfinite(err) && err/scale<=1e-12;
}
static inline int lis_opencl_sell_tune_probe(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,int mode,double *ref,double *got,double *score)
{
    double start,end,prep,a[3],tmp;int i,j,r;cl_event event=NULL;cl_int status,release;
    size_t bytes=(size_t)n*sizeof(double);
    start=lis_opencl_spmv_tune_now();
    r=lis_opencl_sell_tune_launch(s,n,x,y,mode,&event);
    if(r<=0){if(event)s->cl.clReleaseEvent(event);return event?-1:r;}
    if(!event || s->cl.clFinish(s->queue)!=CL_SUCCESS ||
       s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)!=CL_SUCCESS ||
       status!=CL_COMPLETE){if(event)s->cl.clReleaseEvent(event);return -1;}
    release=s->cl.clReleaseEvent(event);event=NULL;if(release!=CL_SUCCESS)return -1;
    end=lis_opencl_spmv_tune_now();prep=end-start;
    if(start<0 || !isfinite(prep) || prep<=0)return 0;
    for(i=0;i<3;++i){
        start=lis_opencl_spmv_tune_now();
        for(j=0;j<3;++j)if(lis_opencl_sell_tune_launch(s,n,x,y,mode,NULL)!=1)return -1;
        if(s->cl.clFinish(s->queue)!=CL_SUCCESS)return -1;
        end=lis_opencl_spmv_tune_now();a[i]=(end-start)/3.;
        if(start<0 || !isfinite(a[i]) || a[i]<=0.)return 0;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,y,CL_TRUE,0,bytes,mode?got:ref,0,NULL,NULL)!=CL_SUCCESS)return -1;
    r=lis_opencl_sell_tune_evidence(n,ref,mode?got:NULL);
    if(r!=1)return r;
    if(a[0]>a[1]){tmp=a[0];a[0]=a[1];a[1]=tmp;}
    if(a[1]>a[2]){tmp=a[1];a[1]=a[2];a[2]=tmp;}
    *score=fmax(a[0],a[1])+prep/64.;
    return isfinite(*score) && *score>0;
}
/* Retrying a zero or otherwise uninformative scalar baseline is useful,
 * but never allow unbounded speculative work on a fixed matrix. */
#define LIS_FP64_SELL_TUNE_MAX_ATTEMPTS 3u
static inline void lis_opencl_sell_tune_no_evidence(lis_opencl_state *s)
{
    s->sell_tune_mode=s->sell_tune_c=s->sell_tune_sigma=s->sell_tune_valid=0;
    s->sell_tune_done=s->sell_tune_attempts>=LIS_FP64_SELL_TUNE_MAX_ATTEMPTS;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP64 SELL tune baseline unavailable attempt=%u/%u retry=%d\n",
        s->sell_tune_attempts,LIS_FP64_SELL_TUNE_MAX_ATTEMPTS,!s->sell_tune_done);
}
static int lis_opencl_sell_tune(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{
    static const int cs[]={16,32,64,32},sigmas[]={64,256,256,1024};
    double *ref=NULL,*got=NULL,baseline=0.,best=0.,score;
    int i,r,mode,ok=1;
    size_t scalar=s->spmv_scalar_calls,group=s->spmv_group_calls,
           vector=s->spmv_vector_calls,sell=s->sell_calls,candidates=0;
    if(s->sell_tune_n!=n || s->sell_tune_uploads!=s->matrix_uploads)s->sell_tune_attempts=0;
    s->sell_tune_done=1;s->sell_tune_n=n;s->sell_tune_uploads=s->matrix_uploads;s->sell_tune_valid=0;
    s->sell_tune_mode=0;s->sell_tune_c=s->sell_tune_sigma=0;
    lis_opencl_sell_invalidate(s);
    if((uint64_t)n*2*sizeof(double)>UINT64_C(16)*1024*1024){
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP64 SELL tune skipped: 16 MiB host scratch limit (rows=%d); scalar CSR retained\n",n);
        return 1;
    }
    ref=malloc((size_t)n*sizeof(double));got=malloc((size_t)n*sizeof(double));
    if(!ref || !got)goto done;
    ++s->sell_tune_runs;++s->sell_tune_attempts;
    r=lis_opencl_sell_tune_probe(s,n,x,y,0,ref,got,&baseline);
    if(r<0)goto fail;
    if(!r){lis_opencl_sell_tune_no_evidence(s);goto done;}
    /* The 10% margin is relative to the scalar baseline; the fastest
     * qualifying candidate wins, independent of the order of its score. */
    best=baseline;
    for(mode=1;mode<=3;mode+=2){
        if(mode==1 && (!lis_opencl_spmv_group_init(s) || (size_t)n>SIZE_MAX/s->spmv_local))continue;
        if(mode==3 && (!lis_opencl_spmv_vector_init(s,n) ||
            (size_t)n>(SIZE_MAX-(s->spmv_vector_local-1))/s->spmv_vector_lanes))continue;
        r=lis_opencl_sell_tune_probe(s,n,x,y,mode,ref,got,&score);
        if(r<0)goto fail;
        if(r){++candidates;if(score<best && score<.9*baseline){best=score;s->sell_tune_mode=mode;}}
    }
    for(i=0;i<(s->sell_tune_explicit?1:4);++i){
        lis_opencl_sell_invalidate(s);
        s->sell_c=s->sell_tune_explicit?s->sell_tune_requested_c:cs[i];
        s->sell_sigma=s->sell_tune_explicit?s->sell_tune_requested_sigma:sigmas[i];
        r=lis_opencl_sell_tune_probe(s,n,x,y,4,ref,got,&score);
        if(r<0)goto fail;
        if(r){
            ++candidates;
            if(score<best && score<.9*baseline){
                best=score;s->sell_tune_mode=4;s->sell_tune_c=s->sell_c;s->sell_tune_sigma=s->sell_sigma;
            }
        }
    }
done:
    s->sell_tune_valid=ok && baseline>0. && best>0. && isfinite(best);
    if(s->sell_tune_mode!=4 || s->sell_c!=s->sell_tune_c || s->sell_sigma!=s->sell_tune_sigma)
        lis_opencl_sell_invalidate(s);
    if(s->sell_tune_mode==4){s->sell_c=s->sell_tune_c;s->sell_sigma=s->sell_tune_sigma;}
    else{s->sell_c=s->sell_tune_requested_c;s->sell_sigma=s->sell_tune_requested_sigma;}
    if(lis_opencl_verbose() && baseline>0.)
        fprintf(stderr,"LIS OpenCL: FP64 SELL tune baseline_s=%.9g selected_s=%.9g choice=%d C=%d sigma=%d candidates=%zu\n",
            baseline,best,s->sell_tune_mode,s->sell_tune_c,s->sell_tune_sigma,candidates);
    s->sell_tune_candidates+=candidates;
    /* Launch counts are actual solve calls; setup counts include probes. */
    s->spmv_scalar_calls=scalar;s->spmv_group_calls=group;s->spmv_vector_calls=vector;s->sell_calls=sell;
    free(ref);free(got);return ok;
fail:
    ok=0;s->sell_tune_mode=s->sell_tune_c=s->sell_tune_sigma=0;goto done;
}
/* key_mode=3 is reserved for the exact-value SELL choice. Existing
 * structure-only and fused CG tuner entries never match this key. */
static inline int lis_opencl_sell_tune_restore(lis_opencl_state *s,int n)
{
    const char *on=getenv("LIS_OPENCL_SELL_TUNE_CACHE");
    lis_opencl_tune_snapshot *t=&s->prior_tune;
    int mode=t->mode;
    if(!on || strcmp(on,"1") || s->sell_tune_done ||
       !lis_opencl_tune_snapshot_match(s,0,3) ||
       t->sell_explicit!=s->sell_tune_explicit ||
       t->sell_request_c!=s->sell_tune_requested_c || t->sell_request_sigma!=s->sell_tune_requested_sigma ||
       (mode!=0 && mode!=1 && mode!=3 && mode!=4))return 0;
    if(mode==4 && ((t->sell_c!=16 && t->sell_c!=32 && t->sell_c!=64) ||
       t->sell_sigma<t->sell_c || t->sell_sigma>4096 || t->sell_sigma%t->sell_c))return 0;
    if(mode==1 && (!lis_opencl_spmv_group_init(s) || (size_t)n>SIZE_MAX/s->spmv_local))return 0;
    if(mode==3 && (!lis_opencl_spmv_vector_init(s,n) ||
       (size_t)n>(SIZE_MAX-(s->spmv_vector_local-1))/s->spmv_vector_lanes))return 0;
    s->sell_tune_done=s->sell_tune_valid=1;s->sell_tune_n=n;s->sell_tune_uploads=s->matrix_uploads;
    s->sell_tune_mode=mode;s->sell_tune_c=t->sell_c;s->sell_tune_sigma=t->sell_sigma;
    if(mode==4){s->sell_c=t->sell_c;s->sell_sigma=t->sell_sigma;}
    return 1;
}
static inline int lis_opencl_spmv_device_event(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_event *completion)
{
    int i,r,hit=0;
    if(!s || s->spmv_policy!=5)return lis_opencl_spmv_device_raw(s,n,x,y,completion);
    if(s->disabled || n<=0 || !x || !y || x==y || !s->kernel || !s->queue ||
       (size_t)n>=SIZE_MAX/sizeof(cl_int) || s->sizes[0]!=((size_t)n+1)*sizeof(cl_int))return 0;
    for(i=0;i<3;++i)if(!s->buffers[i] || !s->valid[i])return 0;
    if(!s->sell_tune_done || s->sell_tune_n!=n || s->sell_tune_uploads!=s->matrix_uploads){
        double started=lis_opencl_profile_now(&s->profile);
        int ok=(hit=lis_opencl_sell_tune_restore(s,n)) || lis_opencl_sell_tune(s,n,x,y);
        lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_TUNE,started);
        if(!ok)return 0;
    }
    r=lis_opencl_sell_tune_launch(s,n,x,y,s->sell_tune_mode,completion);
    if(r>0){
        if(hit){
            ++s->sell_tune_hits;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP64 SELL tune cache hit choice=%d C=%d sigma=%d\n",
                s->sell_tune_mode,s->sell_tune_mode==4?s->sell_tune_c:0,
                s->sell_tune_mode==4?s->sell_tune_sigma:0);
        }
        return 1;
    }
    s->sell_tune_valid=0;
    if(r<0 || s->sell_tune_mode!=4)return 0;
    ++s->sell_fallbacks;s->sell_tune_mode=0;
    return lis_opencl_sell_tune_launch(s,n,x,y,0,completion)>0;
}

static inline int lis_opencl_spmv_device(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{ return lis_opencl_spmv_device_event(s,n,x,y,NULL); }

/* Requires valid unsplit local CSR (zero-based indices, n rows, np columns).
 * The host int and double representations must match OpenCL int/double.
 * An OpenCL failure disables this state until destroyed, leaving y intact.
 */
static int lis_opencl_csr_spmv_local(lis_opencl_state *s, int n, int np, int nnz,
                                     const int *ptr, const int *idx,
                                     const double *val, const double *x,
                                     double *y)
{
    size_t sizes[5];
    int i,ptr_same,idx_same;
    cl_event event=NULL;
    cl_int status,release_status;
    if (s->disabled || n <= 0 || np < n || nnz <= 0 ||
        !ptr || !idx || !val || !x || !y ||
        sizeof(int) != sizeof(cl_int) || sizeof(double) != sizeof(cl_double))
        return 0;
    if ((size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)np > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double))
        return 0;

    sizes[0] = ((size_t)n + 1) * sizeof(cl_int);
    sizes[1] = (size_t)nnz * sizeof(cl_int);
    sizes[2] = (size_t)nnz * sizeof(cl_double);
    sizes[3] = (size_t)np * sizeof(cl_double);
    sizes[4] = (size_t)n * sizeof(cl_double);
    /* Preserve exact comparisons, avoiding duplicate validation scans only
     * when prior validated bytes and all relevant bounds match. */
    ptr_same=s->staged_structure_valid && s->valid[0] && s->sizes[0]==sizes[0] && s->sizes[1]==sizes[1] &&
        memcmp(s->shadow[0],ptr,sizes[0])==0;
    idx_same=s->staged_structure_valid && s->valid[1] && s->sizes[0]==sizes[0] && s->sizes[1]==sizes[1] &&
        s->sizes[3]==sizes[3] && memcmp(s->shadow[1],idx,sizes[1])==0;
    if(!ptr_same) {
        if(ptr[0]!=0 || ptr[n]!=nnz)return 0;
        for(i=0;i<n;++i)if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz)return 0;
    }
    if(!idx_same)
        for(i=0;i<nnz;++i)if(idx[i]<0 || idx[i]>=np)return 0;
    if (!lis_opencl_state_init(s)) goto fail;

    for (i = 0; i < 5; ++i)
        if (!lis_opencl_reserve(s, i, sizes[i])) goto fail;
    if ((!ptr_same && !lis_opencl_upload_matrix(s, 0, ptr)) ||
        (!idx_same && !lis_opencl_upload_matrix(s, 1, idx)) ||
        !lis_opencl_upload_matrix(s, 2, val))
        goto fail;
    s->staged_structure_valid=1;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[3], CL_TRUE,
                            0, sizes[3], x, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    if (!lis_opencl_spmv_device_event(s,n,s->buffers[3],s->buffers[4],&event) || !event)
        goto fail;
    if (s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizes[4],
                            s->result,1,&event,NULL)!=CL_SUCCESS ||
        s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,
                             sizeof(status),&status,NULL)!=CL_SUCCESS ||
        status!=CL_COMPLETE) goto fail;
    release_status=s->cl.clReleaseEvent(event);event=NULL;
    if(release_status!=CL_SUCCESS)goto fail;
    memcpy(y, s->result, sizes[4]);
    return 1;

fail:
    {
        size_t uploads=s->matrix_uploads,scalar=s->spmv_scalar_calls,
            group=s->spmv_group_calls,vector=s->spmv_vector_calls,
            sell=s->sell_calls,builds=s->sell_builds,refresh=s->sell_refreshes,falls=s->sell_fallbacks;
        if(event)s->cl.clReleaseEvent(event);
        s->profile.accepted=0;
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: host-staged CSR failed; using CPU for the remainder of this solve\n");
        lis_opencl_state_destroy(s);
        s->matrix_uploads=uploads;s->spmv_scalar_calls=scalar;
        s->spmv_group_calls=group;s->spmv_vector_calls=vector;s->disabled=1;
        s->sell_calls=sell;s->sell_builds=builds;s->sell_refreshes=refresh;s->sell_fallbacks=falls;
    }
    return 0;
}
static inline int lis_opencl_csr_spmv_cached(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *x,double *y)
{
    return lis_opencl_csr_spmv_local(s,n,n,nnz,ptr,idx,val,x,y);
}

/* Private block device primitive; caller owns a valid uploaded square CSR
 * and distinct row-major buffers of n*nrhs doubles. A completion event
 * is mandatory for the staged transaction. No scalar fallback here. */
/* Reserve at most half the existing block workspace budget for the
 * shared SELL packer. No separate cache or cross-solve publication.
 * A preparation rejection leaves the CSR block path authoritative. */
static inline void lis_opencl_block_sell_budget(lis_opencl_state *s,uint64_t estimate)
{
    const char *on=getenv("LIS_OPENCL_BLOCK_SELL"),*policy=getenv("LIS_OPENCL_SPMV");
    s->block_sell_allowed=0;
#if !defined(USE_MPI)
    s->block_sell_allowed=on && !strcmp(on,"1") && policy && !strcmp(policy,"sell") &&
        !getenv("LIS_OPENCL_DEVICES") && estimate<=UINT64_C(128)*1024*1024;
#else
    (void)on;(void)policy;(void)estimate;
#endif
    if(!s->block_sell_allowed && s->sell_buffers[3])lis_opencl_sell_invalidate(s);
}
static inline int lis_opencl_sell_spmm4_device(lis_opencl_state *s,int n,int nrhs,
    cl_mem x,cl_mem y,size_t global,cl_event *event)
{
    cl_kernel k=NULL;cl_int err,c=s->sell_c;int i,result=0;
    if(!lis_opencl_sell_prepare(s,n))return 0;
    k=lis_opencl_optional_kernel(s,"lis_sell_spmm4",&err);
    if(!k || err!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(k,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(cl_int),&nrhs)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,2,sizeof(cl_int),&c)!=CL_SUCCESS)goto done;
    for(i=0;i<4;++i)
        if(s->cl.clSetKernelArg(k,(cl_uint)i+3,sizeof(cl_mem),&s->sell_buffers[i])!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(k,7,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,8,sizeof(y),&y)!=CL_SUCCESS)goto done;
    /* After an enqueue attempt, reject rather than overwrite a possibly
     * partial output. Caller owns any returned event even on failure. */
    result=-1;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,event)!=CL_SUCCESS || !*event)goto done;
    result=1;
done:
    if(k && s->cl.clReleaseKernel(k)!=CL_SUCCESS)result=-1;
    if(result==1)++s->block_sell_calls;
    else if(result==0){lis_opencl_sell_invalidate(s);s->sell_attempted=1;}
    return result;
}
static inline int lis_opencl_spmm4_device(lis_opencl_state *s,int n,int nrhs,
    cl_mem x,cl_mem y,cl_event *event)
{
    cl_kernel k=NULL;cl_int err;size_t global,groups;
    int i,ok=0;
    if(!s || s->disabled || n<=0 || nrhs<2 || nrhs>32 || !x || !y || x==y ||
       !event || *event || !s->queue || (size_t)n>=SIZE_MAX/sizeof(int) ||
       s->sizes[0]!=((size_t)n+1)*sizeof(int))return 0;
    for(i=0;i<3;++i)if(!s->buffers[i] || !s->valid[i] || x==s->buffers[i] || y==s->buffers[i])return 0;
    groups=((size_t)nrhs+3)/4;
    if((size_t)n>SIZE_MAX/groups)return 0;
    global=(size_t)n*groups;
    if(s->block_sell_allowed && s->spmv_policy==4){
        int result=lis_opencl_sell_spmm4_device(s,n,nrhs,x,y,global,event);
        if(result)return result>0;
        ++s->block_sell_fallbacks;
    }
    k=lis_opencl_optional_kernel(s,"lis_csr_spmm4",&err);
    if(!k || err!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(k,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(cl_int),&nrhs)!=CL_SUCCESS)goto done;
    for(i=0;i<3;++i)if(s->cl.clSetKernelArg(k,(cl_uint)i+2,sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(k,5,sizeof(cl_mem),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,sizeof(cl_mem),&y)!=CL_SUCCESS)goto done;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,event)!=CL_SUCCESS || !*event)goto done;
    ok=1;
done:
    if(k && s->cl.clReleaseKernel(k)!=CL_SUCCESS)ok=0;
    return ok;
}

/* Initial public API adapter uses a private temporary state, not the
 * resident solver's buffers. Publish only a complete finite block.
 * The memory estimate covers host and device CSR/block payload, not
 * runtime/driver overhead. */
static inline int lis_opencl_csr_spmm_staged(lis_opencl_state *s,int n,int nnz,int nrhs,
    const int *ptr,const int *idx,const double *val,const double *x,double *y)
{
    size_t sizes[5],count;int i,ok=0;size_t j;
    cl_event event=NULL;cl_int status;
    const uint64_t cap=UINT64_C(256)*1024*1024;
    uint64_t estimate;
    if(!s || s->disabled || n<=0 || n==INT_MAX || nnz<=0 || nrhs<2 || nrhs>32 ||
       !ptr || !idx || !val || !x || !y || x==y ||
       sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double))return 0;
    estimate=2*((uint64_t)(n+1)*sizeof(int)+(uint64_t)nnz*(sizeof(int)+sizeof(double)))+
       5*(uint64_t)n*nrhs*sizeof(double);
    if(estimate>cap)return 0;
    count=(size_t)n*nrhs;
    if(ptr[0]!=0 || ptr[n]!=nnz)return 0;
    for(i=0;i<n;++i)if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz)return 0;
    for(i=0;i<nnz;++i)if(idx[i]<0 || idx[i]>=n || !isfinite(val[i]))return 0;
    for(j=0;j<count;++j)if(!isfinite(x[j]))return 0;
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)nnz*sizeof(int);
    sizes[2]=(size_t)nnz*sizeof(double);sizes[3]=sizes[4]=count*sizeof(double);
    for(i=0;i<5;++i)if(s->sizes[i]!=sizes[i])estimate+=2*(uint64_t)s->sizes[i];
    if(estimate>cap)return 0;
    lis_opencl_block_sell_budget(s,estimate);
    if(!lis_opencl_state_init(s))goto done;
    s->staged_structure_valid=0;
    for(i=0;i<5;++i)if(!lis_opencl_reserve(s,i,sizes[i]))goto done;
    for(i=0;i<3;++i)if(!lis_opencl_upload_matrix(s,i,i==0?(const void *)ptr:i==1?(const void *)idx:(const void *)val))goto done;
    if(s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[3],CL_TRUE,0,sizes[3],x,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_spmm4_device(s,n,nrhs,s->buffers[3],s->buffers[4],&event))goto done;
    if(s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizes[4],s->result,1,&event,NULL)!=CL_SUCCESS ||
       s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)!=CL_SUCCESS ||
       status!=CL_COMPLETE)goto done;
    status=s->cl.clReleaseEvent(event);event=NULL;
    if(status!=CL_SUCCESS)goto done;
    for(j=0;j<count;++j)if(!isfinite(s->result[j]))goto done;
    memcpy(y,s->result,sizes[4]);ok=1;
done:
    if(event)s->cl.clReleaseEvent(event);
    if(!ok)s->disabled=1;
    return ok;
}
