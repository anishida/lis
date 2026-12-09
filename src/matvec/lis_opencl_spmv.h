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
    return s && s->spmv_policy!=3 && !lis_opencl_spmv_wants_group(s,n);
}

static inline int lis_opencl_spmv_device_event(lis_opencl_state *s, int n,
                                         cl_mem x, cl_mem y,cl_event *completion)
{
    cl_int rows = (cl_int)n;
    size_t global, local=0;
    cl_kernel kernel;
    int i, group=0,vector=0;
    size_t lanes=1;
    if (!s || s->disabled || n <= 0 || !x || !y || x == y ||
        !s->kernel || !s->queue ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        s->sizes[0] != ((size_t)n + 1) * sizeof(cl_int))
        return 0;
    for (i = 0; i < 3; ++i)
        if (!s->buffers[i] || !s->valid[i]) return 0;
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
            group=s->spmv_group_calls,vector=s->spmv_vector_calls;
        if(event)s->cl.clReleaseEvent(event);
        s->profile.accepted=0;
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: host-staged CSR failed; using CPU for the remainder of this solve\n");
        lis_opencl_state_destroy(s);
        s->matrix_uploads=uploads;s->spmv_scalar_calls=scalar;
        s->spmv_group_calls=group;s->spmv_vector_calls=vector;s->disabled=1;
    }
    return 0;
}
static inline int lis_opencl_csr_spmv_cached(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *x,double *y)
{
    return lis_opencl_csr_spmv_local(s,n,n,nnz,ptr,idx,val,x,y);
}
