/* Device BLAS, vector updates and reductions.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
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

/* Fused device-only updates reduce global-memory passes and queue launches.
 * Only used with disjoint solver-owned vectors. */
static inline int lis_opencl_vec_xpay(lis_opencl_state *s,int n,double beta,cl_mem x,cl_mem y)
{
    cl_int rows=n,err;
    cl_double b=beta;
    size_t global=(size_t)n;
    if(!s || s->disabled || n<0 || !isfinite(beta)) return 0;
    if(!n) return 1;
    if(!x || !y || x==y || !lis_opencl_state_init(s)) return 0;
    if(!s->vec_xpay) {
        s->vec_xpay=s->cl.clCreateKernel(s->program,"lis_vec_xpay",&err);
        if(err!=CL_SUCCESS || !s->vec_xpay) return 0;
    }
    return s->cl.clSetKernelArg(s->vec_xpay,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_xpay,1,sizeof(b),&b)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_xpay,2,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_xpay,3,sizeof(y),&y)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->vec_xpay,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_vec_pair(lis_opencl_state *s,int n,double alpha,
                                     cl_mem p,cl_mem q,cl_mem x,cl_mem r)
{
    cl_int rows=n,err;
    cl_double a=alpha;
    size_t global=(size_t)n;
    if(!s || s->disabled || n<0 || !isfinite(alpha)) return 0;
    if(!n) return 1;
    if(!p || !q || !x || !r || p==q || p==x || p==r || q==x || q==r ||
       x==r || !lis_opencl_state_init(s)) return 0;
    if(!s->vec_pair) {
        s->vec_pair=s->cl.clCreateKernel(s->program,"lis_vec_pair",&err);
        if(err!=CL_SUCCESS || !s->vec_pair) return 0;
    }
    return s->cl.clSetKernelArg(s->vec_pair,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,1,sizeof(a),&a)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,2,sizeof(p),&p)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,3,sizeof(q),&q)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,4,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,5,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->vec_pair,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Fuse the CG solution/residual update with the exact native Jacobi
 * reciprocal. Only independent, solver-owned vectors are accepted. */
static inline int lis_opencl_cg_pair_jacobi(lis_opencl_state *s,int n,double alpha,
    cl_mem p,cl_mem q,cl_mem x,cl_mem r,cl_mem d,cl_mem z)
{
    cl_int rows=n,err;
    cl_double a=alpha;
    cl_mem v[]={p,q,x,r,d,z};
    size_t global=(size_t)n;
    int i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !isfinite(alpha)) return 0;
    if(!n) return 1;
    for(i=0;i<6;++i) {
        if(!v[i]) return 0;
        for(j=0;j<i;++j) if(v[i]==v[j]) return 0;
    }
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->cg_pair_jacobi) {
        s->cg_pair_jacobi=lis_opencl_optional_kernel(s,"lis_cg_pair_jacobi",&err);
        if(err!=CL_SUCCESS || !s->cg_pair_jacobi) return 0;
    }
    if(s->cl.clSetKernelArg(s->cg_pair_jacobi,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->cg_pair_jacobi,1,sizeof(a),&a)!=CL_SUCCESS) return 0;
    for(i=0;i<6;++i)
        if(s->cl.clSetKernelArg(s->cg_pair_jacobi,(cl_uint)(i+2),sizeof(v[i]),&v[i])!=CL_SUCCESS) return 0;
    return lis_opencl_optional_enqueue(s,s->cg_pair_jacobi,&global,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_bicg_direction(lis_opencl_state *s,int n,
    double beta,double omega,cl_mem r,cl_mem q,cl_mem p)
{
    cl_int rows=n,err;
    cl_double b=beta,w=omega;
    size_t global=(size_t)n;
    if(!s || s->disabled || n<0 || !isfinite(beta) || !isfinite(omega)) return 0;
    if(!n) return 1;
    if(!r || !q || !p || r==q || r==p || q==p || !lis_opencl_state_init(s)) return 0;
    if(!s->bicg_direction) {
        s->bicg_direction=s->cl.clCreateKernel(s->program,"lis_bicg_direction",&err);
        if(err!=CL_SUCCESS || !s->bicg_direction) return 0;
    }
    return s->cl.clSetKernelArg(s->bicg_direction,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,1,sizeof(b),&b)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,2,sizeof(w),&w)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,3,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,4,sizeof(q),&q)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,5,sizeof(p),&p)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->bicg_direction,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Fuse the search-direction update (or first-iteration copy) with Jacobi.
 * First iteration must not read the uninitialized p or q buffers. */
static inline int lis_opencl_bicg_direction_jacobi(lis_opencl_state *s,int n,
    int first,double beta,double omega,cl_mem r,cl_mem q,cl_mem p,cl_mem d,cl_mem z)
{
    cl_int rows=n,initial=first,err;
    cl_double b=beta,w=omega;
    cl_mem v[]={r,q,p,d,z};
    size_t global=(size_t)n;
    int i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || (first!=0 && first!=1) ||
       !isfinite(beta) || !isfinite(omega)) return 0;
    if(!n) return 1;
    for(i=0;i<5;++i) {
        if(!v[i]) return 0;
        for(j=0;j<i;++j) if(v[i]==v[j]) return 0;
    }
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->bicg_direction_jacobi) {
        s->bicg_direction_jacobi=lis_opencl_optional_kernel(s,"lis_bicg_direction_jacobi",&err);
        if(err!=CL_SUCCESS || !s->bicg_direction_jacobi) return 0;
    }
    if(s->cl.clSetKernelArg(s->bicg_direction_jacobi,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->bicg_direction_jacobi,1,sizeof(initial),&initial)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->bicg_direction_jacobi,2,sizeof(b),&b)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->bicg_direction_jacobi,3,sizeof(w),&w)!=CL_SUCCESS) return 0;
    for(i=0;i<5;++i)
        if(s->cl.clSetKernelArg(s->bicg_direction_jacobi,(cl_uint)(i+4),sizeof(v[i]),&v[i])!=CL_SUCCESS) return 0;
    if(lis_opencl_optional_enqueue(s,s->bicg_direction_jacobi,&global,NULL)!=CL_SUCCESS) return 0;
    ++s->bicg_jacobi_calls;
    return 1;
}

/* Probe the optional compiler in an isolated program once per solve.
 * Restrict this first implementation to selected OpenCL C 3.x.
 * Portable DOT and stable hypot NRM2 never depend on this program. */
static inline void lis_opencl_subgroup_disable(lis_opencl_state *s)
{
    if(s->subgroup_dot) s->cl.clReleaseKernel(s->subgroup_dot);
    if(s->subgroup_pair) s->cl.clReleaseKernel(s->subgroup_pair);
    if(s->subgroup_program) s->cl.clReleaseProgram(s->subgroup_program);
    s->subgroup_dot=NULL;s->subgroup_pair=NULL;s->subgroup_program=NULL;
    s->subgroup_dot_local=s->subgroup_pair_local=0;
    s->subgroup_checked=1;
    ++s->subgroup_fallbacks;
}

static inline int lis_opencl_subgroup_init(lis_opencl_state *s)
{
    const char *source=lis_opencl_subgroup_source;
    cl_int err;
    if(!s->subgroup_policy) return 0;
    if(s->subgroup_checked) return s->subgroup_dot_local && s->subgroup_pair_local;
    s->subgroup_checked=1;
    if(s->c_version<300) goto fail;
    s->subgroup_program=s->cl.clCreateProgramWithSource(s->context,1,&source,NULL,&err);
    if(err!=CL_SUCCESS || !s->subgroup_program) goto fail;
    if(s->cl.clBuildProgram(s->subgroup_program,1,&s->device,
                           lis_opencl_build_option(s->c_version),NULL,NULL)!=CL_SUCCESS) goto fail;
    s->subgroup_dot=s->cl.clCreateKernel(s->subgroup_program,"lis_dot_subgroup",&err);
    if(err!=CL_SUCCESS || !s->subgroup_dot) goto fail;
    s->subgroup_pair=s->cl.clCreateKernel(s->subgroup_program,"lis_pair_subgroup",&err);
    if(err!=CL_SUCCESS || !s->subgroup_pair) goto fail;
    s->subgroup_dot_local=lis_opencl_local_width(s,s->subgroup_dot,128,sizeof(cl_double));
    s->subgroup_pair_local=lis_opencl_local_width(s,s->subgroup_pair,128,2*sizeof(cl_double));
    if(!s->subgroup_dot_local || !s->subgroup_pair_local) goto fail;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: optional subgroup reductions enabled\n");
    return 1;
fail:
    lis_opencl_subgroup_disable(s);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: subgroup reductions unavailable; using portable\n");
    return 0;
}

static inline int lis_opencl_reduction_init(lis_opencl_state *s)
{
    cl_int err;
    if(s->reduction_local) return 1;
    if(!s->vec_reduce) {
        s->vec_reduce=s->cl.clCreateKernel(s->program,"lis_vec_reduce",&err);
        if(err!=CL_SUCCESS || !s->vec_reduce) return 0;
    }
    if(!s->vec_reduce_wide) {
        s->vec_reduce_wide=s->cl.clCreateKernel(s->program,"lis_vec_reduce_wide",&err);
        if(err!=CL_SUCCESS || !s->vec_reduce_wide) return 0;
    }
    s->reduction_wide_local=lis_opencl_local_width(s,s->vec_reduce_wide,128,sizeof(cl_double));
    if(!s->reduction_wide_local) return 0;
    s->reduction_local=lis_opencl_local_width(s,s->vec_reduce,128,sizeof(cl_double));
    return s->reduction_local!=0;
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

/* Private experimental block-vector primitives. Caller owns valid
 * same-context row-major buffers and their extents. Gram publication is
 * transactional; failed update candidates must not be used by a solver. */
static inline int lis_opencl_block_shape(int n,int k)
{
    return n>0 && k>=2 && k<=32 &&
        (uint64_t)n*k*sizeof(double)<=UINT64_C(256)*1024*1024;
}

/* Only schedule a physical certificate; recursive convergence is never
 * sufficient for publishing a device iterate. After a failed certificate,
 * use a conservative trigger and always check the last available iterate. */
static inline int lis_opencl_block_cg_checkpoint(int k,const double *gram,
    const double *bn,double tol,int retrying,int last)
{
    int j,ready=1;
    double rel,target=retrying?tol*.5:tol;
    if(k<1 || k>32 || !gram || !bn || !isfinite(tol) || tol<=0.)return -1;
    for(j=0;j<k;++j){
        if(!isfinite(gram[j*k+j]) || gram[j*k+j]<0. ||
           !isfinite(bn[j]) || bn[j]<0.)return -1;
        rel=sqrt(gram[j*k+j]);
        if(bn[j]>0.)rel/=bn[j];
        if(!isfinite(rel))return -1;
        if(rel>target)ready=0;
    }
    return last || ready;
}

static inline int lis_opencl_block_gram(lis_opencl_state *s,int n,int k,
    cl_mem u,cl_mem v,double *gram)
{
    cl_kernel kernel=NULL;
    cl_int err,status;
    cl_event event=NULL;
    size_t local,global,pairs,bytes,i;
    double candidate[32*32];
    int ok=0;
    if(!s || s->disabled || !u || !v || !gram || !s->queue ||
       !lis_opencl_block_shape(n,k) ||
       u==s->reduction[0] || u==s->reduction[1] ||
       v==s->reduction[0] || v==s->reduction[1])return 0;
    pairs=(size_t)k*k;bytes=pairs*sizeof(double);
    kernel=lis_opencl_optional_kernel(s,"lis_block_gram",&err);
    if(!kernel || err!=CL_SUCCESS)goto done;
    local=lis_opencl_local_width(s,kernel,128,sizeof(cl_double));
    if(!local || (local&(local-1)) || !lis_opencl_reduction_reserve(s,pairs))goto done;
    global=pairs*local;
    if(s->cl.clSetKernelArg(kernel,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,1,sizeof(cl_int),&k)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,2,sizeof(cl_mem),&u)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,3,sizeof(cl_mem),&v)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,4,sizeof(cl_mem),&s->reduction[0])!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,5,local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
       s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,&local,0,NULL,&event)!=CL_SUCCESS || !event ||
       s->cl.clEnqueueReadBuffer(s->queue,s->reduction[0],CL_TRUE,0,bytes,candidate,1,&event,NULL)!=CL_SUCCESS ||
       s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)!=CL_SUCCESS ||
       status!=CL_COMPLETE)goto done;
    for(i=0;i<pairs;++i)if(!isfinite(candidate[i]))goto done;
    ok=1;
done:
    if(event && s->cl.clReleaseEvent(event)!=CL_SUCCESS)ok=0;
    if(kernel && s->cl.clReleaseKernel(kernel)!=CL_SUCCESS)ok=0;
    if(ok)memcpy(gram,candidate,bytes);
    return ok;
}

static inline int lis_opencl_block_axpy(lis_opencl_state *s,int n,int k,double alpha,
    cl_mem base,cl_mem u,cl_mem coeff,cl_mem out,cl_event *event)
{
    cl_kernel kernel=NULL;
    cl_int err;
    size_t global;
    int ok=0;
    if(!s || s->disabled || !s->queue || !lis_opencl_block_shape(n,k) ||
       !isfinite(alpha) || !base || !u || !coeff || !out || out==u ||
       coeff==base || coeff==u || coeff==out || !event || *event)return 0;
    global=(size_t)n*k;
    kernel=lis_opencl_optional_kernel(s,"lis_block_axpy",&err);
    if(!kernel || err!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(kernel,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,1,sizeof(cl_int),&k)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,2,sizeof(cl_double),&alpha)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,3,sizeof(cl_mem),&base)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,4,sizeof(cl_mem),&u)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,5,sizeof(cl_mem),&coeff)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,6,sizeof(cl_mem),&out)!=CL_SUCCESS ||
       s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,NULL,0,NULL,event)!=CL_SUCCESS ||
       !*event)goto done;
    ok=1;
done:
    if(kernel && s->cl.clReleaseKernel(kernel)!=CL_SUCCESS)ok=0;
    return ok;
}

/* No enqueue here: failures can safely disable an optimization before a
 * trial changes its recurrence. Reserve scratch before the first iteration. */
static inline int lis_opencl_optional_prepare(lis_opencl_state *s,cl_kernel *kernel,
    const char *name,size_t *local,size_t cap,size_t components,int n,size_t batches)
{
    cl_int err;
    size_t groups;
    if(!*kernel) *kernel=lis_opencl_optional_kernel(s,name,&err);
    if(!*kernel) return 0;
    if(!local) return 1;
    if(!*local) *local=lis_opencl_local_width(s,*kernel,cap,components*sizeof(cl_double));
    if(!*local || n<=0 || !components || !batches) return 0;
    groups=((size_t)n+2*(*local)-1)/(2*(*local));
    if(groups>(size_t)-1/components || groups*components>(size_t)-1/batches) return 0;
    return lis_opencl_reduction_reserve(s,groups*components*batches);
}

/* Entries per work-item in each pass. WIDE must match LIS_REDUCE_PER_ITEM in
 * lis_opencl_kernels.h. Short vectors keep the two-entry tree: on a Quadro
 * K1100M the wide kernel was slower at 10k entries and faster from 90k. */
#define LIS_OPENCL_REDUCE_PER_ITEM 2
#define LIS_OPENCL_REDUCE_WIDE_PER_ITEM 32
#define LIS_OPENCL_REDUCE_WIDE_MIN 32768

/* Every reduction pass is queued on GPU; only one scalar is read to host. */
static inline int lis_opencl_vec_reduce_impl(lis_opencl_state *s,int n,int norm,
    cl_mem x,cl_mem y,double *result,cl_kernel kernel,size_t local,size_t per_item)
{
    cl_int count, mode;
    cl_double scalar;
    cl_mem inx = x, iny = y, out;
    size_t groups, global, block;
    int slot = 0;
    if (!s || s->disabled || n < 0 || !result || (norm != 0 && norm != 1))
        return 0;
    if (!n) { *result = 0.0; return 1; }
    if (!x || !y || !kernel || !local || !per_item) return 0;
    block = per_item * local;
    groups = ((size_t)n + block - 1) / block;
    if (!lis_opencl_reduction_reserve(s, groups)) return 0;
    count = (cl_int)n;
    mode = (cl_int)norm;
    for (;;) {
        out = s->reduction[slot];
        global = groups * local;
        if (s->cl.clSetKernelArg(kernel, 0, sizeof(count), &count) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 1, sizeof(mode), &mode) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 2, sizeof(inx), &inx) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 3, sizeof(iny), &iny) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 4, sizeof(out), &out) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 5, local * sizeof(cl_double), NULL) != CL_SUCCESS ||
            s->cl.clEnqueueNDRangeKernel(s->queue, kernel, 1, NULL,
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

static inline int lis_opencl_vec_reduce(lis_opencl_state *s,int n,int norm,
    cl_mem x,cl_mem y,double *result)
{
    if(!s || s->disabled || n<0 || !result || (norm!=0 && norm!=1)) return 0;
    if(!n) { *result=0; return 1; }
    if(!x || !y || !lis_opencl_state_init(s)) return 0;
    /* NRM2 stays on the overflow-safe hypot tree. */
    if(!norm && lis_opencl_subgroup_init(s)) {
        if(lis_opencl_vec_reduce_impl(s,n,norm,x,y,result,s->subgroup_dot,s->subgroup_dot_local,
                                      LIS_OPENCL_REDUCE_PER_ITEM)) {
            ++s->subgroup_dot_calls;return 1;
        }
        /* Only scratch has been written; restart with original input. */
        lis_opencl_subgroup_disable(s);
    }
    if(!lis_opencl_reduction_init(s)) return 0;
    if(n>=LIS_OPENCL_REDUCE_WIDE_MIN)
        return lis_opencl_vec_reduce_impl(s,n,norm,x,y,result,s->vec_reduce_wide,
                   s->reduction_wide_local,LIS_OPENCL_REDUCE_WIDE_PER_ITEM);
    return lis_opencl_vec_reduce_impl(s,n,norm,x,y,result,s->vec_reduce,
               s->reduction_local,LIS_OPENCL_REDUCE_PER_ITEM);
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
/* Fused update and norm. After enqueueing an update, any failure must
 * reject the enclosing transactional trial; never replay the update. */
static inline int lis_opencl_vec_axpy_norm(lis_opencl_state *s,int n,double alpha,
    cl_mem x,cl_mem y,double *norm)
{
    cl_int count=n,err;
    cl_double a=alpha,scalar;
    cl_mem out;
    size_t local,block,groups,global;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !norm || !isfinite(alpha)) return 0;
    if(!n) { *norm=0; return 1; }
    if(!x || !y || x==y || !lis_opencl_state_init(s) ||
       !lis_opencl_reduction_init(s)) return 0;
    if(!s->axpy_norm) {
        s->axpy_norm=lis_opencl_optional_kernel(s,"lis_axpy_norm",&err);
        if(err!=CL_SUCCESS || !s->axpy_norm) return 0;
    }
    if(!s->axpy_norm_local)
        s->axpy_norm_local=lis_opencl_local_width(s,s->axpy_norm,s->reduction_local,sizeof(cl_double));
    local=s->axpy_norm_local;
    if(!local) return 0;
    block=2*local; groups=((size_t)n+block-1)/block; global=groups*local;
    if(!lis_opencl_reduction_reserve(s,groups)) return 0;
    /* Existing reduction starts in slot zero, so first pass writes slot one. */
    out=s->reduction[1];
    if(s->cl.clSetKernelArg(s->axpy_norm,0,sizeof(count),&count)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,1,sizeof(a),&a)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,2,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,3,sizeof(y),&y)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,4,sizeof(out),&out)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,5,local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
       lis_opencl_optional_enqueue(s,s->axpy_norm,&global,&local)!=CL_SUCCESS) return 0;
    if(groups==1) {
        if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),&scalar,0,NULL,NULL)!=CL_SUCCESS) return 0;
        *norm=scalar;
    } else if(!lis_opencl_vec_reduce_impl(s,(int)groups,1,out,out,norm,
                                          s->vec_reduce,s->reduction_local,
                                          LIS_OPENCL_REDUCE_PER_ITEM)) return 0;
    ++s->axpy_norm_calls;
    return 1;
}

/* Two or four components, one device traversal and one blocking read. */
static inline int lis_opencl_vec_pair_reduce_impl(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_mem z,cl_double *scalar,cl_kernel kernel,size_t local,size_t components)
{
    cl_int count,partial=0;
    cl_mem in,out;
    size_t block,groups,global;
    int slot=0;
    if(!s || s->disabled || n<=0 || !scalar || (components!=2 && components!=4)) return 0;
    if(!x || !y || !z || !kernel || !local) return 0;
    block=2*local;
    groups=((size_t)n+block-1)/block;
    if(groups>(size_t)-1/components || !lis_opencl_reduction_reserve(s,components*groups)) return 0;
    count=(cl_int)n;
    in=s->reduction[1];
    for(;;) {
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(kernel,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,1,sizeof(partial),&partial)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,2,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,3,sizeof(y),&y)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,4,sizeof(z),&z)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,5,sizeof(in),&in)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,6,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,7,components*local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,kernel,&global,&local)!=CL_SUCCESS)
            return 0;
        if(groups==1) break;
        count=(cl_int)groups;groups=(groups+block-1)/block;
        in=out;partial=1;slot=1-slot;
    }
    return s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,components*sizeof(*scalar),
                                      scalar,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_vec_dot_pair_impl(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_mem z,double *first,double *second,cl_kernel kernel,size_t local)
{
    cl_double scalar[2];
    if(!s || s->disabled || n<0 || !first || !second || first==second) return 0;
    if(!n) { *first=*second=0; return 1; }
    if(!lis_opencl_vec_pair_reduce_impl(s,n,x,y,z,scalar,kernel,local,2)) return 0;
    *first=scalar[0];*second=scalar[1];
    return 1;
}

static inline int lis_opencl_vec_dot_pair(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_mem z,double *first,double *second)
{
    cl_int err;
    if(!s || s->disabled || n<0 || !first || !second || first==second) return 0;
    if(!n) { *first=*second=0; return 1; }
    if(!x || !y || !z || !lis_opencl_state_init(s)) return 0;
    if(lis_opencl_subgroup_init(s)) {
        if(lis_opencl_vec_dot_pair_impl(s,n,x,y,z,first,second,s->subgroup_pair,s->subgroup_pair_local)) {
            ++s->subgroup_pair_calls;++s->dot_pair_calls;return 1;
        }
        lis_opencl_subgroup_disable(s);
    }
    if(!s->dot_pair) {
        s->dot_pair=s->cl.clCreateKernel(s->program,"lis_dot_pair",&err);
        if(err!=CL_SUCCESS || !s->dot_pair) return 0;
    }
    if(!s->dot_pair_local)
        s->dot_pair_local=lis_opencl_local_width(s,s->dot_pair,128,2*sizeof(cl_double));
    if(!lis_opencl_vec_dot_pair_impl(s,n,x,y,z,first,second,s->dot_pair,s->dot_pair_local)) return 0;
    ++s->dot_pair_calls;return 1;
}

