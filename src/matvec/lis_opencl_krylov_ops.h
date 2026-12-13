/* Fused SpMV/reductions, tuning, deadlines and constant buffers.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Fused scalar SpMV + DOT, with a scratch-only reduction tree.
 * On failure the enclosing transactional CG trial is abandoned. */
static inline int lis_opencl_cg_spmv_dot(lis_opencl_state *s,int n,
    cl_mem p,cl_mem q,double *result)
{
    cl_int err,count=n,partial=0;
    cl_double scalar;
    cl_mem in,out;
    size_t local,block,groups,global;
    int i,slot=0;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || !p || !q || p==q || !result ||
       !s->kernel || !s->queue || !lis_opencl_spmv_allows_fusion(s,n) ||
       (size_t)n>=(size_t)-1/sizeof(cl_int) ||
       s->sizes[0]!=((size_t)n+1)*sizeof(cl_int)) return 0;
    for(i=0;i<3;++i) if(!s->buffers[i] || !s->valid[i]) return 0;
    if(!s->cg_spmv_dot) {
        s->cg_spmv_dot=lis_opencl_optional_kernel(s,"lis_cg_spmv_dot",&err);
        if(err!=CL_SUCCESS || !s->cg_spmv_dot) return 0;
    }
    if(!s->cg_spmv_dot_local)
        s->cg_spmv_dot_local=lis_opencl_local_width(s,s->cg_spmv_dot,128,sizeof(cl_double));
    local=s->cg_spmv_dot_local;
    if(!local) return 0;
    block=2*local;
    groups=((size_t)n+block-1)/block;
    if(!lis_opencl_reduction_reserve(s,groups)) return 0;
    in=s->reduction[1];
    for(;;) {
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(s->cg_spmv_dot,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,1,sizeof(partial),&partial)!=CL_SUCCESS) return 0;
        for(i=0;i<3;++i)
            if(s->cl.clSetKernelArg(s->cg_spmv_dot,(cl_uint)(i+2),sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS) return 0;
        if(s->cl.clSetKernelArg(s->cg_spmv_dot,5,sizeof(p),&p)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,6,sizeof(q),&q)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,7,sizeof(in),&in)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,8,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,9,local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,s->cg_spmv_dot,&global,&local)!=CL_SUCCESS) return 0;
        if(groups==1) break;
        count=(cl_int)groups;groups=(groups+block-1)/block;
        in=out;partial=1;slot=1-slot;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),&scalar,0,NULL,NULL)!=CL_SUCCESS) return 0;
    *result=scalar;
    ++s->spmv_scalar_calls;
    return 1;
}

/* Scalar SpMV with a distinct left vector. In the alpha step no squared
 * norm is needed; in the omega step both ordinary DOTs are reduced.
 * As in the separate DOT path, nonfinite results are rejected by the solver.
 * The caller owns distinct vectors and discards a failed transactional trial. */
static inline int lis_opencl_bicg_spmv_dots(lis_opencl_state *s,int n,int omega_step,
    cl_mem x,cl_mem left,cl_mem y,double *first,double *second)
{
    cl_int err,count=n,partial=0,mode=omega_step;
    cl_double scalar[2];
    cl_mem in,out,kargs[3]={x,left,y};
    size_t local,block,groups,global;
    int i,slot=0;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || (omega_step!=0 && omega_step!=1) ||
       !x || !left || !y || x==y || left==y || !first || !second || first==second ||
       !s->kernel || !s->queue || !lis_opencl_spmv_allows_fusion(s,n) ||
       (size_t)n>=(size_t)-1/sizeof(cl_int) ||
       s->sizes[0]!=((size_t)n+1)*sizeof(cl_int)) return 0;
    for(i=0;i<3;++i) if(!s->buffers[i] || !s->valid[i]) return 0;
    if(!s->bicg_spmv_dots) {
        s->bicg_spmv_dots=lis_opencl_optional_kernel(s,"lis_bicg_spmv_dots",&err);
        if(err!=CL_SUCCESS || !s->bicg_spmv_dots) return 0;
    }
    if(!s->bicg_spmv_dots_local)
        s->bicg_spmv_dots_local=lis_opencl_local_width(s,s->bicg_spmv_dots,128,2*sizeof(cl_double));
    local=s->bicg_spmv_dots_local;
    if(!local) return 0;
    block=2*local;
    groups=((size_t)n+block-1)/block;
    if(groups>(size_t)-1/2 || !lis_opencl_reduction_reserve(s,2*groups)) return 0;
    in=s->reduction[1];
    for(;;) {
        cl_kernel k=s->bicg_spmv_dots;
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(k,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(partial),&partial)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(mode),&mode)!=CL_SUCCESS) return 0;
        for(i=0;i<3;++i)
            if(s->cl.clSetKernelArg(k,(cl_uint)(i+3),sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,(cl_uint)(i+6),sizeof(cl_mem),&kargs[i])!=CL_SUCCESS) return 0;
        if(s->cl.clSetKernelArg(k,9,sizeof(in),&in)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,10,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,11,2*local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,k,&global,&local)!=CL_SUCCESS) return 0;
        if(groups==1) break;
        count=(cl_int)groups;groups=(groups+block-1)/block;
        in=out;partial=1;slot=1-slot;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),scalar,0,NULL,NULL)!=CL_SUCCESS) return 0;
    *first=scalar[0];*second=scalar[1];
    ++s->spmv_scalar_calls;++s->bicg_spmv_dots_calls;
    return 1;
}

/* Optional CG-only, solve-local tuning of the complete p^T A p path.
 * No vendor IDs, profiling queue, persistent cache or extra vector allocation.
 * Every probe reads the same p, overwrites only q and reduction scratch,
 * and completes via the usual blocking scalar read. */
static inline double lis_opencl_spmv_tune_now(void)
{
#ifdef _WIN32
    LARGE_INTEGER counter,frequency;
    if(!QueryPerformanceFrequency(&frequency) || frequency.QuadPart<=0 ||
       !QueryPerformanceCounter(&counter)) return -1;
    return (double)counter.QuadPart/(double)frequency.QuadPart;
#else
    struct timespec ts;
#ifdef CLOCK_MONOTONIC
    if(clock_gettime(CLOCK_MONOTONIC,&ts)!=0) return -1;
#else
    if(timespec_get(&ts,TIME_UTC)!=TIME_UTC) return -1;
#endif
    return (double)ts.tv_sec+1e-9*(double)ts.tv_nsec;
#endif
}

/* A time budget is opt-in. Invalid values fail closed; zero preserves the
 * existing iteration budget. A blocking driver call cannot be preempted. */
static inline double lis_opencl_trial_deadline(const char *policy,double now)
{
    char *end;
    double seconds;
    if(!policy) return 0;
    errno=0;seconds=strtod(policy,&end);
    if(end==policy || *end || errno || !isfinite(seconds) || seconds<0) return -1;
    if(seconds==0) return 0;
    if(now<0 || !isfinite(now) || !isfinite(now+seconds)) return -1;
    return now+seconds;
}

static inline int lis_opencl_trial_expired(double deadline)
{
    double now;
    if(deadline<0) return 1;
    if(deadline==0) return 0;
    now=lis_opencl_spmv_tune_now();
    if(now>=0 && now<deadline) return 0;
    if(lis_opencl_verbose()) {
        fprintf(stderr,"LIS OpenCL: trial time budget exhausted; rejecting candidate\n");
        fflush(stderr);
    }
    return 1;
}

/* Modes: 0 scalar+DOT, 1 group+DOT, 2 fused scalar+DOT, 3 vector+DOT.
 * Keep the heuristic unless a measured candidate is at least 5% faster.
 * Invalid measurements cannot win. */
static inline int lis_opencl_spmv_tune_choice(const double t[4],int baseline)
{
    int i,best=baseline;
    if(baseline<0 || baseline>3) return 0;
    if(!(t[baseline]>0) || !isfinite(t[baseline])) return baseline;
    for(i=0;i<4;++i)
        if(t[i]>0 && isfinite(t[i]) && t[i]<t[best]) best=i;
    return t[best]<0.95*t[baseline]?best:baseline;
}

static inline double lis_opencl_spmv_tune_median(double a,double b,double c)
{
    if(!(a>0) || !(b>0) || !(c>0) ||
       !isfinite(a) || !isfinite(b) || !isfinite(c)) return -1;
    if(a>b) { double t=a;a=b;b=t; }
    if(b>c) { double t=b;b=c;c=t; }
    return a>b?a:b;
}

/* Both pilot proxies now measure the same operations. A factor-of-two
 * margin is deliberately conservative; omitted Krylov work and differing
 * convergence may still change the preferred device. */
static inline int lis_opencl_ilu_cpu_choice(double cpu,double gpu)
{
    return isfinite(cpu) && isfinite(gpu) && cpu>0 && gpu>0 && gpu/cpu>2.0;
}

static inline int lis_opencl_spmv_tune_probe(lis_opencl_state *s,int n,
    cl_mem p,cl_mem q,int mode,double *pq)
{
    s->spmv_policy=mode==1?1:mode==3?3:0;
    if(mode==2) return lis_opencl_cg_spmv_dot(s,n,p,q,pq);
    return lis_opencl_spmv_device(s,n,p,q) && lis_opencl_vec_dot(s,n,p,q,pq);
}

static inline int lis_opencl_cg_spmv_tune(lis_opencl_state *s,int n,
    cl_mem p,cl_mem q,int allow_fused,int *chosen)
{
    int previous=s->spmv_policy,baseline,mode,round,j,ok=0,probes=0;
    int requested_fused=allow_fused;
    int available[4]={1,0,allow_fused,0};
    double samples[4][3]={{-1,-1,-1},{-1,-1,-1},{-1,-1,-1},{-1,-1,-1}};
    double med[4],pq,start,end,total_start,total_end,deadline;
    size_t scalar=s->spmv_scalar_calls,group=s->spmv_group_calls,vector=s->spmv_vector_calls;
    const char *cache=getenv("LIS_OPENCL_TUNE_CACHE");
    if(!cache && lis_opencl_performance_auto())cache="structure";
    size_t subgroup=s->subgroup_dot_calls;
    if(s->tune_cached && s->tune_cached_n==n && s->tune_cached_uploads==s->matrix_uploads &&
       s->tune_cached_fused==allow_fused) {
        *chosen=s->tune_cached_mode;
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: CG SpMV tune cached selected=%d\n",*chosen);
        return 1;
    }
    total_start=lis_opencl_spmv_tune_now();
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_CG_SPMV_TUNE_MAX_SECONDS"),total_start);
    if(allow_fused && !lis_opencl_optional_prepare(s,&s->cg_spmv_dot,"lis_cg_spmv_dot",
            &s->cg_spmv_dot_local,128,1,n,1)) available[2]=allow_fused=0;
    available[1]=lis_opencl_spmv_group_init(s) && (size_t)n<=(size_t)-1/s->spmv_local;
    baseline=available[1] && lis_opencl_spmv_wants_group(s,n)?1:(allow_fused?2:0);
    *chosen=baseline;
    /* Do not pay for a full group-per-row probe when most nonempty rows
     * are very short relative to that device's chosen group width.
     * Never prune the existing baseline. */
    if(available[1] && baseline!=1 &&
       lis_opencl_spmv_vector_width((const int *)s->shadow[0],n,s->spmv_local)<s->spmv_local/4)
        available[1]=0;
    /* Prune a one-lane vector candidate and the equivalent
     * group-per-row geometry. */
    if(deadline>=0 && (deadline==0 || lis_opencl_spmv_tune_now()<deadline) &&
       lis_opencl_spmv_vector_init(s,n) && s->spmv_vector_lanes<s->spmv_vector_local &&
       (size_t)n<=(SIZE_MAX-(s->spmv_vector_local-1))/s->spmv_vector_lanes)
        available[3]=1;
    if(lis_opencl_tune_snapshot_match(s,requested_fused,lis_opencl_tune_key_mode(cache)) &&
       s->prior_tune.mode>=0 && s->prior_tune.mode<4 && available[s->prior_tune.mode]) {
        *chosen=s->prior_tune.mode;
        s->tune_cached=1;s->tune_cached_n=n;s->tune_cached_uploads=s->matrix_uploads;
        s->tune_cached_fused=requested_fused;s->tune_cached_mode=*chosen;
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: CG SpMV tune reused selected=%d\n",*chosen);
        ok=1;goto done;
    }
    if(total_start<0 || deadline<0) { ok=1;goto done; }
    /* Warm each available path once; rotate the order for three samples.
     * Budget checked between complete probes; incomplete candidates cannot win. */
    for(round=-1;round<3;++round) {
        for(j=0;j<4;++j) {
            mode=(j+(round<0?0:round))%4;
            if(!available[mode]) continue;
            start=lis_opencl_spmv_tune_now();
            if(deadline>0 && (start<0 || start>=deadline)) goto measured;
            if(!lis_opencl_spmv_tune_probe(s,n,p,q,mode,&pq)) {
                if(mode!=2 || !lis_opencl_optional_fallback(s,"CG SpMV tuning candidate")) goto done;
                available[2]=0;
                samples[2][0]=samples[2][1]=samples[2][2]=-1;
                if(baseline==2) { baseline=0;*chosen=0; }
                continue;
            }
            end=lis_opencl_spmv_tune_now();
            ++probes;
            if(!isfinite(pq) || pq<=0) goto done;
            if(round>=0 && start>=0 && end>start) samples[mode][round]=end-start;
        }
    }
measured:
    for(mode=0;mode<4;++mode)
        med[mode]=lis_opencl_spmv_tune_median(samples[mode][0],samples[mode][1],samples[mode][2]);
    *chosen=lis_opencl_spmv_tune_choice(med,baseline);
    total_end=lis_opencl_spmv_tune_now();
    if(med[baseline]>0 && isfinite(med[baseline])) {
        s->tune_cached=1;s->tune_cached_n=n;s->tune_cached_uploads=s->matrix_uploads;
        s->tune_cached_fused=requested_fused;s->tune_cached_mode=*chosen;
    }
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG SpMV tune baseline=%d selected=%d probes=%d scalar_s=%.9g group_s=%.9g fused_s=%.9g vector_s=%.9g overhead_s=%.9g\n",
            baseline,*chosen,probes,med[0],med[1],med[2],med[3],total_end>=total_start?total_end-total_start:-1.0);
    ok=1;
done:
    /* Solver counters count real iterations, not the tuning probes. */
    s->spmv_policy=previous;
    s->spmv_scalar_calls=scalar;s->spmv_group_calls=group;s->spmv_vector_calls=vector;
    s->subgroup_dot_calls=subgroup;
    return ok;
}

/* Opt-in scaled reduction for fused DOT/NRM2 paths. */
static inline int lis_opencl_vec_dot_norm_scaled(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,double *dot,double *norm)
{
    cl_int err;
    cl_double scalar[4];
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !dot || !norm || dot==norm) return 0;
    if(!n) { *dot=*norm=0; return 1; }
    if(!x || !y || !lis_opencl_state_init(s)) return 0;
    if(!s->dot_norm_scaled) {
        s->dot_norm_scaled=lis_opencl_optional_kernel(s,"lis_dot_norm_scaled",&err);
        if(err!=CL_SUCCESS || !s->dot_norm_scaled) return 0;
    }
    if(!s->dot_norm_scaled_local)
        s->dot_norm_scaled_local=lis_opencl_local_width(s,s->dot_norm_scaled,128,4*sizeof(cl_double));
    if(!lis_opencl_vec_pair_reduce_impl(s,n,x,y,x,scalar,s->dot_norm_scaled,
                                        s->dot_norm_scaled_local,4)) return 0;
    *dot=scalar[0];
    *norm=scalar[1]*sqrt(scalar[2]);
    ++s->dot_norm_scaled_calls;
    return 1;
}

/* The default remains the scale-safe hypot tree. */
static inline int lis_opencl_vec_dot_norm(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,double *dot,double *norm)
{
    cl_int err;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !dot || !norm || dot==norm) return 0;
    if(!n) { *dot=*norm=0; return 1; }
    if(!x || !y || !lis_opencl_state_init(s)) return 0;
    if(!s->dot_norm) {
        s->dot_norm=lis_opencl_optional_kernel(s,"lis_dot_norm",&err);
        if(err!=CL_SUCCESS || !s->dot_norm) return 0;
    }
    if(!s->dot_norm_local)
        s->dot_norm_local=lis_opencl_local_width(s,s->dot_norm,128,2*sizeof(cl_double));
    return lis_opencl_vec_dot_pair_impl(s,n,x,y,x,dot,norm,s->dot_norm,s->dot_norm_local);
}

static inline cl_mem lis_opencl_const_buffer(lis_opencl_state *s,
                                              size_t bytes,const void *data)
{
    cl_int err;
    cl_mem b=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                                  bytes,(void *)data,&err);
    if(err==CL_SUCCESS && b) return b;
    if(b) s->cl.clReleaseMemObject(b);
    return NULL;
}

