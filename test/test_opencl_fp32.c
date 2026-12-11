/* FP32 discovery, exact cache, conversion and failure-atomic output. */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#include "../src/matvec/lis_opencl_fp32_backend.h"
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e); rc=1; goto done; } } while(0)


/* No runtime required: verify a single blocking read consumes the event,
 * rejects failed/incomplete commands and does not publish a failed scalar. */
static int mock_read_mode,mock_status,mock_reads,mock_releases,mock_deps;
static int mock_event_token;
static cl_int CL_API_CALL mock_scalar_read(cl_command_queue q,cl_mem b,cl_bool blocking,
    size_t off,size_t bytes,void *dst,cl_uint count,const cl_event *wait,cl_event *event)
{
    (void)q;(void)b;(void)event;
    ++mock_reads;mock_deps=(int)count;
    if(blocking!=CL_TRUE || off || bytes!=sizeof(cl_float) ||
       (count?(!wait || count!=1 || *wait!=(cl_event)&mock_event_token):wait!=NULL))
        return CL_INVALID_VALUE;
    if(mock_read_mode==1)return CL_EXEC_STATUS_ERROR_FOR_EVENTS_IN_WAIT_LIST;
    *(cl_float *)dst=mock_read_mode==2?INFINITY:7.0f;
    return CL_SUCCESS;
}
static cl_int CL_API_CALL mock_scalar_status(cl_event event,cl_event_info key,
    size_t bytes,void *dst,size_t *written)
{
    (void)written;
    if(event!=(cl_event)&mock_event_token || key!=CL_EVENT_COMMAND_EXECUTION_STATUS ||
       bytes!=sizeof(cl_int))return CL_INVALID_VALUE;
    *(cl_int *)dst=mock_status;return CL_SUCCESS;
}
static cl_int CL_API_CALL mock_scalar_release(cl_event event)
{
    if(event!=(cl_event)&mock_event_token)return CL_INVALID_EVENT;
    ++mock_releases;return CL_SUCCESS;
}
static int test_fp32_read_dependency(void)
{
    lis_opencl_state s={0};cl_float out;int rc=0,i;
    s.cl.clEnqueueReadBuffer=mock_scalar_read;
    s.cl.clGetEventInfo=mock_scalar_status;
    s.cl.clReleaseEvent=mock_scalar_release;
    /* Deliberately leave clWaitForEvents NULL: no standalone wait is allowed. */
    for(i=0;i<5;++i){
        mock_reads=mock_releases=mock_deps=0;
        mock_read_mode=i==1?1:i==4?2:0;
        mock_status=i==2?-1:i==3?CL_RUNNING:CL_COMPLETE;
        out=123.0f;
        CHECK(lis_fp32_read_reduction(&s,NULL,(cl_event)&mock_event_token,&out)==(i==0));
        CHECK(mock_reads==1 && mock_deps==1 && mock_releases==1);
        CHECK(out==(i==0?7.0f:123.0f));
    }
    mock_read_mode=mock_reads=mock_releases=mock_deps=0;out=123.0f;
    CHECK(lis_fp32_read_reduction(&s,NULL,NULL,&out) && out==7.0f);
    CHECK(mock_reads==1 && mock_deps==0 && mock_releases==0);
    puts("PASS: FP32 reduction read dependency, event lifetime and failure atomicity");
done:
    return !rc;
}

static clGetDeviceInfo_t *real_info;
static unsigned double_queries;
static cl_int CL_API_CALL single_only_info(cl_device_id dev,cl_device_info key,
    size_t size,void *value,size_t *written)
{
    if(key==CL_DEVICE_DOUBLE_FP_CONFIG) {
        cl_device_fp_config none=0;
        ++double_queries;
        if(written) *written=sizeof(none);
        if(value) {
            if(size<sizeof(none)) return CL_INVALID_VALUE;
            memcpy(value,&none,sizeof(none));
        }
        return CL_SUCCESS;
    }
    return real_info(dev,key,size,value,written);
}


/* Odd vector length forces multiple reduction passes for every legal
 * workgroup width. Compare against independent double host references. */
static int test_fp32_vectors(lis_opencl_fp32_state *f)
{
    enum { N=1031 };
    float x[N],y[N],d[N],out[N];
    lis_opencl_state *s=&f->inner;
    cl_mem a=NULL,b=NULL,c=NULL;
    cl_int err;
    double dot=0,norm=0,result=0,expected;
    size_t bytes=sizeof(x);
    int i,rc=0;
    for(i=0;i<N;++i) {
        x[i]=(float)((i%17)-8)*0.25f;
        d[i]=(i%2)?0.5f:2.0f;
        y[i]=0;
    }
    a=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,x,&err);
    CHECK(err==CL_SUCCESS && a);
    b=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,y,&err);
    CHECK(err==CL_SUCCESS && b);
    c=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,d,&err);
    CHECK(err==CL_SUCCESS && c);
    CHECK(lis_opencl_fp32_copy(f,N,a,b));
    CHECK(lis_fp32_xpay(f,N,0.5,a,b));
    for(i=0;i<N;++i) {
        expected=1.5*(double)x[i];
        dot+=(double)x[i]*expected;
        norm=hypot(norm,expected);
    }
    CHECK(lis_opencl_fp32_dot(f,N,a,b,&result) && fabs(result-dot)<=1e-5*fabs(dot));
    CHECK(lis_opencl_fp32_nrm2(f,N,b,&result) && fabs(result-norm)<=1e-5*norm);
    CHECK(lis_opencl_fp32_nrm2(f,N,b,&result) && fabs(result-norm)<=1e-5*norm);
    if(s->command_ready)CHECK(s->command_records>0 && s->command_replays>s->command_records);
    CHECK(s->reduction_local>0 && s->reduction_bytes>=
          ((N+2*s->reduction_local-1)/(2*s->reduction_local))*sizeof(float));
    CHECK(lis_opencl_fp32_apply_diag(f,N,c,b,b));
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,b,CL_TRUE,0,bytes,out,0,NULL,NULL)==CL_SUCCESS);
    for(i=0;i<N;++i) CHECK(out[i]==1.5f*x[i]*d[i]);
    CHECK(lis_opencl_fp32_apply_diag(f,N,NULL,a,b));
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,b,CL_TRUE,0,bytes,out,0,NULL,NULL)==CL_SUCCESS);
    for(i=0;i<N;++i) CHECK(out[i]==x[i]);
    CHECK(!lis_opencl_fp32_scale(f,N,DBL_MAX,b));
    CHECK(!lis_opencl_fp32_axpy(f,N,DBL_MIN,a,b));
    CHECK(lis_opencl_fp32_dot(f,0,NULL,NULL,&result) && result==0);
    CHECK(lis_opencl_fp32_nrm2(f,0,NULL,&result) && result==0);
    CHECK(!lis_opencl_fp32_dot(f,-1,a,b,&result));
    /* Stable hypot: neither overflow nor underflow from squaring. */
    for(i=0;i<N;++i) x[i]=1e30f;
    CHECK(s->cl.clEnqueueWriteBuffer(s->queue,a,CL_TRUE,0,bytes,x,0,NULL,NULL)==CL_SUCCESS);
    expected=sqrt((double)N)*(double)x[0];
    CHECK(lis_opencl_fp32_nrm2(f,N,a,&result) && fabs(result-expected)<=1e-5*expected);
    result=123;
    CHECK(!lis_opencl_fp32_dot(f,N,a,a,&result) && result==123);
    for(i=0;i<N;++i) x[i]=1e-30f;
    CHECK(s->cl.clEnqueueWriteBuffer(s->queue,a,CL_TRUE,0,bytes,x,0,NULL,NULL)==CL_SUCCESS);
    expected=sqrt((double)N)*(double)x[0];
    CHECK(lis_opencl_fp32_nrm2(f,N,a,&result) && fabs(result-expected)<=1e-5*expected);
    if(getenv("LIS_OPENCL_FP32_REDUCE"))printf("FP32 subgroup calls=%zu (zero means portable fallback)\n",s->subgroup_calls);
    if(getenv("LIS_OPENCL_FP32_COMMAND_BUFFER"))printf("FP32 command records=%zu replays=%zu (zero means portable fallback)\n",s->command_records,s->command_replays);
    puts("PASS: native FP32 COPY SCALE AXPY DOT NRM2 Jacobi; multipass reductions and extreme norms");
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_fp32_command_clear(s);
    if(a) s->cl.clReleaseMemObject(a);
    if(b) s->cl.clReleaseMemObject(b);
    if(c) s->cl.clReleaseMemObject(c);
    return !rc;
}

static int coarse_one(void *ctx,const double *b,double *x) { (void)ctx;x[0]=b[0]/4;return 1; }
static int coarse_two(void *ctx,const double *b,double *x) { (void)ctx;x[0]=(3*b[0]+b[1])/17;x[1]=(b[0]+6*b[1])/17;return 1; }
static int test_distributed_sell(void)
{
    enum {N=256,NNZ=2*N};
    lis_opencl_fp32_multi p={0};lis_cl_api cl={0};
    int ptr[N+1],idx[NNZ],i,j,pass,have_two=0,ok=0;
    float a[NNZ],x[N],y[N],ref;
    if(lis_cl_load(&cl)){have_two=lis_opencl_select_gpu_precision(&cl,1,1).device!=NULL;lis_cl_unload(&cl);}
    if(!have_two){puts("SKIP: second compatible FP32 device absent for SELL");return 1;}
    for(i=0;i<N;++i){
        ptr[i]=2*i;idx[2*i]=i;idx[2*i+1]=(i+N/2)%N;
        a[2*i]=4.;a[2*i+1]=-1.;x[i]=(i%13-6)*.125;
    }
    ptr[N]=NNZ;
    for(pass=0;pass<4;++pass){
        if(pass==1)x[0]+=2.;
        if(pass==2)a[0]+=1.;
        if(pass==3)idx[1]=N/2+1;
        if(!lis_opencl_fp32_multi_spmv(&p,N,NNZ,ptr,idx,a,x,y,"0,1"))goto done;
        for(i=0;i<N;++i){ref=0.;for(j=ptr[i];j<ptr[i+1];++j)ref+=a[j]*x[idx[j]];if(y[i]!=ref)goto done;}
        for(i=0;i<2;++i){
            lis_opencl_state *s=&p.device[i];
            if(s->sell_calls!=(size_t)pass+1 || s->sell_fallbacks ||
               s->sell_builds!=(size_t)(i==0 && pass==3?2:1) ||
               s->sell_refreshes!=(size_t)(i==0 && pass>=2?1:0) ||
               s->matrix_uploads!=(size_t)(i==0?(pass>=3?5:pass>=2?4:3):3))goto done;
        }
    }
    for(i=0;i<N;++i)y[i]=123.;
    if(lis_opencl_fp32_multi_spmv(&p,N,NNZ,ptr,idx,a,x,y,"0,999999") || !p.disabled)goto done;
    for(i=0;i<N;++i)if(y[i]!=123.)goto done;
    puts("PASS: actual two-device FP32 SELL weighted slices, refresh, rebuild and transactional failure");
    ok=1;
done:
    lis_opencl_fp32_multi_destroy(&p);return ok;
}
static int test_fp32_multi(void)
{
    lis_opencl_fp32_multi m={0};lis_cl_api cl={0};
    int p[]={0,2,2,4,5},j[]={0,2,1,3,3};
    float a[]={2,-1,3,4,-2},x[]={1,2,3,4},y[]={99,99,99,99};
    int rc=0,i,have_two=0,bounds[3];unsigned weights[2];
    CHECK(lis_fp32_multi_weights("3,1",2,weights));
    CHECK(!lis_fp32_multi_weights("0,1",2,weights));
    CHECK(!lis_fp32_multi_weights("3,1,1",2,weights));
    CHECK(lis_fp32_multi_weights("3,1",2,weights));
    CHECK(lis_fp32_multi_partition(4,5,p,2,weights,bounds) && bounds[0]==0 && bounds[1]==3 && bounds[2]==4);
    CHECK(!lis_opencl_fp32_multi_spmv(&m,4,5,p,j,a,x,y,"0,0"));
    for(i=0;i<4;++i)CHECK(y[i]==99);
    CHECK(!lis_opencl_fp32_multi_spmv(&m,4,5,p,j,a,x,y,"0,999999"));
    for(i=0;i<4;++i)CHECK(y[i]==99);
    lis_opencl_fp32_multi_destroy(&m);
    if(lis_cl_load(&cl))have_two=lis_opencl_select_gpu_precision(&cl,1,1).device!=NULL;
    if(!have_two){puts("SKIP: second compatible FP32 device absent");goto done;}
    CHECK(lis_opencl_fp32_multi_spmv(&m,4,5,p,j,a,x,y,"0,1"));
    CHECK(y[0]==-1 && y[1]==0 && y[2]==22 && y[3]==-8);
    x[0]=3;CHECK(lis_opencl_fp32_multi_spmv(&m,4,5,p,j,a,x,y,"0,1"));
    CHECK(y[0]==3 && m.device[0].matrix_uploads==3 && m.device[1].matrix_uploads==3);
    {
        int rp[]={0,2,4},ci[]={0,2,1,3};
        float a[]={3,-1,4,0.5f},vx[]={1,2,3,4},out[]={99,99};
        CHECK(lis_opencl_fp32_multi_spmv_local(&m,2,4,4,rp,ci,a,vx,out,"0,1"));
        CHECK(out[0]==0 && out[1]==10);
    }
    puts("PASS: actual two-device FP32 CSR partition and exact cache");
done:
    lis_cl_unload(&cl);lis_opencl_fp32_multi_destroy(&m);return !rc;
}
static int test_fp32_preconditioners(void)
{
    int p[]={0,2,5,7},j[]={0,1,0,1,2,1,2};
    double a[]={4,-1,-1,4,-1,-1,3},b[]={2,4,7},x[]={0,0,0},res=-1;
    int lc[]={0,1,1},uc[]={1,1,0},l1[]={0},l2[]={1},u0[]={1},u1[]={2};
    int *li[]={NULL,l1,l2},*ui[]={u0,u1,NULL};
    double lv1[]={-.25},lv2[]={-1.0/3.75},uv0[]={-1},uv1[]={-1};
    double *lv[]={NULL,lv1,lv2},*uv[]={uv0,uv1,NULL},d[]={.25,1.0/3.75,1.0/(3-1.0/3.75)};
    lis_opencl_fp32_ilu ip={0};lis_opencl_fp32_amg ap={0};lis_opencl_mfamg_view v={0};
    int ag[]={0,0,0},it=-1,rc=0,i;double diag[]={4,4,3},prolong[]={1,1,1};
    ip.n=3;ip.count[0]=lc;ip.count[1]=uc;ip.index[0]=li;ip.index[1]=ui;
    ip.value[0]=lv;ip.value[1]=uv;ip.diagonal=d;
    CHECK(lis_opencl_fp32_certified_trial_ex(2,1,3,7,p,j,a,b,NULL,x,1,1e-11,100,3,&it,&res,&ip,
        lis_fp32_ilu_setup,lis_fp32_ilu_apply,lis_fp32_ilu_drop));
    for(i=0;i<3;++i) CHECK(fabs(x[i]-(i+1))<1e-10);
    memset(x,0,sizeof(x));it=-1;res=-1;
    v.nlevels=2;v.smooth_steps=1;v.coarse=coarse_one;
    v.level[0]=(lis_opencl_mfamg_level_view){.n=3,.nnz=7,.nc=1,.ptr=p,.idx=j,.val=a,.diagonal=diag,.aggregate=ag,.prolong=prolong,.omega=0.7};
    v.level[1].n=1;ap.view=&v;
    CHECK(lis_opencl_fp32_certified_trial_ex(2,3,3,7,p,j,a,b,NULL,x,1,1e-11,200,3,&it,&res,&ap,
        lis_fp32_amg_setup,lis_fp32_amg_apply,lis_fp32_amg_drop));
    for(i=0;i<3;++i) CHECK(fabs(x[i]-(i+1))<1e-10);
    {
        double lu[]={4,-1,-0.25,3.75,3,0,0,0};
        int piv[]={0,1,0,0},valid[]={1,1};
        int pp[]={0,1,2,3},rank[]={1},offset[]={0,1};
        v.level[0].block_size=2;v.level[0].block_count=2;v.level[0].block_lu=lu;
        v.level[0].block_pivots=piv;v.level[0].block_valid=valid;
        v.level[0].aggregate_count=1;v.level[0].aggregate_rank=rank;
        v.level[0].aggregate_offset=offset;v.level[0].prolong_row_ptr=pp;
        memset(x,0,sizeof(x));it=-1;res=-1;
        CHECK(lis_opencl_fp32_certified_trial_ex(2,3,3,7,p,j,a,b,NULL,x,1,1e-11,200,3,&it,&res,&ap,
            lis_fp32_amg_setup,lis_fp32_amg_apply,lis_fp32_amg_drop));
        for(i=0;i<3;++i)CHECK(fabs(x[i]-(i+1))<1e-10);
        piv[0]=9;memset(x,0,sizeof(x));it=-1;res=-1;
        CHECK(!lis_opencl_fp32_certified_trial_ex(2,3,3,7,p,j,a,b,NULL,x,1,1e-11,200,3,&it,&res,&ap,
            lis_fp32_amg_setup,lis_fp32_amg_apply,lis_fp32_amg_drop));
        CHECK(x[0]==0 && x[1]==0 && x[2]==0 && it==-1 && res==-1);
    }
    {
        int pp[]={0,2,4,6},rank[]={2},offset[]={0,2},piv[]={0,1,0,0},valid[]={1,1};
        uint16_t ph[]={0x3c00,0,0x3c00,0,0,0x3c00};
        uint16_t dh[]={0x4400,0x4400,0x4200};
        uint16_t lh[]={0x4400,0xbc00,0xb400,0x4380,0x4200,0,0,0};
        v.coarse=coarse_two;v.level[1].n=2;v.level[0].nc=2;
        v.level[0].aggregate_count=1;v.level[0].aggregate_rank=rank;
        v.level[0].aggregate_offset=offset;v.level[0].prolong_row_ptr=pp;
        v.level[0].prolong=NULL;v.level[0].prolong_half=ph;
        v.level[0].diagonal=NULL;v.level[0].diagonal_half=dh;
        v.level[0].block_size=2;v.level[0].block_count=2;v.level[0].block_lu=NULL;
        v.level[0].block_lu_half=lh;v.level[0].block_pivots=piv;v.level[0].block_valid=valid;
        memset(x,0,sizeof(x));it=-1;res=-1;
        CHECK(lis_opencl_fp32_certified_trial_ex(2,3,3,7,p,j,a,b,NULL,x,1,1e-11,200,3,&it,&res,&ap,
            lis_fp32_amg_setup,lis_fp32_amg_apply,lis_fp32_amg_drop));
        for(i=0;i<3;++i)CHECK(fabs(x[i]-(i+1))<1e-10);
        pp[2]=3;memset(x,0,sizeof(x));it=-1;res=-1;
        CHECK(!lis_opencl_fp32_certified_trial_ex(2,3,3,7,p,j,a,b,NULL,x,1,1e-11,200,3,&it,&res,&ap,
            lis_fp32_amg_setup,lis_fp32_amg_apply,lis_fp32_amg_drop));
        CHECK(x[0]==0 && x[1]==0 && x[2]==0 && it==-1 && res==-1);
    }
    puts("PASS: native FP32 triangular, scalar and fixed-block MFAMG correction kernels");
    puts("PASS: rank-two MFAMG transfer and packed FP16 coefficients");
done:
    return !rc;
}

static int test_fp32_idle_cache(void)
{
#ifdef LIS_FP32_CONTEXT_CACHE
    lis_opencl_fp32_state a={0},b={0},c={0},busy={0};
    int p[]={0,2,4},j[]={0,1,0,1},rc=0;
    float val[]={4,-1,-1,3},x[]={1,2},y[]={0,0};
    cl_context first;
    if(!lis_fp32_env_on("LIS_OPENCL_CONTEXT_CACHE") || !lis_fp32_env_on("LIS_OPENCL_FP32_CSR_CACHE"))return 1;
    lis_fp32_cache_clear();
    a.inner.cache_allowed=1;
    CHECK(lis_opencl_fp32_spmv_cached(&a,2,4,p,j,val,x,y));
    CHECK(a.inner.matrix_uploads==3 && y[0]==2 && y[1]==5);
    first=a.inner.context;a.inner.cache_accepted=1;
    CHECK(lis_fp32_work_get(&a.inner,2*sizeof(float),x));
    lis_fp32_work_end(&a.inner,1);
    lis_opencl_fp32_destroy(&a);
    b.inner.cache_allowed=1;
    CHECK(lis_opencl_fp32_spmv_cached(&b,2,4,p,j,val,x,y));
    CHECK(b.inner.context==first && b.inner.matrix_uploads==0);
    if(lis_fp32_env_on("LIS_OPENCL_FP32_WORK_CACHE")){
        CHECK(lis_fp32_work_get(&b.inner,2*sizeof(float),x) && b.inner.work_reuses==1);
        lis_fp32_work_end(&b.inner,1);
    }
    /* While b owns the cached entry no other solver may take it. */
    busy.inner.cache_allowed=1;
    CHECK(lis_opencl_fp32_init(&busy) && busy.inner.context!=first);
    lis_opencl_fp32_destroy(&busy);
    val[0]=5;CHECK(lis_opencl_fp32_spmv_cached(&b,2,4,p,j,val,x,y));
    CHECK(b.inner.matrix_uploads==1 && y[0]==3 && y[1]==5);
    b.inner.cache_accepted=1;lis_opencl_fp32_destroy(&b);
    c.inner.cache_allowed=1;
    CHECK(lis_opencl_fp32_spmv_cached(&c,2,4,p,j,val,x,y));
    CHECK(c.inner.context==first && c.inner.matrix_uploads==0 && y[0]==3);
    j[1]=0;CHECK(lis_opencl_fp32_spmv_cached(&c,2,4,p,j,val,x,y));
    CHECK(c.inner.matrix_uploads==1 && y[0]==4);
    p[1]=1;CHECK(lis_opencl_fp32_spmv_cached(&c,2,4,p,j,val,x,y));
    CHECK(c.inner.matrix_uploads==2 && y[0]==5 && y[1]==4);
    /* Rejected trial cannot repopulate idle cache. */
    lis_opencl_fp32_destroy(&c);
    CHECK(!lis_fp32_idle.context);
    puts("PASS: exclusive FP32 idle context and exact cross-solve CSR cache");
done:
    lis_opencl_fp32_destroy(&a);lis_opencl_fp32_destroy(&b);lis_opencl_fp32_destroy(&c);
    lis_opencl_fp32_destroy(&busy);lis_fp32_cache_clear();return !rc;
#else
    return 1;
#endif
}
static int test_fp32_certified(void)
{
    int p[]={0,2,5,7},j[]={0,1,0,1,2,1,2};
    double a[]={4,-1,-1,4,-1,-1,3},b[]={2,4,7},d[]={.25,.25,1.0/3};
    double x[3],res; int method,pc,i,it,rc=0;
    { lis_fp32_norm_acc a={0},b={0};
      CHECK(lis_fp32_norm_add(&a,1e300) && lis_fp32_norm_add(&a,-1e300));
      CHECK(fabs(lis_fp32_norm_value(&a)/hypot(1e300,1e300)-1)<1e-15);
      CHECK(lis_fp32_norm_add(&b,1e-300) && lis_fp32_norm_add(&b,1e-300));
      CHECK(fabs(lis_fp32_norm_value(&b)/hypot(1e-300,1e-300)-1)<1e-15);
      CHECK(!lis_fp32_norm_add(&b,INFINITY)); }
    CHECK(lis_opencl_auto_matrix(8192,65536) && !lis_opencl_auto_matrix(8191,65536) && !lis_opencl_auto_matrix(8192,65535));
    CHECK(lis_opencl_proxy_gpu(1,0.5) && !lis_opencl_proxy_gpu(1,0.9) && !lis_opencl_proxy_gpu(1,NAN));
    CHECK(lis_opencl_proxy_median(3,1,2)==2);
    CHECK(fabs(lis_fp32_inner_target(1,1e-5,1.0)-5e-6)<1e-15);
    CHECK(lis_fp32_inner_target(1,1e-12,1.0)==1e-6);
    CHECK(lis_fp32_inner_target(2,1e-10,1.0)==1e-4);
    CHECK(fabs(lis_fp32_inner_target(2,1e-5,1e-4)-0.05)<1e-12);
    CHECK(lis_fp32_inner_target(2,1e-5,1.1e-5)==0.1);
    for(method=0;method<4;++method) for(pc=0;pc<2;++pc) {
        x[0]=0.1;x[1]=-0.2;x[2]=0.3;it=-1;res=-1;
        CHECK(lis_opencl_fp32_certified_trial(2,method,3,7,p,j,a,b,pc?d:NULL,x,1.0,1e-11,200,3,&it,&res));
        CHECK(it>0 && it<=200 && res<=1e-11);
        for(i=0;i<3;++i) CHECK(fabs(x[i]-(i+1))<1e-10);
    }
    x[0]=0.1;x[1]=-0.2;x[2]=0.3;it=-1;res=-1;
    CHECK(!lis_opencl_fp32_certified_trial(2,0,3,7,p,j,a,b,NULL,x,1.0,1e-14,1,3,&it,&res));
    CHECK(x[0]==0.1 && x[1]==-0.2 && x[2]==0.3 && it==-1 && res==-1);
    a[0]=DBL_MAX;
    CHECK(!lis_opencl_fp32_certified_trial(2,0,3,7,p,j,a,b,NULL,x,1.0,1e-14,100,3,&it,&res));
    CHECK(x[0]==0.1 && x[1]==-0.2 && x[2]==0.3 && it==-1 && res==-1);
    puts("PASS: eight mixed precision corrections, FP64 certification and transactional rejection");
done:
    return !rc;
}

static int test_fp32_sell(void)
{
    enum {N=64,NNZ=N*3};
    lis_opencl_fp32_state f={0};int p[N+1],j[NNZ],i,k,pass,nnz=0,rc=0;
    float a[NNZ],x[N],y[N],ref;
    for(i=0;i<N;++i){
        p[i]=nnz;x[i]=(float)(i%11-5);
        j[nnz]=i;a[nnz++]=4.f;
        j[nnz]=(i+1)%N;a[nnz++]=-1.f;
        if(i%2){j[nnz]=(i+N-1)%N;a[nnz++]=-2.f;}
    }
    p[N]=nnz;
    for(pass=0;pass<5;++pass){
        if(pass==1)x[0]+=2.f;
        if(pass==2)a[0]+=1.f;
        if(pass==3)j[1]=2;
        if(pass==4)x[1]-=1.f;
        CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
        for(i=0;i<N;++i){
            ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
            CHECK(y[i]==ref);
        }
        CHECK(f.inner.sell_calls==(size_t)pass+1 &&
              f.inner.sell_builds==(size_t)(pass>=3?2:1) &&
              f.inner.sell_refreshes==(size_t)(pass>=2?1:0) &&
              !f.inner.sell_fallbacks && !f.inner.spmv_scalar_calls);
    }
    puts("PASS: actual FP32 SELL permutation, RHS reuse, numeric refresh and structural rebuild");
done:
    lis_opencl_fp32_destroy(&f);return !rc;
}

#ifdef LIS_FP32_CONTEXT_CACHE
static int test_sell_env(const char *name,const char *value)
{
#ifdef _WIN32
    return _putenv_s(name,value);
#else
    return setenv(name,value,1);
#endif
}
static int test_fp32_sell_cache(void)
{
    enum {N=64,NNZ=N*3};
    lis_opencl_fp32_state f={0};int p[N+1],j[NNZ],i,k,pass,nnz=0,rc=0;
    float a[NNZ],x[N],y[N],ref;
    static const int builds[]={1,0,0,1,0,0,1,1,0,1,0,1,0,1,1,0};
    static const int hits[]={0,1,1,0,1,1,0,0,1,0,1,0,1,0,0,1};
    static const int refresh[]={0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0};
    static const int uploads[]={3,0,1,1,0,0,3,0,0,0,0,0,0,0,0,0};
    const uint64_t mb=UINT64_C(1024)*1024;
    CHECK(lis_fp32_sell_retention_fits(64*mb,16*mb,32*mb));
    CHECK(!lis_fp32_sell_retention_fits(64*mb+1,0,0));
    CHECK(!lis_fp32_sell_retention_fits(64*mb,16*mb,32*mb+1));
    CHECK(!lis_fp32_sell_retention_fits(UINT64_MAX,0,0));
    lis_fp32_cache_clear();
    for(i=0;i<N;++i){
        p[i]=nnz;x[i]=(float)(i%11-5);
        j[nnz]=i;a[nnz++]=4.f;
        j[nnz]=(i+1)%N;a[nnz++]=-1.f;
        if(i%2){j[nnz]=(i+N-1)%N;a[nnz++]=-2.f;}
    }
    p[N]=nnz;
    for(pass=0;pass<16;++pass){
        CHECK(!test_sell_env("LIS_OPENCL_SELL_C",pass>=7 && pass<=10?"16":"32"));
        CHECK(!test_sell_env("LIS_OPENCL_SELL_SIGMA",pass>=9 && pass<=10?"64":"256"));
        CHECK(!test_sell_env("LIS_OPENCL_SELL_CACHE",pass==13?"0":"1"));
        if(pass==1)x[0]+=2.f;
        if(pass==2)a[0]+=1.f;
        if(pass==3)j[1]=2;
        if(pass==4)x[1]-=1.f;
        f.inner.cache_allowed=1;
        CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
        for(i=0;i<N;++i){
            ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
            CHECK(y[i]==ref);
        }
        CHECK(f.inner.sell_calls==1 && f.inner.sell_builds==(size_t)builds[pass] &&
              f.inner.sell_cache_hits==(size_t)hits[pass] &&
              f.inner.sell_refreshes==(size_t)refresh[pass] &&
              f.inner.matrix_uploads==(size_t)uploads[pass] &&
              !f.inner.sell_fallbacks);
        /* Simulate the certified publication boundary in a direct test.
         * Pass 5 is rejected even though its SpMV is valid. */
        f.inner.cache_accepted=pass!=5;
        lis_opencl_fp32_destroy(&f);
        if(pass==5)CHECK(!lis_fp32_idle.context && !lis_fp32_idle.sell_map);
        else if(pass==13)CHECK(lis_fp32_idle.context && !lis_fp32_idle.sell_map);
        else CHECK(lis_fp32_idle.context && lis_fp32_idle.sell_map);
        if(pass==0){
            /* Synthetic foreign device key: no actual driver calls. */
            lis_opencl_state foreign={0};
            foreign.cache_allowed=foreign.fp32=1;
            foreign.cl.handle=lis_fp32_idle.cl.handle;
            foreign.api_version=lis_fp32_idle.api_version;
            foreign.c_version=lis_fp32_idle.c_version;
            CHECK(!lis_fp32_cache_take(&foreign) && lis_fp32_idle.sell_map);
        }
    }
    puts("PASS: persistent FP32 SELL exact CSR key, refresh, rebuild and rejected publication");
    puts("PASS: persistent FP32 SELL layout/cache transitions, foreign device guard and memory budget");
done:
    /* Test-local settings only; later baseline checks use the default layout. */
    if(test_sell_env("LIS_OPENCL_SELL_C","32") ||
       test_sell_env("LIS_OPENCL_SELL_SIGMA","256") ||
       test_sell_env("LIS_OPENCL_SELL_CACHE","1"))rc=1;
    f.inner.cache_accepted=0;
    lis_opencl_fp32_destroy(&f);lis_fp32_cache_clear();return !rc;
}

static clCreateBuffer_t *fp32_sell_real_create;
static int fp32_sell_create_count,fp32_sell_fail_at,fp32_sell_write_count;
static cl_mem CL_API_CALL fp32_sell_fail_create(cl_context ctx,cl_mem_flags flags,
                                           size_t bytes,void *host,cl_int *err)
{
    if(++fp32_sell_create_count==fp32_sell_fail_at){
        if(err)*err=CL_MEM_OBJECT_ALLOCATION_FAILURE;
        return NULL;
    }
    return fp32_sell_real_create(ctx,flags,bytes,host,err);
}
static cl_int CL_API_CALL fp32_sell_fail_write(cl_command_queue q,cl_mem b,cl_bool blocking,
    size_t off,size_t bytes,const void *p,cl_uint n,const cl_event *wait,cl_event *event)
{
    (void)q;(void)b;(void)blocking;(void)off;(void)bytes;
    (void)p;(void)n;(void)wait;(void)event;
    ++fp32_sell_write_count;return CL_OUT_OF_RESOURCES;
}
static int fp32_sell_empty(const lis_opencl_state *s)
{
    return !s->sell_buffers[0] && !s->sell_buffers[1] &&
           !s->sell_buffers[2] && !s->sell_buffers[3] && !s->sell_map &&
           !s->sell_values && !s->sell_slots && !s->sell_dirty && !s->sell_cache_pending;
}
static int test_fp32_sell_faults(void)
{
    enum {N=32};
    lis_opencl_fp32_state f={0};lis_opencl_state *s=&f.inner;
    int p[N+1],j[N],i,fail,result,rc=0;
    float a[N],x[N],y[N];
    size_t calls,builds,falls,scalar;
    clCreateBuffer_t *create=NULL;
    clEnqueueWriteBuffer_t *write=NULL;
    lis_fp32_cache_clear();
    for(i=0;i<N;++i){p[i]=j[i]=i;a[i]=2.f;x[i]=(float)(i+1);}
    p[N]=N;f.inner.cache_allowed=1;
    CHECK(lis_opencl_fp32_spmv_cached(&f,N,N,p,j,a,x,y));
    create=s->cl.clCreateBuffer;
    for(fail=1;fail<=4;++fail){
        lis_fp32_sell_reset(s);calls=s->sell_calls;builds=s->sell_builds;
        falls=s->sell_fallbacks;scalar=s->spmv_scalar_calls;
        fp32_sell_real_create=create;fp32_sell_create_count=0;fp32_sell_fail_at=fail;
        s->cl.clCreateBuffer=fp32_sell_fail_create;
        result=lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]);
        s->cl.clCreateBuffer=create;
        CHECK(result && fp32_sell_create_count==fail && fp32_sell_empty(s) &&
              s->sell_builds==builds && s->sell_calls==calls &&
              s->sell_fallbacks==falls+1 && s->spmv_scalar_calls==scalar+1);
        CHECK(s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizeof(y),
                  y,0,NULL,NULL)==CL_SUCCESS);
        for(i=0;i<N;++i)CHECK(y[i]==2.f*x[i]);
        s->cl.clCreateBuffer=fp32_sell_fail_create;
        result=lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]);
        s->cl.clCreateBuffer=create;
        CHECK(result && fp32_sell_create_count==fail && s->sell_fallbacks==falls+2);
    }
    lis_fp32_sell_reset(s);
    CHECK(lis_opencl_fp32_spmv_cached(&f,N,N,p,j,a,x,y));
    s->cache_accepted=1;
    lis_opencl_fp32_destroy(&f);create=NULL;
    CHECK(lis_fp32_idle.sell_map);
    s->cache_allowed=1;
    CHECK(lis_opencl_fp32_init(&f) && s->sell_cache_pending);
    CHECK(lis_opencl_reserve(s,3,sizeof(x)) && lis_opencl_reserve(s,4,sizeof(y)));
    for(i=0;i<N;++i)a[i]=3.f;
    CHECK(lis_opencl_upload_matrix(s,2,a) && s->sell_dirty);
    CHECK(s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[3],CL_TRUE,0,sizeof(x),
                  x,0,NULL,NULL)==CL_SUCCESS);
    write=s->cl.clEnqueueWriteBuffer;fp32_sell_write_count=0;
    s->cl.clEnqueueWriteBuffer=fp32_sell_fail_write;
    result=lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]);
    s->cl.clEnqueueWriteBuffer=write;write=NULL;
    CHECK(result && fp32_sell_write_count==1 && fp32_sell_empty(s) &&
          s->sell_cache_hits==1 && !s->sell_calls && !s->sell_builds &&
          !s->sell_refreshes && s->sell_fallbacks==1 && s->spmv_scalar_calls==1);
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizeof(y),
                  y,0,NULL,NULL)==CL_SUCCESS);
    for(i=0;i<N;++i)CHECK(y[i]==3.f*x[i]);
    s->cache_accepted=1;
    lis_opencl_fp32_destroy(&f);
    CHECK(lis_fp32_idle.context && !lis_fp32_idle.sell_map);
    s->cache_allowed=1;
    CHECK(lis_opencl_fp32_spmv_cached(&f,N,N,p,j,a,x,y) &&
          s->sell_builds==1 && s->sell_calls==1 && !s->sell_cache_hits);
    for(i=0;i<N;++i)CHECK(y[i]==3.f*x[i]);
    puts("PASS: persistent FP32 SELL four allocation failures and refresh-write rollback");
done:
    if(create)s->cl.clCreateBuffer=create;
    if(write)s->cl.clEnqueueWriteBuffer=write;
    s->cache_accepted=0;lis_opencl_fp32_destroy(&f);lis_fp32_cache_clear();return !rc;
}
#endif

#if !defined(USE_MPI)
static int test_fp32_sell_tune_retry_policy(void)
{
    lis_opencl_state s={0};unsigned int i;
    for(i=1;i<=LIS_FP32_SELL_TUNE_MAX_ATTEMPTS;++i){
        s.sell_tune_attempts=i;s.sell_tune_choice=2;s.sell_tune_valid=s.sell_tune_pending=1;
        lis_fp32_sell_tune_no_evidence(&s);
        if(s.sell_tune_choice || s.sell_tune_valid || s.sell_tune_pending ||
           s.sell_tune_done!=(i==LIS_FP32_SELL_TUNE_MAX_ATTEMPTS))return 0;
    }
    /* The scratch-budget guard must not touch the runtime or allocate. */
    memset(&s,0,sizeof(s));
    if(!lis_fp32_sell_tune(&s,2097153,NULL,NULL) || !s.sell_tune_done ||
       s.sell_tune_valid || s.sell_tune_choice || s.sell_tune_attempts)return 0;
    return 1;
}
static int test_fp32_sell_tune_evidence(void)
{
    const float scales[]={FLT_TRUE_MIN,1e-30f,1e-12f,1.f,1e11f,1e30f,FLT_MAX};
    float ref[3],got[3];size_t j;
    for(j=0;j<sizeof(scales)/sizeof(scales[0]);++j){
        ref[0]=scales[j];ref[1]=-scales[j];ref[2]=0.f;
        memcpy(got,ref,sizeof(ref));
        if(lis_fp32_sell_tune_evidence(3,ref,NULL)!=1 ||
           lis_fp32_sell_tune_evidence(3,ref,got)!=1)return 0;
        got[0]=0.f;
        if(lis_fp32_sell_tune_evidence(3,ref,got)!=0)return 0;
        got[0]=-ref[0];
        if(lis_fp32_sell_tune_evidence(3,ref,got)!=0)return 0;
    }
    ref[0]=1e11f;ref[1]=-1e11f;ref[2]=0.f;memcpy(got,ref,sizeof(ref));
    got[2]=1e3f;
    if(lis_fp32_sell_tune_evidence(3,ref,got)!=1)return 0;
    got[2]=1e7f;
    if(lis_fp32_sell_tune_evidence(3,ref,got)!=0)return 0;
    got[2]=INFINITY;
    if(lis_fp32_sell_tune_evidence(3,ref,got)!=0)return 0;
    ref[2]=NAN;
    if(lis_fp32_sell_tune_evidence(3,ref,got)!=-1)return 0;
    memset(ref,0,sizeof(ref));memset(got,0,sizeof(got));
    return lis_fp32_sell_tune_evidence(3,ref,NULL)==0 &&
           lis_fp32_sell_tune_evidence(3,ref,got)==0;
}
static int test_fp32_sell_tune(void)
{
    enum {N=256,NNZ=N*3};
    lis_opencl_fp32_state f={0};int p[N+1],j[NNZ],i,k,pass,nnz=0,rc=0;
    float a[NNZ],x[N],y[N],ref;
    for(i=0;i<N;++i){
        p[i]=nnz;x[i]=(float)(i%11-5);
        j[nnz]=i;a[nnz++]=4.f;
        j[nnz]=(i+1)%N;a[nnz++]=-1.f;
        if(i%2){j[nnz]=(i+N-1)%N;a[nnz++]=-2.f;}
    }
    p[N]=nnz;
    for(pass=0;pass<5;++pass){
        if(pass==1)x[0]+=2.f;
        if(pass==2)a[0]+=1.f;
        if(pass==3)j[1]=2;
        if(pass==4)x[1]-=1.f;
        CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
        for(i=0;i<N;++i){
            ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
            CHECK(y[i]==ref);
        }
        CHECK(f.inner.sell_tune_done && f.inner.sell_tune_choice>=0 &&
              f.inner.sell_tune_choice<=2 &&
              f.inner.sell_tune_runs==(size_t)(pass>=3?3:pass>=2?2:1));
    }
    CHECK(f.inner.sell_tune_candidates>0);
    for(pass=0;pass<3;++pass){
        const float scale=pass==0?0.f:pass==1?0x1p-40f:0x1p40f;
        lis_opencl_fp32_destroy(&f);memset(&f,0,sizeof(f));lis_fp32_cache_clear();
        for(i=0;i<N;++i)x[i]=scale*(i%11-5);
        CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
        for(i=0;i<N;++i){
            ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
            CHECK(isfinite(y[i]) && y[i]==ref);
        }
        CHECK(f.inner.sell_tune_runs==1);
        if(pass==0){
            CHECK(!f.inner.sell_tune_done && !f.inner.sell_tune_valid && !f.inner.sell_tune_candidates && !f.inner.sell_tune_choice);
            for(i=0;i<N;++i)x[i]=(float)(i%11-5);
            CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
            CHECK(f.inner.sell_tune_done && f.inner.sell_tune_valid && f.inner.sell_tune_runs==2);
            for(i=0;i<N;++i){
                ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
                CHECK(y[i]==ref);
            }
            lis_opencl_fp32_destroy(&f);memset(&f,0,sizeof(f));lis_fp32_cache_clear();
            memset(x,0,sizeof(x));
            for(k=0;k<5;++k){
                CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
                CHECK(f.inner.sell_tune_runs==(size_t)(k<3?k+1:3));
                CHECK(!f.inner.sell_tune_valid && !f.inner.sell_tune_choice);
            }
            CHECK(f.inner.sell_tune_done);
            a[0]+=1.f;
            for(i=0;i<N;++i)x[i]=(float)(i%11-5);
            CHECK(lis_opencl_fp32_spmv_cached(&f,N,nnz,p,j,a,x,y));
            CHECK(f.inner.sell_tune_done && f.inner.sell_tune_valid &&
                  f.inner.sell_tune_attempts==1 && f.inner.sell_tune_runs==4);
            for(i=0;i<N;++i){
                ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
                CHECK(y[i]==ref);
            }
            puts("PASS: FP32 SELL tune retries zero baseline and bounds repeated misses");
        }else CHECK(f.inner.sell_tune_done && f.inner.sell_tune_valid && f.inner.sell_tune_candidates>0);
    }
    puts("PASS: actual FP32 SELL tuning at zero, tiny and large scales");
    puts("PASS: measured FP32 CSR/SELL tuning, exact output, reuse and mutation invalidation");
done:
    lis_opencl_fp32_destroy(&f);return !rc;
}

#ifdef LIS_FP32_CONTEXT_CACHE
static int test_persistent_sell_tuning(void)
{
    enum {N=128,NNZ=2*N};
    lis_opencl_fp32_state f={0};
    int p[N+1],j[NNZ],i,k,pass,rc=0,choice=-1;
    float a[NNZ],x[N],y[N],ref;
    const int hits[]={0,1,0,1,0,0,0,1,0,0};
    lis_fp32_cache_clear();
    for(i=0;i<N;++i){
        p[i]=2*i;j[2*i]=i;j[2*i+1]=(i+1)%N;
        a[2*i]=4.f;a[2*i+1]=-1.f;x[i]=(float)(i%11-5);
    }
    p[N]=NNZ;
    for(pass=0;pass<10;++pass){
        CHECK(!test_sell_env("LIS_OPENCL_SELL_C",pass>=6?"16":"32"));
        CHECK(!test_sell_env("LIS_OPENCL_SELL_SIGMA","64"));
        CHECK(!test_sell_env("LIS_OPENCL_SELL_TUNE_CACHE",pass==8?"0":"1"));
        if(pass==1)x[0]+=2.f;
        if(pass==2)a[0]+=1.f;
        if(pass==4)j[1]=2;
        f.inner.cache_allowed=1;
        CHECK(lis_opencl_fp32_spmv_cached(&f,N,NNZ,p,j,a,x,y));
        for(i=0;i<N;++i){
            ref=0.f;for(k=p[i];k<p[i+1];++k)ref+=a[k]*x[j[k]];
            CHECK(y[i]==ref);
        }
        /* pass 8 disables publication, so pass 9 must measure again. */
        CHECK(f.inner.sell_tune_hits==(size_t)hits[pass]);
        CHECK(f.inner.sell_tune_runs==(size_t)!hits[pass]);
        CHECK(f.inner.sell_tune_valid && !f.inner.sell_fallbacks);
        if(hits[pass])CHECK(f.inner.sell_tune_choice==choice);
        choice=f.inner.sell_tune_choice;
        f.inner.cache_accepted=pass!=4;
        lis_opencl_fp32_destroy(&f);
        if(pass==4 || pass==8)CHECK(!lis_fp32_idle.tune_valid);
        else CHECK(lis_fp32_idle.tune_valid);
    }
    puts("PASS: persistent FP32 SELL tuning exact CSR, layout, disable and rejection guards");
done:
    lis_fp32_cache_clear();lis_opencl_fp32_destroy(&f);
    test_sell_env("LIS_OPENCL_SELL_C","32");test_sell_env("LIS_OPENCL_SELL_SIGMA","256");
    test_sell_env("LIS_OPENCL_SELL_TUNE_CACHE","1");
    return !rc;
}
#endif

#endif /* !USE_MPI */

/* Shared layout is independently checked even without an OpenCL ICD. */
static int test_shared_sell_layout_host(void)
{
    enum {N=32, CAP=96};
    lis_sell layout={0},typed={0};
    int ptr[N+1],idx[CAP],seen[CAP]={0},rows[N]={0};
    double values[CAP],x[N];
    int i,j,k,nnz=0,rc=0;
    for(i=0;i<N;++i){
        ptr[i]=nnz;x[i]=(double)(i-7);
        for(j=0;j<2+(i%2);++j){idx[nnz]=(i+j)%N;values[nnz]=(double)(j+1);++nnz;}
    }
    ptr[N]=nnz;
    CHECK(lis_sell_pack_layout(&layout,N,nnz,ptr,idx,16,32));
    CHECK(lis_sell_pack(&typed,N,nnz,ptr,idx,values,16,32));
    CHECK(!layout.value && layout.slots==typed.slots && layout.slots<=CAP);
    CHECK(layout.offset[layout.nslices]==layout.slots);
    for(i=0;i<N;++i){
        int row=layout.row[i];double actual=0.,ref=0.;
        CHECK(row>=0 && row<N && !rows[row]++);
        CHECK(row==typed.row[i]);
        for(j=ptr[row];j<ptr[row+1];++j)ref+=values[j]*x[idx[j]];
        for(k=layout.offset[i/16]+i%16;k<layout.offset[i/16+1];k+=16){
            CHECK(layout.col[k]==typed.col[k]);
            if(layout.col[k]<0){CHECK(typed.value[k]==0.);continue;}
            CHECK(layout.col[k]<N);actual+=typed.value[k]*x[layout.col[k]];
        }
        CHECK(actual==ref);
    }
    for(j=0;j<nnz;++j){k=layout.csr_to_sell[j];CHECK(k>=0 && k<layout.slots && !seen[k]++);
        CHECK(layout.col[k]==idx[j] && k==typed.csr_to_sell[j]);values[j]=-values[j];}
    lis_sell_refresh_values(nnz,typed.csr_to_sell,values,typed.value);
    for(j=0;j<nnz;++j)CHECK(typed.value[typed.csr_to_sell[j]]==values[j]);
    lis_sell_free(&layout);lis_sell_free(&typed);
    CHECK(!lis_sell_pack_layout(&layout,N,nnz,ptr,idx,8,32));
    idx[0]=-1;CHECK(!lis_sell_pack_layout(&layout,N,nnz,ptr,idx,16,32));idx[0]=0;
    CHECK(!lis_sell_pack_layout(&layout,1,1,(int[]){0,1},idx,16,16));
    CHECK(!layout.offset && !layout.row && !layout.col && !layout.csr_to_sell && !layout.value);
    puts("PASS: shared SELL host layout, permutation, map, refresh and rejection");
done:
    lis_sell_free(&layout);lis_sell_free(&typed);return !rc;
}

int main(int argc,char **argv)
{
    lis_opencl_fp32_state f={0};
    lis_cl_api probe={0};
    lis_opencl_device device;
    int ptr[]={0,2,2,4,5},idx[]={0,2,1,3,3};
    float val[]={2,-1,3,4,-2},x[]={1,2,3,4},y[]={99,99,99,99};
    const double good[]={1.25,-2.5},bad[]={1,DBL_MAX},tiny[]={1,DBL_MIN};
    float out[]={99,99};
    int i,rc=0,required=argc==2 && !strcmp(argv[1],"--require-device");
    int unavailable=argc==2 && !strcmp(argv[1],"--require-unavailable");
    CHECK(argc==1 || required || unavailable);
    CHECK(test_shared_sell_layout_host());
    CHECK(test_fp32_read_dependency());
#if !defined(USE_MPI)
    CHECK(test_fp32_sell_tune_retry_policy());
    puts("PASS: FP32 SELL bounded retry policy");
    CHECK(test_fp32_sell_tune_evidence());
    puts("PASS: FP32 SELL tuning scale, cancellation, zero and nonfinite evidence");
#endif
    CHECK(lis_opencl_fp32_convert(good,out,2) && out[0]==1.25f && out[1]==-2.5f);
    CHECK(!lis_opencl_fp32_convert(bad,out,2) && out[0]==1.25f && out[1]==-2.5f);
    CHECK(!lis_opencl_fp32_convert(tiny,out,2) && out[0]==1.25f && out[1]==-2.5f);
    if(!lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y)) {
        CHECK(!required && f.inner.disabled && !f.inner.cl.handle);
        for(i=0;i<4;++i) CHECK(y[i]==99);
        puts("PASS: missing FP32 runtime/device preserves output");
        goto done;
    }
    CHECK(!unavailable);
    CHECK(f.inner.fp32==1 && f.inner.sizes[2]==5*sizeof(float));
    CHECK(f.inner.sizes[3]==4*sizeof(float) && f.inner.sizes[4]==4*sizeof(float));
    CHECK(y[0]==-1 && y[1]==0 && y[2]==22 && y[3]==-8 && f.inner.matrix_uploads==3);
    x[0]=3; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==3 && f.inner.matrix_uploads==3);
    val[0]=4; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==9 && f.inner.matrix_uploads==4);
    idx[1]=1; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==10 && f.inner.matrix_uploads==5);
    ptr[1]=1; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-2 && f.inner.matrix_uploads==6);
    idx[0]=4; CHECK(!lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-2 && f.inner.matrix_uploads==6);
    idx[0]=0;
    /* FP64 entry point must not reuse an FP32 context. */
    CHECK(!lis_opencl_state_init_precision(&f.inner,0,NULL));
    CHECK(lis_cl_load(&probe));
    real_info=probe.clGetDeviceInfo;
    probe.clGetDeviceInfo=single_only_info;
    double_queries=0;
    device=lis_opencl_select_gpu_precision(&probe,-2,1);
    CHECK(device.device && double_queries==0);
    CHECK(!lis_opencl_select_gpu(&probe).device && double_queries>0);
    CHECK(lis_opencl_auto_precision(&probe,0)==2);
    CHECK(lis_opencl_auto_precision(&probe,1)==2);
    probe.clGetDeviceInfo=real_info;
    CHECK(lis_opencl_auto_precision(&probe,0)==(lis_opencl_select_gpu(&probe).device?0:2));
    CHECK(lis_opencl_auto_precision(&probe,1)==2);
    { lis_cl_api absent={0}; CHECK(lis_opencl_auto_precision(&absent,0)==-1); }
    puts("PASS: auto precision policy: FP64 preferred, FP32-only mixed, missing runtime CPU");
    puts("PASS: FP32 selects a device even when FP64 is reported unavailable (injected query)");
    CHECK(test_fp32_vectors(&f));
    if(!getenv("LIS_OPENCL_FP32_FUSE"))CHECK(f.inner.fused_calls>0);
    if(getenv("LIS_OPENCL_FP32_SPMV") && !strcmp(getenv("LIS_OPENCL_FP32_SPMV"),"group"))CHECK(f.inner.group_calls>0);
    if(getenv("LIS_OPENCL_FP32_SPMV") && !strcmp(getenv("LIS_OPENCL_FP32_SPMV"),"tune"))CHECK(f.inner.tuning_runs>0);
    if(getenv("LIS_OPENCL_FP32_SPMV") && !strcmp(getenv("LIS_OPENCL_FP32_SPMV"),"sell"))CHECK(test_fp32_sell());
#ifdef LIS_FP32_CONTEXT_CACHE
    if(lis_fp32_sell_cache_requested() && lis_fp32_env_on("LIS_OPENCL_CONTEXT_CACHE")){
        CHECK(test_fp32_sell_cache());
        CHECK(test_fp32_sell_faults());
    }
#endif
#if !defined(USE_MPI)
    if(getenv("LIS_OPENCL_FP32_SPMV") && !strcmp(getenv("LIS_OPENCL_FP32_SPMV"),"sell-tune"))CHECK(test_fp32_sell_tune());
#ifdef LIS_FP32_CONTEXT_CACHE
    if(lis_fp32_tune_cache_requested() && lis_fp32_env_on("LIS_OPENCL_CONTEXT_CACHE"))CHECK(test_persistent_sell_tuning());
#endif
#endif /* !USE_MPI */
    CHECK(test_fp32_idle_cache());
    CHECK(test_fp32_certified());
    CHECK(test_fp32_preconditioners());
    CHECK(test_fp32_multi());
    if(getenv("LIS_OPENCL_TEST_DISTRIBUTED_SELL"))CHECK(test_distributed_sell());
    /* Output overflow must reject the entire result, not publish partial rows. */
    val[0]=FLT_MAX; x[0]=2;
    CHECK(!lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-2 && y[2]==22 && y[3]==-8 && f.inner.disabled);
    puts("PASS: actual FP32 scalar kernels, 4-byte buffers, mutations, overflow rejection");
done:
    lis_cl_unload(&probe);
    lis_opencl_fp32_destroy(&f);
    lis_fp32_cache_clear();
    return rc;
}
