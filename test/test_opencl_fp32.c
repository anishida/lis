/* FP32 discovery, exact cache, conversion and failure-atomic output. */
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
    CHECK(test_fp32_read_dependency());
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
    CHECK(test_fp32_idle_cache());
    CHECK(test_fp32_certified());
    CHECK(test_fp32_preconditioners());
    CHECK(test_fp32_multi());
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
