/* Private FP64 basis allocator policy and resident trial regression.
 * No SDK or runtime is required for --policy-only. */
#define _POSIX_C_SOURCE 200809L
#define LIS_OPENCL_TEST_GMRES_BASIS_ALLOC 1
#include "../src/matvec/lis_matvec_opencl.h"

#define CHECK(expr) do { if(!(expr)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#expr); goto done; } } while(0)

static int calls,releases,fail_call;
static cl_mem CL_API_CALL mock_create(cl_context ctx,cl_mem_flags flags,size_t bytes,
    void *host,cl_int *err)
{
    (void)ctx;(void)flags;(void)bytes;(void)host;
    ++calls;
    if(calls==fail_call) {*err=CL_MEM_OBJECT_ALLOCATION_FAILURE;return NULL;}
    *err=CL_SUCCESS;
    return (cl_mem)(uintptr_t)calls;
}
static cl_int CL_API_CALL mock_release(cl_mem mem)
{
    if(mem)++releases;
    return CL_SUCCESS;
}

static int policy(void)
{
    lis_opencl_state s={0};
    uint64_t cap=0,allocated=0;
    cl_mem slots[3]={0};
    int count=0,i,ok=0,lazy=0,trace=0;
    lis_opencl_gmres_options options={-1,0,0,0,NULL};
    unsigned char key1[32],key2[32];
    size_t size1=0,size2=0;
    s.cl.clCreateBuffer=mock_create;s.cl.clReleaseMemObject=mock_release;
    CHECK(lis_opencl_gmres_basis_limit(NULL,&cap) && cap==UINT64_MAX);
    CHECK(lis_opencl_gmres_basis_limit("18446744073709551615",&cap) && cap==UINT64_MAX);
    CHECK(!lis_opencl_gmres_basis_limit("18446744073709551616",&cap));
    CHECK(!lis_opencl_gmres_basis_limit("12junk",&cap));
    CHECK(!lis_opencl_gmres_basis_limit("-1",&cap));
    CHECK(!lis_opencl_gmres_basis_limit("",&cap));
    CHECK(lis_opencl_gmres_basis_limit("0",&cap) && cap==0);
    CHECK(lis_opencl_gmres_basis_ensure(&s,&slots[0],8,cap,&allocated,&count)==-1 && calls==0);
    CHECK(lis_opencl_gmres_basis_limit("16",&cap) && cap==16);
    CHECK(lis_opencl_gmres_basis_ensure(&s,&slots[0],8,cap,&allocated,&count)==1);
    CHECK(lis_opencl_gmres_basis_ensure(&s,&slots[0],8,cap,&allocated,&count)==1 && calls==1);
    fail_call=2;
    CHECK(lis_opencl_gmres_basis_ensure(&s,&slots[1],8,cap,&allocated,&count)==0);
    CHECK(!slots[1] && allocated==8 && count==1);
    CHECK(lis_opencl_gmres_basis_ensure(&s,&slots[1],8,cap,&allocated,&count)==1);
    CHECK(lis_opencl_gmres_basis_ensure(&s,&slots[2],8,cap,&allocated,&count)==-1);
    CHECK(calls==3 && allocated==16 && count==2 && !slots[2]);
    /* Explicit policy wins over a hostile legacy cap, trace and switch. */
    CHECK(!setenv("LIS_OPENCL_GMRES_LAZY","1",1));
    CHECK(!setenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES","0",1));
    CHECK(!setenv("LIS_OPENCL_GMRES_BASIS_TRACE","1",1));
    CHECK(lis_opencl_gmres_basis_policy(NULL,1,&lazy,&trace,&cap) && lazy && trace && cap==0);
    options.lazy=0;
    CHECK(lis_opencl_gmres_basis_policy(&options,1,&lazy,&trace,&cap) && !lazy && !trace && cap==UINT64_MAX);
    options.lazy=1;options.print=1;
    CHECK(lis_opencl_gmres_basis_policy(&options,1,&lazy,&trace,&cap) && lazy && trace && cap==UINT64_MAX);
    options.cap_configured=1;options.max_bytes=128;
    CHECK(lis_opencl_gmres_basis_policy(&options,1,&lazy,&trace,&cap) && lazy && trace && cap==128);
    options.print=0;
    CHECK(lis_opencl_gmres_basis_policy(&options,0,&lazy,&trace,&cap) && !lazy && trace && cap==UINT64_MAX);
    CHECK(lis_opencl_gmres_basis_policy(NULL,1,&lazy,&trace,&cap) && lazy && trace && cap==0);
    CHECK(lis_opencl_gmres_basis_key(key1,&size1,sizeof(key1),&options));
    options.lazy=-1;options.max_bytes=0;
    CHECK(lis_opencl_gmres_basis_policy(&options,1,&lazy,&trace,&cap) && lazy && !trace && cap==UINT64_MAX);
    CHECK(lis_opencl_gmres_basis_key(key2,&size2,sizeof(key2),&options));
    CHECK(size1==size2 && memcmp(key1,key2,size1));
    /* Effective unlimited profiles have the same full-solve timing key,
     * regardless of whether unlimited was spelled explicitly. */
    memcpy(key1,key2,size2);size1=size2;size2=0;
    options.lazy=1;options.cap_configured=0;
    CHECK(lis_opencl_gmres_basis_key(key2,&size2,sizeof(key2),&options));
    CHECK(size1==size2 && !memcmp(key1,key2,size1));
    size2=0;
    CHECK(!lis_opencl_gmres_basis_key(key2,&size2,size1-1,&options));
    CHECK(!unsetenv("LIS_OPENCL_GMRES_LAZY"));
    CHECK(!unsetenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES"));
    CHECK(!unsetenv("LIS_OPENCL_GMRES_BASIS_TRACE"));
    ok=1;
done:
    for(i=0;i<3;++i)if(slots[i])s.cl.clReleaseMemObject(slots[i]);
    return ok && releases==2;
}

/* Inject a driver allocation failure after V[0],Z[0],V[1],Z[1].
 * Track those real device buffers and require every one to be released
 * before returning from the trial, not only when destroying its state. */
static clReleaseMemObject_t *real_release;
static cl_mem live[4];
static int fault_active,fault_calls,fault_frees;
static cl_mem lis_opencl_test_gmres_basis_create(lis_opencl_state *s,size_t bytes,cl_int *err)
{
    cl_mem mem;
    if(fault_active && ++fault_calls==5) {
        *err=CL_MEM_OBJECT_ALLOCATION_FAILURE;
        return NULL;
    }
    mem=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,err);
    if(fault_active && fault_calls<=4 && *err==CL_SUCCESS && mem)
        live[fault_calls-1]=mem;
    return mem;
}
static cl_int CL_API_CALL fault_release(cl_mem mem)
{
    int i;
    cl_int rc=real_release(mem);
    if(rc==CL_SUCCESS)for(i=0;i<4;++i)if(live[i]==mem) {
        live[i]=NULL;++fault_frees;break;
    }
    return rc;
}

/* Diagonal fixture with either one-step convergence or a genuine restarted
 * Krylov solve. Host x, iterations and residual must be untouched on rejection. */
static int trial(int hard,int restart,int reject,int *iters,double *answer)
{
    enum {N=8};
    lis_opencl_state s={0};
    int ptr[N+1],idx[N],i,iter=-123,ok=0;
    double val[N],b[N],r[N],x[N],res=-123,norm=0,independent=0;
    for(i=0;i<N;++i){
        ptr[i]=idx[i]=i;val[i]=hard?1.+(i%4):2.;
        x[i]=0.25;b[i]=val[i]*(i+1.);r[i]=b[i]-val[i]*x[i];
        norm=hypot(norm,b[i]);
    }
    ptr[N]=N;
    if(reject==2) {
        CHECK(lis_opencl_state_init(&s));
        real_release=s.cl.clReleaseMemObject;
        fault_calls=fault_frees=0;memset(live,0,sizeof(live));
        fault_active=1;s.cl.clReleaseMemObject=fault_release;
    }
    CHECK(lis_opencl_gmres_trial(&s,N,N,ptr,idx,val,b,r,NULL,x,1./norm,1e-10,
        200,restart,&iter,&res)==!reject);
    if(reject) {
        if(reject==2)CHECK(fault_calls==5 && fault_frees==4);
        if(reject==3)CHECK(!s.context && !s.queue && !s.program);
        CHECK(iter==-123 && res==-123);
        for(i=0;i<N;++i)CHECK(x[i]==0.25);
    } else {
        for(i=0;i<N;++i){
            independent=hypot(independent,b[i]-val[i]*x[i]);
            CHECK(fabs(x[i]-(i+1.))<1e-8);
        }
        CHECK(independent/norm<=1e-10 && res<=1e-10);
        CHECK(hard==1?iter>restart:hard==2?iter==4:iter==1);
        *iters=iter;memcpy(answer,x,sizeof(x));
    }
    ok=1;
done:
    fault_active=0;
    lis_opencl_state_destroy(&s);
    return ok;
}

/* Same physical context across ordinary explicit and legacy trials.
 * A failed attempt may not change either public output or the borrowed
 * residual history. A later legacy trial must not inherit that pointer. */
static int scoped_policy_trial(void)
{
    enum {N=8,H=41};
    lis_opencl_state s={0};
    lis_opencl_gmres_options options={1,1,1,128,NULL};
    int ptr[N+1],idx[N],i,iter=-123,ok=0;
    double val[N],b[N],r[N],x[N],history[H],norm=0,res=-123,accepted_res=0;
    for(i=0;i<N;++i){
        ptr[i]=idx[i]=i;val[i]=2.;x[i]=0.25;
        b[i]=2.*(i+1.);r[i]=b[i]-val[i]*x[i];norm=hypot(norm,b[i]);
    }
    ptr[N]=N;
    for(i=0;i<H;++i)history[i]=-42.;
    options.history_out=history;
    CHECK(!setenv("LIS_OPENCL_GMRES_LAZY","1",1));
    CHECK(!setenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES","0",1));
    CHECK(!lis_opencl_gmres_trial_with_policy(&s,N,N,ptr,idx,val,b,r,NULL,x,
        1./norm,1e-12,40,8,&iter,&res,&options));
    CHECK(iter==-123 && res==-123);
    for(i=0;i<N;++i)CHECK(x[i]==0.25);
    for(i=0;i<H;++i)CHECK(history[i]==-42.);
    /* Explicit zero is unlimited and suppresses legacy zero on this trial. */
    options.max_bytes=0;
    CHECK(lis_opencl_gmres_trial_with_policy(&s,N,N,ptr,idx,val,b,r,NULL,x,
        1./norm,1e-12,40,8,&iter,&res,&options));
    CHECK(iter==1 && res<=1e-12 && history[1]==res);
    CHECK(history[0]==-42. && history[2]==-42.);
    accepted_res=res;
    for(i=0;i<N;++i){CHECK(fabs(x[i]-(i+1.))<1e-10);x[i]=0.25;}
    iter=-123;res=-123;
    CHECK(!lis_opencl_gmres_trial(&s,N,N,ptr,idx,val,b,r,NULL,x,
        1./norm,1e-12,40,8,&iter,&res));
    CHECK(iter==-123 && res==-123);
    for(i=0;i<N;++i)CHECK(x[i]==0.25);
    CHECK(history[1]==accepted_res && history[0]==-42. && history[2]==-42.);
    ok=1;
done:
    lis_opencl_state_destroy(&s);
    return ok;
}

int main(int argc,char **argv)
{
    int hard,restart,i,eager,lazy;
    double x[8],y[8];
    CHECK(policy());
    puts("PASS: lazy basis allocator policy and allocation failure");
    if(argc==2 && !strcmp(argv[1],"--policy-only"))return 0;
    CHECK(!setenv("LIS_OPENCL_GMRES_TRACE","1",1));
    CHECK(!setenv("LIS_OPENCL_GMRES_BASIS_TRACE","1",1));
    CHECK(!unsetenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES"));
    for(hard=0;hard<=2;++hard){
        restart=hard==1?2:8;
        CHECK(!setenv("LIS_OPENCL_GMRES_LAZY","0",1));
        CHECK(trial(hard,restart,0,&eager,x));
        CHECK(!setenv("LIS_OPENCL_GMRES_LAZY","1",1));
        CHECK(trial(hard,restart,0,&lazy,y));
        CHECK(eager==lazy);
        for(i=0;i<8;++i)CHECK(fabs(x[i]-y[i])<=1e-12);
    }
    if(argc==2 && !strcmp(argv[1],"--optimized"))return 0;
    /* Reject after a completed Arnoldi step and after allocating Z[1]
     * but before V[2]; the next trial must start fresh. */
    CHECK(!setenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES","256",1));
    CHECK(trial(1,2,1,&lazy,y));
    CHECK(!setenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES","bad",1));
    CHECK(trial(1,2,3,&lazy,y));
    CHECK(!unsetenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES"));
    CHECK(trial(1,2,2,&lazy,y));
    CHECK(trial(1,2,0,&lazy,y));
    CHECK(scoped_policy_trial());
    puts("PASS: FP64 scoped Krylov policy and transactional history on reused state");
    puts("PASS: FP64 lazy basis early convergence, restart, rejection and recovery");
    return 0;
done:
    return 1;
}
