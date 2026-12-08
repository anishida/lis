#include "../src/matvec/lis_matvec_opencl.h"
#include <math.h>
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e); rc=1; goto done; } } while(0)
static cl_int CL_API_CALL failed_event_status(cl_event event,cl_event_info key,
    size_t bytes,void *value,size_t *written)
{
    (void)event;
    if(key!=CL_EVENT_COMMAND_EXECUTION_STATUS || bytes!=sizeof(cl_int) || !value)
        return CL_INVALID_VALUE;
    *(cl_int *)value=-1;
    if(written) *written=sizeof(cl_int);
    return CL_SUCCESS;
}
/* Deterministic irregular CSR, exact-byte cache checks across two dimensions,
 * and independent CPU accumulation. Values and products are binary fractions. */
static int test_irregular_csr(void)
{
    enum { N=1021, M=257, MAX_NNZ=N*13 };
    int *ptr=NULL,*idx=NULL,*p2=NULL,*i2=NULL;
    double *val=NULL,*x=NULL,*y=NULL,*v2=NULL;
    lis_opencl_state s={0};
    uint32_t rng=UINT32_C(0x519c3f21);
    int i,j,nz=0,nz2=0,pass,ok=0;
    ptr=malloc((N+1)*sizeof(*ptr));idx=malloc(MAX_NNZ*sizeof(*idx));
    val=malloc(MAX_NNZ*sizeof(*val));x=malloc(N*sizeof(*x));y=malloc(N*sizeof(*y));
    p2=malloc((M+1)*sizeof(*p2));i2=malloc(M*sizeof(*i2));v2=malloc(M*sizeof(*v2));
    if(!ptr||!idx||!val||!x||!y||!p2||!i2||!v2)goto done;
    for(i=0;i<N;++i){
        int width;
        rng=rng*UINT32_C(1664525)+UINT32_C(1013904223);
        width=(int)((rng>>16)%14);ptr[i]=nz;
        x[i]=(double)(i%31-15)/8.0;
        for(j=0;j<width;++j){
            rng=rng*UINT32_C(1664525)+UINT32_C(1013904223);
            idx[nz]=(int)(rng%N);val[nz++]=(double)((int)((rng>>20)%37)-18)/16.0;
        }
    }
    ptr[N]=nz;
    for(i=0;i<M;++i){p2[i]=nz2;i2[nz2]=i;v2[nz2++]=2.0;}
    p2[M]=nz2;
    for(pass=0;pass<4;++pass){
        if(pass==1)x[0]+=1.0;
        if(pass==2){idx[0]=(idx[0]+1)%N;val[0]+=0.5;}
        if(pass==3){
            if(!lis_opencl_csr_spmv_cached(&s,M,nz2,p2,i2,v2,x,y))goto done;
            for(i=0;i<M;++i)if(y[i]!=2.0*x[i])goto done;
        }
        if(!lis_opencl_csr_spmv_cached(&s,N,nz,ptr,idx,val,x,y))goto done;
        for(i=0;i<N;++i){
            double want=0;
            for(j=ptr[i];j<ptr[i+1];++j)want+=val[j]*x[idx[j]];
            if(y[i]!=want)goto done;
        }
        if(s.matrix_uploads!=(size_t)(pass==0||pass==1?3:pass==2?5:11))goto done;
    }
    ok=1;
done:
    lis_opencl_state_destroy(&s);
    free(ptr);free(idx);free(val);free(x);free(y);free(p2);free(i2);free(v2);
    return ok;
}

static clReleaseEvent_t *real_release;
static int release_calls;
static cl_int CL_API_CALL failed_event_release(cl_event event)
{
    ++release_calls;
    if(release_calls==1 && real_release(event)!=CL_SUCCESS)return CL_INVALID_EVENT;
    return CL_INVALID_EVENT;
}

int main(int argc,char **argv)
{
    lis_opencl_state s={0};
    int ptr[]={0,2,2,4,5},idx[]={0,2,1,3,3};
    double val[]={2,-1,3,4,-2},x[]={1,2,3,4},y[]={99,99,99,99};
    int rc=0,required=argc==2 && !strcmp(argv[1],"--require-device");
    int unavailable=argc==2 && !strcmp(argv[1],"--require-unavailable");
    CHECK(argc==1 || required || unavailable);
    CHECK(!lis_opencl_csr_spmv_cached(&s,0,5,ptr,idx,val,x,y));
    if(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y)) {
        CHECK(!required && s.disabled && !s.cl.handle);
        CHECK(y[0]==99 && y[1]==99 && y[2]==99 && y[3]==99);
        puts("PASS: missing runtime leaves output unchanged"); goto done;
    }
    CHECK(!unavailable);
    CHECK(y[0]==-1 && y[1]==0 && y[2]==22 && y[3]==-8 && s.matrix_uploads==3);
    x[0]=3; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==3 && s.matrix_uploads==3);
    val[0]=4; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==9 && s.matrix_uploads==4);
    idx[1]=0; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==9 && s.matrix_uploads==5);
    ptr[1]=1; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-3 && s.matrix_uploads==6);
    idx[0]=4; CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-3 && s.matrix_uploads==6);
    puts("PASS: actual scalar CSR, exact cache reuse, mutations and invalid index rejection");
    idx[0]=0;
#ifdef LIS_OPENCL_IDLE_CACHE
    if(lis_opencl_cache_enabled()) {
        cl_context context=s.context;cl_program program=s.program;
        lis_opencl_state_release(&s,1);
        CHECK(lis_opencl_idle.context==context && lis_opencl_idle.program==program);
        CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
        CHECK(s.context==context && s.program==program && s.matrix_uploads==3);
        CHECK(!lis_opencl_idle.context && y[0]==12 && y[1]==-3);
        puts("PASS: idle context and program reused with fresh matrix buffers");
    }
#endif
    { size_t uploads=s.matrix_uploads,calls=s.spmv_scalar_calls;
      double before[4];memcpy(before,y,sizeof(y));
      s.cl.clGetEventInfo=failed_event_status;
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(!memcmp(before,y,sizeof(y)) && s.disabled && !s.cl.handle);
      CHECK(s.matrix_uploads==uploads && s.spmv_scalar_calls==calls);
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(!memcmp(before,y,sizeof(y)));
    }
    puts("PASS: failed kernel event rejects output, preserves counters and disables solve offload");
    lis_opencl_state_destroy(&s);
    CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    { double before[4];memcpy(before,y,sizeof(y));
      real_release=s.cl.clReleaseEvent;release_calls=0;
      s.cl.clReleaseEvent=failed_event_release;
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(release_calls==1 && s.disabled && !memcmp(before,y,sizeof(y)));
    }
    CHECK(test_irregular_csr());
    puts("PASS: irregular 1021-row CSR, dimension changes and event release failure");
done:
    lis_opencl_state_destroy(&s);
    lis_opencl_cache_clear();
    return rc;
}
