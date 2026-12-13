/* Independent host-only fixed-pattern ISAI least-squares contract. */
#define _POSIX_C_SOURCE 200809L
#include "../src/matvec/lis_matvec_opencl.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define N 5
#define CAP 2
static double row_defect(int row,int start,int end,const int *j,const double *v,
                         double T[N][N])
{
    double r[N]={0},norm=0.;
    r[row]=1.;
    for(int k=start;k<end;++k)
        for(int c=0;c<N;++c)r[c]-=v[k]*T[j[k]][c];
    for(int c=0;c<N;++c)norm=hypot(norm,r[c]);
    return norm;
}
static int check_factor(int upper)
{
    int counts[N],idx[N][N],*indices[N],mp[N+1],lp[N+1],mj[N*CAP],lj[N*CAP];
    double vals[N][N],*values[N],d[N],mv[N*CAP],lv[N*CAP],T[N][N]={{0}};
    uint64_t basework,lswork;
    int improved=0;
    for(int i=0;i<N;++i){
        indices[i]=idx[i];values[i]=vals[i];counts[i]=0;
        T[i][i]=upper?1.+.25*i:1.;d[i]=1./T[i][i];
        for(int j=0;j<N;++j)if(upper?j>i:j<i){
            double v=((i+j)%2?-.7:1.6)+.1*(i+j);
            idx[i][counts[i]]=j;vals[i][counts[i]++]=v;T[i][j]=v;
        }
    }
    if(setenv("LIS_OPENCL_ISAI_LS","0",1) ||
       !lis_native_isai_rows(N,upper,CAP,0.,counts,indices,values,d,mp,mj,mv,&basework) ||
       setenv("LIS_OPENCL_ISAI_LS","1",1) ||
       !lis_native_isai_rows(N,upper,CAP,0.,counts,indices,values,d,lp,lj,lv,&lswork))return 0;
    if(basework!=lswork || memcmp(mp,lp,sizeof(mp)) ||
       memcmp(mj,lj,(size_t)mp[N]*sizeof(int)))return 0;
    for(int i=0;i<N;++i){
        double a=row_defect(i,mp[i],mp[i+1],mj,mv,T);
        double b=row_defect(i,lp[i],lp[i+1],lj,lv,T);
        if(!isfinite(a) || !isfinite(b) || b>a+1e-12)return 0;
        if(b<a-1e-8)++improved;
    }
    if(!improved)return 0;
    /* LS construction remains FP64. Check decoded FP32 payload independently
     * against the original coefficients and triangular row residuals. */
    {
        float packed[N*CAP];int16_t scale[N];
        double decoded[N*CAP];
        if(!lis_native_isai_pack(N,1,lp,lj,lv,packed,scale))return 0;
        for(int i=0;i<N;++i){
            double largest=0.;
            for(int k=lp[i];k<lp[i+1];++k)largest=fmax(largest,fabs(lv[k]));
            for(int k=lp[i];k<lp[i+1];++k){
                decoded[k]=ldexp((double)packed[k],scale[i]);
                if(!isfinite(decoded[k]) || fabs(decoded[k]-lv[k])>1e-7*largest ||
                   (lj[k]==i && decoded[k]==0.))return 0;
            }
            if(row_defect(i,lp[i],lp[i+1],lj,decoded,T)>
               row_defect(i,lp[i],lp[i+1],lj,lv,T)+1e-5)return 0;
        }
    }
    /* With ample work, ranked and sequential modes refine identical rows. */
    {
        int p[N+1],j[N*CAP];double v[N*CAP];uint64_t work;
        if(setenv("LIS_OPENCL_ISAI_LS","2",1) ||
           !lis_native_isai_rows(N,upper,CAP,0.,counts,indices,values,d,p,j,v,&work) ||
           work!=lswork || memcmp(p,lp,sizeof(p)) ||
           memcmp(j,lj,(size_t)p[N]*sizeof(int)) ||
           memcmp(v,lv,(size_t)p[N]*sizeof(double)))return 0;
        if(setenv("LIS_OPENCL_ISAI_LS","1",1))return 0;
    }
    /* Full triangular pattern must retain an accurate inverse. */
    {
        int p[N+1],j[N*N];double v[N*N];uint64_t work;
        if(!lis_native_isai_rows(N,upper,N,0.,counts,indices,values,d,p,j,v,&work))return 0;
        for(int i=0;i<N;++i)if(row_defect(i,p[i],p[i+1],j,v,T)>1e-10)return 0;
    }
    /* A budget rejection cannot publish different coefficients. */
    {
        int seen[N]={0},stamp=0;
        double slots[N],v=1.,defect=2.;
        int row=upper?0:N-1;
        uint64_t work=LIS_NATIVE_ISAI_LS_WORK;
        if(lis_native_isai_ls_row(row,upper,1,counts,indices,values,d,
              seen,slots,&stamp,&row,&v,&defect,&work)!=-1 ||
           v!=1. || defect!=2. || work!=LIS_NATIVE_ISAI_LS_WORK)return 0;
    }
    printf("ISAI_LS_HOST upper=%d improved=%d same_pattern=1 PASS\n",upper,improved);
    return 1;
}
/* Inject every device allocation failure, including the second factor.
 * No ICD is required: mock objects own one byte and must be released once. */
static int fail_at,allocs,live;
static cl_mem CL_API_CALL mock_buffer(cl_context c,cl_mem_flags f,size_t n,void *v,cl_int *err)
{
    (void)c;(void)f;(void)n;(void)v;
    if(++allocs==fail_at){*err=CL_MEM_OBJECT_ALLOCATION_FAILURE;return NULL;}
    void *p=malloc(1);*err=p?CL_SUCCESS:CL_OUT_OF_HOST_MEMORY;if(p)++live;return (cl_mem)p;
}
static cl_kernel CL_API_CALL mock_kernel(cl_program p,const char *name,cl_int *err)
{
    (void)p;(void)name;return (cl_kernel)mock_buffer(NULL,0,1,NULL,err);
}
static cl_int CL_API_CALL mock_release_mem(cl_mem p){free(p);--live;return CL_SUCCESS;}
static cl_int CL_API_CALL mock_release_kernel(cl_kernel p){free(p);--live;return CL_SUCCESS;}
static int check_retry(void)
{
    int counts[N]={0},*idx[N]={0};double *vals[N]={0},d[N];
    for(int i=0;i<N;++i)d[i]=1.;
    if(setenv("LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP","2",1) ||
       setenv("LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP","2",1) ||
       setenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","fp64",1) ||
       setenv("LIS_OPENCL_ILU_NATIVE_ISAI_LANES","1",1) ||
       setenv("LIS_OPENCL_ISAI_BUILD_THREADS","1",1) ||
       setenv("LIS_OPENCL_ISAI_CACHE","0",1) || setenv("LIS_OPENCL_ISAI_REFRESH","0",1))return 0;
    for(int mode=0;mode<=2;++mode){
        char opt[2]={(char)('0'+mode),0};if(setenv("LIS_OPENCL_ISAI_LS",opt,1))return 0;
        for(int k=1;k<=9;++k){
            lis_opencl_state s={0};s.cl.clCreateBuffer=mock_buffer;s.cl.clCreateKernel=mock_kernel;
            s.cl.clReleaseMemObject=mock_release_mem;s.cl.clReleaseKernel=mock_release_kernel;
            fail_at=k;allocs=live=0;
            if(lis_native_isai_prepare(&s,N,counts,idx,vals,counts,idx,vals,d) || live){
                fprintf(stderr,"ISAI_LS_RETRY mode=%d allocation=%d live=%d FAIL\n",mode,k,live);
                lis_opencl_ilu_destroy(&s);return 0;
            }
            fail_at=allocs=0;
            if(!lis_native_isai_prepare(&s,N,counts,idx,vals,counts,idx,vals,d) || live!=9){lis_opencl_ilu_destroy(&s);return 0;}
            lis_opencl_ilu_destroy(&s);if(live)return 0;
        }
        printf("ISAI_LS_RETRY mode=%d allocation_failures=9 PASS\n",mode);
    }
    return 1;
}
/* Candidate setup must release only its own allocations on rejection. */
static int check_candidate_retry(void)
{
    int counts[N]={0},*idx[N]={0};double *vals[N]={0},d[N];
    if(unsetenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE") ||
       setenv("LIS_OPENCL_ISAI_LS","0",1))return 0;
    for(int i=0;i<N;++i)d[i]=1.;
    for(int k=1;k<=9;++k){
        lis_opencl_state s={0};lis_opencl_ilu exact;cl_int err;
        s.cl.clCreateBuffer=mock_buffer;s.cl.clCreateKernel=mock_kernel;
        s.cl.clReleaseMemObject=mock_release_mem;s.cl.clReleaseKernel=mock_release_kernel;
        fail_at=allocs=live=0;
        s.ilu.n=N;s.ilu.ready=1;
        s.ilu.diag=mock_buffer(NULL,0,1,NULL,&err);
        s.ilu.level=mock_kernel(NULL,"exact",&err);
        for(int i=0;i<2;++i){
            s.ilu.tri[i].ptr=mock_buffer(NULL,0,1,NULL,&err);
            s.ilu.tri[i].idx=mock_buffer(NULL,0,1,NULL,&err);
            s.ilu.tri[i].val=mock_buffer(NULL,0,1,NULL,&err);
            s.ilu.tri[i].order=mock_buffer(NULL,0,1,NULL,&err);
            s.ilu.tri[i].offset=calloc(2,sizeof(int));s.ilu.tri[i].levels=1;
            if(!s.ilu.tri[i].offset){lis_opencl_ilu_destroy(&s);return 0;}
        }
        memcpy(&exact,&s.ilu,sizeof(exact));
        if(setenv("LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP","invalid",1) ||
           lis_native_isai_prepare_candidate(&s,N,counts,idx,vals,counts,idx,vals,d) ||
           memcmp(&exact,&s.ilu,sizeof(exact)) ||
           setenv("LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP","2",1)){
            lis_opencl_ilu_destroy(&s);return 0;
        }
        fail_at=k;allocs=0;
        if(lis_native_isai_prepare_candidate(&s,N,counts,idx,vals,counts,idx,vals,d) ||
           live!=10 || s.disabled || memcmp(&exact,&s.ilu,sizeof(exact))){
            fprintf(stderr,"ISAI_CANDIDATE_RETRY allocation=%d live=%d ready=%d FAIL\n",k,live,s.ilu.ready);
            lis_opencl_ilu_destroy(&s);return 0;
        }
        fail_at=allocs=0;
        if(!lis_native_isai_prepare_candidate(&s,N,counts,idx,vals,counts,idx,vals,d) || live!=19 ||
           !lis_opencl_adaptive_isai_drop(&s) || live!=10 || memcmp(&exact,&s.ilu,sizeof(exact))){
            lis_opencl_ilu_destroy(&s);return 0;
        }
        lis_opencl_ilu_destroy(&s);if(live)return 0;
    }
    puts("PASS: ISAI candidate nine allocation failures preserve exact ILU and permit retry");
    return 1;
}
int main(void)
{
    lis_native_isai_ls_candidate rows[]={{.5,4},{2.,3},{2.,1},{.2,0}};
    qsort(rows,4,sizeof(rows[0]),lis_native_isai_ls_compare);
    if(rows[0].row!=1 || rows[1].row!=3 || rows[2].row!=4 || rows[3].row!=0)return 1;
    {
        uint64_t work=7;
        if(lis_native_isai_ls_charge(&work,4,10) || work!=7 ||
           !lis_native_isai_ls_charge(&work,3,10) || work!=10)return 1;
    }
    {
        /* A quantized zero diagonal cannot be admitted. */
        int p[]={0,2,3},j[]={0,1,1};
        double v[]={ldexp(1.,-1000),1.,1.};
        float packed[3];int16_t scale[2];
        if(lis_native_isai_pack(2,1,p,j,v,packed,scale))return 1;
    }
    if(!check_factor(0) || !check_factor(1) || !check_retry() || !check_candidate_retry())return 1;
    puts("PASS: row-scaled FP32 LS storage and zero-diagonal rejection");
    puts("PASS: fixed-pattern ISAI LS independent triangular residual and work rejection");
    return 0;
}
