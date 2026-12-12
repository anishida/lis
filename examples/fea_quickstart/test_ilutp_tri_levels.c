/* Compare actual scheduled and serial symbolic ILUTP factor application.
 * Instrumented builds assert actual OpenMP team sizes, not just output. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(_OPENMP) && !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define N 256
#define LARGE_N 196608
#ifdef LIS_TEST_ILUTP_TRI
extern LIS_INT lis_test_ilutp_tri_stats(LIS_PRECON,int*,int*,LIS_INT*,LIS_INT*);
#endif
#define CHECK(c) do{if(!(c)){fprintf(stderr,"tri level line %d: %s\n",__LINE__,#c);goto done;}}while(0)
#define OK(c) CHECK((c)==LIS_SUCCESS)
static int run(int narrow,int mode,int large,int capacity)
{
    LIS_MATRIX a=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,y=NULL,r=NULL;
    LIS_INT i,j,k,step,adj,n=large?LARGE_N:N;
    LIS_INT *ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
    LIS_REAL bn,rn;
    int fail=1,threads;
    const char *opt="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 3 -ilutp_full_limit 100000 -scale none";
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,n));
    if(large){
        /* Independent nonsymmetric 2x2 blocks: two wide levels and enough
         * work for the unmodified production mode-4 heuristic to choose
         * parallel L and U. Sorted CSR avoids expensive entry insertion. */
        OK(lis_matrix_malloc_csr(n,2*n,&ptr,&index,&value));
        for(i=0;i<n;i++){
            ptr[i]=2*i;
            index[2*i]=i&~1;index[2*i+1]=(i&~1)+1;
            value[2*i]=(i%2)?-0.7:4.0;
            value[2*i+1]=(i%2)?4.0:-0.4;
        }
        ptr[n]=2*n;
        OK(lis_matrix_set_csr(2*n,ptr,index,value,a));
        ptr=NULL;index=NULL;value=NULL;
    }else for(i=0;i<n;i++){
        LIS_INT lo=narrow?(i?i-1:0):(i/8)*8;
        LIS_INT hi=narrow?(i+1<n?i+1:i):(i/8)*8+7;
        for(j=lo;j<=hi;j++){
            if(!narrow && i!=j && abs((int)(i-j))>1)continue;
            OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0:(j<i?-0.7:-0.4),a));
        }
    }
    if(!large)OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));
    OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));OK(lis_solver_set_option((char*)opt,s));
    if(mode==4)OK(lis_solver_set_option("-ilutp_reuse 4",s));
    if(large)OK(lis_solver_set_option("-ilutp_md 2 -ilutp_full_limit 1000000",s));
    CHECK(s->ilutp_reuse==mode);
    OK(lis_solver_set_matrix(a,s));OK(lis_precon_create(s,&pc));
    CHECK(pc && pc->ilutp_reuse && pc->ilutp_symbolic_valid);
    s->precon=pc;
    OK(lis_vector_duplicate(a,&b));OK(lis_vector_duplicate(a,&x));
    OK(lis_vector_duplicate(a,&y));OK(lis_vector_duplicate(a,&r));
    for(step=0;step<3;step++){
        if(step){
            for(k=0;k<a->nnz;k++)a->value[k]*=1.01;
            OK(lis_matrix_mark_values_changed(a));
            omp_set_num_threads(capacity);
            OK(lis_precon_update_ilut_frozen(s,pc));
        }
        for(i=0;i<n;i++)b->value[i]=1+sin((i+step)*0.13);
        OK(lis_vector_nrm2(b,&bn));
        for(adj=0;adj<2;adj++){
            omp_set_num_threads(1);
            if(adj)OK(lis_psolveh_dispatch(s,b,x));else OK(lis_psolve_dispatch(s,b,x));
            for(threads=2;threads<=capacity;threads++){
                omp_set_num_threads(threads);
                if(adj)OK(lis_psolveh_dispatch(s,b,y));else OK(lis_psolve_dispatch(s,b,y));
                CHECK(memcmp(x->value,y->value,(size_t)n*sizeof(LIS_SCALAR))==0);
                if(!adj){
#ifdef LIS_TEST_ILUTP_TRI
                    int lower,upper;LIS_INT lw,uw;
                    OK(lis_test_ilutp_tri_stats(pc,&lower,&upper,&lw,&uw));
                    if((mode==3&&!narrow)||large){
                        CHECK(lower>=2 && upper>=2);
                        CHECK(lw>=2*lower && uw>=2*upper);
                    }
                    if(mode==4&&!large)CHECK(lower==1 && upper==1);
                    if(step==0)printf("mode=%d n=%lld requested=%d actual L/U=%d/%d widths=%lld/%lld\n",
                        mode,(long long)n,threads,lower,upper,(long long)lw,(long long)uw);
#endif
                    OK(lis_matvec(a,y,r));OK(lis_vector_axpy(-1,b,r));
                    OK(lis_vector_nrm2(r,&rn));CHECK(isfinite((double)rn)&&rn/bn<1e-12);
                }
                OK(lis_vector_copy(b,y));
                if(adj)OK(lis_psolveh_dispatch(s,y,y));else OK(lis_psolve_dispatch(s,y,y));
                CHECK(memcmp(x->value,y->value,(size_t)n*sizeof(LIS_SCALAR))==0);
            }
        }
    }
    printf("ILUTP mode %d %s n=%lld: bitwise serial agreement, transpose, alias and refresh PASS\n",mode,narrow?"chain":"wide",(long long)n);
    fail=0;
done:
    omp_set_num_threads(capacity);
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(y)lis_vector_destroy(y);
    if(r)lis_vector_destroy(r);
    if(a)lis_matrix_destroy(a);
    lis_free(ptr);lis_free(index);lis_free(value);
    return fail;
}
/* Verify that the new modes do not bypass the existing symbolic
 * configuration guards. Neither a rejected setup nor parser failure
 * is treated as a successful serial fallback. */
static int reject_unsupported(void)
{
    LIS_MATRIX a=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_INT rc;int mode,j,fail=1;
    const char *invalid[]={"-ilutp 2","-ilutp_threshold 0.5",
        "-ilutp_md 0","-ilutp_full 0","-ilutp_symbolic 0","-scale jacobi"};
    const char *bad_options[]={"-ilutp_reuse 5","-ilutp_reuse -1",
        "-ilutp_reuse 03","-ilutp_md 3","-ilutp_symbolic 2"};
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,2));
    OK(lis_matrix_set_value(LIS_INS_VALUE,0,0,2,a));
    OK(lis_matrix_set_value(LIS_INS_VALUE,1,1,3,a));
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));
    for(j=0;j<(int)(sizeof(bad_options)/sizeof(bad_options[0]));j++)
        CHECK(lis_solver_set_option((char*)bad_options[j],s)==LIS_ERR_ILL_ARG);
    lis_solver_destroy(s);s=NULL;
    for(mode=3;mode<=4;mode++)for(j=0;j<(int)(sizeof(invalid)/sizeof(invalid[0]));j++){
        OK(lis_solver_create(&s));
        OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 3 -scale none",s));
        if(mode==4)OK(lis_solver_set_option("-ilutp_reuse 4",s));
        OK(lis_solver_set_option((char*)invalid[j],s));
        OK(lis_solver_set_matrix(a,s));
        rc=lis_precon_create(s,&pc);
        if(rc)pc=NULL; /* create owns cleanup on failure */
        CHECK(rc==LIS_ERR_NOT_IMPLEMENTED);
        lis_solver_destroy(s);s=NULL;
    }
    puts("ILUTP mode 3/4 unsupported combinations and parser: PASS");
    fail=0;
done:
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(a)lis_matrix_destroy(a);
    return fail;
}
int main(int argc,char **argv){
    int fail,capacity;
    omp_set_dynamic(0);
    /* Symbolic ILUTP reuse modes 3/4 require INT32 in the existing
     * production admission guard. Do not expect successful setup for
     * an explicitly unsupported integer width. Other INT64 ILUTP
     * regressions still run normally. */
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=sizeof(double)){
        puts("SKIP: symbolic ILUTP triangular levels require INT32/FP64");
        return 77;
    }
    if(lis_initialize(&argc,&argv))return 1;
    capacity=omp_get_max_threads();
    if(capacity>omp_get_num_procs())capacity=omp_get_num_procs();
    if(capacity>omp_get_thread_limit())capacity=omp_get_thread_limit();
    if(capacity>8)capacity=8; /* regression cost bound, include 3/5/6/7 */
    if(capacity<2){lis_finalize();return 77;}
    omp_set_num_threads(capacity);
    fail=run(0,3,0,capacity)|run(1,3,0,capacity)|
         run(0,4,0,capacity)|run(1,4,0,capacity)|
         run(0,4,1,capacity)|reject_unsupported();
    if(lis_finalize())return 1;
    return fail;
}
#else
int main(void){return 77;}
#endif
