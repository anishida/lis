/* Symbolic ILUTP mode 3: compare scheduled and serial factor application
 * on wide disconnected nonsymmetric blocks and a narrow dependency chain. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(_OPENMP) && !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define N 256
#define CHECK(c) do{if(!(c)){fprintf(stderr,"tri level line %d: %s\n",__LINE__,#c);goto done;}}while(0)
#define OK(c) CHECK((c)==LIS_SUCCESS)
static int run(int narrow,int mode)
{
    LIS_MATRIX a=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,y=NULL,r=NULL;
    LIS_INT i,j,k,step,adj;
    LIS_REAL bn,rn;
    int fail=1,capacity=omp_get_max_threads(),threads;
    const char *opt="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 3 -ilutp_full_limit 100000 -scale none";
    CHECK(capacity>=2 && capacity<=64);
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,N));
    for(i=0;i<N;i++){
        LIS_INT lo=narrow?(i?i-1:0):(i/8)*8;
        LIS_INT hi=narrow?(i+1<N?i+1:i):(i/8)*8+7;
        for(j=lo;j<=hi;j++){
            if(!narrow && i!=j && abs((int)(i-j))>1)continue;
            OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0:(j<i?-0.7:-0.4),a));
        }
    }
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));OK(lis_solver_set_option((char*)opt,s));
    if(mode==4)OK(lis_solver_set_option("-ilutp_reuse 4",s));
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
        for(i=0;i<N;i++)b->value[i]=1+sin((i+step)*0.13);
        OK(lis_vector_nrm2(b,&bn));
        for(adj=0;adj<2;adj++){
            omp_set_num_threads(1);
            if(adj)OK(lis_psolveh_dispatch(s,b,x));else OK(lis_psolve_dispatch(s,b,x));
            for(threads=2;threads<=capacity;threads*=2){
                omp_set_num_threads(threads);
                if(adj)OK(lis_psolveh_dispatch(s,b,y));else OK(lis_psolve_dispatch(s,b,y));
                CHECK(memcmp(x->value,y->value,N*sizeof(LIS_SCALAR))==0);
                if(!adj){
                    OK(lis_matvec(a,y,r));OK(lis_vector_axpy(-1,b,r));
                    OK(lis_vector_nrm2(r,&rn));CHECK(isfinite((double)rn)&&rn/bn<1e-12);
                }
                OK(lis_vector_copy(b,y));
                if(adj)OK(lis_psolveh_dispatch(s,y,y));else OK(lis_psolve_dispatch(s,y,y));
                CHECK(memcmp(x->value,y->value,N*sizeof(LIS_SCALAR))==0);
            }
        }
    }
    printf("ILUTP mode %d %s: bitwise serial agreement, transpose, alias and refresh PASS\n",mode,narrow?"chain":"wide");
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
    return fail;
}
int main(int argc,char **argv){
    int fail;
    if(lis_initialize(&argc,&argv))return 1;
    fail=run(0,3)|run(1,3)|run(0,4)|run(1,4);
    if(lis_finalize())return 1;
    return fail;
}
#else
int main(void){return 77;}
#endif
