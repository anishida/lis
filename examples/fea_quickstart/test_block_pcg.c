/* Real-double serial native Block PCG regression. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "fea_dof_scale.h"
#include <stdio.h>
#include <float.h>

#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define N 8
#define K 2
#define CHECK(c) do { if(!(c)){fprintf(stderr,"PCG line %d: %s\n",__LINE__,#c);goto done;} } while(0)
#define OK(c) CHECK((c)==LIS_SUCCESS)
static int run(void)
{
    LIS_MATRIX A=NULL,C=NULL;
    LIS_VECTOR b[K]={NULL},x[K]={NULL},truth[K]={NULL},d=NULL,r=NULL;
    LIS_INT i,j,steps=0,scalar[K],base_steps,pcg_steps,group_steps,rc;
    LIS_REAL rel[K],norm,bnorm;
    double diag[N]={1,2,3,4,1e6,2e6,3e6,4e6},inv[N],bad[N];
    unsigned char classes[N]={0,0,0,0,1,1,1,1};
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 1;
    CHECK(fea_dof_inverse_diagonal(N,2,classes,diag,inv)==0);
    for(i=0;i<N;i++){
        double expected=i<4?0.25:0.25e-6;
        CHECK(fabs(inv[i]-expected)<=4*DBL_EPSILON*expected);
    }
    for(i=0;i<N;i++)bad[i]=17;
    classes[0]=2;
    CHECK(fea_dof_inverse_diagonal(N,2,classes,diag,bad)==1 && bad[0]==17);
    classes[0]=0;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));
    OK(lis_matrix_set_size(A,0,N));
    for(i=0;i<N;i++)OK(lis_matrix_set_value(LIS_INS_VALUE,i,i,diag[i],A));
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_vector_duplicate(A,&d));OK(lis_vector_duplicate(A,&r));
    for(j=0;j<K;j++){
        OK(lis_vector_duplicate(A,&b[j]));OK(lis_vector_duplicate(A,&x[j]));
        OK(lis_vector_duplicate(A,&truth[j]));
        for(i=0;i<N;i++)OK(lis_vector_set_value(LIS_INS_VALUE,i,
                      j==0?1.0:((i%2)?2.0:-1.0),truth[j]));
        OK(lis_matvec(A,truth[j],b[j]));OK(lis_vector_set_all(0,x[j]));
    }
    OK(lis_solve_block_cg(A,K,b,x,100,1e-10,&steps,scalar,rel));
    base_steps=steps+(scalar[0]>scalar[1]?scalar[0]:scalar[1]);
    for(i=0;i<N;i++)OK(lis_vector_set_value(LIS_INS_VALUE,i,1.0/diag[i],d));
    for(j=0;j<K;j++)OK(lis_vector_set_all(0,x[j]));
    OK(lis_solve_block_pcg_diag(A,K,b,x,d,100,1e-10,&steps,scalar,rel));
    pcg_steps=steps+(scalar[0]>scalar[1]?scalar[0]:scalar[1]);
    CHECK(steps==1 && scalar[0]==0 && scalar[1]==0 && pcg_steps<base_steps);
    for(j=0;j<K;j++){
        OK(lis_matvec(A,x[j],r));OK(lis_vector_axpy(-1,b[j],r));
        OK(lis_vector_nrm2(r,&norm));OK(lis_vector_nrm2(b[j],&bnorm));
        CHECK(isfinite((double)norm) && norm/bnorm<=1e-10 && rel[j]<=1e-10);
        OK(lis_vector_copy(x[j],r));OK(lis_vector_axpy(-1,truth[j],r));
        OK(lis_vector_nrm2(r,&norm));CHECK(norm<1e-8);
    }
    /* Exact warm start, zero iteration budget. */
    OK(lis_solve_block_pcg_diag(A,K,b,x,d,0,1e-10,&steps,scalar,rel));
    CHECK(steps==0 && scalar[0]==0 && scalar[1]==0);
    /* Repeated RHS triggers scalar recovery with the same preconditioner. */
    OK(lis_vector_copy(b[0],b[1]));
    for(j=0;j<K;j++)OK(lis_vector_set_all(0,x[j]));
    OK(lis_solve_block_pcg_diag(A,K,b,x,d,2,1e-10,&steps,scalar,rel));
    CHECK(steps==0 && scalar[0]==1 && scalar[1]==1);
    /* Group weights: same effective spectrum in both DOF classes. */
    OK(lis_matvec(A,truth[1],b[1]));
    for(i=0;i<N;i++)OK(lis_vector_set_value(LIS_INS_VALUE,i,inv[i],d));
    for(j=0;j<K;j++)OK(lis_vector_set_all(0,x[j]));
    OK(lis_solve_block_pcg_diag(A,K,b,x,d,100,1e-10,&steps,scalar,rel));
    group_steps=steps+(scalar[0]>scalar[1]?scalar[0]:scalar[1]);
    CHECK(rel[0]<=1e-10 && rel[1]<=1e-10);
    for(j=0;j<K;j++){
        OK(lis_matvec(A,x[j],r));OK(lis_vector_axpy(-1,b[j],r));
        OK(lis_vector_nrm2(r,&norm));OK(lis_vector_nrm2(b[j],&bnorm));
        CHECK(isfinite((double)norm) && norm/bnorm<=1e-10);
    }
    for(j=0;j<K;j++)OK(lis_vector_set_all(0,x[j]));
    rc=lis_solve_block_pcg_diag(A,K,b,x,d,0,1e-10,&steps,scalar,rel);
    CHECK(rc==LIS_MAXITER && steps==0 && scalar[0]==0 && scalar[1]==0);
    CHECK(lis_solve_block_pcg_diag(A,K,b,x,x[0],10,1e-10,&steps,scalar,rel)==LIS_ERR_ILL_ARG);
    CHECK(lis_solve_block_pcg_diag(A,K,b,x,NULL,10,1e-10,&steps,scalar,rel)==LIS_ERR_ILL_ARG);
    OK(lis_vector_set_value(LIS_INS_VALUE,0,-1,d));
    CHECK(lis_solve_block_pcg_diag(A,K,b,x,d,10,1e-10,&steps,scalar,rel)==LIS_ERR_ILL_ARG);
    OK(lis_vector_set_value(LIS_INS_VALUE,0,NAN,d));
    CHECK(lis_solve_block_pcg_diag(A,K,b,x,d,10,1e-10,&steps,scalar,rel)==LIS_ERR_ILL_ARG);
    OK(lis_vector_set_value(LIS_INS_VALUE,0,0,d));
    CHECK(lis_solve_block_pcg_diag(A,K,b,x,d,10,1e-10,&steps,scalar,rel)==LIS_ERR_ILL_ARG);
    printf("manufactured diagonal SPD: block CG=%lld Jacobi PCG=%lld class PCG=%lld steps (max per RHS)\n",
           (long long)base_steps,(long long)pcg_steps,(long long)group_steps);
    /* Noncommuting A and diagonal preconditioner: congruence of an
       SPD tridiagonal matrix. Exercise multiple actual block updates. */
    OK(lis_matrix_create(LIS_COMM_WORLD,&C));
    OK(lis_matrix_set_size(C,0,N));
    for(i=0;i<N;i++){
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,i,diag[i],C));
        OK(lis_vector_set_value(LIS_INS_VALUE,i,1.0/diag[i],d));
        if(i+1<N){
            double v=-0.2*sqrt(diag[i]*diag[i+1]);
            OK(lis_matrix_set_value(LIS_INS_VALUE,i,i+1,v,C));
            OK(lis_matrix_set_value(LIS_INS_VALUE,i+1,i,v,C));
        }
    }
    OK(lis_matrix_set_type(C,LIS_MATRIX_CSR));OK(lis_matrix_assemble(C));
    for(j=0;j<K;j++){
        OK(lis_matvec(C,truth[j],b[j]));OK(lis_vector_set_all(0,x[j]));
    }
    OK(lis_solve_block_pcg_diag(C,K,b,x,d,100,1e-10,&steps,scalar,rel));
    CHECK(steps>=2);
    for(j=0;j<K;j++){
        OK(lis_matvec(C,x[j],r));OK(lis_vector_axpy(-1,b[j],r));
        OK(lis_vector_nrm2(r,&norm));OK(lis_vector_nrm2(b[j],&bnorm));
        CHECK(isfinite((double)norm) && norm/bnorm<=1e-10);
        OK(lis_vector_copy(x[j],r));OK(lis_vector_axpy(-1,truth[j],r));
        OK(lis_vector_nrm2(r,&norm));CHECK(norm<1e-5);
    }
    printf("coupled SPD: block steps=%lld scalar recovery=%lld,%lld\n",
           (long long)steps,(long long)scalar[0],(long long)scalar[1]);
    failed=0;
done:
    for(j=0;j<K;j++){
        if(b[j])lis_vector_destroy(b[j]);
        if(x[j])lis_vector_destroy(x[j]);
        if(truth[j])lis_vector_destroy(truth[j]);
    }
    if(d)lis_vector_destroy(d);
    if(r)lis_vector_destroy(r);
    if(C)lis_matrix_destroy(C);
    if(A)lis_matrix_destroy(A);
    return failed;
}
int main(int argc,char **argv){
    int failed;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 77;
    if(lis_initialize(&argc,&argv))return 1;
    failed=run();
    if(lis_finalize())return 1;
    return failed;
}
#else
int main(void){return 77;}
#endif
