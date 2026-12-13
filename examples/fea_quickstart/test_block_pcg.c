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
/* Resident Block FGMRES on a nonsymmetric, diagonally dominant ring.
 * Independent original CSR residual; dependent RHS and callback paths
 * must remain valid in the existing native CPU algorithm. */
#if defined(LIS_ENABLE_OPENCL) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern unsigned long lis_opencl_block_fgmres_certified_count(void);
#endif
extern LIS_INT lis_bfg_diag_precon(LIS_INT,LIS_VECTOR,LIS_VECTOR,void *);
static LIS_INT bfg_identity(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *data)
{
    int *calls=data;(void)direction;++*calls;
    return lis_vector_copy(v,z);
}
static int run_bfg(void)
{
    enum {ROWS=96,WIDTH=2};
    LIS_MATRIX a=NULL;
    LIS_VECTOR b[WIDTH]={0},x[WIDTH]={0},truth[WIDTH]={0},d=NULL;
    LIS_INT i,j,p,steps,batches,rc;
    LIS_REAL rel[WIDTH];
    double bn,norm,ax;
    int failed=1,pass,calls=0;
#if defined(LIS_ENABLE_OPENCL) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
    unsigned long before=lis_opencl_block_fgmres_certified_count();
#endif
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,ROWS));
    for(i=0;i<ROWS;++i){
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,i,5.+(i%19)*.0625,a));
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,(i+1)%ROWS,-1.,a));
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,(i+ROWS-1)%ROWS,-.375,a));
    }
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    for(j=0;j<WIDTH;++j){
        OK(lis_vector_duplicate(a,&b[j]));OK(lis_vector_duplicate(a,&x[j]));
        OK(lis_vector_duplicate(a,&truth[j]));
        for(i=0;i<ROWS;++i)truth[j]->value[i]=j?cos(.31*i)+.1*sin(.91*i):sin(.17*i)+.2*cos(.73*i);
        OK(lis_matvec(a,truth[j],b[j]));
    }
    OK(lis_vector_duplicate(a,&d));
    for(i=0;i<ROWS;++i)d->value[i]=1./(5.+(i%19)*.0625);
    for(pass=0;pass<6;++pass){
        if(pass==4)OK(lis_vector_copy(b[0],b[1]));
        for(j=0;j<WIDTH;++j)OK(lis_vector_set_all(0.,x[j]));
        rc=lis_solve_block_fgmres(a,WIDTH,b,x,pass==5?0:96,pass==1?8:40,1e-10,
            pass==2?lis_bfg_diag_precon:pass==3?bfg_identity:NULL,
            pass==2?(void *)d:pass==3?(void *)&calls:NULL,&steps,&batches,rel);
        if(pass==5){
            CHECK(rc==LIS_MAXITER && steps==0 && batches==0);
            for(j=0;j<WIDTH;++j)for(i=0;i<ROWS;++i)CHECK(x[j]->value[i]==0.);
            continue;
        }
        CHECK(rc==LIS_SUCCESS && steps>0 && steps<=96 && batches>0);
        for(j=0;j<WIDTH;++j){
            bn=norm=0.;
            for(i=0;i<ROWS;++i){
                ax=0.;for(p=a->ptr[i];p<a->ptr[i+1];++p)ax+=a->value[p]*x[j]->value[a->index[p]];
                bn=hypot(bn,b[j]->value[i]);norm=hypot(norm,b[j]->value[i]-ax);
            }
            CHECK(bn>0. && norm/bn<=1e-10 && rel[j]<=1e-10);
            printf("Block FGMRES case=%d rhs=%d original residual=%.17g\n",pass,(int)j,norm/bn);
        }
#if defined(LIS_ENABLE_OPENCL) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
        if(pass<=2){
            if(pass==2)printf("Diagonal Block FGMRES certifications: %lu\n",lis_opencl_block_fgmres_certified_count()-before);
            else if(pass==1)printf("Restarted Block FGMRES certifications: %lu\n",lis_opencl_block_fgmres_certified_count()-before);
            else printf("Resident Block FGMRES certifications: %lu\n",lis_opencl_block_fgmres_certified_count()-before);
            before=lis_opencl_block_fgmres_certified_count();
        }else CHECK(lis_opencl_block_fgmres_certified_count()==before);
#endif
    }
    CHECK(calls>0);
    d->value[0]=0.;
    CHECK(lis_solve_block_fgmres(a,WIDTH,b,x,96,40,1e-10,lis_bfg_diag_precon,d,&steps,&batches,rel)==LIS_ERR_ILL_ARG);
    CHECK(lis_solve_block_fgmres(a,WIDTH,b,x,96,40,1e-10,lis_bfg_diag_precon,x[0],&steps,&batches,rel)==LIS_ERR_ILL_ARG);
    puts("PASS: Block FGMRES diagonal and invalid diagonal/alias guards");
    puts("PASS: Block FGMRES full rank, callback, dependent RHS and zero budget");
    failed=0;
done:
    for(j=0;j<WIDTH;++j){
        if(b[j])lis_vector_destroy(b[j]);if(x[j])lis_vector_destroy(x[j]);
        if(truth[j])lis_vector_destroy(truth[j]);
    }
    if(d)lis_vector_destroy(d);
    if(a)lis_matrix_destroy(a);
    return failed;
}
int main(int argc,char **argv){
    int failed;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 77;
    if(lis_initialize(&argc,&argv))return 1;
    failed=run();
    failed|=run_bfg();
    if(lis_finalize())return 1;
    return failed;
}
#else
int main(void){return 77;}
#endif
