/* End-to-end native LIS CG/PCG/BiCGSTAB/GMRES/FGMRES contract; native preconditioners.
 * A compatible GPU is not required: the CPU fallback must also pass.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "lis_solver_options.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_TEST_RESIDENT_AVAILABLE 1
extern unsigned long lis_opencl_certified_count(void);
extern unsigned long lis_opencl_recycle_cache_hit_count(void);
extern int lis_opencl_harmonic_select(int,int,const double *,const double *,int,double *);

/* Independent host tests: smallest harmonic Ritz value, a conjugate
 * pair, and rejection without publishing a non-finite pencil. */
static int test_harmonic_selector(void)
{
    const double G[]={2,0,0,0,5,0},F[]={1,0,0,0,1,0};
    const double I[]={1,0,0,0,1,0},R[]={0,1,0,-1,0,0};
    const double bad[]={NAN,0,0,0,1,0},singular[]={0,0,0,0,1,0};
    double out[4]={123,456,789,101};
    if(lis_opencl_harmonic_select(2,3,G,F,1,out)!=1 ||
       !(fabs(out[0])>0.999999 && fabs(out[1])<1e-6)) return 0;
    if(lis_opencl_harmonic_select(2,3,I,R,1,out)!=0) return 0;
    if(lis_opencl_harmonic_select(2,3,I,R,2,out)!=2 ||
       !(fabs(out[0]*out[3]-out[1]*out[2])>0.1)) return 0;
    out[0]=123;out[1]=456;
    if(lis_opencl_harmonic_select(2,3,bad,F,1,out)!=0 ||
       lis_opencl_harmonic_select(2,3,singular,F,1,out)!=0 ||
       out[0]!=123 || out[1]!=456) return 0;
    return 1;
}
#endif

static int solve_case(int method,int jacobi)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    const int ptr[]={0,2,5,7}, idx[]={0,1,0,1,2,1,2};
    const double spd[]={4,-1,-1,4,-1,-1,3};
    const double nonsym[]={4,-2,1,4,-1,-1,3};
    const double rhs1[]={2,4,7}, rhs2[]={0,6,7};
    const double *val=method?nonsym:spd, *rhs=method?rhs2:rhs1;
    const char *names[]={"cg","bicgstab","gmres","fgmres"};
    const char *precons[]={"none","jacobi","ilu","ilut","ilut","ilut","ilut"};
    const char *suffix[]={"","","",""," -ilutp 1 -ilutp_full 1 -ilutp_threshold 0",
        " -ilutp 2 -ilutp_full 1 -ilutp_threshold 0"," -precon_half 2"};
    char options[256];
    LIS_INT i,j;
    int rc=1;
    if (lis_matrix_create(LIS_COMM_WORLD,&A) ||
        lis_matrix_set_size(A,0,3)) goto done;
    for (i=0;i<3;++i)
        for (j=ptr[i];j<ptr[i+1];++j)
            if (lis_matrix_set_value(LIS_INS_VALUE,i,idx[j],val[j],A))
                goto done;
    if (lis_matrix_set_type(A,LIS_MATRIX_CSR) ||
        lis_matrix_assemble(A) || lis_vector_duplicate(A,&b) ||
        lis_vector_duplicate(A,&x) || lis_solver_create(&solver)) goto done;
    for (i=0;i<3;++i)
        if (lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b)) goto done;
    snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
        "-restart 2 -maxiter 100 -maxiter_noimp 0 -tol 1e-12%s",
        names[method],precons[jacobi],suffix[jacobi]);
    if (lis_vector_set_all(0.0,x) || lis_solver_set_option(options,solver) ||
        lis_solve(A,b,x,solver)) goto done;
    if (solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) ||
        solver->resid>1e-12) goto done;
    for (i=0;i<3;++i)
        if (!(fabs(x->value[i]-(double)(i+1))<=1e-10)) goto done;
    rc=0;
done:
    if (solver) lis_solver_destroy(solver);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    if (rc) fprintf(stderr,"FAIL: %s/%s\n",names[method],jacobi==6?"ilut-fp16":jacobi==5?"ilutp-fp32":jacobi==4?"ilutp":precons[jacobi]);
    return rc;
}

/* Three fresh SPD CSR systems in one process. Cases 0/1 have exactly
 * the same sparsity, different values and RHS; case 2 changes column
 * indices without changing dimensions or number of nonzeros. */
static int structure_case(int variant)
{
    enum { N=4 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    double a[N][N]={{0}},want[N],rhs[N]={0},res=0,norm=0;
    int i,j,rc=1;
    for(i=0;i<N;++i) {
        a[i][i]=4+i+variant;
        want[i]=1+i+0.25*variant;
        j=(i+1)%N;
        if(variant!=2) a[i][j]=a[j][i]=variant?-0.5:-1.0;
    }
    if(variant==2) {
        a[0][1]=a[1][0]=a[0][2]=a[2][0]=-0.75;
        a[1][3]=a[3][1]=a[2][3]=a[3][2]=-0.75;
    }
    fprintf(stderr,"structure-cache case=%d\n",variant);
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;++i) for(j=0;j<N;++j) if(a[i][j]) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A)) goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) || A->nnz!=3*N ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver)) goto done;
    for(i=0;i<N;++i) if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b)) goto done;
    if(lis_vector_set_all(0.0,x) || lis_solver_set_option("-i cg -p jacobi -scale none -print none "
       "-maxiter 100 -maxiter_noimp 0 -tol 1e-12",solver) || lis_solve(A,b,x,solver) ||
       solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-12) goto done;
    for(i=0;i<N;++i) {
        double ax=0;
        if(!(fabs(x->value[i]-want[i])<=1e-10)) goto done;
        for(j=0;j<N;++j) ax+=a[i][j]*x->value[j];
        res=hypot(res,rhs[i]-ax);norm=hypot(norm,rhs[i]);
    }
    if(!(norm>0 && res/norm<=1e-12)) goto done;
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    if(rc) fprintf(stderr,"FAIL: structure-cache case=%d\n",variant);
    return rc;
}

/* Exact manufactured solution with a full-width three-entry CSR pattern:
 * no SELL padding fallback is needed for N=128, C=32. */
static int sell_case(int method,int step)
{
    enum { N=128 };
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double want[N],rhs[N],res=0.,norm=0.;
    char opt[256];int i,j,rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i) {
        want[i]=1.+((i+step)%17)*.125;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,step>=2?9.:8.,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+(step>=3?3:1))%N,-1.,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+N-(step>=3?3:1))%N,-1.,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<N;++i) {
        rhs[i]=0.;
        for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs[i]+=A->value[j]*want[A->index[j]];
        if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    }
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -restart 30 "
        "-maxiter 100 -maxiter_noimp 0 -tol 1e-12",method?"fgmres":"cg");
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver) || lis_solve(A,b,x,solver) ||
       solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-12)goto done;
    for(i=0;i<N;++i) {
        double ax=0.;
        if(!(fabs(x->value[i]-want[i])<=1e-9))goto done;
        for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
        res=hypot(res,rhs[i]-ax);norm=hypot(norm,rhs[i]);
    }
    if(!(norm>0. && res/norm<=1e-12))goto done;
    printf("SELL solve method=%s residual=%.17g PASS\n",method?"fgmres":"cg",res/norm);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return rc;
}

/* Real public block API, including sequential alias fallback semantics. */
static int block_product_case(void)
{
    enum { N=7,K=5 };
    LIS_MATRIX A=NULL;LIS_VECTOR x[K]={0},y[K]={0},alias[2];
    int i,j,rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i)if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.,A))goto done;
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A))goto done;
    for(j=0;j<K;++j){
        if(lis_vector_duplicate(A,&x[j]) || lis_vector_duplicate(A,&y[j]))goto done;
        for(i=0;i<N;++i)
            if(lis_vector_set_value(LIS_INS_VALUE,i,1.+i+j*.25,x[j]))goto done;
    }
    if(lis_matvec_block(A,K,x,y))goto done;
    for(i=0;i<N;++i)for(j=0;j<K;++j)
        if(y[j]->value[i]!=2.*(1.+i+j*.25))goto done;
    alias[0]=x[1];alias[1]=y[1];
    if(lis_matvec_block(A,2,x,alias))goto done;
    for(i=0;i<N;++i)
        if(x[1]->value[i]!=2.*(1.+i) || y[1]->value[i]!=4.*(1.+i))goto done;
    puts("PASS: public block product and sequential alias fallback");
    rc=0;
done:
    for(j=0;j<K;++j){
        if(x[j])lis_vector_destroy(x[j]);
        if(y[j])lis_vector_destroy(y[j]);
    }
    if(A)lis_matrix_destroy(A);
    return rc;
}

#ifdef LIS_TEST_RESIDENT_AVAILABLE
static int tns_case(int m,int scaled,int rhs,int require,int changed,const char *method)
{
    int n=m*m,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[100][100]={{0}},want[100],bv[100]={0},res=0.,norm=0.;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[512];
    if(n>100)return 1;
    for(i=0;i<n;++i){
        a[i][i]=4.2+(changed && i==0?.125:0.);
        if(i%m)a[i][i-1]=-1.5;
        if(i%m!=m-1)a[i][i+1]=-.5;
        if(i>=m)a[i][i-m]=-1.;
        if(i+m<n)a[i][i+m]=-1.;
        want[i]=rhs==0?sin(.21*(i+1)):rhs==1?cos(.37*(i+1)):-sin(.21*(i+1));
    }
    if(scaled)for(i=0;i<n;++i)for(j=0;j<n;++j)a[i][j]*=(1.+.1*(i%7))*(1.+.2*(j%5));
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i)for(j=0;j<n;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        bv[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<n;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,bv[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop 0.005 -ilut_rate 8 -ilut_rcm %d -ilut_row_scale %d -ilut_equil %d -ilutp 0",method,scaled,scaled,scaled);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    if(lis_solve(A,b,x,solver))goto done;
    if(solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-8)goto done;
    for(i=0;i<n;++i){
        double ax=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)ax+=a[i][j]*x->value[j];
        res=hypot(res,bv[i]-ax);norm=hypot(norm,bv[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(norm>0. && res/norm<=1e-8) || delta!=(unsigned long)require)goto done;
    printf("TNS solve rows=%d rhs=%d residual=%.17g certification=%lu\n",n,rhs,res/norm,delta);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL native TNS m=%d scaled=%d rhs=%d require=%d\n",m,scaled,rhs,require);
    return rc;
}
#endif

#ifdef LIS_TEST_RESIDENT_AVAILABLE
static int isai_case(int m,int scaled,int rhs,int require)
{
    int n=m*m,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[100][100]={{0}},want[100],bv[100]={0},res=0.,norm=0.;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    if(n>100)return 1;
    for(i=0;i<n;++i){
        a[i][i]=4.2;
        if(i%m)a[i][i-1]=-1.5;
        if(i%m!=m-1)a[i][i+1]=-.5;
        if(i>=m)a[i][i-m]=-1.;
        if(i+m<n)a[i][i+m]=-1.;
        want[i]=rhs==0?sin(.21*(i+1)):rhs==1?cos(.37*(i+1)):-sin(.21*(i+1));
    }
    if(scaled)for(i=0;i<n;++i)for(j=0;j<n;++j)a[i][j]*=(1.+.1*(i%7))*(1.+.2*(j%5));
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i)for(j=0;j<n;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        bv[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<n;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,bv[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i fgmres -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop 0.005 -ilut_rate 8 -ilut_rcm %d -ilut_row_scale %d -ilut_equil %d -ilutp 0",scaled,scaled,scaled);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver) || lis_solve(A,b,x,solver) ||
       solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-8)goto done;
    for(i=0;i<n;++i){
        double ax=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)ax+=a[i][j]*x->value[j];
        res=hypot(res,bv[i]-ax);norm=hypot(norm,bv[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(norm>0. && res/norm<=1e-8) || delta!=(unsigned long)require)goto done;
    printf("NATIVE_ISAI rows=%d scaled=%d rhs=%d iterations=%d residual=%.17g certification=%lu\n",n,scaled,rhs,(int)solver->iter,res/norm,delta);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL native ISAI m=%d scaled=%d rhs=%d require=%d\n",m,scaled,rhs,require);
    return rc;
}
#endif

#ifdef LIS_TEST_RESIDENT_AVAILABLE
static int fsai_trial(int n,int asymmetric,const char *method,int require,int variant)
{
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[64][64]={{0}},want[64],rhs[64]={0},rn=0.,bn=0.;
    char opt[256];int i,j,rc=1;
    unsigned long before=lis_opencl_certified_count(),delta;
    if(n>64 || n<3)goto done;
    for(i=0;i<n;++i){
        a[i][i]=4.+.01*i+.125*variant;
        for(j=0;j<n;++j)if(i!=j && abs(i-j)<=2)a[i][j]=-.65/(abs(i-j));
        want[i]=sin(.23*(i+1));
    }
    if(asymmetric)a[0][1]-=.1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i)for(j=0;j<n;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<n;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10",method);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver) || lis_solve(A,b,x,solver) ||
       solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-10)goto done;
    for(i=0;i<n;++i){
        double v=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)v+=a[i][j]*x->value[j];
        rn=hypot(rn,rhs[i]-v);bn=hypot(bn,rhs[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(bn>0.) || !isfinite(rn) || rn/bn>1e-10 || delta!=(unsigned long)require)goto done;
    printf("NATIVE_FSAI rows=%d asymmetric=%d method=%s iterations=%d residual=%.17g certification=%lu PASS\n",
        n,asymmetric,method,(int)solver->iter,rn/bn,delta);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);if(b)lis_vector_destroy(b);if(A)lis_matrix_destroy(A);
    return rc;
}
static int fsai_sequence(int require)
{
    int rc=0;
    rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(64,0,"fgmres",require,0);
    rc|=fsai_trial(24,1,"fgmres",0,0);
    rc|=fsai_trial(24,0,"gmres",0,0);
    return rc;
}
#endif

/* Two related diagonal systems, using a single native GCRO-DR solver.
 * Strict mode witnesses a resident solve rather than a CPU fallback.
 */
extern LIS_INT lis_fgcrodr_get_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_get_policy_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_validate_recycle(LIS_SOLVER,LIS_REAL *,LIS_REAL *);
static int recycle_sequence(int strict,int jacobi,int flexible)
{
    enum { N=6 };
    LIS_MATRIX A[3]={NULL,NULL,NULL};
    LIS_VECTOR b[3]={NULL,NULL,NULL},x[3]={NULL,NULL,NULL};
    LIS_SOLVER solver=NULL;
    int i,j,step,rc=1,steps=flexible?3:2;
    char options[256];
    LIS_UNSIGNED_INT cross=0,builds=0,uses=0,nextcross=0,policy_rejects=0,prev_rejects=0;
    LIS_REAL orth=0,relation=0;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    unsigned long before;
#else
    (void)strict;
#endif
    snprintf(options,sizeof(options),"-i %s -p %s -restart 3 %s -maxiter 150 "
        "-maxiter_noimp 0 -tol 1e-12 -scale none -print none",flexible?"fgcrodr":"gcrodr",jacobi?"jacobi":"none",
        flexible?"-fgcrodr_k 1 -fgcrodr_intra 1":"-gcrodr_keep 1");
    if(lis_solver_create(&solver) || lis_solver_set_option(options,solver)) goto done;
    for(step=0;step<steps;++step) {
        if(flexible && step==1) {
            /* Transport is supported only within the same matrix object
             * and structure generation. Change values and notify LIS. */
            A[step]=A[0];
            for(i=0;i<N;++i) for(j=A[step]->ptr[i];j<A[step]->ptr[i+1];++j)
                if(A[step]->index[j]==i) A[step]->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A[step])) goto done;
        } else {
        if(lis_matrix_create(LIS_COMM_WORLD,&A[step]) || lis_matrix_set_size(A[step],0,N)) goto done;
        for(i=0;i<N;++i)
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,(double)(i+1)+0.01*step,A[step])) goto done;
        if(jacobi) for(i=0;i<N;++i) {
            if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-0.25,A[step])) goto done;
            if(i+1<N && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.35,A[step])) goto done;
        }
        if(lis_matrix_set_type(A[step],LIS_MATRIX_CSR) || lis_matrix_assemble(A[step])) goto done;
        }
        if(lis_vector_duplicate(A[step],&b[step]) || lis_vector_duplicate(A[step],&x[step]) ||
           lis_vector_set_all(0.0,x[step])) goto done;
        for(i=0;i<N;++i) {
            double rhs=((double)(i+1)+0.01*step)*(1.0+i+step);
            if(jacobi && i>0) rhs-=0.25*(i+step);
            if(jacobi && i+1<N) rhs-=0.35*(2.0+i+step);
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b[step])) goto done;
        }
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        before=lis_opencl_certified_count();
#endif
        if(lis_solve(A[step],b[step],x[step],solver) || solver->retcode!=LIS_SUCCESS ||
           !isfinite(solver->resid) || solver->resid>1e-12) goto done;
        if(!flexible && (!solver->recycle_valid || solver->recycle_dim!=1 || !solver->recycle_builds)) goto done;
        for(i=0;i<N;++i)
            if(!(fabs(x[step]->value[i]-(1.0+i+step))<=1e-10)) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(strict && lis_opencl_certified_count()-before!=1ul) goto done;
#endif
        if(!flexible) for(i=0;i<N;++i) {
            double u=solver->recycle_u[0]->value[i],zu=solver->recycle_zu[0]->value[i];
            double expected=jacobi?u/((double)(i+1)+0.01*step):u;
            double image=((double)(i+1)+0.01*step)*zu;
            if(jacobi && i>0) image-=0.25*solver->recycle_zu[0]->value[i-1];
            if(jacobi && i+1<N) image-=0.35*solver->recycle_zu[0]->value[i+1];
            if(!isfinite(zu) || fabs(zu-expected)>1e-10 ||
               fabs(image-solver->recycle_c[0]->value[i])>1e-8) goto done;
        }
        if(flexible) {
            if(lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
               lis_fgcrodr_get_policy_stats(solver,&nextcross,NULL,NULL,&policy_rejects) ||
               lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
               !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8) goto done;
        } else nextcross=solver->recycle_cross_uses;
        if(flexible && step==2) {
            if(nextcross!=cross || policy_rejects<=prev_rejects) {
                fprintf(stderr,"FAIL: different matrix object should reject old flexible basis: cross=%llu->%llu rejects=%llu->%llu\n",
                    (unsigned long long)cross,(unsigned long long)nextcross,
                    (unsigned long long)prev_rejects,(unsigned long long)policy_rejects);
                goto done;
            }
        } else if(step && nextcross<=cross) {
            fprintf(stderr,"FAIL: recycle transport not witnessed step=%d cross=%llu->%llu\n",step,
                (unsigned long long)cross,(unsigned long long)nextcross);
            goto done;
        }
        cross=nextcross;prev_rejects=policy_rejects;
    }
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    for(step=steps-1;step>=0;--step) {
        if(x[step]) lis_vector_destroy(x[step]);
        if(b[step]) lis_vector_destroy(b[step]);
        if(A[step] && !(flexible && step==1)) lis_matrix_destroy(A[step]);
    }
    fprintf(rc?stderr:stdout,"%s: native %s recycle sequence (%s)\n",rc?"FAIL":"PASS",flexible?"FGCRO-DR":"GCRO-DR",jacobi?"Jacobi":"identity");
    return rc;
}

/* A nonsymmetric 4x4 grid produces fill outside ILU(0)'s pattern.
 * Check both solvers and both ordinary factor types over an in-place
 * numerical update; the strict mode cannot accept CPU fallback. */
static int recycle_factor_sequence(int strict,int flexible,int ilut)
{
    enum { N=16 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    int i,j,step,rc=1;
    double want[N],rhs,ax,rn,bn;
    char options[256];
    LIS_UNSIGNED_INT builds=0,uses=0,cross=0,previous=0;
    LIS_REAL orth=0,relation=0;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    unsigned long before;
#else
    (void)strict;
#endif
    snprintf(options,sizeof(options),"-i %s -p %s -restart 4 %s -maxiter 150 "
        "-maxiter_noimp 0 -tol 1e-12 -scale none -print none %s",
        flexible?"fgcrodr":"gcrodr",ilut?"ilut":"ilu",
        flexible?"-fgcrodr_k 1 -fgcrodr_intra 1":"-gcrodr_keep 1",
        ilut?"-ilut_rate 1 -ilut_drop 0.05":"-ilu_fill 0");
    if(lis_solver_create(&solver) || lis_solver_set_option(options,solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;++i) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.2+0.03*i,A) ||
           (i%4 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A)) ||
           (i%4!=3 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.8,A)) ||
           (i>=4 && lis_matrix_set_value(LIS_INS_VALUE,i,i-4,-0.9,A)) ||
           (i<12 && lis_matrix_set_value(LIS_INS_VALUE,i,i+4,-0.7,A))) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x)) goto done;
    for(step=0;step<2;++step) {
        if(step) {
            for(i=0;i<N;++i) for(j=A->ptr[i];j<A->ptr[i+1];++j)
                if(A->index[j]==i) A->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A)) goto done;
        }
        for(i=0;i<N;++i) want[i]=1.0+0.12*i+0.01*step*(i%3);
        for(i=0;i<N;++i) {
            rhs=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) rhs+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b)) goto done;
        }
        if(lis_vector_set_all(0.0,x)) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        before=lis_opencl_certified_count();
#endif
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           !isfinite(solver->resid) || solver->resid>1e-12) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(strict && lis_opencl_certified_count()-before!=1ul) goto done;
#endif
        rn=bn=0;
        for(i=0;i<N;++i) {
            if(!(fabs(x->value[i]-want[i])<=1e-10)) goto done;
            ax=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) ax+=A->value[j]*x->value[A->index[j]];
            rn=hypot(rn,b->value[i]-ax);bn=hypot(bn,b->value[i]);
        }
        if(!isfinite(rn) || !(bn>0) || rn/bn>1e-10) goto done;
        if(flexible) {
            if(lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
               lis_fgcrodr_get_policy_stats(solver,&cross,NULL,NULL,NULL) ||
               lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
               !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8) goto done;
        } else {
            if(!solver->recycle_valid || solver->recycle_dim!=1 || !solver->recycle_builds) goto done;
            cross=solver->recycle_cross_uses;
            for(i=0;i<N;++i) {
                ax=0;
                for(j=A->ptr[i];j<A->ptr[i+1];++j)
                    ax+=A->value[j]*solver->recycle_zu[0]->value[A->index[j]];
                if(!isfinite(ax) || fabs(ax-solver->recycle_c[0]->value[i])>1e-8) goto done;
            }
        }
        if(step && cross<=previous) goto done;
        previous=cross;
    }
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    fprintf(rc?stderr:stdout,"%s: %s recycle factors (%s)\n",rc?"FAIL":"PASS",
        flexible?"FGCRO-DR":"GCRO-DR",ilut?"ILUT":"ILU");
    return rc;
}

/* A single flexible solver keeps the exact historical W/Z basis.
 * The unchanged-operator calls must hit, and a marked numerical update
 * must miss even when the structure, pointer and dimensions are equal.
 */
static int recycle_cache_sequence(int strict)
{
    enum { N=12 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    int i,j,step,rc=1;
    double rhs,want[N];
    LIS_REAL orth,relation;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    unsigned long before,hits;
#else
    (void)strict;
#endif
    if(lis_solver_create(&solver) || lis_solver_set_option(
        "-i fgcrodr -p jacobi -restart 4 -fgcrodr_k 1 -fgcrodr_intra 1 "
        "-maxiter 150 -maxiter_noimp 0 -tol 1e-12 -scale none -print none",solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;++i) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,3.0+0.07*i,A) ||
           (i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-0.5,A)) ||
           (i<N-1 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.6,A))) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x)) goto done;
    for(step=0;step<4;++step) {
        if(step==2) {
            for(i=0;i<N;++i) for(j=A->ptr[i];j<A->ptr[i+1];++j)
                if(A->index[j]==i) A->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A)) goto done;
        }
        for(i=0;i<N;++i) want[i]=1.0+0.03*i+0.02*step*(i%3);
        for(i=0;i<N;++i) {
            rhs=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) rhs+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b)) goto done;
        }
        if(lis_vector_set_all(0.0,x)) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        before=lis_opencl_certified_count();hits=lis_opencl_recycle_cache_hit_count();
#endif
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           !isfinite(solver->resid) || solver->resid>1e-12 ||
           lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
           !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8) goto done;
        for(i=0;i<N;++i) if(!(fabs(x->value[i]-want[i])<=1e-10)) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(strict && (lis_opencl_certified_count()-before!=1ul ||
           lis_opencl_recycle_cache_hit_count()-hits!=(unsigned long)(step==1 || step==3))) {
            fprintf(stderr,"FAIL: recycle cache step=%d certifications=%lu hits=%lu\n",step,
                lis_opencl_certified_count()-before,lis_opencl_recycle_cache_hit_count()-hits);
            goto done;
        }
#endif
    }
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    fprintf(rc?stderr:stdout,"%s: exact recycle cache hit/miss sequence\n",rc?"FAIL":"PASS");
    return rc;
}

/* Smoothed-aggregation MFAMG inside CG and FGMRES on a 48x48 Laplacian. */
static int smoothed_mfamg_case(int strict,int flexible)
{
    enum { M=48, N=M*M };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,one=NULL;
    LIS_SOLVER solver=NULL;
    double rn=0,bn=0;
    int i,j,rc=1;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    unsigned long before=lis_opencl_certified_count();
#else
    (void)strict;
#endif
    if(lis_solver_create(&solver) ||
       lis_solver_set_option(flexible?"-i fgmres -p mfamg -mfamg_smoothed_aggregation 2 -tol 1e-10 -maxiter 60":
                                      "-i cg -p mfamg -mfamg_smoothed_aggregation 2 -tol 1e-10 -maxiter 60",solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;++i) {
        int at[4]={i>=M?i-M:-1,i%M?i-1:-1,i%M<M-1?i+1:-1,i<N-M?i+M:-1};
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.0,A)) goto done;
        for(j=0;j<4;++j) if(at[j]>=0 && lis_matrix_set_value(LIS_INS_VALUE,i,at[j],-1.0,A)) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&one) ||
       lis_vector_set_all(1.0,one) || lis_vector_set_all(0.0,x) ||
       lis_solver_set_amg_coarse_basis(solver,1,&one)) goto done;
    for(i=0;i<N;++i) if(lis_vector_set_value(LIS_INS_VALUE,i,1.0+i%7,b)) goto done;
    if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS || solver->iter>25) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    if(strict && lis_opencl_certified_count()-before!=1ul) goto done;
#endif
    for(i=0;i<N;++i) {
        double t=b->value[i];
        for(j=A->ptr[i];j<A->ptr[i+1];++j) t-=A->value[j]*x->value[A->index[j]];
        rn=hypot(rn,t);bn=hypot(bn,b->value[i]);
    }
    if(!(rn<=1e-9*bn)) goto done;
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(one) lis_vector_destroy(one);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    fprintf(rc?stderr:stdout,"%s: %s smoothed-aggregation MFAMG\n",rc?"FAIL":"PASS",flexible?"FGMRES":"CG");
    return rc;
}

/* A hopeless CG ends with LIS_MAXITER wherever it runs, and is not repeated
 * on the CPU. */
static int slow_cg_case(void)
{
    enum { M=64, N=M*M };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT status=-1;
    int i,j,rc=1;
    if(lis_solver_create(&solver) ||
       lis_solver_set_option("-i cg -p jacobi -tol 1e-10 -maxiter 1000 -projected_maxiter 50",solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;++i) {
        int at[4]={i>=M?i-M:-1,i%M?i-1:-1,i%M<M-1?i+1:-1,i<N-M?i+M:-1};
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.0,A)) goto done;
        for(j=0;j<4;++j) if(at[j]>=0 && lis_matrix_set_value(LIS_INS_VALUE,i,at[j],-1.0,A)) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_vector_set_all(0.0,x)) goto done;
    for(i=0;i<N;++i) if(lis_vector_set_value(LIS_INS_VALUE,i,1.0+i%7,b)) goto done;
    if(lis_solve(A,b,x,solver) || lis_solver_get_status(solver,&status) ||
       status!=LIS_MAXITER || solver->iter<20 || solver->iter>60) goto done;
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    fprintf(rc?stderr:stdout,"%s: CG given up as too slow\n",rc?"FAIL":"PASS");
    return rc;
}

/* Qualified scalar/block MFAMG V-cycles with a physical recycle basis.
 * Explicit constant AMG basis is not a nullspace constraint.  With near set
 * the same vector arrives as a near-nullspace, which MFAMG consumes itself
 * and which leaves the CPU only with LIS_OPENCL_MFAMG_NEAR_NULLSPACE=1. */
static int recycle_mfamg_sequence(int strict,int flexible,int block,int near)
{
    enum { N=96 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,basis=NULL;
    LIS_SOLVER solver=NULL;
    int i,j,step,rc=1;
    double rhs,want[N],ax,rn,bn;
    char options[256];
    LIS_UNSIGNED_INT builds=0,uses=0,cross=0,previous=0;
    LIS_REAL orth=0,relation=0;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    unsigned long before;
#else
    (void)strict;
#endif
    snprintf(options,sizeof(options),"-i %s -p mfamg -restart 8 %s "
        "-maxiter 150 -maxiter_noimp 0 -tol 1e-12 -scale none -print none "
        "-mfamg_block_size %d -mfamg_vcycle_smooth_steps 2",
        flexible==3?"cg":flexible==2?"fgmres":flexible?"fgcrodr":"gcrodr",
        flexible>=2?"":flexible?"-fgcrodr_k 1 -fgcrodr_intra 1":"-gcrodr_keep 1",block);
    if(lis_solver_create(&solver) || lis_solver_set_option(options,solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;++i) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.2,A) ||
           (i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A)) ||
           (i<N-1 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1.0,A))) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_vector_duplicate(A,&basis) || lis_vector_set_all(1.0,basis) ||
       (near?lis_solver_set_near_nullspace(solver,1,&basis):
             lis_solver_set_amg_coarse_basis(solver,1,&basis))) goto done;
    for(step=0;step<2;++step) {
        if(step) {
            for(i=0;i<N;++i) for(j=A->ptr[i];j<A->ptr[i+1];++j)
                if(A->index[j]==i) A->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A)) goto done;
        }
        for(i=0;i<N;++i) want[i]=1.0+0.03*(i%11)+0.01*step*(i%3);
        for(i=0;i<N;++i) {
            rhs=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) rhs+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b)) goto done;
        }
        if(lis_vector_set_all(0.0,x)) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        before=lis_opencl_certified_count();
#endif
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           !isfinite(solver->resid) || solver->resid>1e-12) goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(strict && lis_opencl_certified_count()-before!=1ul) goto done;
#endif
        rn=bn=0;
        for(i=0;i<N;++i) {
            if(!(fabs(x->value[i]-want[i])<=1e-9)) goto done;
            ax=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) ax+=A->value[j]*x->value[A->index[j]];
            rn=hypot(rn,b->value[i]-ax);bn=hypot(bn,b->value[i]);
        }
        if(!isfinite(rn) || !(bn>0) || rn/bn>1e-10) goto done;
        if(flexible>=2)continue; /* Ordinary FGMRES and CG have no recycle invariants. */
        if(flexible) {
            if(lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
               lis_fgcrodr_get_policy_stats(solver,&cross,NULL,NULL,NULL) ||
               lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
               !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8) goto done;
        } else {
            if(!solver->recycle_valid || solver->recycle_dim!=1 || !solver->recycle_builds) goto done;
            cross=solver->recycle_cross_uses;
            for(i=0;i<N;++i) {
                ax=0;
                for(j=A->ptr[i];j<A->ptr[i+1];++j)
                    ax+=A->value[j]*solver->recycle_zu[0]->value[A->index[j]];
                if(!isfinite(ax) || fabs(ax-solver->recycle_c[0]->value[i])>1e-8) goto done;
            }
        }
        if(step && cross<=previous) goto done;
        previous=cross;
    }
    rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(basis) lis_vector_destroy(basis);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    fprintf(rc?stderr:stdout,"%s: %s MFAMG block=%d%s\n",rc?"FAIL":"PASS",
        flexible==3?"ordinary CG":flexible==2?"ordinary FGMRES":flexible?"FGCRO-DR recycle":"GCRO-DR recycle",block,
        near?" near-nullspace":"");
    return rc;
}

/* Strict original-operator acceptance in FP32 and mixed modes, with
 * an in-place value change. Tolerances match the requested precision;
 * an independent residual and native basis invariant are required. */
static int recycle_precision_sequence(int strict,int flexible,int jacobi,int mixed)
{
    enum { N=12 };
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    int i,j,step,rc=1;
    double tol=mixed?1e-10:1e-5,want[N],rhs,ax,rn,bn;
    char options[256];LIS_REAL orth=0,relation=0;
    LIS_UNSIGNED_INT builds=0,uses=0,cross=0,previous=0;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    unsigned long before;
#else
    (void)strict;
#endif
    snprintf(options,sizeof(options),"-i %s -p %s -restart 4 %s -maxiter 150 "
        "-maxiter_noimp 0 -tol %.17g -scale none -print none",flexible?"fgcrodr":"gcrodr",
        jacobi?"jacobi":"none",flexible?"-fgcrodr_k 1 -fgcrodr_intra 1":"-gcrodr_keep 1",tol);
    if(lis_solver_create(&solver) || lis_solver_set_option(options,solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i)if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.4+0.07*i,A) ||
        (i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-0.5,A)) ||
        (i+1<N && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.7,A)))goto done;
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x))goto done;
    for(step=0;step<2;++step) {
        if(step) {
            for(i=0;i<N;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
                if(A->index[j]==i)A->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A))goto done;
        }
        for(i=0;i<N;++i)want[i]=1.0+0.03*i+0.02*step*(i%3);
        for(i=0;i<N;++i) {
            rhs=0;for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b))goto done;
        }
        if(lis_vector_set_all(0.0,x))goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        before=lis_opencl_certified_count();
#endif
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           !isfinite(solver->resid) || solver->resid>tol)goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(strict && lis_opencl_certified_count()-before!=1ul)goto done;
#endif
        rn=bn=0;
        for(i=0;i<N;++i) {
            ax=0;for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
            rn=hypot(rn,b->value[i]-ax);bn=hypot(bn,b->value[i]);
            if(!(fabs(x->value[i]-want[i])<=50*tol))goto done;
        }
        if(!isfinite(rn) || !(bn>0) || rn/bn>tol)goto done;
        if(flexible) {
            if(lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
               lis_fgcrodr_get_policy_stats(solver,&cross,NULL,NULL,NULL) ||
               lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
               !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8)goto done;
        }else {
            if(!solver->recycle_valid || solver->recycle_dim!=1 || !solver->recycle_builds)goto done;
            cross=solver->recycle_cross_uses;
            for(i=0;i<N;++i) {
                ax=0;for(j=A->ptr[i];j<A->ptr[i+1];++j)
                    ax+=A->value[j]*solver->recycle_zu[0]->value[A->index[j]];
                if(!isfinite(ax) || fabs(ax-solver->recycle_c[0]->value[i])>1e-8)goto done;
            }
        }
        if(step && cross<=previous)goto done;previous=cross;
    }
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);if(A)lis_matrix_destroy(A);
    fprintf(rc?stderr:stdout,"%s: %s %s recycle %s\n",rc?"FAIL":"PASS",
        flexible?"FGCRO-DR":"GCRO-DR",mixed?"mixed":"FP32",jacobi?"Jacobi":"identity");
    return rc;
}


/* Only the test changes process environment, between completed solves. */
static int sell_test_env(const char *name,const char *value)
{
#ifdef _WIN32
    return _putenv_s(name,value);
#else
    return setenv(name,value,1);
#endif
}


#ifdef LIS_TEST_RESIDENT_AVAILABLE
/* A pivoted disjoint RAS factor is representable by the resident triangular
 * kernels. An overlapping factor is not: require a correct CPU fallback. */
static int ras_view_case(int overlap,int strict)
{
    enum { N=12,D=3 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL,want=NULL;
    LIS_SOLVER s=NULL;
    LIS_INT i,status;
    LIS_REAL rn,bn;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    int fail=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;i++) {
        /* The native RCO conversion preserves insertion order. */
        if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,i%4==1?2.0:-0.25,A))goto done;
        if(i%4 && lis_matrix_set_value(LIS_INS_VALUE,i,i,8.0,A))goto done;
        if(i+1<N && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,i%4==0?3.0:-0.5,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_vector_duplicate(A,&r) || lis_vector_duplicate(A,&want) ||
       lis_solver_create(&s))goto done;
    for(i=0;i<N;i++)want->value[i]=1.0+0.125*i;
    if(lis_matvec(A,want,b) || lis_vector_set_all(0.0,x))goto done;
    snprintf(opt,sizeof(opt),"-i fgmres -p ilut -scale none -print none "
        "-restart 12 -maxiter 300 -maxiter_noimp 0 -initx_zeros true -tol 1e-6 -ilutp 1 -ilutp_full 1 "
        "-ilutp_threshold 1 -ilut_ras_domains %d -ilut_ras_overlap %d -ilut_ras_view 1",D,overlap);
    if(lis_solver_set_option(opt,s) || lis_solve(A,b,x,s) ||
       lis_solver_get_status(s,&status) || status!=LIS_SUCCESS ||
       lis_matvec(A,x,r) || lis_vector_axpy(-1.0,b,r) ||
       lis_vector_nrm2(b,&bn) || lis_vector_nrm2(r,&rn) ||
       !(bn>0) || !(rn/bn<=1e-6))goto done;
    delta=lis_opencl_certified_count()-before;
    if((overlap && delta) || (!overlap && strict && delta!=1)) {
        fprintf(stderr,"RAS certification mismatch: overlap=%d actual=%lu strict=%d\n",overlap,delta,strict);
        goto done;
    }
    printf("DIRECT_RAS_OPENCL overlap=%d certification=%lu residual=%.9g PASS\n",
        overlap,delta,(double)(rn/bn));
    fail=0;
done:
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(want)lis_vector_destroy(want);
    if(A)lis_matrix_destroy(A);
    if(fail)fprintf(stderr,"DIRECT_RAS_OPENCL overlap=%d FAIL\n",overlap);
    return fail;
}
#endif

/* Exercise the public profile with and without a resident runtime. Two
 * live solvers use opposite policies in the same process, then a cap
 * rejects after allocating V[0] and Z[0]. */
static int unified_lazy_case(int strict)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER sol[2]={NULL,NULL};
    LIS_INT i,changed=0;
    int method=-1,policy=-1,rc=1,status;
    char opts[256];
    const char *names[]={"gmres","fgmres"};
    const char *caps[]={"0","0","128","0"};
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,8))goto done;
    for(i=0;i<8;i++)if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.0,A))goto done;
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_solver_create(&sol[0]) || lis_solver_create(&sol[1]))goto done;
    for(i=0;i<8;i++)if(lis_vector_set_value(LIS_INS_VALUE,i,2.0*(i+1),b))goto done;
    for(method=0;method<2;method++)for(policy=0;policy<4;policy++) {
        LIS_SOLVER s=sol[policy==1];
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        unsigned long before=lis_opencl_certified_count();
#endif
        snprintf(opts,sizeof(opts),"-i %s -p none -scale none -print %s "
            "-restart 8 -maxiter 40 -maxiter_noimp 0 -tol 1e-12 -initx_zeros false "
            "-krylov_lazy %d -opencl_krylov_lazy_max_bytes %s",
            names[method],policy==3?"none":"all",policy!=1,caps[policy]);
        if(lis_solver_set_option_replace(opts,s) ||
           lis_solver_set_option_replace_if_changed(opts,s,&changed) || changed ||
           lis_vector_set_all(0.25,x))goto done;
        status=lis_solve(A,b,x,s);
#ifndef LIS_TEST_RESIDENT_AVAILABLE
        if(policy==2) {
            if(status!=LIS_ERR_NOT_IMPLEMENTED)goto done;
            continue;
        }
#endif
        if(status || s->retcode || !isfinite(s->resid) || s->resid>1e-12 ||
           s->iter!=1)goto done;
        for(i=0;i<8;i++)if(fabs(x->value[i]-(double)(i+1))>1e-10)goto done;
        if(policy!=3 && (!s->rhistory || !isfinite(s->rhistory[s->iter]) ||
           fabs(s->rhistory[s->iter]-s->resid)>1e-12))goto done;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(strict && lis_opencl_certified_count()-before!=(policy==2?0ul:1ul))goto done;
#else
        (void)strict;
#endif
    }
    if(lis_solver_set_option("-opencl_krylov_lazy_max_bytes 18446744073709551615",sol[0]) ||
       sol[0]->opencl_krylov_lazy_max_bytes!=UINT64_MAX ||
       lis_solver_set_option_replace("-opencl_krylov_lazy_max_bytes 18446744073709551616",sol[0])!=LIS_ERR_ILL_ARG ||
       sol[0]->opencl_krylov_lazy_max_bytes!=UINT64_MAX ||
       lis_solver_set_option_replace("-i cg -p none -scale none -krylov_lazy 1 -opencl_krylov_lazy_max_bytes 128",sol[0]) ||
       lis_solve(A,b,x,sol[0])!=LIS_ERR_NOT_IMPLEMENTED ||
       lis_solver_set_option_replace("-i gmres -p none -scale none -krylov_lazy 0 -opencl_krylov_lazy_max_bytes 128",sol[0]) ||
       lis_solve(A,b,x,sol[0])!=LIS_ERR_NOT_IMPLEMENTED ||
       lis_solver_set_option_replace("-i gmres",sol[0]) ||
       sol[0]->opencl_krylov_lazy_cap_configured || sol[0]->opencl_krylov_lazy_max_bytes ||
       sol[0]->krylov_lazy!=-1)goto done;
    puts("PASS: unified Krylov lazy solver policy, byte cap and fallback");
    rc=0;
done:
    for(i=0;i<2;i++)if(sol[i])lis_solver_destroy(sol[i]);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL: unified lazy policy (method=%d policy=%d)\n",method,policy);
    return rc;
}

int main(int argc,char **argv)
{
    int method,pc,rc=0,strict=0,structure=0,sell=0,sell_cache=0,sell_layout=0,sell_tune_layout=0,block=0,tns=0,isai=0,fsai=0,recycle=0,factors=0,cache=0,amg=0,precision=0,ras_view=0,lazy_basis=0,unified_lazy=0;
    unsigned int certified=0;
    while(argc>1 && (!strcmp(argv[1],"--require-resident") || !strcmp(argv[1],"--structure-cache") || !strcmp(argv[1],"--sell") || !strcmp(argv[1],"--sell-cache") || !strcmp(argv[1],"--sell-layout-cache") || !strcmp(argv[1],"--sell-tune-layout-cache") || !strcmp(argv[1],"--block-spmm") || !strcmp(argv[1],"--tns") || !strcmp(argv[1],"--isai") || !strcmp(argv[1],"--fsai") || !strcmp(argv[1],"--recycle") || !strcmp(argv[1],"--recycle-factors") || !strcmp(argv[1],"--recycle-cache") || !strcmp(argv[1],"--recycle-mfamg") || !strcmp(argv[1],"--recycle-fp32") || !strcmp(argv[1],"--recycle-mixed") || !strcmp(argv[1],"--ras-view") || !strcmp(argv[1],"--lazy-basis") || !strcmp(argv[1],"--unified-lazy"))) {
        if(!strcmp(argv[1],"--structure-cache")) structure=1;
        else if(!strcmp(argv[1],"--sell")) sell=1;
        else if(!strcmp(argv[1],"--sell-cache")) sell_cache=1;
        else if(!strcmp(argv[1],"--sell-layout-cache")) sell_layout=1;
        else if(!strcmp(argv[1],"--sell-tune-layout-cache")) sell_layout=sell_tune_layout=1;
        else if(!strcmp(argv[1],"--block-spmm")) block=1;
        else if(!strcmp(argv[1],"--tns")) tns=1;
        else if(!strcmp(argv[1],"--isai")) isai=1;
        else if(!strcmp(argv[1],"--fsai")) fsai=1;
        else if(!strcmp(argv[1],"--recycle")) recycle=1;
        else if(!strcmp(argv[1],"--recycle-factors")) factors=1;
        else if(!strcmp(argv[1],"--recycle-cache")) cache=1;
        else if(!strcmp(argv[1],"--recycle-mfamg")) amg=1;
        else if(!strcmp(argv[1],"--recycle-fp32")) precision=1;
        else if(!strcmp(argv[1],"--recycle-mixed")) precision=2;
        else if(!strcmp(argv[1],"--ras-view")) ras_view=1;
        else if(!strcmp(argv[1],"--lazy-basis")) lazy_basis=1;
        else if(!strcmp(argv[1],"--unified-lazy")) unified_lazy=1;
        else strict=1;
        memmove(argv+1,argv+2,(size_t)(argc-1)*sizeof(*argv));
        --argc; /* Preserve argv[0] and the terminating NULL. */
    }
#ifndef LIS_TEST_RESIDENT_AVAILABLE
    if(strict) {
        fputs("FAIL: --require-resident needs a serial real FP64/int32 OpenCL-enabled build; regenerate configure first\n",stderr);
        return 1;
    }
#endif
#ifdef USE_HALF_PRECISION
    const int count=7;
#else
    const int count=6;
#endif
    if (lis_initialize(&argc,&argv)) return 1;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    if(!test_harmonic_selector()) {
        fputs("FAIL: OpenCL harmonic Ritz selector\n",stderr);
        lis_finalize();return 1;
    }
#endif
    if(unified_lazy) {rc=unified_lazy_case(strict);lis_finalize();return rc;}
    if(lazy_basis) {
        /* Direct GMRES/FGMRES with none, Jacobi, ILU and ILUT.
         * Strict mode requires device certification; non-strict mode
         * requires NO device certification (CPU fallback). */
        for(method=2;method<=3;++method)for(pc=0;pc<4;++pc) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=solve_case(method,pc);
            rc|=result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul)++certified;
#endif
        }
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        unsigned long before_mfamg=lis_opencl_certified_count();
#endif
        rc|=recycle_mfamg_sequence(strict,2,1,0);
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        certified+=(unsigned int)(lis_opencl_certified_count()-before_mfamg);
#endif
        if(certified!=(strict?10u:0u))rc=1;
        printf("Resident lazy-basis certifications: %u/10\n",certified);
        lis_finalize();
        return rc;
    }
    if(precision) {
        for(method=0;method<2;++method)for(pc=0;pc<2;++pc)
            rc|=recycle_precision_sequence(strict,method,pc,precision==2);
        lis_finalize();return rc;
    }
    if(amg) {
        for(method=0;method<2;++method) for(pc=1;pc<=2;++pc)
            rc|=recycle_mfamg_sequence(strict,method,pc==1?1:4,0);
        {
            /* Ordinary FGMRES is resident only with its own opt-in, and a
             * near-nullspace only with the MFAMG one. */
            const char *gmres=getenv("LIS_OPENCL_GMRES"),*cg=getenv("LIS_OPENCL_CG");
            const char *near=getenv("LIS_OPENCL_MFAMG_NEAR_NULLSPACE");
            int on=near && !strcmp(near,"1");
            for(method=0;method<2;++method)
                rc|=recycle_mfamg_sequence(strict && on,method,1,1);
            rc|=recycle_mfamg_sequence(strict && on && gmres && !strcmp(gmres,"1"),2,1,1);
            rc|=smoothed_mfamg_case(strict && cg && !strcmp(cg,"1"),0);
            rc|=slow_cg_case();
            rc|=smoothed_mfamg_case(strict && gmres && !strcmp(gmres,"1"),1);
            for(pc=0;pc<2;++pc) /* scalar and block smoothing, both bases */
                rc|=recycle_mfamg_sequence(strict && (on || !pc) && cg && !strcmp(cg,"1"),3,pc?4:1,pc);
        }
        lis_finalize();return rc;
    }
    if(cache) {rc=recycle_cache_sequence(strict);lis_finalize();return rc;}
    if(factors) {
        for(method=0;method<2;++method) for(pc=0;pc<2;++pc)
            rc|=recycle_factor_sequence(strict,method,pc);
        lis_finalize();return rc;
    }
    if(ras_view) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        rc=ras_view_case(0,strict);rc|=ras_view_case(1,strict);
#else
        rc=77;
#endif
        lis_finalize();return rc;
    }
    if(recycle) {
        rc=recycle_sequence(strict,0,0);rc|=recycle_sequence(strict,1,0);
        rc|=recycle_sequence(strict,0,1);rc|=recycle_sequence(strict,1,1);
        lis_finalize();return rc;
    }
    if(block) {rc=block_product_case();lis_finalize();return rc;}
    if(tns) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        int m,j;
        for(m=8;m<=10;m+=2)for(j=0;j<3;++j)rc|=tns_case(m,0,j,strict,0,"fgmres");
        rc|=tns_case(8,1,0,0,0,"fgmres");
        rc|=tns_case(8,0,1,0,0,"gmres");
#else
        rc=77;
#endif
        lis_finalize();return rc;
    }
    if(isai) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        int m,s,r;
        for(m=8;m<=10;m+=2)for(s=0;s<2;++s)for(r=0;r<3;++r)rc|=isai_case(m,s,r,strict);
#else
        rc=77;
#endif
        lis_finalize();return rc;
    }
    if(fsai) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        rc=fsai_sequence(strict);
#else
        rc=77;
#endif
        lis_finalize();return rc;
    }
    if(sell_layout) {
        /* Same exact CSR structure/values throughout; alternate manufactured RHS.
         * Change C alone, sigma alone, return to old layout, disable/re-enable.
         * The single idle slot must never resurrect an obsolete mirror. */
        static const char *const cs[]={"32","32","16","16","16","16","32","32","32","32","32"};
        static const char *const sigmas[]={"256","256","256","256","64","64","256","256","256","256","256"};
        const int steps=(int)(sizeof(cs)/sizeof(cs[0]));
        for(method=0;method<steps;++method) {
            if(sell_test_env("LIS_OPENCL_SELL_C",cs[method]) ||
               sell_test_env("LIS_OPENCL_SELL_SIGMA",sigmas[method]) ||
               sell_test_env(sell_tune_layout?"LIS_OPENCL_SELL_TUNE_CACHE":"LIS_OPENCL_SELL_CACHE",method==8?"0":"1")) {
                rc=1;break;
            }
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=sell_case(method%2,method%2);
            rc|=result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul) ++certified;
            else if(strict) rc=1;
#endif
        }
        lis_finalize();
        printf("Resident SELL layout-cache certifications: %u/%d\n",certified,steps);
        return rc;
    }
    if(sell || sell_cache) {
        int steps=sell_cache?5:2;
        for(method=0;method<steps;++method) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=sell_case(method%2,sell_cache?method:0);
            rc|=result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul) ++certified;
            else if(strict) rc=1;
#endif
        }
        lis_finalize();
        printf("Resident SELL certifications: %u/%d\n",certified,steps);
        return rc;
    }
    if(structure) {
        for(method=0;method<3;++method) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=structure_case(method);
            rc|=result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul) ++certified;
            else if(strict) rc=1;
#endif
        }
        lis_finalize();
        printf("Resident OpenCL structure-cache certifications: %u/3\n",certified);
        if(!rc) puts("PASS: changed-value and changed-pattern CSR solutions");
        return rc;
    }
    for (method=0;method<4;++method) {
        for (pc=0;pc<(method?count:2);++pc) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=solve_case(method,pc);
            rc |= result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul) ++certified;
            else if(strict) {
                fprintf(stderr,"FAIL: resident OpenCL certification missing for method=%d preconditioner_case=%d\n",method,pc);
                rc=1;
            }
#endif
        }
    }
    lis_finalize();
    printf("Resident OpenCL certifications: %u/%d\n",certified,2+3*count);
    if (!rc) puts(strict?"PASS: every native case used certified resident OpenCL":"PASS: native solver correctness (CPU fallback allowed)");
    return rc;
}
