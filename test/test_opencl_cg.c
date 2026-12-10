/* End-to-end native LIS CG/PCG/BiCGSTAB/GMRES/FGMRES contract; native preconditioners.
 * A compatible GPU is not required: the CPU fallback must also pass.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_TEST_RESIDENT_AVAILABLE 1
extern unsigned long lis_opencl_certified_count(void);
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
static int sell_case(int method)
{
    enum { N=128 };
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double want[N],rhs[N],res=0.,norm=0.;
    char opt[256];int i,j,rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i) {
        want[i]=1.+(i%17)*.125;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,8.,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+1)%N,-1.,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+N-1)%N,-1.,A))goto done;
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

int main(int argc,char **argv)
{
    int method,pc,rc=0,strict=0,structure=0,sell=0,block=0,tns=0,isai=0,fsai=0;
    unsigned int certified=0;
    while(argc>1 && (!strcmp(argv[1],"--require-resident") || !strcmp(argv[1],"--structure-cache") || !strcmp(argv[1],"--sell") || !strcmp(argv[1],"--block-spmm") || !strcmp(argv[1],"--tns") || !strcmp(argv[1],"--isai") || !strcmp(argv[1],"--fsai"))) {
        if(!strcmp(argv[1],"--structure-cache")) structure=1;
        else if(!strcmp(argv[1],"--sell")) sell=1;
        else if(!strcmp(argv[1],"--block-spmm")) block=1;
        else if(!strcmp(argv[1],"--tns")) tns=1;
        else if(!strcmp(argv[1],"--isai")) isai=1;
        else if(!strcmp(argv[1],"--fsai")) fsai=1;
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
    if(sell) {
        for(method=0;method<2;++method) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=sell_case(method);
            rc|=result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul) ++certified;
            else if(strict) rc=1;
#endif
        }
        lis_finalize();
        printf("Resident SELL certifications: %u/2\n",certified);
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
