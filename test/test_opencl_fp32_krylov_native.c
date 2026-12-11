/* End-to-end native LIS CG/PCG/BiCGSTAB/GMRES/FGMRES contract; both identity and Jacobi.
 * A compatible GPU is not required: the CPU fallback must also pass.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI)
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
    char options[256];
    const char *precision=getenv("LIS_OPENCL_PRECISION");
    int loose=precision && !strcmp(precision,"fp32");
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
        "-restart 2 -maxiter 100 -maxiter_noimp 0 -tol %s",
        names[method],jacobi?"jacobi":"none",loose?"1e-5":"1e-12");
    if (lis_vector_set_all(0.0,x) || lis_solver_set_option(options,solver) ||
        lis_solve(A,b,x,solver)) goto done;
    if (solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) ||
        solver->resid>(loose?1e-5:1e-12)) goto done;
    for (i=0;i<3;++i)
        if (!(fabs(x->value[i]-(double)(i+1))<=(loose?1e-4:1e-10))) goto done;
    rc=0;
done:
    if (solver) lis_solver_destroy(solver);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    if (rc) fprintf(stderr,"FAIL: %s/%s\n",names[method],jacobi?"Jacobi":"identity");
    return rc;
}

/* A full-width ring avoids the SELL padding gate, unlike the 3-row
 * baseline. Original CSR residual is evaluated independently in FP64. */
static int sell_solve_case(int method,int jacobi)
{
    enum {N=64};
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    const char *names[]={"cg","bicgstab","gmres","fgmres"};
    const char *precision=getenv("LIS_OPENCL_PRECISION");
    int loose=precision && !strcmp(precision,"fp32"),rc=1,i,j;
    double want[N],rhs[N],res=0.,norm=0.;
    char opt[256];
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i){
        want[i]=1.+(i%13)*.125;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,8.,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+1)%N,method?-2.:-1.,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+N-1)%N,-1.,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<N;++i){
        rhs[i]=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs[i]+=A->value[j]*want[A->index[j]];
        if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    }
    snprintf(opt,sizeof(opt),"-i %s -p %s -scale none -print none -restart 20 -maxiter 100 -maxiter_noimp 0 -tol %s",
        names[method],jacobi?"jacobi":"none",loose?"1e-5":"1e-12");
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver) || lis_solve(A,b,x,solver) ||
       solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) ||
       solver->resid>(loose?1e-5:1e-12))goto done;
    for(i=0;i<N;++i){
        double ax=0.;
        if(!(fabs(x->value[i]-want[i])<=(loose?1e-4:1e-10)))goto done;
        for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
        res=hypot(res,rhs[i]-ax);norm=hypot(norm,rhs[i]);
    }
    if(!(norm>0. && res/norm<=(loose?1e-5:1e-12)))goto done;
    printf("SELL %s/%s original residual=%.17g PASS\n",names[method],jacobi?"Jacobi":"identity",res/norm);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return rc;
}
int main(int argc,char **argv)
{
    int method,pc,rc=0,sell=argc==2 && !strcmp(argv[1],"--sell-require-resident");
    int require=sell || (argc==2 && !strcmp(argv[1],"--require-resident"));
    if(require) argc=1;
    if (lis_initialize(&argc,&argv)) return 1;
    for (method=0;method<4;++method)
        for (pc=0;pc<2;++pc) rc |= sell?sell_solve_case(method,pc):solve_case(method,pc);
    lis_finalize();
    if(require) {
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI)
        if(lis_opencl_certified_count()!=8) { fprintf(stderr,"FAIL: expected 8 actual resident certifications, got %lu\n",lis_opencl_certified_count()); rc=1; }
#else
        rc=1;
#endif
    }
    if (!rc) puts("PASS: native LIS CG/PCG/BiCGSTAB/GMRES/FGMRES and certified residuals");
    return rc;
}
