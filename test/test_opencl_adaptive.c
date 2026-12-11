/* Adaptive preconditioner qualification with independent residuals. */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern unsigned long lis_opencl_certified_count(void);
#else
static unsigned long lis_opencl_certified_count(void) { return 0; }
#endif
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
static double adaptive_test_clock(void)
{
    LARGE_INTEGER t,f;
    if(!QueryPerformanceFrequency(&f) || !QueryPerformanceCounter(&t) ||
       f.QuadPart<=0)return NAN;
    return (double)t.QuadPart/(double)f.QuadPart;
}
static int adaptive_test_setenv(const char *n,const char *v,int overwrite)
{
    if(!overwrite && getenv(n))return 0;
    return _putenv_s(n,v);
}
#define setenv adaptive_test_setenv
#define unsetenv(n) _putenv_s((n),"")
#else
static double adaptive_test_clock(void) { return lis_wtime(); }
#endif

#ifdef LIS_OPENCL_TEST_ADAPTIVE_FAULTS
/* Four identical solves: fault, full retry, two hits; or warm, fault on
 * hit, full retry, hit. The ordinary fixture still checks the solution
 * independently and requires exactly the expected resident counter. */
static int adaptive_fault_step(int pass,int *expected)
{
    const char *c=getenv("LIS_OPENCL_TEST_ADAPTIVE_CASE");
    int cache,inject;
    if(!c || !*c)return 0;
    cache=!strcmp(c,"cache-0");
    inject=strcmp(c,"none") && pass==(cache?1:0);
    *expected=!(inject && (cache || !strcmp(c,"setup-0") ||
        !strcmp(c,"solve-0") || !strcmp(c,"result-0") || !strcmp(c,"corrupt-0")));
    fprintf(stderr,"ADAPTIVE_FAULT_STEP pass=%d expected=%d case=%s\n",pass,*expected,c);
    return !(inject?setenv("LIS_OPENCL_TEST_ADAPTIVE_FAULT",c,1):
        unsetenv("LIS_OPENCL_TEST_ADAPTIVE_FAULT"));
}
#endif

static int adaptive_execution_policy_step(int pass)
{
    if(pass==0)return setenv("LIS_OPENCL_SPMV","scalar",1) ||
        unsetenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
    if(pass==2)return setenv("LIS_OPENCL_GMRES_BATCH_UPDATE","1",1);
    if(pass==4)return unsetenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
    if(pass==6)return setenv("LIS_OPENCL_SPMV","vector",1);
    return 0;
}
static int adaptive_quality_sequence(int cache_test,int require)
{
    enum {N=768,SIDE=16};
    int alternative_cache=cache_test==7 || cache_test==8;
    int execution_test=cache_test==9,multi_cache_test=cache_test==12,multi_cost_test=cache_test==13,fault_test=cache_test==14;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    int grid=cache_test==3 || cache_test==4,n=grid?N:256,weak=cache_test==5 || cache_test==6 || alternative_cache || execution_test || multi_cache_test || multi_cost_test || fault_test;
    int tiny=cache_test==6 || cache_test==8 || multi_cache_test || multi_cost_test || fault_test || (execution_test && policy && !strcmp(policy,"parilut-cache"));
    char options[512];
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double want[N],rhs[N],res,norm,ax,started,solve_s,check_s,err,wn;int i,j,pass,rc=1;
    unsigned long before;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i){
        if(grid){
            int node=i/3,dof=i%3,other;
            /* Connected synthetic 2-D grid with three coupled scalar
             * unknowns per node, not an assembled elasticity matrix. */
            if(node%SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i-3,-1.5,A))goto done;
            if(node%SIDE!=SIDE-1 && lis_matrix_set_value(LIS_INS_VALUE,i,i+3,-.5,A))goto done;
            if(node>=SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i-3*SIDE,-1.,A))goto done;
            if(node<SIDE*(SIDE-1) && lis_matrix_set_value(LIS_INS_VALUE,i,i+3*SIDE,-1.,A))goto done;
            for(other=0;other<3;++other)if(other!=dof &&
                lis_matrix_set_value(LIS_INS_VALUE,i,3*node+other,-.12,A))goto done;
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.7+.05*(node%7)+.03*dof,A))goto done;
        }else{
            if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,tiny?-.0001:weak?-.0006:-.06,A))goto done;
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.+(i%7)*.125,A))goto done;
            if(i+1<n && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,tiny?-.00008:weak?-.0004:-.04,A))goto done;
        }
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x))goto done;
    for(pass=0;pass<(fault_test?4:multi_cache_test?15:multi_cost_test?6:execution_test?8:grid?6:alternative_cache?12:cache_test==2?12:cache_test==1?7:3);++pass){
        int rhs_id=fault_test?0:multi_cache_test?(pass<10?0:1):multi_cost_test?(pass<3?0:1):(alternative_cache || execution_test)?0:cache_test==1?(pass<2?0:1):pass;
        int expected=(grid && cache_test==4 && pass==2) || (multi_cache_test && pass==12)?0:require;
#ifdef LIS_OPENCL_TEST_ADAPTIVE_FAULTS
        if(fault_test && (!require || !adaptive_fault_step(pass,&expected)))goto done;
#else
        if(fault_test)goto done;
#endif
        if(multi_cache_test && pass==12 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(multi_cache_test && pass==13 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        if(execution_test && adaptive_execution_policy_step(pass))goto done;
        if(cache_test==4 && pass==2 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(cache_test==4 && pass==3 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        if((cache_test==1 && pass==4) || (cache_test==2 && pass==10) || (grid && pass==4) || (alternative_cache && pass==10) || (multi_cache_test && pass==10) || (multi_cost_test && pass==3)){
            for(j=A->ptr[0];j<A->ptr[1];++j)if(A->index[j]==0)A->value[j]+=.125;
        }
        if(cache_test==1 && pass==5 && setenv("LIS_OPENCL_PRECON_AUTO","tns",1))goto done;
        if(cache_test==1 && pass==6 && setenv("LIS_OPENCL_PRECON_AUTO","tns-cache",1))goto done;
        for(i=0;i<n;++i)want[i]=sin(.17*(i+1+rhs_id))+.25*cos(.31*(i+2));
        for(i=0;i<n;++i){
            rhs[i]=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs[i]+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
        }
        if(snprintf(options,sizeof(options),"-i fgmres -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop %s -ilut_rate 8 -ilut_rcm 0 -ilut_row_scale 0 -ilut_equil 0 -ilutp 0",weak?"1e-8":"0.005")>=(int)sizeof(options))goto done;
        if(lis_solver_create(&solver) || lis_vector_set_all(0.,x) ||
           lis_solver_set_option(options,solver))goto done;
        before=lis_opencl_certified_count();
        started=adaptive_test_clock();
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           lis_opencl_certified_count()-before!=(unsigned long)expected || !isfinite(solver->resid) ||
           solver->resid>1e-8)goto done;
        solve_s=adaptive_test_clock()-started;
        started=adaptive_test_clock();
        res=norm=err=wn=0.;
        for(i=0;i<n;++i){
            ax=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
            res=hypot(res,rhs[i]-ax);norm=hypot(norm,rhs[i]);
            err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
        }
        check_s=adaptive_test_clock()-started;
        if(!(norm>0. && res/norm<=1e-8 && wn>0. && err/wn<=1e-7) ||
           !isfinite(solve_s) || solve_s<=0. || !isfinite(check_s) || check_s<0.)goto done;
        printf("ADAPTIVE_COST pass=%d solve_s=%.17g independent_check_s=%.17g forward_error=%.17g iterations=%d\n",
            pass,solve_s,check_s,err/wn,(int)solver->iter);
        if(grid)printf("ADAPTIVE_GRID rows=%d pass=%d iterations=%d original_residual=%.17g certification=%d PASS\n",n,pass,(int)solver->iter,res/norm,expected);
        else printf("ADAPTIVE_QUALITY rows=%d pass=%d iterations=%d original_residual=%.17g PASS\n",n,pass,(int)solver->iter,res/norm);
        lis_solver_destroy(solver);solver=NULL;
    }
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);return rc;
}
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
static int fsai_adaptive_cache_sequence(int require)
{
    int rc=0,i;
    for(i=0;i<10;++i)rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",0,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",require,1);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    return rc;
}
#ifdef LIS_OPENCL_TEST_ADAPTIVE_FAULTS
static int fsai_fault_sequence(int require)
{
    int i,expected;
    if(!require)return 1;
    for(i=0;i<4;++i){
        if(!adaptive_fault_step(i,&expected) || fsai_trial(24,0,"fgmres",expected,0))return 1;
    }
    return 0;
}
#endif
int main(int argc,char **argv)
{
    int rc=2,require=0;
    if(lis_initialize(&argc,&argv))return 1;
    if(argc==3 && !strcmp(argv[2],"--require-resident"))require=1;
    if(argc==2 || (argc==3 && require)){
        const char *m=argv[1];
        if(!strcmp(m,"--quality"))rc=adaptive_quality_sequence(0,require);
        else if(!strcmp(m,"--cache"))rc=adaptive_quality_sequence(1,require);
        else if(!strcmp(m,"--revalidate"))rc=adaptive_quality_sequence(2,require);
        else if(!strcmp(m,"--grid"))rc=adaptive_quality_sequence(3,require);
        else if(!strcmp(m,"--grid-reject"))rc=adaptive_quality_sequence(4,require);
        else if(!strcmp(m,"--isai"))rc=adaptive_quality_sequence(5,require);
        else if(!strcmp(m,"--parilut"))rc=adaptive_quality_sequence(6,require);
        else if(!strcmp(m,"--isai-cache"))rc=adaptive_quality_sequence(7,require);
        else if(!strcmp(m,"--parilut-cache"))rc=adaptive_quality_sequence(8,require);
        else if(!strcmp(m,"--execution-key"))rc=adaptive_quality_sequence(9,require);
        else if(!strcmp(m,"--multi-cache"))rc=adaptive_quality_sequence(12,require);
        else if(!strcmp(m,"--multi-cost"))rc=adaptive_quality_sequence(13,require);
#ifdef LIS_OPENCL_TEST_ADAPTIVE_FAULTS
        else if(!strcmp(m,"--multi-fault"))rc=adaptive_quality_sequence(14,require);
        else if(!strcmp(m,"--fsai-fault"))rc=fsai_fault_sequence(require);
#endif
        else if(!strcmp(m,"--fsai"))rc=fsai_trial(24,0,"fgmres",require,0);
        else if(!strcmp(m,"--fsai-cache"))rc=fsai_adaptive_cache_sequence(require);
    }
    lis_finalize();return rc;
}
