/* Native experimental ISAI: independent physical residual, strict certification. */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
/* This same fixture is also built against a true CPU-only library.
 * No OpenCL symbols are expected in that configuration. These private
 * test witnesses are identically zero; production code is unchanged. */
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern unsigned long lis_opencl_certified_count(void);
#else
static unsigned long lis_opencl_certified_count(void) { return 0; }
#endif
static int trial_mode(int m,int scaled,int rhs,int require,int changed,const char *method,const char *ras)
{
    int n=m*m,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;LIS_PRECON pc=NULL;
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
    snprintf(opt,sizeof(opt),"-i %s -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop 0.005 -ilut_rate 8 -ilut_rcm %d -ilut_row_scale %d -ilut_equil %d %s",method,scaled,scaled,scaled,ras?ras:"-ilutp 0");
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    if(ras) {
        /* Prove that the tested object really contains native RAS,
         * rather than an accidental ordinary ILUT fallback. */
        if(lis_solver_set_matrix(A,solver) || lis_precon_create(solver,&pc) ||
           !pc || !pc->ilut_ras || lis_solve_kernel(A,b,x,solver,pc))goto done;
    }else if(lis_solve(A,b,x,solver))goto done;
    if(solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-8)goto done;
    for(i=0;i<n;++i){
        double ax=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)ax+=a[i][j]*x->value[j];
        res=hypot(res,bv[i]-ax);norm=hypot(norm,bv[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(norm>0. && res/norm<=1e-8) || delta!=(unsigned long)require)goto done;
    if(ras)printf("RAS_GUARD method=%s options=%s residual=%.17g certification=%lu\n",method,ras,res/norm,delta);
    else printf("NATIVE_ISAI rows=%d scaled=%d rhs=%d iterations=%d residual=%.17g certification=%lu\n",n,scaled,rhs,(int)solver->iter,res/norm,delta);
    rc=0;
done:
    if(pc) {
        if(solver && solver->precon==pc)solver->precon=NULL;
        lis_precon_destroy(pc);
    }
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL native ISAI m=%d scaled=%d rhs=%d require=%d\n",m,scaled,rhs,require);
    return rc;
}
static int trial(int m,int scaled,int rhs,int require,int changed)
{
    return trial_mode(m,scaled,rhs,require,changed,"fgmres",NULL);
}
static int cache_sequence(int require)
{
    int rc=0;
    /* Same factor bytes across independent solver/matrix allocations. */
    rc|=trial(8,0,0,require,0);rc|=trial(8,0,1,require,0);
    /* Change one diagonal value, then hold the new factors fixed. */
    rc|=trial(8,0,0,require,1);rc|=trial(8,0,1,require,1);
    /* Policy invalidation, including the packed scale buffer layout. */
    if(setenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","fp16",1))return 1;
    rc|=trial(8,0,0,require,1);rc|=trial(8,0,1,require,1);
    if(setenv("LIS_OPENCL_ILU_NATIVE_ISAI_LANES","4",1))return 1;
    rc|=trial(8,0,0,require,1);rc|=trial(8,0,1,require,1);
    /* A rejected cached trial must not publish the inverse. */
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=trial(8,0,2,0,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=trial(8,0,2,require,1);
    /* Explicit disable must not hit or republish a prior key. */
    if(setenv("LIS_OPENCL_ISAI_CACHE","0",1))return 1;
    rc|=trial(8,0,0,require,1);
    if(setenv("LIS_OPENCL_ISAI_CACHE","1",1))return 1;
    rc|=trial(8,0,0,require,1);
    return rc;
}
static int refresh_sequence(int require)
{
    int rc=0;
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","100",1))return 1;
    rc|=trial(8,0,0,require,0); /* fresh */
    rc|=trial(8,0,1,require,1); /* changed factors, frozen structure */
    rc|=trial(8,0,2,require,1); /* exact hit on refreshed values */
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","0",1))return 1;
    rc|=trial(8,0,0,require,1); /* same factors, tighter policy must reject and rebuild */
    rc|=trial(8,0,1,require,1); /* exact hit on rebuilt values */
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","100",1))return 1;
    rc|=trial(8,0,0,require,0); /* refreshed back to original factors */
    if(setenv("LIS_OPENCL_ISAI_REFRESH","0",1))return 1;
    rc|=trial(8,0,0,require,0); /* disabling refresh must rebuild even on numeric match */
    rc|=trial(8,0,1,require,0); /* exact hit on adaptive values */
    if(setenv("LIS_OPENCL_ISAI_REFRESH","1",1) || setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","0",1))return 1;
    rc|=trial(8,0,0,require,1); /* changed values, strict defect rejection and rebuild */
    rc|=trial(10,0,0,require,0); /* changed dimension, rebuild */
    return rc;
}
static int auto_refresh_sequence(int require)
{
    int rc=0;
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","100",1) ||
       setenv("LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT","200",1) ||
       setenv("LIS_OPENCL_ISAI_REFRESH_MAX_AGE","1",1))return 1;
    rc|=trial(8,0,0,require,0); /* no cache */
    rc|=trial(8,0,1,require,1); /* accepted refresh */
    rc|=trial(8,0,2,require,1); /* exact hit, not a refresh generation */
    rc|=trial(8,0,0,require,0); /* age cap, rebuild */
    if(setenv("LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT","0",1))return 1;
    rc|=trial(8,0,1,require,1); /* drift cap, rebuild */
    rc|=trial(8,0,2,require,1); /* exact hit */
    rc|=trial(10,0,0,require,0); /* structure mismatch */
    return rc;
}
static int parilut_sequence(int require)
{
    int rc=0,m,r;
    /* Connected nonsymmetric grid, independent original residual via
     * the existing strict FGMRES fixture. Ordered/scaled native ILUT,
     * fixed GMRES and exhausted trial budget must use CPU. */
    for(m=8;m<=10;m+=2)for(r=0;r<3;++r)rc|=trial(m,0,r,require,r==2);
    rc|=trial(8,1,0,0,0);
    rc|=trial_mode(8,0,1,0,0,"gmres",NULL);
    return rc;
}
static int tns_sequence(int require)
{
    int rc=0,m,r;
    for(m=8;m<=10;m+=2)for(r=0;r<3;++r)rc|=trial(m,0,r,require,0);
    /* Ordered/equilibrated native factors are not yet supported. */
    rc|=trial(8,1,0,0,0);
    rc|=trial_mode(8,0,1,0,0,"gmres",NULL);
    rc|=trial_mode(8,0,1,0,0,"fgcrodr",NULL);
    return rc;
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
static int fsai_sequence(int require)
{
    int rc=0;
    rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(64,0,"fgmres",require,0);
    rc|=fsai_trial(24,1,"fgmres",0,0);
    rc|=fsai_trial(24,0,"gmres",0,0);
    return rc;
}
static int fsai_cache_sequence(int require)
{
    int rc=0;
    if(setenv("LIS_OPENCL_FSAI_CAP","3",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    if(setenv("LIS_OPENCL_FSAI_CAP","8",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",require,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",0,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",require,1);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    return rc;
}
static int fsai_refresh_sequence(int require)
{
    int rc=0;
    if(setenv("LIS_OPENCL_FSAI_CAP","3",1) ||
       setenv("LIS_OPENCL_FSAI_REFRESH_MAX_AGE","1",1) ||
       setenv("LIS_OPENCL_FSAI_REFRESH_DRIFT_PCT","10",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    rc|=fsai_trial(24,0,"fgmres",require,1);
    rc|=fsai_trial(24,0,"fgmres",require,2);
    rc|=fsai_trial(24,0,"fgmres",require,100);
    rc|=fsai_trial(24,0,"fgmres",require,100);
    if(setenv("LIS_OPENCL_FSAI_CAP","8",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",require,100);
    return rc;
}
static int block_jacobi_trial(int bs,int coupled,int extra,int asymmetric,const char *method,int require)
{
    enum {MAX=25};
    int size=24+extra,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[MAX][MAX]={{0}},want[MAX],rhs[MAX]={0},rn=0.,bn=0.,err=0.,wn=0.,started,elapsed;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    for(i=0;i<size;++i){
        want[i]=sin(.23*(i+1))+.1*cos(.13*i);
        for(j=0;j<size;++j){
            if(i==j)a[i][j]=4.+.025*i;
            else if(i/bs==j/bs)a[i][j]=-.35/(1.+abs(i-j));
            else if(coupled && abs(i-j)==bs)a[i][j]=-.2;
        }
    }
    if(asymmetric==1)a[0][1]-=.1; /* invalid local symmetry */
    if(asymmetric==2){ /* valid SPD blocks, asymmetric coupling and missing local edge */
        a[0][bs]-=.3;a[0][1]=a[1][0]=0.;
    }
    if(asymmetric==3){ /* symmetric indefinite global system */
        double energy=0.;
        for(i=0;i<size;++i)for(j=0;j<size;++j){
            if(abs(i-j)==bs)a[i][j]=-4.5;
            energy+=a[i][j];
        }
        /* e_i^T A e_i > 0, ones^T A ones < 0: explicit witness. */
        if(!(a[0][0]>0. && energy<0.))goto done;
    }
    if(asymmetric==4)a[0][1]=a[1][0]=5.; /* invalid local SPD */
    if(asymmetric==5){ /* nonsymmetric pivoting blocks */
        for(i=0;i<size-1;i+=bs){a[i][i]=.125;a[i+1][i]=2.;a[i][i+1]=1.;}
    }
    if(asymmetric==7){ /* SPD without strict diagonal dominance. */
        for(i=0;i<3;++i)for(j=0;j<size;++j)a[i][j]=a[j][i]=0.;
        a[0][0]=1.;a[1][1]=a[2][2]=2.;
        a[0][1]=a[1][0]=a[0][2]=a[2][0]=.9;
        /* Positive Schur complement: 1 - 2*0.9^2/2 = 0.19. */
    }
    if(asymmetric==6){ /* singular first local block, coupled original system */
        for(j=0;j<bs;++j)a[1][j]=a[0][j];
    }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,size))goto done;
    for(i=0;i<size;++i)for(j=0;j<size;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<size;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10",method);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    started=lis_wtime();
    if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
       !isfinite(solver->resid) || solver->resid>1e-10)goto done;
    elapsed=lis_wtime()-started;
    for(i=0;i<size;++i){
        double v=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<size;++j)v+=a[i][j]*x->value[j];
        rn=hypot(rn,rhs[i]-v);bn=hypot(bn,rhs[i]);
        err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(bn>0. && wn>0. && rn/bn<=1e-10 && err/wn<=1e-8) ||
       !isfinite(elapsed) || elapsed<=0. || delta!=(unsigned long)require ||
       (require && ((!coupled && solver->iter!=1) || (coupled && solver->iter<=1))))goto done;
    printf("BLOCK_JACOBI_SOLVE dof=%d rows=%d coupled=%d asymmetric=%d method=%s iterations=%d residual=%.17g forward_error=%.17g solve_s=%.17g certification=%lu PASS\n",
        bs,size,coupled,asymmetric,method,(int)solver->iter,rn/bn,err/wn,elapsed,delta);
    if(fflush(stdout)==EOF)goto done;
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);return rc;
}
static int block_jacobi_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3") && strcmp(policy,"block6")))return 1;
    bs=!strcmp(policy,"block3")?3:6;
    rc|=block_jacobi_trial(bs,0,0,0,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,0,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,1,0,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,1,"fgmres",0);
    rc|=block_jacobi_trial(bs,0,0,7,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,0,"gmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,0,"fgmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,0,"fgmres",require);
    return rc;
}
static int block_jacobi_local_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3-local") && strcmp(policy,"block6-local")))return 1;
    bs=!strcmp(policy,"block3-local")?3:6;
    rc|=block_jacobi_trial(bs,1,0,2,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,3,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,1,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,4,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,1,2,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,2,"gmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,2,"fgmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,2,"fgmres",require);
    return rc;
}
static int block_lu_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3-lu") && strcmp(policy,"block6-lu")))return 1;
    bs=!strcmp(policy,"block3-lu")?3:6;
    rc|=block_jacobi_trial(bs,0,0,5,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,5,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,4,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,6,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,1,5,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,5,"gmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,5,"fgmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,5,"fgmres",require);
    return rc;
}
static int block_ilu0_trial(int bs,int coupled,int extra,int asymmetric,const char *method,int require,int exact)
{
    enum {MAX=25};
    int size=24+extra,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[MAX][MAX]={{0}},want[MAX],rhs[MAX]={0},rn=0.,bn=0.,err=0.,wn=0.,started,elapsed;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    for(i=0;i<size;++i){
        want[i]=sin(.23*(i+1))+.1*cos(.13*i);
        for(j=0;j<size;++j){
            if(i==j)a[i][j]=4.+.025*i;
            else if(i/bs==j/bs)a[i][j]=-.35/(1.+abs(i-j));
            else if(coupled && abs(i-j)==bs)a[i][j]=-.2;
        }
    }
    if(asymmetric==1)a[0][1]-=.1; /* invalid local symmetry */
    if(asymmetric==2){ /* valid SPD blocks, asymmetric coupling and missing local edge */
        a[0][bs]-=.3;a[0][1]=a[1][0]=0.;
    }
    if(asymmetric==3){ /* symmetric indefinite global system */
        double energy=0.;
        for(i=0;i<size;++i)for(j=0;j<size;++j){
            if(abs(i-j)==bs)a[i][j]=-4.5;
            energy+=a[i][j];
        }
        /* e_i^T A e_i > 0, ones^T A ones < 0: explicit witness. */
        if(!(a[0][0]>0. && energy<0.))goto done;
    }
    if(asymmetric==4)a[0][1]=a[1][0]=5.; /* invalid local SPD */
    if(asymmetric==5){ /* nonsymmetric pivoting blocks */
        for(i=0;i<size-1;i+=bs){a[i][i]=.125;a[i+1][i]=2.;a[i][i+1]=1.;}
    }
    if(asymmetric==6){ /* singular first local block, coupled original system */
        for(j=0;j<bs;++j)a[1][j]=a[0][j];
    }
    if(asymmetric==7){
        for(i=0;i<bs;++i){a[i][i]=.125+.03*i;a[i][size-bs+i]=-.2;a[size-bs+i][i]=.15;}
        a[0][1]=1.;a[1][0]=2.;a[1][1]=4.;
    }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,size))goto done;
    for(i=0;i<size;++i)for(j=0;j<size;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<size;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10",method);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    started=lis_wtime();
    if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
       !isfinite(solver->resid) || solver->resid>1e-10)goto done;
    elapsed=lis_wtime()-started;
    for(i=0;i<size;++i){
        double v=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<size;++j)v+=a[i][j]*x->value[j];
        rn=hypot(rn,rhs[i]-v);bn=hypot(bn,rhs[i]);
        err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(bn>0. && wn>0. && rn/bn<=1e-10 && err/wn<=1e-8) ||
       !isfinite(elapsed) || elapsed<=0. || delta!=(unsigned long)require ||
       (require && ((exact && solver->iter!=1) || (!exact && solver->iter<=1))))goto done;
    printf("BLOCK_ILU0_SOLVE dof=%d rows=%d coupled=%d asymmetric=%d method=%s iterations=%d residual=%.17g forward_error=%.17g solve_s=%.17g certification=%lu PASS\n",
        bs,size,coupled,asymmetric,method,(int)solver->iter,rn/bn,err/wn,elapsed,delta);
    if(fflush(stdout)==EOF)goto done;
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);return rc;
}
static int block_ilu0_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3-ilu0") && strcmp(policy,"block6-ilu0")))return 1;
    bs=!strcmp(policy,"block3-ilu0")?3:6;
    rc|=block_ilu0_trial(bs,0,0,5,"fgmres",require,1);
    rc|=block_ilu0_trial(bs,1,0,5,"fgmres",require,1);
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",require,0);
    rc|=block_ilu0_trial(bs,1,0,6,"fgmres",0,0);
    rc|=block_ilu0_trial(bs,1,1,5,"fgmres",0,0);
    rc|=block_ilu0_trial(bs,1,0,7,"gmres",0,0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",0,0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",require,0);
    if(setenv("LIS_OPENCL_FSAI_CACHE","0",1))return 1;
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",0,0);
    if(unsetenv("LIS_OPENCL_FSAI_CACHE"))return 1;
    return rc;
}
int main(int argc,char **argv)
{
    int require=1,rc=0,m,s,r;
    const char *mode=argc>1?argv[1]:"--isai";
    if(argc>2 && !strcmp(argv[2],"--cpu"))require=0;
    if(lis_initialize(&argc,&argv))return 1;
    if(!strcmp(mode,"--block-ilu0"))rc=block_ilu0_sequence(require);
    else if(!strcmp(mode,"--block-lu"))rc=block_lu_sequence(require);
    else if(!strcmp(mode,"--block-jacobi-local"))rc=block_jacobi_local_sequence(require);
    else if(!strcmp(mode,"--block-jacobi"))rc=block_jacobi_sequence(require);
    else if(!strcmp(mode,"--fsai-refresh"))rc=fsai_refresh_sequence(require);
    else if(!strcmp(mode,"--fsai-cache"))rc=fsai_cache_sequence(require);
    else if(!strcmp(mode,"--fsai"))rc=fsai_sequence(require);
    else if(!strcmp(mode,"--tns"))rc=tns_sequence(require);
    else if(!strcmp(mode,"--parilut"))rc=parilut_sequence(require);
    else if(!strcmp(mode,"--auto-refresh"))rc=auto_refresh_sequence(require);
    else if(!strcmp(mode,"--refresh"))rc=refresh_sequence(require);
    else if(!strcmp(mode,"--cache"))rc=cache_sequence(require);
    else if(!strcmp(mode,"--isai"))for(m=8;m<=10;m+=2)for(s=0;s<2;++s)for(r=0;r<3;++r)rc|=trial(m,s,r,require,0);
    else rc=1;
    lis_finalize();return rc;
}
