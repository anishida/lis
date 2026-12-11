/* Flexible approximate-preconditioner recycling: independent residual, strict certification. */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "lis_esolver.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#define setenv(name,value,overwrite) _putenv_s((name),(value))
#define unsetenv(name) _putenv_s((name),"")
#endif
/* This same fixture is also built against a true CPU-only library.
 * No OpenCL symbols are expected in that configuration. These private
 * test witnesses are identically zero; production code is unchanged. */
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern unsigned long lis_opencl_certified_count(void);
extern unsigned long lis_opencl_recycle_cache_hit_count(void);
#else
static unsigned long lis_opencl_certified_count(void) { return 0; }
static unsigned long lis_opencl_recycle_cache_hit_count(void) { return 0; }
#endif
/* Existing internal diagnostics, as in test_opencl_cg.c. */
extern LIS_INT lis_fgcrodr_get_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_get_policy_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_validate_recycle(LIS_SOLVER,LIS_REAL *,LIS_REAL *);
static int recycle_approx_sequence(int mode,int strict)
{
    enum { N=16 };
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    LIS_UNSIGNED_INT builds=0,uses=0,cross=0,previous=0;
    LIS_REAL orth=0,relation=0;
    double want[N],rhs,ax,rn,bn;
    int i,j,step,rc=1;
    const unsigned long expected_hits[]={0,1,0,1,1,1,1,0,0};
    const char *label=mode==2?"FSAI":mode==1?"TNS":"ISAI";
    if(lis_solver_create(&solver) || lis_solver_set_option(
        "-i fgcrodr -p ilut -restart 4 -fgcrodr_k 1 -fgcrodr_intra 1 "
        "-maxiter 300 -maxiter_noimp 0 -tol 1e-10 -scale none -print none "
        "-initx_zeros true -ilut_rate 1 -ilut_drop 0.05 -ilut_rcm 0 "
        "-ilut_row_scale 0 -ilut_equil 0 -ilutp 0",solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    if(mode==2 && lis_solver_set_option("-p jacobi",solver))goto done;
    for(i=0;i<N;++i) {
        if(mode==2) {
            /* FSAI requires canonical sorted, exactly symmetric CSR.
             * RCO->CSR preserves insertion order; insert by column. */
            for(j=0;j<N;++j) {
                double v=0.;
                if(i==j)v=4.2+0.03*i;
                else if(i/4==j/4 && abs(i-j)==1)v=-1.;
                else if(abs(i-j)==4)v=-0.9;
                if(v && lis_matrix_set_value(LIS_INS_VALUE,i,j,v,A))goto done;
            }
        }else if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.2+0.03*i,A) ||
           (i%4 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A)) ||
           (i%4!=3 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.8,A)) ||
           (i>=4 && lis_matrix_set_value(LIS_INS_VALUE,i,i-4,-0.9,A)) ||
           (i<12 && lis_matrix_set_value(LIS_INS_VALUE,i,i+4,-0.7,A)))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x))goto done;
    if(mode==2) {
        for(i=0;i<N;++i)for(j=A->ptr[i]+1;j<A->ptr[i+1];++j)
            if(A->index[j-1]>=A->index[j]) {
                fprintf(stderr,"FAIL FSAI recycling fixture is not canonical CSR: row %d\n",i);
                goto done;
            }
    }
    for(step=0;step<9;++step) {
        unsigned long before=lis_opencl_certified_count(),hits=lis_opencl_recycle_cache_hit_count();
        unsigned long delta,hit_delta;
        if(step==2) {
            for(i=0;i<N;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
                if(A->index[j]==i)A->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A))goto done;
        }
        if(mode==2) {
            if(step==4 && setenv("LIS_OPENCL_FSAI_CAP","1",1))goto done;
            if(step==5 && unsetenv("LIS_OPENCL_FSAI_CAP"))goto done;
            if(step==6 && setenv("LIS_OPENCL_FSAI_CAP","3",1))goto done;
        }else if(mode==1) {
            if(step==4 && setenv("LIS_OPENCL_ILU_TNS_DEGREE","4",1))goto done;
            if(step==5 && unsetenv("LIS_OPENCL_ILU_TNS_DEGREE"))goto done;
            if(step==6 && setenv("LIS_OPENCL_ILU_TNS_DEGREE","2",1))goto done;
        }else{
            if(step==4 && (setenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","fp16",1) ||
                           setenv("LIS_OPENCL_ILU_NATIVE_ISAI_LANES","4",1)))goto done;
            if(step==5 && setenv("LIS_OPENCL_ILU_NATIVE_ISAI","0",1))goto done;
            if(step==6 && setenv("LIS_OPENCL_ILU_NATIVE_ISAI","1",1))goto done;
        }
        if(step==7 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(step==8 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        for(i=0;i<N;++i)want[i]=step>=7?cos(.63*(i+1))+.02*step*sin(i+1.):1.+.12*i+.01*step*(i%3);
        for(i=0;i<N;++i) {
            rhs=0.;
            for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b))goto done;
        }
        if(lis_vector_set_all(0.,x) || lis_solve(A,b,x,solver) ||
           solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-10)goto done;
        rn=bn=0.;
        for(i=0;i<N;++i) {
            if(!isfinite(x->value[i]) || fabs(x->value[i]-want[i])>1e-8)goto done;
            ax=0.;
            for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
            rn=hypot(rn,b->value[i]-ax);bn=hypot(bn,b->value[i]);
        }
        if(!isfinite(rn) || !(bn>0.) || rn/bn>1e-10 ||
           lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
           lis_fgcrodr_get_policy_stats(solver,&cross,NULL,NULL,NULL) ||
           lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
           !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8)goto done;
        delta=lis_opencl_certified_count()-before;hit_delta=lis_opencl_recycle_cache_hit_count()-hits;
        printf("RECYCLE_%s step=%d certification=%lu recycle_hits=%lu residual=%.17g orth=%.17g relation=%.17g\n",
            label,step,delta,hit_delta,rn/bn,(double)orth,(double)relation);
        if((strict && (delta!=(unsigned long)(step!=7) || hit_delta!=expected_hits[step])) || (!strict && (delta || hit_delta)) || (step==2 && cross<=previous))goto done;
        previous=cross;
    }
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL combined %s recycling sequence\n",label);
    return rc;
}
int main(int argc,char **argv)
{
    int mode,strict=0,rc;
    if(argc!=2 && argc!=3)return 2;
    if(!strcmp(argv[1],"--isai"))mode=0;
    else if(!strcmp(argv[1],"--tns"))mode=1;
    else if(!strcmp(argv[1],"--fsai"))mode=2;
    else return 2;
    if(argc==3){if(strcmp(argv[2],"--require-resident"))return 2;strict=1;}
    argc=1;argv[1]=NULL;
    if(lis_initialize(&argc,&argv))return 1;
    rc=recycle_approx_sequence(mode,strict);lis_finalize();return rc;
}
