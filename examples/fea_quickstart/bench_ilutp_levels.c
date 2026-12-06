/* Real-double symbolic ILUTP benchmark: cold setup, warm apply,
 * numeric refresh, and complete FGMRES sequence on original matrices. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(_OPENMP) && !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TRY(c) do{rc=(c);if(rc!=LIS_SUCCESS){fprintf(stderr,"%s: %lld\n",#c,(long long)rc);goto done;}}while(0)
static int run(char *path,int mode,int md,int repeats,int limit)
{
    LIS_MATRIX a=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL,truth=NULL;
    LIS_INT i,k,step,status,it,rc=0,n,nnz;
    LIS_REAL bn,rn,tn,en;
    uint64_t fill=0;
    double start,setup,first,apply,refresh,solve,res,forward,seq_total=0;
    char opt[320];
    int fail=1,threads=omp_get_max_threads();
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 2;
    TRY(lis_matrix_create(LIS_COMM_WORLD,&a));TRY(lis_input_matrix(a,path));
    n=a->n;nnz=a->nnz;
    if(n<=0 || a->matrix_type!=LIS_MATRIX_CSR)goto done;
    TRY(lis_vector_duplicate(a,&b));TRY(lis_vector_duplicate(a,&x));
    TRY(lis_vector_duplicate(a,&r));TRY(lis_vector_duplicate(a,&truth));
    TRY(lis_solver_create(&s));
    snprintf(opt,sizeof(opt),"-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md %d -ilutp_reuse %d -ilutp_full_limit %d -scale none -tol 1e-10 -maxiter 100 -restart 30 -print none",md,mode,limit);
    TRY(lis_solver_set_option(opt,s));TRY(lis_solver_set_matrix(a,s));
    for(i=0;i<n;i++)truth->value[i]=1.0+0.25*sin(i*0.13);
    TRY(lis_matvec(a,truth,b));TRY(lis_vector_nrm2(b,&bn));
    TRY(lis_vector_nrm2(truth,&tn));
    if(!isfinite((double)bn)||bn<=0||!isfinite((double)tn)||tn<=0)goto done;
    start=lis_wtime();rc=lis_precon_create(s,&pc);setup=lis_wtime()-start;
    if(rc){pc=NULL;fprintf(stderr,"setup failed: %lld\n",(long long)rc);goto done;}
    if(!pc->ilutp_reuse || !pc->ilutp_symbolic_valid)goto done;
    s->precon=pc;
    for(i=0;i<n;i++)fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
    start=lis_wtime();TRY(lis_psolve_dispatch(s,b,x));first=lis_wtime()-start;
    start=lis_wtime();
    for(k=0;k<repeats;k++)TRY(lis_psolve_dispatch(s,b,x));
    apply=(lis_wtime()-start)/repeats;
    TRY(lis_matvec(a,x,r));TRY(lis_vector_axpy(-1,b,r));TRY(lis_vector_nrm2(r,&rn));
    res=rn/bn;
    if(!isfinite(res)||res>1e-8){fprintf(stderr,"apply residual %.17g\n",res);goto done;}
    /* Nonuniform positive diagonal perturbation; preserves pattern.
       This is a manufactured sequence on a real stiffness matrix. */
    for(i=0;i<n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
        if(a->index[k]==i)a->value[k]*=1.0001+0.0001*(i%7);
    TRY(lis_matrix_mark_values_changed(a));
    start=lis_wtime();TRY(lis_precon_update_ilut_frozen(s,pc));refresh=lis_wtime()-start;
    TRY(lis_matvec(a,truth,b));TRY(lis_vector_nrm2(b,&bn));
    TRY(lis_psolve_dispatch(s,b,x));
    TRY(lis_matvec(a,x,r));TRY(lis_vector_axpy(-1,b,r));TRY(lis_vector_nrm2(r,&rn));
    if(!isfinite((double)rn)||!isfinite((double)bn)||bn<=0||rn/bn>1e-8)goto done;
    /* Separate whole-sequence timing: first solve + two numeric changes. */
    s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
    TRY(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    TRY(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    for(step=0;step<3;step++){
        if(step){
            for(i=0;i<n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)a->value[k]*=1.0001+0.0001*((i+step)%7);
            TRY(lis_matrix_mark_values_changed(a));
        }
        TRY(lis_matvec(a,truth,b));TRY(lis_vector_nrm2(b,&bn));
        TRY(lis_vector_set_all(0,x));
        start=lis_wtime();TRY(lis_solve_sequence(a,b,x,s));solve=lis_wtime()-start;
        seq_total+=solve;
        TRY(lis_solver_get_status(s,&status));TRY(lis_solver_get_iter(s,&it));
        TRY(lis_matvec(a,x,r));TRY(lis_vector_axpy(-1,b,r));TRY(lis_vector_nrm2(r,&rn));
        TRY(lis_vector_copy(x,r));TRY(lis_vector_axpy(-1,truth,r));TRY(lis_vector_nrm2(r,&en));
        res=rn/bn;forward=en/tn;
        if(status!=LIS_SUCCESS || !isfinite(res)||res>1e-8||!isfinite(forward))goto done;
        printf("SEQ,%d,%d,%d,%d,%.9g,%lld,%.17g,%.17g\n",md,mode,threads,(int)step,solve,(long long)it,res,forward);
    }
    printf("BENCH,%d,%d,%d,%lld,%lld,%llu,%.9g,%.9g,%.9g,%.9g,%.9g\n",md,mode,threads,(long long)n,(long long)nnz,(unsigned long long)fill,setup,first,apply,refresh,seq_total);
    fail=0;
done:
    if(pc){s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(truth)lis_vector_destroy(truth);
    if(a)lis_matrix_destroy(a);
    return fail;
}
static int number(const char *s,int low,int high){
    char *end;long v=strtol(s,&end,10);
    return !*s||*end||v<low||v>high?-1:(int)v;
}
int main(int argc,char **argv){
    int mode,md,repeats,limit,rc,ac=1;char *av[]={argv[0],NULL},**p=av;
    if(argc!=6||(mode=number(argv[2],1,4))<0||(md=number(argv[3],1,2))<0||
       (repeats=number(argv[4],1,10000))<0||(limit=number(argv[5],1,2147483647))<0){
        fprintf(stderr,"usage: %s matrix.mtx reuse_mode md_mode apply_repeats fill_limit\n",argv[0]);return 2;
    }
    if(lis_initialize(&ac,&p))return 2;
    rc=run(argv[1],mode,md,repeats,limit);
    if(lis_finalize())return 2;
    return rc;
}
#else
int main(void){fprintf(stderr,"OpenMP real-double LIS required\n");return 77;}
#endif
