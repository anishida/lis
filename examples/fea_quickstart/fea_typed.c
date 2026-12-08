/* Generic typed FEA profile driver: multi-RHS and symmetric modal pencil.
 * No application-specific numbering or input format. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TOL 1e-8
#define TRY(c) do{rc=(c);if(rc!=LIS_SUCCESS){fprintf(stderr,"%s: %lld\n",#c,(long long)rc);goto done;}}while(0)
enum { PCG, BLOCK_GENERAL, MODAL };
static int run(int profile,char *path,char *mass,LIS_INT k)
{
    LIS_MATRIX A=NULL,B=NULL;
    LIS_VECTOR b[16]={NULL},x[16]={NULL},d=NULL,r=NULL,truth=NULL;
    LIS_INT i,j,n,local,nb,lb,rc=0,steps=0,scalar[16]={0},batches=0;
    LIS_REAL rel[16],physical[16],bn,rn,err;
    LIS_SCALAR lambda[16],v;
    double start,wall;
    int fail=1;
    if(sizeof(LIS_SCALAR)!=8)return 2;
    TRY(lis_matrix_create(LIS_COMM_WORLD,&A));TRY(lis_input_matrix(A,path));
    TRY(lis_matrix_get_size(A,&local,&n));
    if(n<k||local!=n)goto done;
    if(profile==MODAL){
        TRY(lis_matrix_create(LIS_COMM_WORLD,&B));TRY(lis_input_matrix(B,mass));
        TRY(lis_matrix_get_size(B,&lb,&nb));if(nb!=n||lb!=n)goto done;
    }
    TRY(lis_vector_duplicate(A,&r));TRY(lis_vector_duplicate(A,&truth));
    for(j=0;j<k;j++){
        TRY(lis_vector_duplicate(A,&x[j]));
        TRY(lis_vector_duplicate(A,&b[j]));
        if(profile==MODAL){
            for(i=0;i<n;i++)TRY(lis_vector_set_value(LIS_INS_VALUE,i,
                sin(0.37*(i+1)*(j+1))+0.1*cos(0.13*(i+1)*(j+2)),x[j]));
        }else{
            for(i=0;i<n;i++)TRY(lis_vector_set_value(LIS_INS_VALUE,i,
                1.0+0.25*sin(0.13*(i+1)*(j+1)),truth));
            TRY(lis_matvec(A,truth,b[j]));TRY(lis_vector_set_all(0,x[j]));
        }
    }
    if(profile==PCG){
        TRY(lis_vector_duplicate(A,&d));TRY(lis_matrix_get_diagonal(A,d));
        for(i=0;i<n;i++){
            TRY(lis_vector_get_value(d,i,&v));
            if(!isfinite((double)v)||v<=0||!isfinite(1.0/v))goto done;
            TRY(lis_vector_set_value(LIS_INS_VALUE,i,1.0/v,d));
        }
    }
    start=lis_wtime();
    if(profile==PCG){
        TRY(lis_solve_block_pcg_diag(A,k,b,x,d,1000,TOL,&steps,scalar,rel));
    }else if(profile==BLOCK_GENERAL){
        TRY(lis_solve_block_fgmres(A,k,b,x,1000,32,TOL,NULL,NULL,&steps,&batches,rel));
    }else{
        /* Normwise gate supports free-body zero modes; report the
         * action-relative residual separately without imposing it. */
        TRY(lis_gesolve_lobpcg_ex(A,B,k,x,300,1e-10,0,NULL,NULL,lambda,rel,physical,&steps));
    }
    wall=lis_wtime()-start;
    if(profile==MODAL){
        puts("profile,mode,eigenvalue,normwise_residual,action_relative_residual,iterations,wall_s");
        for(j=0;j<k;j++){
            if(!isfinite((double)lambda[j])||!isfinite((double)rel[j])||
               rel[j]>1e-10||!isfinite((double)physical[j]))goto done;
            printf("modal-lowest,%lld,%.17g,%.17g,%.17g,%lld,%.9g\n",
                   (long long)j,(double)lambda[j],(double)rel[j],(double)physical[j],(long long)steps,wall);
        }
    }else{
        puts("profile,rhs,relative_residual,relative_forward_error,shared_steps,scalar_steps,arnoldi_batches,wall_s");
        for(j=0;j<k;j++){
            TRY(lis_matvec(A,x[j],r));TRY(lis_vector_axpy(-1,b[j],r));
            TRY(lis_vector_nrm2(b[j],&bn));TRY(lis_vector_nrm2(r,&rn));
            if(!isfinite((double)bn)||!isfinite((double)rn)||
               (bn>0?rn/bn:rn)>TOL)goto done;
            for(i=0;i<n;i++)TRY(lis_vector_set_value(LIS_INS_VALUE,i,
                1.0+0.25*sin(0.13*(i+1)*(j+1)),truth));
            TRY(lis_vector_nrm2(truth,&err));TRY(lis_vector_copy(x[j],r));
            TRY(lis_vector_axpy(-1,truth,r));TRY(lis_vector_nrm2(r,&rn));
            if(!(err>0)||!isfinite((double)rn))goto done;
            printf("%s,%lld,%.17g,%.17g,%lld,%lld,%lld,%.9g\n",
                   profile==PCG?"multi-rhs-spd":"multi-rhs-general",(long long)j,
                   (double)rel[j],(double)(rn/err),(long long)steps,
                   (long long)scalar[j],(long long)batches,wall);
        }
    }
    fail=0;
done:
    for(j=0;j<k;j++){if(x[j])lis_vector_destroy(x[j]);if(b[j])lis_vector_destroy(b[j]);}
    if(d)lis_vector_destroy(d);
    if(r)lis_vector_destroy(r);
    if(truth)lis_vector_destroy(truth);
    if(B)lis_matrix_destroy(B);
    if(A)lis_matrix_destroy(A);
    return fail;
}
int main(int argc,char **argv)
{
    int p,rc,ac=1;long k;char *end,*mass=NULL,*av[]={argv[0],NULL},**args=av;
    if(argc==2&&!strcmp(argv[1],"--list")){
        puts("multi-rhs-spd\nmulti-rhs-general\nmodal-lowest");return 0;
    }
    if(argc<4)goto usage;
    if(!strcmp(argv[1],"multi-rhs-spd"))p=PCG;
    else if(!strcmp(argv[1],"multi-rhs-general"))p=BLOCK_GENERAL;
    else if(!strcmp(argv[1],"modal-lowest"))p=MODAL;
    else goto usage;
    if(argc!=(p==MODAL?5:4))goto usage;
    if(p==MODAL)mass=argv[3];
    k=strtol(argv[argc-1],&end,10);
    if(*end||k<1||k>(p==PCG?16:8))goto usage;
    if(lis_initialize(&ac,&args))return 2;
    rc=run(p,argv[2],mass,(LIS_INT)k);
    if(lis_finalize())return 2;
    return rc;
usage:
    fprintf(stderr,"usage: %s multi-rhs-spd|multi-rhs-general A.mtx nrhs\n       %s modal-lowest A.mtx B.mtx nmodes\n",argv[0],argv[0]);return 2;
}
#else
int main(void){return 77;}
#endif
