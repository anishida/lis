/* Direct packed FP32 symbolic LU: certify the original FP64 operator.
 * Each process retains only one factorization for independent peak RSS. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <string.h>
#include <float.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
/* Fail only the three new packed allocations; preserve all upstream
 * allocation behavior and test cleanup with ASan/LSan. */
static const char *fail_tag;
static int failed_alloc;
void *__real_lis_malloc(size_t size,char *tag);
void *__wrap_lis_malloc(size_t size,char *tag)
{
    if(fail_tag && tag && !strcmp(tag,fail_tag)){
        failed_alloc++;return NULL;
    }
    return __real_lis_malloc(size,tag);
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT i,j,k,n,w,md,mode,status,it,rc,sign=0;
    uint64_t fill=0;double start,setup,solve;
    LIS_REAL bn,rn,en,tn;
    int ret=1,init=0;
    char option[128];
    if(argc!=5){fprintf(stderr,"usage: %s {1|2} {0|1|2} {12|20|30|2} {0|1|2|3|4|5|6|7}\n",argv[0]);return 2;}
    mode=atoi(argv[1]);md=atoi(argv[2]);w=atoi(argv[3]);sign=atoi(argv[4]);
    if((mode!=1&&mode!=2)||(md!=0&&md!=1&&md!=2)||(w!=12&&w!=20&&w!=30&&w!=2)||sign<0||sign>7)return 2;
    {int ac=1;char *av[]={argv[0],NULL};char **args=av;OK(lis_initialize(&ac,&args));init=1;}
    {
        const char *expected=getenv("DIRECT_EXPECT_THREADS");
        int actual=1;
#ifdef _OPENMP
#pragma omp parallel
        {
#pragma omp single
            actual=omp_get_num_threads();
        }
#endif
        if(expected)CK(actual==atoi(expected));
        printf("DIRECT_THREADS actual=%d\n",actual);
    }
    n=w==2?2:w*w*w;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++) {
        LIS_INT cols[7];int c=0;
        if(w==2) {cols[c++]=0;cols[c++]=1;}
        else {
            if(i>=w*w)cols[c++]=i-w*w;
            if((i/w)%w)cols[c++]=i-w;
            if(i%w)cols[c++]=i-1;
            cols[c++]=i;
            if(i%w!=w-1)cols[c++]=i+1;
            if((i/w)%w!=w-1)cols[c++]=i+w;
            if(i<n-w*w)cols[c++]=i+w*w;
        }
        for(k=0;k<c;k++){
            double v;j=cols[k];
            if(w==2&&sign==5&&i!=j)continue;
            v=i==j?(sign==1&&i%2?-8.0:8.0):0.01*(1+(i+2*j)%7);
            if(w==2&&sign==2&&i!=j)v=1e40;
            if(w==2&&sign==3)v=i==j?0.0:1.0; /* zero pivot, nonsingular */
            if(w==2&&sign==4&&i!=j)v=1e-46; /* allowed FP32 underflow */
            if(w==2&&sign==6)v=i==j?4.0:2.0; /* exact packed layout */
            if(w!=2&&sign==7)v=i==j?6.01:-1.0; /* shifted diffusion */
            OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,v,A));
        }
    }
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_reuse 0 -scale none -tol 1e-12 -maxiter 80 -restart 30 -print none",s));
    snprintf(option,sizeof(option),"-ilutp %d -ilutp_md %d -ilutp_full_limit 20000000",(int)mode,(int)md);
    OK(lis_solver_set_option(option,s));OK(lis_solver_set_matrix(A,s));
    if(w==2&&(sign==2||sign==3)){
        CK(mode==2);rc=lis_precon_create(s,&pc);CK(rc==LIS_BREAKDOWN&&pc==NULL);
        puts(sign==2?"PASS FP32 coefficient overflow rejected":"PASS zero pivot rejected");ret=0;goto done;
    }
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    start=lis_wtime();OK(lis_precon_create(s,&pc));setup=lis_wtime()-start;
    CK(pc&&pc->ilutp_symbolic_valid&&pc->ilutp_symbolic_factor&&!pc->ilutp_reuse);
    if(mode==2)CK(pc->ilutp_fp32_l&&pc->ilutp_fp32_u);
    else CK(!pc->ilutp_fp32_l&&!pc->ilutp_fp32_u);
    for(i=0;i<n;i++){
        fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
        if(mode==2)CK(!pc->L->value[i]&&!pc->U->value[i]);
    }
    if(mode==2&&w==2&&sign==6){
        /* Exact values for [4 2; 2 4], independent of the symmetric
         * permutation. U is stored unscaled; D holds reciprocal pivots. */
        CK(fill==2&&pc->L->nnz[1]==1&&pc->L->index[1][0]==0&&
           pc->U->nnz[0]==1&&pc->U->index[0][0]==1);
        CK(pc->ilutp_fp32_l[0]==0.5f&&pc->ilutp_fp32_u[0]==2.0f);
        CK(pc->D->value[0]==0.25&&pc->D->value[1]==1.0/3.0);
        puts("PASS exact packed layout and unscaled upper coefficient");
    }
    if(mode==2&&w==2&&sign==5){
        CK(fill==0&&pc->ilutp_fp32_l&&pc->ilutp_fp32_u);
        puts("PASS empty packed factor sentinels");
    }
    if(mode==2&&w==2&&sign==4){
        CK(pc->L->nnz[1]==1&&pc->U->nnz[0]==1);
        CK(pc->ilutp_fp32_l[0]==0.0f&&pc->ilutp_fp32_u[0]==0.0f);
        puts("PASS FP32 coefficient underflow allowed");
    }
    /* Check ordinary and adjoint packed application against the physical
     * operator, independently of Krylov convergence. A is nonsymmetric. */
    if(mode==2){
        LIS_REAL norm;
        s->precon=pc;
        OK(lis_matvec(A,t,b));OK(lis_psolve_ilut_csr(s,b,x));
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));
        OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&norm));CK(norm>0&&en/norm<1e-5);
        OK(lis_matvech(A,t,b));OK(lis_psolveh_ilut_csr(s,b,x));
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));
        OK(lis_vector_nrm2(r,&en));CK(en/norm<1e-5);
        s->precon=NULL;
        puts("PASS ordinary and adjoint original operator");
    }
    OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));
    start=lis_wtime();OK(lis_solve_kernel(A,b,x,s,pc));solve=lis_wtime()-start;
    OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
    OK(lis_solver_get_iter(s,&it));
    OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
    OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&isfinite(en)&&en/tn<1e-11);
    printf("PASS direct mode=%d md=%d n=%d sign=%d fill=%" PRIu64 " setup_s=%.9g solve_s=%.9g iter=%d residual=%.9g error=%.9g\n",(int)mode,(int)md,(int)n,(int)sign,fill,setup,solve,(int)it,(double)(rn/bn),(double)(en/tn));
    /* Explicitly check that the packed refresh path refuses mutation. */
    if(mode==2)CK(lis_precon_update_ilut_frozen(s,pc)==LIS_ERR_NOT_IMPLEMENTED);
    s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
    if(fill){
        snprintf(option,sizeof(option),"-ilutp_full_limit %" PRIu64,fill-1);
        OK(lis_solver_set_option(option,s));
        CK(lis_precon_create(s,&pc)==LIS_OUT_OF_MEMORY&&pc==NULL);
        puts("PASS one-entry-below-fill cap rejected");
    }
    if(mode==2&&w==2&&(sign==4||sign==5)){
        const char *tags[]={"symbolic FP32 L values","symbolic FP32 U values","symbolic FP32 U offsets"};
        OK(lis_solver_set_option("-ilutp_full_limit 20000000",s));
        for(k=0;k<3;k++){
            failed_alloc=0;fail_tag=tags[k];
            rc=lis_precon_create(s,&pc);fail_tag=NULL;
            CK(failed_alloc==1&&rc==LIS_OUT_OF_MEMORY&&pc==NULL);
            OK(lis_precon_create(s,&pc));CK(pc->ilutp_symbolic_valid);
            lis_precon_destroy(pc);pc=NULL;
        }
        puts("PASS three packed allocation failures and recovery");
    }
    if(mode==2){
        OK(lis_solver_set_option("-ilutp_reuse 1 -ilutp_full_limit 20000000",s));
        CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
        puts("PASS packed symbolic reuse rejected");
        OK(lis_solver_set_option("-ilutp_reuse 0 -ilutp_full 0",s));
        CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
        OK(lis_solver_set_option("-ilutp_full 1 -ilutp_threshold 0.1",s));
        CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
        OK(lis_solver_set_option("-ilutp_threshold 0 -ilutp_reuse 2",s));
        CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
        puts("PASS unsupported symbolic configuration rejected");
    }
    ret=0;
done:
    fail_tag=NULL;
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    if(init)lis_finalize();
    return ret;
}
