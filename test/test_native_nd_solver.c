/* Native ND integration regression for real-double int32 symbolic ILUTP. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "lis_precon.h"
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__LONG)
#include "../src/precon/lis_ilut_nested_dissection.inc"
#include <stdio.h>
#include <math.h>
#include <inttypes.h>
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
static int check_nd_case(int w,int mode)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT n=mode==3?w*w*w:w*w+(mode==2),i,j,k,step,status,rc;int ret=1,*perm=NULL,groups;
    uint64_t predicted=0,actual=0,md_fill=0;LIS_REAL bn,rn,en,tn;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++)for(j=0;j<n;j++) {
        int edge=i==j;
        if(mode==3 && i!=j) {
            /* Seven-point 3D grid: no wraparound between rows or planes. */
            edge=abs((int)(i%w-j%w))+
                 abs((int)((i/w)%w-(j/w)%w))+
                 abs((int)(i/(w*w)-j/(w*w)))==1;
        } else if(mode==1 && i!=j) {
            uint32_t child=(uint32_t)(i>j?i:j), parent=(uint32_t)(i<j?i:j);
            edge=((child*UINT32_C(2654435761))>>8)%child==parent;
        } else if(i!=j && mode==2 && (i==n-1||j==n-1)) {
            edge=(i==n-1?j:i)%5<2;
        } else if(i!=j) {
            edge=i-j==w||j-i==w||(i/w==j/w&&(i-j==1||j-i==1));
        }
        if(edge) OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?9.0:0.002*(1+(i+2*j)%7),A));
    }
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    perm=malloc((size_t)n*sizeof(int));CK(perm);
    CK(!native_nd_compressed((int)n,(int)A->nnz,(const int*)A->ptr,(const int*)A->index,perm,NULL,&groups));
    CK(!native_nd_count((int)n,(const int*)A->ptr,(const int*)A->index,perm,UINT64_MAX,&predicted));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 1000000 -ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 30 -print none",s));
    CK(s->ilutp_md==2);
    CK(lis_solver_set_option("-ilutp_md 3",s)==LIS_ERR_ILL_ARG&&s->ilutp_md==2);
    OK(lis_solver_set_matrix(A,s));OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    /* Independent numerical MD setup provides the comparison baseline. */
    OK(lis_solver_set_option("-ilutp_md 1",s));
    OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_symbolic_valid);
    for(i=0;i<n;i++)md_fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
    s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
    OK(lis_solver_set_option("-ilutp_md 2",s));
    OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_symbolic_valid&&pc->ilutp_reuse);
    for(i=0;i<n;i++)actual+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
    CK(actual<=predicted&&actual<=md_fill);
    if(mode==1)CK(actual==(uint64_t)(A->nnz-n));
    /* This case must exercise the actual ND candidate, not merely MD
     * fallback. Check both the fill advantage and the raw permutation. */
    if(mode==3) {
        CK(actual<md_fill&&actual==predicted);
        CK(!memcmp(perm,pc->ilut_perm,(size_t)n*sizeof(int)));
    }
    memcpy(perm,pc->ilut_perm,(size_t)n*sizeof(int));
    CK(!native_nd_count((int)n,(const int*)A->ptr,(const int*)A->index,perm,UINT64_MAX,&predicted));
    CK(predicted==actual);
    for(step=0;step<4;step++){
        if(step){for(k=0;k<A->nnz;k++)A->value[k]*=1.0+0.001*((k+step)%5);OK(lis_matrix_mark_values_changed(A));OK(lis_precon_update_ilut_frozen(s,pc));CK(!memcmp(perm,pc->ilut_perm,(size_t)n*sizeof(int)));}
        OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));OK(lis_solve_kernel(A,b,x,s,pc));OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
        OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&en/tn<1e-11);
    }
    s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
    /* At the exact ND count, MD must reject while ND must still fit.
     * This tests the entry-cap advantage through the public create path. */
    if(mode==3) {
        char option[80];
        snprintf(option,sizeof(option),"-ilutp_full_limit %" PRIu64,predicted);
        OK(lis_solver_set_option(option,s));
        OK(lis_solver_set_option("-ilutp_md 1",s));
        CK(lis_precon_create(s,&pc)==LIS_OUT_OF_MEMORY&&pc==NULL);
        OK(lis_solver_set_option("-ilutp_md 2",s));
        OK(lis_precon_create(s,&pc));
        CK(pc&&pc->ilutp_symbolic_valid&&
           !memcmp(perm,pc->ilut_perm,(size_t)n*sizeof(int)));
        actual=0;
        for(i=0;i<n;i++)actual+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
        CK(actual==predicted);
        s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
        printf("PASS strict ND win n=%d selected=%" PRIu64 " md=%" PRIu64 " exact cap\n",(int)n,predicted,md_fill);
    }
    /* Explicit small cap must reject before constructing factor rows. */
    OK(lis_solver_set_option("-ilutp_full_limit 2",s));rc=lis_precon_create(s,&pc);CK(rc==LIS_OUT_OF_MEMORY&&pc==NULL);
    OK(lis_solver_set_option("-ilutp_full_limit 1000000",s));
    OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    OK(lis_vector_set_all(0,x));OK(lis_solve_sequence(A,b,x,s));OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS&&s->sequence_precon&&s->sequence_precon_ilutp_md==2);
    OK(lis_solver_set_option("-ilutp_md 1",s));
    OK(lis_vector_set_all(0,x));OK(lis_solve_sequence(A,b,x,s));OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS&&s->sequence_precon&&s->sequence_precon_ilutp_md==1);
    OK(lis_solver_set_option("-ilutp_md 2",s));
    OK(lis_vector_set_all(0,x));OK(lis_solve_sequence(A,b,x,s));OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS&&s->sequence_precon&&s->sequence_precon_ilutp_md==2);
    printf("PASS ND integration mode=%d n=%d selected=%" PRIu64 " md=%" PRIu64 " refresh=3 cap/rebuild\n",mode,(int)n,predicted,md_fill);ret=0;
done:
    if(pc){if(s)s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    free(perm);return ret;
}
static int check_nd_asymmetric(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    int ret=1;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,2));
    OK(lis_matrix_set_value(LIS_INS_VALUE,0,0,4,A));
    OK(lis_matrix_set_value(LIS_INS_VALUE,1,1,4,A));
    OK(lis_matrix_set_value(LIS_INS_VALUE,0,1,1,A));
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -scale none -print none",s));
    OK(lis_solver_set_matrix(A,s));
    CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
    OK(lis_solver_set_option("-ilutp_md 2",s));
    CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
    puts("PASS ND structurally asymmetric input matches MD error");ret=0;
done:
    if(pc){if(s)s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(A)lis_matrix_destroy(A);
    return ret;
}
#undef OK
#undef CK
static int check_native_nd_solver(void)
{
    if(sizeof(LIS_INT)!=sizeof(int)||sizeof(LIS_SCALAR)!=8)return 0;
    return check_nd_case(9,0)||check_nd_case(16,0)||check_nd_case(24,0)||
           check_nd_case(16,1)||check_nd_case(24,2)||check_nd_case(12,3)||
           check_nd_asymmetric();
}
#else
static int check_native_nd_solver(void) { return 0; }
#endif
#ifndef LIS_ND_EMBEDDED_TEST
int main(int argc,char **argv)
{
    int rc;
    if(lis_initialize(&argc,&argv))return 1;
    rc=check_native_nd_solver();lis_finalize();return rc;
}
#endif
