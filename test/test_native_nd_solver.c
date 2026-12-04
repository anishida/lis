/* Native ND integration regression for real-double int32 symbolic ILUTP. */
#include "lis.h"
#include "lis_precon.h"
#include "lis_ilut_nested_dissection.inc"
#include <stdio.h>
#include <math.h>
#include <inttypes.h>
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
static int test_grid(int w)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT n=w*w,i,j,k,step,status,rc;int ret=1,*perm=NULL,groups;
    uint64_t predicted=0,actual=0;LIS_REAL bn,rn,en,tn;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++)for(j=0;j<n;j++)if(i==j||i-j==w||j-i==w||(i/w==j/w&&(i-j==1||j-i==1)))
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?9.0:0.1*(1+(i+2*j)%7),A));
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    perm=malloc((size_t)n*sizeof(int));CK(perm);
    CK(!native_nd_compressed((int)n,(int)A->nnz,(const int*)A->ptr,(const int*)A->index,perm,NULL,&groups));
    CK(!native_nd_count((int)n,(const int*)A->ptr,(const int*)A->index,perm,UINT64_MAX,&predicted));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 1000000 -ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 30 -print none",s));
    CK(s->ilutp_md==2);
    CK(lis_solver_set_option("-ilutp_md 3",s)==LIS_ERR_ILL_ARG&&s->ilutp_md==2);
    OK(lis_solver_set_matrix(A,s));OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_symbolic_valid&&pc->ilutp_reuse);
    CK(!memcmp(perm,pc->ilut_perm,(size_t)n*sizeof(int)));
    for(i=0;i<n;i++)actual+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
    CK(predicted==actual);
    for(step=0;step<4;step++){
        if(step){for(k=0;k<A->nnz;k++)A->value[k]*=1.0+0.001*((k+step)%5);OK(lis_matrix_mark_values_changed(A));OK(lis_precon_update_ilut_frozen(s,pc));CK(!memcmp(perm,pc->ilut_perm,(size_t)n*sizeof(int)));}
        OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));OK(lis_solve_kernel(A,b,x,s,pc));OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
        OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&en/tn<1e-11);
    }
    s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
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
    printf("PASS ND integration n=%d predicted=%" PRIu64 " refresh=3 cap/rebuild\n",(int)n,predicted);ret=0;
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
int main(int argc,char **argv)
{
    int rc=0;
#if defined(USE_MPI)||defined(_COMPLEX)||defined(USE_COMPLEX)
    (void)argc;(void)argv;return 0;
#else
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 0;
    if(lis_initialize(&argc,&argv))return 1;
    rc=test_grid(9)||test_grid(16)||test_grid(24);lis_finalize();return rc;
#endif
}
