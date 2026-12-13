/* Independent physical residual for fixed-weight MFAMG+ISAI composition. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern unsigned long lis_opencl_certified_count(void);
#else
static unsigned long lis_opencl_certified_count(void){return 0;}
#endif
static int run(int recycle,int strict)
{
    enum {N=144};LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL,basis=NULL;LIS_SOLVER s=NULL;
    double want[N],rn=0.,bn=0.;int i,j,rc=1;LIS_INT status,steps;
    char options[512];unsigned long before=lis_opencl_certified_count(),delta;
    snprintf(options,sizeof(options),"-i %s -p mfamg_ilutp -scale none -print none -maxiter_noimp 0 -maxiter 200 -restart %d -tol 1e-10 -ilutp 1 -ilutp_threshold 0.5 -ilut_equil 1 -ilut_rcm 1 -ilut_drop 0.005 -ilut_rate 8 -mfamg_vcycle_smooth_steps 1%s",recycle?"fgcrodr":"fgmres",recycle?3:30,recycle?" -fgcrodr_k 1 -fgcrodr_intra 1":"");
    if(lis_matrix_create(LIS_COMM_WORLD,&A)||lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i){
        if((i && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.,A)) || lis_matrix_set_value(LIS_INS_VALUE,i,i,4.,A) || (i<N-1 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1.,A)))goto done;
        want[i]=1.;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR)||lis_matrix_assemble(A)||lis_vector_duplicate(A,&b)||lis_vector_duplicate(A,&x)||lis_vector_duplicate(A,&basis)||lis_vector_set_all(1.,basis)||lis_vector_set_all(0.,x)||lis_solver_create(&s)||lis_solver_set_option(options,s)||lis_solver_set_amg_coarse_basis(s,1,&basis))goto done;
    for(i=0;i<N;++i){b->value[i]=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)b->value[i]+=A->value[j]*want[A->index[j]];}
    if(lis_solve(A,b,x,s)||lis_solver_get_status(s,&status)||status||lis_solver_get_iter(s,&steps))goto done;
    for(i=0;i<N;++i){double ax=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];rn=hypot(rn,b->value[i]-ax);bn=hypot(bn,b->value[i]);}
    delta=lis_opencl_certified_count()-before;
    if(!isfinite(rn)||rn>1e-10*bn||delta!=(unsigned long)strict)goto done;
    printf("COMPOSITE_RECYCLE method=%s steps=%d certification=%lu residual=%.17g PASS\n",recycle?"fgcrodr":"fgmres",(int)steps,delta,rn/bn);rc=0;
done:
    if(s)lis_solver_destroy(s);if(basis)lis_vector_destroy(basis);if(x)lis_vector_destroy(x);if(b)lis_vector_destroy(b);if(A)lis_matrix_destroy(A);return rc;
}
int main(int argc,char **argv){int recycle,strict,rc;if(argc!=2 && argc!=3)return 2;recycle=!strcmp(argv[1],"--recycle");if(!recycle && strcmp(argv[1],"--ordinary"))return 2;strict=argc==3 && !strcmp(argv[2],"--require-resident");if(argc==3&&!strict)return 2;argc=1;argv[1]=NULL;if(lis_initialize(&argc,&argv))return 1;rc=run(recycle,strict);lis_finalize();return rc;}
