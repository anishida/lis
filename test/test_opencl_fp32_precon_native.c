/* End-to-end native LIS CG/PCG/BiCGSTAB/GMRES/FGMRES contract; native preconditioners.
 * A compatible GPU is not required: the CPU fallback must also pass.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_TEST_RESIDENT_AVAILABLE 1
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
    const char *precons[]={"none","jacobi","ilu","ilut","ilut","ilut","ilut"};
    const char *suffix[]={"","","",""," -ilutp 1 -ilutp_full 1 -ilutp_threshold 0",
        " -ilutp 2 -ilutp_full 1 -ilutp_threshold 0"," -precon_half 2"};
    char options[256];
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
        "-restart 2 -maxiter 100 -maxiter_noimp 0 -tol 1e-12%s",
        names[method],precons[jacobi],suffix[jacobi]);
    if (lis_vector_set_all(0.0,x) || lis_solver_set_option(options,solver) ||
        lis_solve(A,b,x,solver)) goto done;
    if (solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) ||
        solver->resid>1e-12) goto done;
    for (i=0;i<3;++i)
        if (!(fabs(x->value[i]-(double)(i+1))<=1e-10)) goto done;
    rc=0;
done:
    if (solver) lis_solver_destroy(solver);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    if (rc) fprintf(stderr,"FAIL: %s/%s\n",names[method],jacobi==6?"ilut-fp16":jacobi==5?"ilutp-fp32":jacobi==4?"ilutp":precons[jacobi]);
    return rc;
}

int main(int argc,char **argv)
{
    int method,pc,rc=0,strict=argc==2 && !strcmp(argv[1],"--require-resident");
    unsigned int certified=0;
    if(strict){argc=1;argv[1]=NULL;}
    if(lis_initialize(&argc,&argv))return 1;
    for(method=1;method<=3;++method)for(pc=2;pc<=5;++pc){
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        unsigned long before=lis_opencl_certified_count();
#endif
        int result=solve_case(method,pc);rc|=result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
        if(!result && lis_opencl_certified_count()-before==1ul)++certified;
        else if(strict){fprintf(stderr,"FAIL: missing FP32 ILU certification method=%d pc=%d\n",method,pc);rc=1;}
#else
        if(strict)rc=1;
#endif
    }
    printf("Resident FP32 ILU/ILUT/ILUTP certifications: %u/12\n",certified);
    lis_finalize();return rc;
}
