#include "lis_config.h"
#include "lis.h"
#include <math.h>
#include <stdio.h>
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL; LIS_VECTOR b=NULL,x=NULL; LIS_SOLVER solver=NULL;
    int i,rc=1;
    const double rhs[]={2,4,7};
    if(lis_initialize(&argc,&argv)) return 1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,3)) goto done;
    for(i=0;i<3;i++) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,i==2?3:4,A)) goto done;
        if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1,A)) goto done;
        if(i<2 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1,A)) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver)) goto done;
    for(i=0;i<3;i++) if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b)) goto done;
    if(lis_vector_set_all(0,x) || lis_solver_set_option("-i cg -p none -scale none -print none -maxiter 100 -tol 1e-12",solver) ||
       lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-12) goto done;
    for(i=0;i<3;i++) if(fabs(x->value[i]-(i+1))>1e-10 || !isfinite(x->value[i])) goto done;
    if(lis_vector_set_all(0,x) || lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-12) goto done;
    for(i=0;i<3;i++) if(fabs(x->value[i]-(i+1))>1e-10 || !isfinite(x->value[i])) goto done;
    puts("PASS: native CPU CG with optional scalar OpenCL SpMV"); rc=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    lis_finalize();
    return rc;
}
