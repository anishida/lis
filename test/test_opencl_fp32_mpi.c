/* Two-rank host-staged MPI CSR OpenCL regression.
 * Every local row references the neighboring rank through a ghost column.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#ifdef USE_MPI
#include <mpi.h>
#endif

int main(int argc,char **argv)
{
#ifndef USE_MPI
    (void)argc; (void)argv; return 77;
#else
    LIS_MATRIX A=NULL;
    LIS_VECTOR x=NULL,y=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT i,is,ie;
    int rank,size,fail=0,allfail=0,pc;
    int sell=argc>1 && (!strcmp(argv[1],"--sell-cg") || !strcmp(argv[1],"--sell-krylov"));
    int cg=argc>1 && (!strcmp(argv[1],"--cg") || !strcmp(argv[1],"--sell-cg"));
    int krylov=argc>1 && (!strcmp(argv[1],"--krylov") || !strcmp(argv[1],"--sell-krylov"));
    int n=sell?256:4;
    int method;
    const char *precision=getenv("LIS_OPENCL_PRECISION");int loose=precision && !strcmp(precision,"fp32");
    const char *names[]={"bicgstab","gmres","fgmres"};
    if(cg || krylov) { argc=1;argv[1]=NULL; }
    if(lis_initialize(&argc,&argv)) return 1;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    if(size!=2) { lis_finalize(); return 77; }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,n) || lis_matrix_get_range(A,&is,&ie)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    for(i=is;i<ie;++i) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,sell?5.+(i%11)*.125:(cg||krylov)?(double)(i+3):2,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+n/2)%n,krylov?(i<n/2?-1.0:0.5):-1.0,A)) fail=1;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(lis_matrix_assemble(A)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&y)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    for(i=is;i<ie;++i)
        if(lis_vector_set_value(LIS_INS_VALUE,i,(double)(i+1),x)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(A->np<=A->n) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(cg || krylov) {
        char options[256];
        for(i=is;i<ie;++i)
            if(lis_vector_set_value(LIS_INS_VALUE,i,(sell?5.+(i%11)*.125:(double)(i+3))*(sell?i%7+1:i+1)+(krylov?(i<n/2?-1.0:0.5):-1.0)*(sell?((i+n/2)%n)%7+1:(i+n/2)%n+1),y)) fail=1;
        MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
        if(allfail) goto done;
        for(method=0;method<(krylov?3:1);++method) for(pc=0;pc<2;++pc) {
            if(lis_solver_create(&solver)) fail=1;
            snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
                     "-restart 3 -maxiter 100 -maxiter_noimp 0 -tol %s",krylov?names[method]:"cg",pc?"jacobi":"none",loose?"1e-5":"1e-12");
            if(!fail && (lis_vector_set_all(0.0,x) || lis_solver_set_option(options,solver))) fail=1;
            MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
            if(allfail) goto done;
            if(lis_solve(A,y,x,solver) || solver->retcode!=LIS_SUCCESS ||
               !isfinite(solver->resid) || solver->resid>(loose?1e-5:1e-12)) fail=1;
            for(i=is;i<ie;++i)
                if(!(fabs(x->value[i-is]-(double)(sell?i%7+1:i+1))<=(loose?1e-4:1e-10))) fail=1;
            MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
            lis_solver_destroy(solver);solver=NULL;
            if(allfail) goto done;
        }
        goto done;
    }
    if(lis_matvec(A,x,y)) fail=1;
    for(i=is;i<ie;++i)
        if(!(fabs(y->value[i-is]-(2.0*(i+1)-((i+2)%4+1)))<=1e-12)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
done:
    if(solver) lis_solver_destroy(solver);
    if(y) lis_vector_destroy(y);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    if(!rank && !allfail) puts(krylov?"PASS: MPI nonsymmetric Krylov certified":cg?"PASS: MPI CG and Jacobi PCG certified":"PASS: MPI ghost-column CSR SpMV");
    lis_finalize();
    return allfail?1:0;
#endif
}
