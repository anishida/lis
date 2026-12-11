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
#ifdef USE_MPI
#include <mpi.h>
#endif

#ifdef USE_MPI
extern LIS_INT lis_fgcrodr_get_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_get_policy_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_validate_recycle(LIS_SOLVER,LIS_REAL *,LIS_REAL *);
/* Independent oracle for this specific 12-row cyclic fixture.  It does
 * not use LIS SpMV, ghost mapping, or the solver's reported residual.
 * The exact RHS is reconstructed from the fixture, including the diagonal
 * update.  Initial x is zero, so NRM2_R has denominator ||b||_2. */
static int recycle_independent_residual(LIS_VECTOR x,LIS_INT is,LIS_INT ie,
    int step,int updates,double tol,int rank)
{
    enum { N=12 };
    double local_x[N]={0.},global_x[N],want[N],local[2]={0.,0.},global[2];
    int i,j,left,right;
    double diag,rhs,ax,residual;
    for(i=is;i<ie;++i)local_x[i]=x->value[i-is];
    if(MPI_Allreduce(local_x,global_x,N,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD)!=MPI_SUCCESS)return 0;
    for(i=0;i<N;++i)want[i]=1.0+0.03*i+0.02*step*(i%3);
    for(i=is;i<ie;++i){
        left=(i+N-1)%N;right=(i+1)%N;
        diag=3.0+0.07*i;
        /* The fixture retains diagonal updates across solver/preconditioner pairs. */
        for(j=0;j<updates;++j)diag+=0.01;
        rhs=diag*want[i]-0.5*want[left]-0.7*want[right];
        ax=diag*global_x[i]-0.5*global_x[left]-0.7*global_x[right];
        local[0]+=(rhs-ax)*(rhs-ax);local[1]+=rhs*rhs;
    }
    if(MPI_Allreduce(local,global,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD)!=MPI_SUCCESS)return 0;
    if(!isfinite(global[0]) || global[0]<0. || !isfinite(global[1]) || global[1]<=0.)return 0;
    residual=sqrt(global[0]/global[1]);
    if(!rank)printf("MPI_RECYCLE_ORACLE step=%d updates=%d residual=%.17g tol=%.17g\n",
        step,updates,residual,tol);
    return isfinite(residual) && residual<=tol;
}
static int recycle_case(int precision)
{
    enum { N=12 };
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT i,j,is,ie;int method,pc,step,updates=0,fail=0,all=0,rank;
    double diag,tol=precision==1?1e-5:precision==2?1e-10:1e-12;
    LIS_UNSIGNED_INT builds,uses,cross,previous;
    LIS_REAL orth,relation;
    char options[256];
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N) ||
       lis_matrix_get_range(A,&is,&ie))fail=1;
    MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
    for(i=is;i<ie;++i) {
        diag=3.0+0.07*i;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,diag,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+N-1)%N,-0.5,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+1)%N,-0.7,A))fail=1;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR))fail=1;
    MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
    if(lis_matrix_assemble(A) || lis_vector_duplicate(A,&b) ||
       lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&exact) || A->np<=A->n)fail=1;
    MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
    for(method=0;method<2;++method)for(pc=0;pc<2;++pc) {
        previous=0;
        if(lis_solver_create(&solver))fail=1;
        snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none -restart 4 "
            "-maxiter 150 -maxiter_noimp 0 -tol %.17g %s",method?"fgcrodr":"gcrodr",pc?"jacobi":"none",tol,
            method?"-fgcrodr_k 1 -fgcrodr_intra 1":"-gcrodr_keep 1");
        if(!fail && lis_solver_set_option(options,solver))fail=1;
        MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
        for(step=0;step<2;++step) {
            if(step) {
                for(i=0;i<A->n;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
                    if(A->index[j]==i)A->value[j]+=0.01;
                if(lis_matrix_mark_values_changed(A))fail=1;
                ++updates;
            }
            for(i=is;i<ie;++i)exact->value[i-is]=1.0+0.03*i+0.02*step*(i%3);
            if(lis_matvec(A,exact,b) || lis_vector_set_all(0.0,x))fail=1;
            MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
            if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
               !isfinite(solver->resid) || solver->resid>tol)fail=1;
            for(i=is;i<ie;++i)if(!(fabs(x->value[i-is]-exact->value[i-is])<=100*tol))fail=1;
            MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
            if(!recycle_independent_residual(x,is,ie,step,updates,tol,rank))fail=1;
            MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
            if(method) {
                if(lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
                   lis_fgcrodr_get_policy_stats(solver,&cross,NULL,NULL,NULL) ||
                   lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
                   !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8)fail=1;
            }else {
                if(!solver->recycle_valid || solver->recycle_dim!=1 || !solver->recycle_builds)fail=1;
                cross=solver->recycle_cross_uses;
            }
            if(step && cross<=previous)fail=1;
            previous=cross;
            MPI_Allreduce(&fail,&all,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(all)goto done;
        }
        lis_solver_destroy(solver);solver=NULL;
    }
done:
    if(solver)lis_solver_destroy(solver);if(exact)lis_vector_destroy(exact);
    if(x)lis_vector_destroy(x);if(b)lis_vector_destroy(b);if(A)lis_matrix_destroy(A);
    if(!rank && !all)puts("PASS: MPI GCRO-DR/FGCRO-DR recycle sequence");
    return all?1:0;
}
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
    int cg=argc>1 && !strcmp(argv[1],"--cg");
    int krylov=argc>1 && !strcmp(argv[1],"--krylov");
    int recycle=argc>1 && !strcmp(argv[1],"--recycle");
    int precision=argc>1 && !strcmp(argv[1],"--recycle-fp32")?1:argc>1 && !strcmp(argv[1],"--recycle-mixed")?2:0;
    if(precision)recycle=1;
    int method;
    const char *names[]={"bicgstab","gmres","fgmres"};
    if(cg || krylov || recycle) { argc=1;argv[1]=NULL; }
    if(lis_initialize(&argc,&argv)) return 1;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    if(size!=2) { lis_finalize(); return 77; }
    if(recycle){int rc=recycle_case(precision);lis_finalize();return rc;}
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,4) || lis_matrix_get_range(A,&is,&ie)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    for(i=is;i<ie;++i) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,(cg||krylov)?(double)(i+3):2,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+2)%4,krylov?(i<2?-1.0:0.5):-1.0,A)) fail=1;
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
            if(lis_vector_set_value(LIS_INS_VALUE,i,(double)(i+3)*(i+1)+(krylov?(i<2?-1.0:0.5):-1.0)*((i+2)%4+1),y)) fail=1;
        MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
        if(allfail) goto done;
        for(method=0;method<(krylov?3:1);++method) for(pc=0;pc<2;++pc) {
            if(lis_solver_create(&solver)) fail=1;
            snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
                     "-restart 3 -maxiter 100 -maxiter_noimp 0 -tol 1e-12",krylov?names[method]:"cg",pc?"jacobi":"none");
            if(!fail && (lis_vector_set_all(0.0,x) || lis_solver_set_option(options,solver))) fail=1;
            MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
            if(allfail) goto done;
            if(lis_solve(A,y,x,solver) || solver->retcode!=LIS_SUCCESS ||
               !isfinite(solver->resid) || solver->resid>1e-12) fail=1;
            for(i=is;i<ie;++i)
                if(!(fabs(x->value[i-is]-(double)(i+1))<=1e-10)) fail=1;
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
