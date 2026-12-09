/* Minimal dependency-free benchmark for exported CalculiX/LIS matrices.
 * Separate processes are used for CPU and GPU to avoid warmed context bias.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>

int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL,csr=NULL;
    LIS_VECTOR b=NULL,x=NULL,basis=NULL;
    LIS_SOLVER solver=NULL;
    LIS_REAL residual=0;
    LIS_INT i,j,iter=0,status=LIS_SUCCESS,call_status;
    LIS_INT *ptr=NULL,*idx=NULL,n,nnz;
    double *val=NULL,*rhs=NULL;
    double elapsed,begin,time,itime,ptime,pc,pi,tol=1e-10;
    double bnorm=0,actual=0;
    char options[256],*end;
    int rc=1,repeat,repeats=1;
    const char *enabled=getenv("LIS_OPENCL"),*reuse=getenv("LIS_OPENCL_BENCH_REUSE_REPEATS");
    if(reuse) {
        long nrep=strtol(reuse,&end,10);
        if(end==reuse || *end || nrep<1 || nrep>1000) return 2;
        repeats=(int)nrep;
    }
    if(argc<5 || argc>6) {
        fprintf(stderr,"usage: %s matrix.mtx rhs.mtx|known cg|bicgstab|gmres|fgmres none|jacobi|ilu|ilut|mfamg [tol]\n",argv[0]);
        return 2;
    }
    if(argc==6) {
        tol=strtod(argv[5],&end);
        if(*end || !isfinite(tol) || tol<=0) return 2;
    }
    if(lis_initialize(&argc,&argv)) return 1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_vector_create(LIS_COMM_WORLD,&b) ||
       lis_vector_create(LIS_COMM_WORLD,&x) || lis_input(A,b,x,argv[1])) goto done;
    if(A->nprocs!=1) { fprintf(stderr,"benchmark currently requires one rank\n"); goto done; }
    if(A->matrix_type!=LIS_MATRIX_CSR) {
        if(lis_matrix_duplicate(A,&csr) || lis_matrix_set_type(csr,LIS_MATRIX_CSR) ||
           lis_matrix_convert(A,csr)) goto done;
        lis_matrix_destroy(A); A=csr; csr=NULL;
    }
    if(A->is_splited || A->n!=A->np || !A->ptr || !A->index || !A->value ||
       A->n<=0 || A->nnz<=0) goto done;
    lis_vector_destroy(b);b=NULL;
    lis_vector_destroy(x);x=NULL;
    if(lis_vector_duplicate(A,&x)) goto done;
    if(!strcmp(argv[2],"known")) {
        if(lis_vector_duplicate(A,&b)) goto done;
        for(i=0;i<A->n;++i) {
            double sum=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) sum+=A->value[j];
            b->value[i]=sum; /* exact x=ones, computed on CPU */
        }
    } else {
        if(lis_vector_create(LIS_COMM_WORLD,&b) || lis_input_vector(b,argv[2])) goto done;
    }
    if(b->n!=A->n) goto done;
    /* Preserve the original operator and RHS outside the timed interval.
     * Solver-side storage conversion or scaling must not alter the reference. */
    n=A->n;nnz=A->nnz;
    if((uintmax_t)n>=SIZE_MAX/sizeof(*ptr) || (uintmax_t)n>SIZE_MAX/sizeof(*rhs) ||
       (uintmax_t)nnz>SIZE_MAX/sizeof(*idx) || (uintmax_t)nnz>SIZE_MAX/sizeof(*val) ||
       A->ptr[0]!=0 || A->ptr[n]!=nnz) goto done;
    for(i=0;i<n;++i)
        if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] || A->ptr[i+1]>nnz || !isfinite(b->value[i])) goto done;
    for(j=0;j<nnz;++j)
        if(A->index[j]<0 || A->index[j]>=n || !isfinite(A->value[j])) goto done;
    ptr=malloc(((size_t)n+1)*sizeof(*ptr));idx=malloc((size_t)nnz*sizeof(*idx));
    val=malloc((size_t)nnz*sizeof(*val));rhs=malloc((size_t)n*sizeof(*rhs));
    if(!ptr || !idx || !val || !rhs) goto done;
    memcpy(ptr,A->ptr,((size_t)n+1)*sizeof(*ptr));
    memcpy(idx,A->index,(size_t)nnz*sizeof(*idx));
    for(j=0;j<nnz;++j) val[j]=(double)A->value[j];
    for(i=0;i<n;++i) { rhs[i]=(double)b->value[i];bnorm=hypot(bnorm,rhs[i]); }
    if(!isfinite(bnorm)) goto done;
    if(snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
        "-maxiter_noimp 0 -maxiter 10000 -restart 40 -tol %.17g",
        argv[3],argv[4],tol)>=(int)sizeof(options)) goto done;
    for(repeat=0;repeat<repeats;++repeat) {
    rc=1;actual=0;residual=0;iter=0;status=LIS_SUCCESS;
    if(repeat) {
        if(A->matrix_type!=LIS_MATRIX_CSR || A->is_splited || A->n!=n || A->nnz!=nnz ||
           b->n!=n || !A->ptr || !A->index || !A->value ||
           memcmp(A->ptr,ptr,((size_t)n+1)*sizeof(*ptr)) ||
           memcmp(A->index,idx,(size_t)nnz*sizeof(*idx))) goto done;
        for(j=0;j<nnz;++j) if((double)A->value[j]!=val[j]) goto done;
        for(i=0;i<n;++i) if((double)b->value[i]!=rhs[i]) goto done;
    }
    if(lis_vector_set_all(0,x) || lis_solver_create(&solver) ||
       lis_solver_set_option(options,solver)) goto done;
    if(!strcmp(argv[4],"mfamg")) {
        const char *basis_mode=getenv("LIS_OPENCL_BENCH_MFAMG_BASIS");
        /* Explicit scalar-Poisson test basis; do not assume this is suitable
         * for arbitrary matrices (e.g. elasticity). AMG owns a copy. */
        if(!basis_mode || strcmp(basis_mode,"constant")) {
            fprintf(stderr,"MFAMG benchmark requires LIS_OPENCL_BENCH_MFAMG_BASIS=constant for scalar Poisson tests\n");
            goto done;
        }
        if(lis_vector_duplicate(A,&basis) || lis_vector_set_all(1.0,basis) ||
           lis_solver_set_amg_coarse_basis(solver,1,&basis)) goto done;
        lis_vector_destroy(basis);basis=NULL;
        fprintf(stderr,"LIS benchmark: MFAMG interpolation basis=constant\n");
    }
    begin=lis_wtime();
    call_status=lis_solve(A,b,x,solver);
    elapsed=lis_wtime()-begin;
    /* lis_solve may return success while solver->retcode is non-success. */
    if(lis_solver_get_status(solver,&status) || lis_solver_get_iter(solver,&iter) ||
       lis_solver_get_residualnorm(solver,&residual) ||
       lis_solver_get_timeex(solver,&time,&itime,&ptime,&pc,&pi)) goto done;
    if(call_status!=LIS_SUCCESS) status=call_status;
    for(i=0;i<n;++i) {
        double ax=0;
        if(!isfinite(x->value[i])) { actual=NAN;break; }
        for(j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*(double)x->value[idx[j]];
        if(!isfinite(ax)) { actual=NAN;break; }
        actual=hypot(actual,rhs[i]-ax);
    }
    actual=bnorm>0?actual/bnorm:actual;
    puts("requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s,lis_s,iteration_s,precon_s");
    printf("%s,%s,%s,%lld,%lld,%lld,%lld,%.17g,%.17g,%.9g,%.9g,%.9g,%.9g\n",
           enabled&&(!strcmp(enabled,"1")||!strcmp(enabled,"auto"))?"opencl":"cpu",argv[3],argv[4],
           (long long)n,(long long)nnz,(long long)status,(long long)iter,
           (double)residual,actual,elapsed,time,itime,ptime);
    rc=(status!=LIS_SUCCESS || !isfinite((double)residual) || residual<0 || residual>tol ||
        !isfinite(actual) || actual>tol);
    fflush(stdout);
    if(rc) goto done;
    lis_solver_destroy(solver);solver=NULL;
    }
done:
    free(ptr);free(idx);free(val);free(rhs);
    if(basis) lis_vector_destroy(basis);
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(csr) lis_matrix_destroy(csr);
    if(A) lis_matrix_destroy(A);
    lis_finalize();
    return rc;
}
