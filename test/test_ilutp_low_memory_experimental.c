/*
 * Public smoke test for opt-in bounded ILUTP and lazy Krylov workspace.
 * No external/private matrices. Run on Linux real-double int32 OpenMP:
 * see doc/ilutp-low-memory-experimental.md.
 */
#if defined(__linux__)
#define _POSIX_C_SOURCE 200809L
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__linux__) && defined(_OPENMP) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static void reset_config(void)
{
    const char *names[] = {
        "ILUTP_EXPERIMENTAL_BUDGET", "ILUTP_EXPERIMENTAL_CONSISTENT_DROP",
        "ILUTP_EXPERIMENTAL_FAST", "ILUTP_EXPERIMENTAL_THREADS",
        "LIS184_DIRECT_CSR", "LIS184_ARENA_TARGET",
        "LIS185_DROP_L", "LIS185_DROP_U", "LIS185_STORE_L",
        "LIS183_LAZY_FGMRES", "LIS186_LAZY_GMRES", NULL
    };
    for(int k=0;names[k];k++) unsetenv(names[k]);
}

static int solve_case(LIS_MATRIX A, LIS_VECTOR b, int flexible,
                      int experimental, int reject)
{
    LIS_SOLVER solver=NULL;
    LIS_VECTOR x=NULL;
    LIS_INT status=-1, rc=LIS_ERR_ILL_ARG;
    int bad=1;
    char opts[512], budget[32];
    LIS_REAL rho;
    reset_config();
    if(experimental){
        snprintf(budget,sizeof(budget),"%lld",
            (long long)(reject?A->n:3*A->nnz));
        setenv("ILUTP_EXPERIMENTAL_BUDGET",budget,1);
        setenv("ILUTP_EXPERIMENTAL_CONSISTENT_DROP","1",1);
        setenv("ILUTP_EXPERIMENTAL_FAST","7",1);
        setenv("ILUTP_EXPERIMENTAL_THREADS","4",1);
        setenv("LIS184_DIRECT_CSR","1",1);
        setenv("LIS184_ARENA_TARGET","65536",1);
        setenv("LIS185_DROP_L","0.0001",1);
        setenv("LIS185_DROP_U","0.0001",1);
        setenv("LIS185_STORE_L","0",1);
        setenv("LIS183_LAZY_FGMRES","1",1);
        setenv("LIS186_LAZY_GMRES","1",1);
    }
    snprintf(opts,sizeof(opts),
        "-i %s -p ilut -ilutp 1 -ilutp_full 0 -ilutp_symbolic 0 "
        "-ilutp_reuse 0 -ilutp_threshold 1e-12 -ilut_drop 1e-4 "
        "-ilut_rate 4 -ilut_equil 0 -ilut_row_scale 0 "
        "-scale none -restart 20 -maxiter 80 -tol 1e-10",
        flexible?"fgmres":"gmres");
    if(lis_solver_create(&solver)||lis_vector_duplicate(A,&x)||
       lis_solver_set_option(opts,solver)||lis_solver_set_num_threads(solver,1))
        goto done;
    lis_vector_set_all(0,x);
    rc=lis_solve(A,b,x,solver);
    lis_solver_get_status(solver,&status);
    if(reject){bad=(rc==LIS_SUCCESS && status==LIS_SUCCESS);goto done;}
    if(rc||status)goto done;
    /* Independent residual using the original tridiagonal operator. */
    long double res=0,bs=0;
    for(LIS_INT i=0;i<A->n;i++){
        double r=4*x->value[i]-(i?x->value[i-1]:0)-
                  (i+1<A->n?x->value[i+1]:0)-b->value[i];
        if(!isfinite(r))goto done;
        res+=(long double)r*r;
        bs+=(long double)b->value[i]*b->value[i];
    }
    rho=(LIS_REAL)sqrtl(res/bs);
    bad=!(rho<=1e-8);
    printf("%s experimental=%d rho=%.17g\n",flexible?"FGMRES":"GMRES",
        experimental,(double)rho);
done:
    if(bad)fprintf(stderr,"smoke case failed rc=%d status=%d experimental=%d reject=%d\n",
        (int)rc,(int)status,experimental,reject);
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    reset_config();
    return bad;
}
#endif

int main(int argc,char **argv)
{
#if defined(__linux__) && defined(_OPENMP) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL;
    LIS_INT *ptr=NULL,*idx=NULL,k=0,n=128,nnz=3*n-2;
    LIS_SCALAR *val=NULL;
    int bad=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8){puts("SKIP");return 77;}
    if(lis_initialize(&argc,&argv))return 1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A)||lis_matrix_set_size(A,0,n)||
       lis_matrix_malloc_csr(n,nnz,&ptr,&idx,&val))goto done;
    for(LIS_INT i=0;i<n;i++){
        ptr[i]=k;
        if(i){idx[k]=i-1;val[k++]=-1;}
        idx[k]=i;val[k++]=4;
        if(i+1<n){idx[k]=i+1;val[k++]=-1;}
    }
    ptr[n]=k;
    if(lis_matrix_set_csr(k,ptr,idx,val,A))goto done;
    ptr=NULL;idx=NULL;val=NULL;
    if(lis_matrix_assemble(A)||lis_vector_duplicate(A,&b))goto done;
    for(LIS_INT i=0;i<n;i++)b->value[i]=(i==0||i==n-1)?3:2;
    bad=solve_case(A,b,0,0,0)||solve_case(A,b,1,0,0)||
        solve_case(A,b,0,1,0)||solve_case(A,b,1,1,0)||
        solve_case(A,b,0,1,1);
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(val)lis_free(val);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    lis_finalize();
    if(!bad)puts("bounded ILUTP / lazy Krylov smoke PASS");
    return bad;
#else
    (void)argc;(void)argv;puts("SKIP: Linux OpenMP real CPU test");return 77;
#endif
}
