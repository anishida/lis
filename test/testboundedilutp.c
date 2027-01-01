/* lis_solve_bounded_ilutp() */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_bounded_ilutp.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
enum { M=14,N=3*M*M*M };

#if defined(_OPENMP) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
/* Three coupled fields on a cube with jumps of the coefficient and an
 * unsymmetric part; the pattern is symmetric unless one_sided. */
static LIS_MATRIX matrix(int one_sided)
{
    LIS_MATRIX A=NULL;
    const int step[3]={M*M,M,1};
    int i,j,k,d,p;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto fail;
    for(i=0;i<M;i++)for(j=0;j<M;j++)for(k=0;k<M;k++) {
        const int at[3]={i,j,k},a=(i*M+j)*M+k;
        for(p=0;p<3;p++) {
            if(lis_matrix_set_value(LIS_ADD_VALUE,3*a+p,3*a+p,(i?0:2)+.02,A) ||
               lis_matrix_set_value(LIS_ADD_VALUE,3*a+p,3*a+(p+1)%3,.004,A) ||
               lis_matrix_set_value(LIS_ADD_VALUE,3*a+(p+1)%3,3*a+p,-.004,A))goto fail;
            for(d=0;d<3;d++)if(at[d]+1<M) {
                const int r=3*a+p,c=3*(a+step[d])+p;
                const double v=j<M/2?1:200;
                if(lis_matrix_set_value(LIS_ADD_VALUE,r,r,v,A) || lis_matrix_set_value(LIS_ADD_VALUE,c,c,v,A) ||
                   lis_matrix_set_value(LIS_ADD_VALUE,r,c,-1.1*v,A) || lis_matrix_set_value(LIS_ADD_VALUE,c,r,-.9*v,A))goto fail;
            }
        }
    }
    if(one_sided && lis_matrix_set_value(LIS_ADD_VALUE,0,N-1,.01,A))goto fail;
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A))goto fail;
    return A;
fail:
    if(A)lis_matrix_destroy(A);
    return NULL;
}

static int check(void)
{
    LIS_MATRIX A=matrix(0),B=matrix(1);
    LIS_VECTOR b=NULL,x=NULL,r=NULL,alias=NULL;
    LIS_SCALAR *shared=NULL;
    LIS_BOUNDED_ILUTP_REPORT p;
    LIS_REAL rn,bn;
    LIS_INT i,err;
    int ok=0,threads=omp_get_max_threads();
    CHECK(A && B && !lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&r));
    for(i=0;i<N;i++)b->value[i]=(i*37)%101-50;
    CHECK(!lis_solve_bounded_ilutp(A,b,x,0,2,500,1e-9,&p));
    printf("status %d, %d attempts, %d iterations, %llu of %llu entries, residual %.1e\n",(int)p.status,(int)p.attempts,
        (int)p.iterations,(unsigned long long)p.entries,(unsigned long long)p.max_entries,(double)p.relative_residual);
    CHECK(p.status==LIS_SUCCESS && p.attempts>=1 && p.iterations>0);
    CHECK(p.max_entries==(uint64_t)6*(uint64_t)A->nnz && p.entries>(uint64_t)N && p.entries<=p.max_entries);
    CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1,r) && !lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn));
    CHECK(rn<=1.01e-9*bn && p.relative_residual<=1e-9);
    CHECK(omp_get_max_threads()==threads);
    /* x is kept without convergence and on errors */
    CHECK(!lis_vector_set_all(7,x));
    CHECK(!lis_solve_bounded_ilutp(A,b,x,0,2,1,1e-12,&p) && p.status!=LIS_SUCCESS && p.attempts==4);
    CHECK(p.relative_residual>1e-12 && x->value[0]==7 && x->value[N-1]==7);
    CHECK(lis_solve_bounded_ilutp(A,b,x,N+10,2,500,1e-9,&p)==LIS_ERR_ILUTP_BUDGET);
    CHECK(p.status!=LIS_SUCCESS && p.relative_residual!=p.relative_residual && x->value[0]==7);
    CHECK(lis_solve_bounded_ilutp(A,b,x,N-1,2,500,1e-9,&p)==LIS_ERR_ILUTP_BUDGET);
    CHECK(lis_solve_bounded_ilutp(B,b,x,0,2,500,1e-9,&p)==LIS_ERR_NOT_IMPLEMENTED && x->value[0]==7);
    CHECK(lis_solve_bounded_ilutp(A,b,b,0,2,500,1e-9,&p)==LIS_ERR_ILL_ARG);
    CHECK(lis_solve_bounded_ilutp(A,b,x,0,1,500,1e-9,&p)==LIS_ERR_ILL_ARG);
    CHECK(lis_solve_bounded_ilutp(A,b,x,0,2,500,0,&p)==LIS_ERR_ILL_ARG);
    CHECK(lis_solve_bounded_ilutp(A,b,x,0,2,500,1e-9,NULL)==LIS_ERR_ILL_ARG);
#pragma omp parallel num_threads(2)
#pragma omp master
    err=lis_solve_bounded_ilutp(A,b,x,0,2,500,1e-9,&p);
    CHECK(err==LIS_ERR_NOT_IMPLEMENTED && omp_get_max_threads()==threads);
    /* Different vector handles can share all or part of external storage. */
    shared=malloc((N+1)*sizeof(*shared));
    CHECK(shared && !lis_vector_duplicate(A,&alias));
    memcpy(shared,b->value,N*sizeof(*shared));
    shared[N]=0;
    CHECK(!lis_vector_set_external(b,shared) && !lis_vector_set_external(alias,shared+1));
    CHECK(lis_solve_bounded_ilutp(A,b,alias,0,2,500,1e-9,&p)==LIS_ERR_ILL_ARG);
    CHECK(lis_solve_bounded_ilutp(A,alias,b,0,2,500,1e-9,&p)==LIS_ERR_ILL_ARG);
    CHECK(shared[0]==-50 && shared[1]==-13);
    CHECK(!lis_vector_set_external(alias,A->value));
    CHECK(lis_solve_bounded_ilutp(A,b,alias,0,2,500,1e-9,&p)==LIS_ERR_ILL_ARG);
    b->value[3]=NAN;
    CHECK(lis_solve_bounded_ilutp(A,b,x,0,2,500,1e-9,&p)==LIS_ERR_ILL_ARG && x->value[0]==7);
    ok=1;
done:
    if(b)lis_vector_destroy(b);
    if(alias)lis_vector_destroy(alias);
    free(shared);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    if(B)lis_matrix_destroy(B);
    return ok;
}
#else
static int check(void) { return 1; }
#endif

int main(int argc,char **argv)
{
    int ok;
    if(lis_initialize(&argc,&argv))return 1;
    if(!lis_bounded_ilutp_supported()) {
        LIS_BOUNDED_ILUTP_REPORT p;
        ok=lis_solve_bounded_ilutp(NULL,NULL,NULL,0,2,1,1e-9,&p)!=LIS_SUCCESS;
        lis_finalize();
        puts("SKIP: bounded ILUTP is not available in this build");
        return ok?77:1;
    }
    ok=check();
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
