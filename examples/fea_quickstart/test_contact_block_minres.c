/* Native LIS regression: use a symmetric USER matrix, not a left
 * preconditioner on the MINRES recurrence. Public manufactured fixture. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "fea_contact_block.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_COMPLEX) || defined(_LONG__DOUBLE) || defined(USE_MPI)
#error "This example requires a non-MPI real double LIS build."
#endif
#define N 256
#define MAXNNZ (5*N)
typedef struct {
    int ptr[N+1],col[MAXNNZ];
    double val[MAXNNZ];
    fcb_blocks blocks;
    double w[N],v[N],trial[N];
} fixture;
static void original(const fixture *c,const double *x,double *y)
{
    int i,k;
    for(i=0;i<N;i++){
        double v=0;
        for(k=c->ptr[i];k<c->ptr[i+1];k++)v+=c->val[k]*x[c->col[k]];
        y[i]=v;
    }
}
static LIS_INT shell(void *data,const LIS_SCALAR *x,LIS_SCALAR *y)
{
    fixture *c=data;
    if(fcb_apply(&c->blocks,0,x,c->w))return LIS_BREAKDOWN;
    original(c,c->w,c->v);
    if(fcb_apply(&c->blocks,1,c->v,c->trial))return LIS_BREAKDOWN;
    memcpy(y,c->trial,sizeof c->trial);
    return LIS_SUCCESS;
}
static int run(int mode)
{
    fixture *c=calloc(1,sizeof *c);
    LIS_MATRIX A=NULL;
    LIS_VECTOR rhs=NULL,y=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT it=0,status=-1;
    double exact[N],b[N],x[N],scale[N];
    int i,j,k=0,rc=1;
    long double rr=0,bb=0;
    if(!c)return 1;
    for(i=0;i<N;i++){scale[i]=pow(10.0,-1.0+2.0*i/(N-1));exact[i]=sin(.1*i)+.1;}
    for(i=0;i<N;i++){
        c->ptr[i]=k;
        for(j=i-2;j<=i+2;j++){
            double a;
            if(j<0||j>=N)continue;
            if(j==i)a=(i%2)?-.02:.03;
            else if(j==(i^1))a=1;
            else if(j==i-2||j==i+2)a=.02;
            else continue;
            c->col[k]=j;c->val[k++]=a*(scale[i]*scale[j]);
        }
    }
    c->ptr[N]=k;
    if(fcb_build(N,k,c->ptr,c->col,c->val,32,mode,&c->blocks))goto cleanup;
    original(c,exact,b);
    if(lis_matrix_create(LIS_COMM_WORLD,&A)||lis_matrix_set_size(A,0,N)||
       lis_matrix_set_user(A,c,shell,shell)||lis_vector_duplicate(A,&rhs)||
       lis_vector_duplicate(A,&y)||lis_solver_create(&solver))goto cleanup;
    if(fcb_apply(&c->blocks,1,b,rhs->value)||lis_vector_set_all(0,y)||
       lis_solver_set_option("-i minres -p none -scale none -initx_zeros false -tol 1e-12 -maxiter 3000 -print none",solver))goto cleanup;
    (void)lis_solve(A,rhs,y,solver);
    if(lis_solver_get_status(solver,&status)||lis_solver_get_iter(solver,&it)||
       fcb_apply(&c->blocks,0,y->value,x))goto cleanup;
    for(i=0;i<N;i++){
        long double e=b[i];
        for(j=c->ptr[i];j<c->ptr[i+1];j++)e-=(long double)c->val[j]*x[c->col[j]];
        rr+=e*e;bb+=(long double)b[i]*b[i];
    }
    printf("CONTACT_BLOCK mode=%s status=%d iterations=%d physical_residual=%.17Lg\n",
           mode==FCB_GRAM?"gram":"absolute",(int)status,(int)it,sqrtl(rr/bb));
    if(status==LIS_SUCCESS&&isfinite(rr)&&bb>0&&sqrtl(rr/bb)<1e-8L)rc=0;
cleanup:
    if(solver)lis_solver_destroy(solver);
    if(y)lis_vector_destroy(y);
    if(rhs)lis_vector_destroy(rhs);
    if(A)lis_matrix_destroy(A);
    fcb_free(&c->blocks);free(c);
    return rc;
}
int main(int argc,char **argv)
{
    int rc;
    if(lis_initialize(&argc,&argv))return 1;
    rc=run(FCB_GRAM)||run(FCB_ABSOLUTE);
    lis_finalize();
    return rc;
}
