/* Public algebraic model; not a contact-equilibrium certificate. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "fea_signed_reduce.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(USE_MPI)||defined(_COMPLEX)||defined(_LONG__DOUBLE)||defined(_LONG__LONG)
#error "Requires non-MPI real double int32 LIS."
#endif
#define N 256
static int native(int n,int nnz,const int *p,const int *j,const double *a,const double *b,double *x,LIS_INT *status,LIS_INT *it){
    LIS_MATRIX A=NULL;LIS_VECTOR rhs=NULL,y=NULL;LIS_SOLVER solver=NULL;
    LIS_INT *ptr=NULL,*col=NULL;LIS_SCALAR *val=NULL;int rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A)||lis_matrix_set_size(A,0,n)||lis_matrix_malloc_csr(n,nnz,&ptr,&col,&val))goto cleanup;
    memcpy(ptr,p,((size_t)n+1)*sizeof *p);memcpy(col,j,(size_t)nnz*sizeof *j);memcpy(val,a,(size_t)nnz*sizeof *a);
    if(lis_matrix_set_csr(nnz,ptr,col,val,A))goto cleanup;
    ptr=NULL;col=NULL;val=NULL;
    if(lis_matrix_assemble(A)||lis_vector_duplicate(A,&rhs)||lis_vector_duplicate(A,&y)||lis_solver_create(&solver))goto cleanup;
    memcpy(rhs->value,b,(size_t)n*sizeof *b);
    if(lis_vector_set_all(0,y)||lis_solver_set_option("-i fgcrodr -p none -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none",solver))goto cleanup;
    (void)lis_solve(A,rhs,y,solver);
    if(lis_solver_get_status(solver,status)||lis_solver_get_iter(solver,it))goto cleanup;
    memcpy(x,y->value,(size_t)n*sizeof *x);rc=0;
cleanup:
    if(ptr)lis_free(ptr);
    if(col)lis_free(col);
    if(val)lis_free(val);
    if(solver)lis_solver_destroy(solver);
    if(y)lis_vector_destroy(y);
    if(rhs)lis_vector_destroy(rhs);
    if(A)lis_matrix_destroy(A);
    return rc;
}
static double residual(const int *p,const int *j,const double *a,const double *b,const double *x){
    long double rr=0,bb=0;
    for(int i=0;i<N;i++){long double v=b[i];for(int k=p[i];k<p[i+1];k++)v-=(long double)a[k]*x[j[k]];rr+=v*v;bb+=(long double)b[i]*b[i];}
    return (double)sqrtl(rr/bb);
}
static int run(void){
    int p[N+1],j[3*N],nz=0,rc=1;double a[3*N],exact[N],b[N],x[N],r[N],w[N],xc[N];
    fsr_factor *f=NULL;fsr_csr s={0};LIS_INT status=-1,it=0;
    for(int i=0;i<N;i++)exact[i]=sin(.1*i)+.1;
    for(int i=0;i<N;i++){
        p[i]=nz;double d=i%4<2?0:(i%2?-2.:3.);
        if(i){j[nz]=i-1;a[nz++]=(i-1)%4==0?1+.01*((i-1)/4):.02;}
        j[nz]=i;a[nz++]=d;
        if(i<N-1){j[nz]=i+1;a[nz++]=i%4==0?1+.01*(i/4):.02;}
    }
    p[N]=nz;
    for(int i=0;i<N;i++){b[i]=0;for(int k=p[i];k<p[i+1];k++)b[i]+=a[k]*exact[j[k]];}
    if(native(N,nz,p,j,a,b,x,&status,&it))goto cleanup;
    printf("SIGNED_FULL n=%d status=%d iterations=%d physical_residual=%.17g\n",N,(int)status,(int)it,residual(p,j,a,b,x));
    if(fsr_build(N,nz,p,j,a,&f,&s)||s.n>=N||fsr_pairs(f)==0||fsr_reduce(f,b,w,r))goto cleanup;
    if(native(s.n,s.nnz,s.p,s.j,s.a,r,xc,&status,&it)||fsr_lift(f,w,xc,x))goto cleanup;
    double rr=residual(p,j,a,b,x);
    printf("SIGNED_SCHUR n=%d reduced=%d pairs=%d status=%d iterations=%d physical_residual=%.17g\n",N,s.n,fsr_pairs(f),(int)status,(int)it,rr);
    if(status==LIS_SUCCESS&&isfinite(rr)&&rr<1e-8)rc=0;
cleanup:
    fsr_free(f);fsr_csr_free(&s);return rc;
}
int main(int argc,char **argv){if(lis_initialize(&argc,&argv))return 1;int rc=run();lis_finalize();return rc;}
