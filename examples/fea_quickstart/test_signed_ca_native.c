/* Public algebraic model. Native comparison with identical signed reduction. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "fea_signed_ca.h"
#include "fea_signed_reduce.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 1152
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);goto cleanup;}}while(0)
static double residual(int n,const int *p,const int *j,const double *a,const double *b,const double *x)
{
    long double rr=0,bb=0;
    for(int i=0;i<n;i++){
        long double e=b[i];for(int k=p[i];k<p[i+1];k++)e-=(long double)a[k]*x[j[k]];
        rr+=e*e;bb+=(long double)b[i]*b[i];
    }
    return (double)sqrtl(rr/bb);
}
static int native(const fsr_csr *S,const double *r,double *xc,int mode,LIS_INT *status,LIS_INT *it)
{
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,y=NULL,v=NULL,alias=NULL;
    LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;LIS_INT *p=NULL,*j=NULL,*labels=NULL;LIS_SCALAR *a=NULL;
    int n=S->n,rc=1,hnnz=0;unsigned long cycles=0,applications=0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));CHECK(!lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,S->nnz,&p,&j,&a));
    memcpy(p,S->p,((size_t)n+1)*sizeof *p);memcpy(j,S->j,(size_t)S->nnz*sizeof *j);memcpy(a,S->a,(size_t)S->nnz*sizeof *a);
    CHECK(!lis_matrix_set_csr(S->nnz,p,j,a,A));p=NULL;j=NULL;a=NULL;
    CHECK(!lis_matrix_assemble(A));CHECK(!lis_vector_duplicate(A,&b));CHECK(!lis_vector_duplicate(A,&y));
    memcpy(b->value,r,(size_t)n*sizeof *r);CHECK(!lis_vector_set_all(0,y));CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option(mode?"-i fgcrodr -p signedca -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none":"-i fgcrodr -p none -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none",s));
    if(mode){
        labels=malloc((size_t)n*sizeof *labels);CHECK(labels);CHECK(!lis_vector_duplicate(A,&v));
        CHECK(!lis_vector_duplicate(A,&alias));
        for(int i=0;i<n;i++){labels[i]=i/32;v->value[i]=1;}
        CHECK(!lis_solver_set_amg_coarse_basis(s,1,&v));CHECK(!lis_solver_set_mfamg_contact_partition(s,n,labels));
        CHECK(!lis_solver_set_matrix(A,s));CHECK(!lis_precon_create(s,&pc));s->precon=pc;
        CHECK(!lis_psolve(s,b,y));CHECK(residual(n,S->p,S->j,S->a,r,y->value)<1);
        CHECK(!fsca_info(pc,&hnnz,&cycles,&applications));CHECK(hnnz>0&&cycles>=1&&cycles<=4&&applications==1);
        printf("SIGNED_CA_APPLY n=%d H_nnz=%d cycles=%lu relative_residual=%.17g\n",n,hnnz,cycles,residual(n,S->p,S->j,S->a,r,y->value));
        CHECK(!lis_vector_copy(b,alias));CHECK(!lis_psolve(s,alias,alias));
        for(int i=0;i<n;i++)CHECK(fabs(alias->value[i]-y->value[i])<=1e-12*fmax(1,fabs(y->value[i])));
        CHECK(!lis_vector_set_all(7,y));alias->value[0]=NAN;
        CHECK(lis_psolve(s,alias,y)==LIS_BREAKDOWN);for(int i=0;i<n;i++)CHECK(y->value[i]==7);
        CHECK(!lis_matrix_mark_values_changed(A));CHECK(lis_psolve(s,b,y)==LIS_ERR_ILL_ARG);
        for(int i=0;i<n;i++)CHECK(y->value[i]==7);
        s->precon=NULL;CHECK(!lis_precon_destroy(pc));pc=NULL;
        CHECK(!lis_vector_set_all(0,y));
    }
    (void)lis_solve(A,b,y,s);CHECK(!lis_solver_get_status(s,status));CHECK(!lis_solver_get_iter(s,it));
    memcpy(xc,y->value,(size_t)n*sizeof *xc);rc=0;
cleanup:
    if(pc){s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(alias)lis_vector_destroy(alias);
    if(v)lis_vector_destroy(v);
    if(y)lis_vector_destroy(y);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(p)lis_free(p);
    if(j)lis_free(j);
    if(a)lis_free(a);
    free(labels);return rc;
}
static int run(int n)
{
    int p[N+1],j[3*N],nz=0,rc=1;double a[3*N],exact[N],b[N],x[N],r[N],w[N],xc[N];
    fsr_factor *f=NULL;fsr_csr S={0};LIS_INT status=-1,it=0;
    for(int i=0;i<n;i++)exact[i]=sin(.1*i)+.1;
    for(int i=0;i<n;i++){
        p[i]=nz;
        if(i){j[nz]=i-1;a[nz++]=(i-1)%4==0?1+.002*((i-1)/4):.02;}
        j[nz]=i;a[nz++]=i%4<2?0:(i%2?-2.:3.);
        if(i<n-1){j[nz]=i+1;a[nz++]=i%4==0?1+.002*(i/4):.02;}
    }
    p[n]=nz;
    for(int i=0;i<n;i++){b[i]=0;for(int k=p[i];k<p[i+1];k++)b[i]+=a[k]*exact[j[k]];}
    CHECK(!fsr_build(n,nz,p,j,a,&f,&S));CHECK(S.n<n&&fsr_pairs(f)>0);CHECK(!fsr_reduce(f,b,w,r));
    for(int mode=0;mode<2;mode++){
        CHECK(!native(&S,r,xc,mode,&status,&it));CHECK(!fsr_lift(f,w,xc,x));
        double rr=residual(n,p,j,a,b,x);
        printf("SIGNED_CA_SOLVE mode=%s original_n=%d retained=%d status=%d iterations=%d physical_residual=%.17g\n",mode?"ca-normal":"none",n,S.n,(int)status,(int)it,rr);
        CHECK(status==LIS_SUCCESS&&isfinite(rr)&&rr<1e-8);
    }
    rc=0;
cleanup:
    fsr_free(f);fsr_csr_free(&S);return rc;
}
int main(int argc,char **argv)
{
    if(lis_initialize(&argc,&argv))return 1;
    int rc=fsca_register();if(!rc)rc=run(256)||run(N);
    lis_precon_register_free();lis_finalize();return rc;
}
