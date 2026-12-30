/* lis_gesolve_buckling() against known factors of a separable problem. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "lis.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: needs a serial real FP64 build with 32-bit indices");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
enum { M=13,N=3*M*M*M,MOST=12 };

/* Laplacian for three fields, fixed all around; G = diag(d) by field. */
static LIS_MATRIX matrix(int stiffness,const double *d,double scale)
{
    LIS_MATRIX A=NULL;
    const int step[3]={3*M*M,3*M,3};
    const double c[3]={1,1.3,1.7};
    int i,j,k,p,q;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto fail;
    for(i=0;i<M;++i) for(j=0;j<M;++j) for(k=0;k<M;++k) for(p=0;p<3;++p) {
        const int row=3*((i*M+j)*M+k)+p,at[3]={i,j,k};
        if(lis_matrix_set_value(LIS_INS_VALUE,row,row,stiffness?scale*8:scale*d[p],A)) goto fail;
        for(q=0;q<3 && stiffness;++q) {
            if(at[q]>0 && lis_matrix_set_value(LIS_INS_VALUE,row,row-step[q],-scale*c[q],A)) goto fail;
            if(at[q]<M-1 && lis_matrix_set_value(LIS_INS_VALUE,row,row+step[q],-scale*c[q],A)) goto fail;
        }
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A)) goto fail;
    return A;
fail:
    if(A)lis_matrix_destroy(A);
    return NULL;
}
static int ascending(const void *a,const void *b)
{
    const double x=*(const double *)a,y=*(const double *)b;
    return (x>y)-(x<y);
}
static int factors(double *all,const double *d)
{
    const double pi=acos(-1.),c[3]={1,1.3,1.7};
    int i,j,k,p,n=0;
    for(i=1;i<=M;++i) for(j=1;j<=M;++j) for(k=1;k<=M;++k) for(p=0;p<3;++p) if(d[p]<0)
        all[n++]=-2*(c[0]*(1-cos(pi*i/(M+1)))+c[1]*(1-cos(pi*j/(M+1)))+c[2]*(1-cos(pi*k/(M+1))))/d[p];
    qsort(all,(size_t)n,sizeof(double),ascending);
    return n;
}

/* scale: units of G against K */
static int run(const char *name,const double *d,int modes,double scale,const char *more)
{
    LIS_MATRIX K=matrix(1,NULL,1),G=matrix(0,d,scale);
    LIS_VECTOR x[MOST]={NULL},z[3]={NULL},u=NULL,v=NULL;
    LIS_SOLVER s=NULL;
    double *all=malloc(N*sizeof(double));
    LIS_SCALAR factor[MOST],dot;
    LIS_REAL residual[MOST],a,b;
    LIS_INT iter,first,status;
    int i,j,ok=0;
    CHECK(K && G && all && factors(all,d)>=modes);
    CHECK(!lis_vector_duplicate(K,&u) && !lis_vector_duplicate(K,&v) && !lis_solver_create(&s));
    for(i=0;i<modes;++i) CHECK(!lis_vector_duplicate(K,&x[i]) && !lis_vector_set_all(0,x[i]));
    for(i=0;i<3;++i) {
        CHECK(!lis_vector_duplicate(K,&z[i]));
        for(j=0;j<N;++j) z[i]->value[j]=j%3==i;
    }
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2",s));
    CHECK((!more || !lis_solver_set_option((char *)more,s)) && !lis_solver_set_near_nullspace(s,3,z));
    CHECK(!lis_gesolve_buckling(K,G,modes,x,s,100,1e-5,factor,residual,&iter));
    CHECK(!lis_solver_get_status(s,&status));
    printf("%s: %d modes, %d iterations, status %d, factors",name,modes,(int)iter,(int)status);
    for(i=0;i<modes;++i) printf(" %.8f",factor[i]*scale);
    puts("");
    CHECK(status==LIS_SUCCESS);
    for(i=0;i<modes;++i) {
        CHECK(residual[i]<=1e-5 && fabs(factor[i]*scale-all[i])<=1e-8*all[i]);
        CHECK(!lis_matvec(K,x[i],u) && !lis_matvec(G,x[i],v) && !lis_vector_nrm2(u,&a));
        for(j=0;j<modes;++j) CHECK(!lis_vector_dot(u,x[j],&dot) && fabs(dot-(i==j))<=1e-9);
        CHECK(!lis_vector_axpy(factor[i],v,u) && !lis_vector_nrm2(u,&b) && b<=1e-3*a);
    }
    first=iter;
    CHECK(!lis_gesolve_buckling(K,G,modes,x,s,100,1e-4,factor,residual,&iter));
    CHECK(iter<=first/2);            /* the modes are good start vectors */
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    for(i=0;i<MOST;++i) if(x[i])lis_vector_destroy(x[i]);
    for(i=0;i<3;++i) if(z[i])lis_vector_destroy(z[i]);
    if(u)lis_vector_destroy(u);
    if(v)lis_vector_destroy(v);
    if(K)lis_matrix_destroy(K);
    if(G)lis_matrix_destroy(G);
    free(all);
    return ok;
}

static int refusals(void)
{
    const double d[3]={-1,2,-.5},stable[3]={1,1,1};
    LIS_MATRIX K=matrix(1,NULL,1),G=matrix(0,d,1),T=matrix(0,stable,1);
    LIS_VECTOR x[2]={NULL,NULL},one=NULL,alias=NULL,twice[2];
    LIS_SOLVER s=NULL;
    LIS_SCALAR factor[2];
    LIS_REAL residual[2],reported;
    LIS_INT iter,status,err;
    int i,ok=0;
    CHECK(K && G && T && !lis_solver_create(&s) && !lis_vector_duplicate(K,&one) && !lis_vector_set_all(1,one));
    for(i=0;i<2;++i) CHECK(!lis_vector_duplicate(K,&x[i]) && !lis_vector_set_all(0,x[i]));
    twice[0]=twice[1]=x[0];
    CHECK(!lis_solver_set_option("-i cg -p jacobi",s));
    CHECK(lis_gesolve_buckling(K,G,2,x,s,10,1e-4,factor,residual,&iter)==LIS_ERR_NOT_IMPLEMENTED);
    CHECK(!lis_solver_set_option("-p mfamg -mfamg_smoothed_aggregation 2",s) && !lis_solver_set_near_nullspace(s,1,&one));
    CHECK(lis_gesolve_buckling(K,G,2,twice,s,10,1e-4,factor,residual,&iter)==LIS_ERR_ILL_ARG);
    CHECK(lis_gesolve_buckling(K,G,0,x,s,10,1e-4,factor,residual,&iter)==LIS_ERR_ILL_ARG);
    CHECK(lis_gesolve_buckling(K,G,2,x,s,10,0,factor,residual,&iter)==LIS_ERR_ILL_ARG);
    CHECK(lis_gesolve_buckling(K,G,2,x,s,10,INFINITY,factor,residual,&iter)==LIS_ERR_ILL_ARG);
    CHECK(!lis_vector_duplicate(K,&alias) && !lis_vector_set_external(alias,x[0]->value));
    twice[0]=x[0];twice[1]=alias;
    CHECK(lis_gesolve_buckling(K,G,2,twice,s,10,1e-4,factor,residual,&iter)==LIS_ERR_ILL_ARG);
    CHECK(!lis_gesolve_buckling(K,G,2,x,s,1,1e-9,factor,residual,&iter));
    CHECK(!lis_solver_get_status(s,&status) && status==LIS_MAXITER && iter==1);
    /* a load that only stiffens has no positive factor */
    for(i=0;i<2;++i) lis_vector_set_all(0,x[i]);
    CHECK(!lis_gesolve_buckling(K,T,2,x,s,20,1e-6,factor,residual,&iter));
    CHECK(!lis_solver_get_status(s,&status) && (status!=LIS_SUCCESS || factor[0]<0) && !(factor[0]>0));
    /* Dependent warm starts need a fresh block, not uninitialized residuals.
     * Also exercise a dynamically restricted actual team when OpenMP is used. */
    for(i=0;i<2;++i) CHECK(!lis_vector_set_all(1,x[i]));
#ifdef _OPENMP
    {
        int nested=omp_get_nested();
        omp_set_nested(0);
#pragma omp parallel num_threads(2)
        {
#pragma omp single
            err=lis_gesolve_buckling(K,G,2,x,s,100,1e-5,factor,residual,&iter);
        }
        omp_set_nested(nested);
    }
#else
    err=lis_gesolve_buckling(K,G,2,x,s,100,1e-5,factor,residual,&iter);
#endif
    CHECK(!err && !lis_solver_get_status(s,&status) && status==LIS_SUCCESS);
    CHECK(factor[0]>0 && factor[1]>=factor[0] && residual[0]<=1e-5 && residual[1]<=1e-5);
    CHECK(!lis_solver_get_residualnorm(s,&reported) && reported==fmax(residual[0],residual[1]));
    printf("dependent warm modes: %d iterations, factors %.8g %.8g\n",(int)iter,factor[0],factor[1]);
    /* Failure before the first valid Ritz basis must initialize every output
     * and leave the caller's input modes alone. */
    G->value[0]=NAN;
    for(i=0;i<2;++i) {CHECK(!lis_vector_set_all(1,x[i]));factor[i]=-123;residual[i]=-456;}
    CHECK(!lis_gesolve_buckling(K,G,2,x,s,10,1e-5,factor,residual,&iter));
    CHECK(!lis_solver_get_status(s,&status) && status==LIS_BREAKDOWN && iter==0);
    CHECK(!isfinite(factor[0]) && !isfinite(factor[1]) && !isfinite(residual[0]) && !isfinite(residual[1]));
    CHECK(x[0]->value[0]==1 && x[1]->value[0]==1);
    CHECK(!lis_solver_get_residualnorm(s,&reported) && !isfinite(reported));
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    if(alias)lis_vector_destroy(alias);
    if(one)lis_vector_destroy(one);
    for(i=0;i<2;++i) if(x[i])lis_vector_destroy(x[i]);
    if(K)lis_matrix_destroy(K);
    if(G)lis_matrix_destroy(G);
    if(T)lis_matrix_destroy(T);
    return ok;
}

int main(int argc,char **argv)
{
    const double mixed[3]={-1,2,-.5},mass[3]={-1,-1,-1};
    int ok;
    if(lis_initialize(&argc,&argv)) return 1;
    ok=run("buckling",mixed,1,1,NULL) & run("buckling",mixed,6,1,NULL);
    ok&=run("other units",mixed,4,1e-9,"-mfamg_sa_fp32 0") & run("triple frequencies",mass,12,1,NULL);
    ok&=refusals();
    lis_finalize();
    puts(ok?"PASS: buckling":"FAIL: buckling");
    return !ok;
}
#endif
