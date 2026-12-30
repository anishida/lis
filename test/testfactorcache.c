/* Factor cache: returning matrices, abandoned attempts, freed matrices, invalid
 * input and unchanged x on failure. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_factor_cache.h"

static int failures=0;
#define CHECK(e) do { if(!(e)) { failures++; \
    fprintf(stderr,"testfactorcache.c:%d: %s\n",__LINE__,#e); } } while(0)

#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)

/* 2D Laplacian. */
static LIS_MATRIX grid(LIS_INT m)
{
    LIS_MATRIX A=NULL;
    LIS_INT n=m*m,*ptr=NULL,*idx=NULL,i,j,k=0,q;
    LIS_SCALAR *val=NULL;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    CHECK(!lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,5*n,&ptr,&idx,&val));
    ptr[0]=0;
    for(i=0;i<n;i++)
    {
        LIS_INT col[5];
        double v[5];
        j=0;
        if(i>=m){col[j]=i-m;v[j++]=-1;}
        if(i%m){col[j]=i-1;v[j++]=-1;}
        col[j]=i;v[j++]=4;
        if(i%m!=m-1){col[j]=i+1;v[j++]=-1;}
        if(i+m<n){col[j]=i+m;v[j++]=-1;}
        for(q=0;q<j;q++){idx[k]=col[q];val[k++]=v[q];}
        ptr[i+1]=k;
    }
    CHECK(!lis_matrix_set_csr(k,ptr,idx,val,A));
    CHECK(!lis_matrix_assemble(A));
    return A;
}

static double true_residual(LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x)
{
    double r=0,n=0,t;
    LIS_INT i,k;
    for(i=0;i<A->n;i++)
    {
        t=b->value[i];n+=t*t;
        for(k=A->ptr[i];k<A->ptr[i+1];k++)t-=A->value[k]*x->value[A->index[k]];
        r+=t*t;
    }
    return sqrt(r/n);
}

/* Contact-like springs on the first `closed` rows; same or different pattern. */
static LIS_MATRIX contact(LIS_INT m, LIS_INT closed, int coupled)
{
    LIS_MATRIX A=NULL,B=grid(m);
    LIS_INT n=m*m,*ptr=NULL,*idx=NULL,i,k,z=0,extra;
    LIS_SCALAR *val=NULL;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,B->nnz+2*n,&ptr,&idx,&val));
    ptr[0]=0;
    for(i=0;i<n;i++)
    {
        extra=coupled && i<2*closed;            /* row i <-> i+n/2, both ways */
        for(k=B->ptr[i];k<B->ptr[i+1];k++)
        {
            idx[z]=B->index[k];val[z]=B->value[k];
            if(idx[z]==i && i<closed)val[z]+=1e3;
            z++;
        }
        if(extra && i+n/2+m<n){idx[z]=i+n/2;val[z++]=i<closed?-0.5:0;}
        ptr[i+1]=z;
    }
    CHECK(!lis_matrix_set_csr(z,ptr,idx,val,A) && !lis_matrix_assemble(A));
    lis_matrix_destroy(B);
    return A;
}

static void check_cache(int coupled, int destroy_early, const char *options)
{
    /* states 0 and 3 return; 60 closes many springs */
    static const LIS_INT state[]={0,60,0,3,60,0,4,61,0,3};
    LIS_FACTOR_CACHE c=NULL;
    LIS_FACTOR_CACHE_REPORT r;
    LIS_MATRIX A=NULL,old=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT i,s,factorized=0,m=20;
    CHECK(!lis_factor_cache_create(options,2,1e-8,&c));
    if(!c)return;
    CHECK(!lis_factor_cache_set_factor_iterations(c,60));
    for(s=0;s<10;s++)
    {
        old=A;A=contact(m,state[s],coupled);
        if(destroy_early && old){lis_matrix_destroy(old);old=NULL;}
        if(b)lis_vector_destroy(b);
        if(x)lis_vector_destroy(x);
        b=x=NULL;
        CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
        for(i=0;i<A->n;i++){b->value[i]=1+(i+s)%4;x->value[i]=7;}
        CHECK(!lis_factor_cache_solve(c,A,b,x,&r));
        CHECK(true_residual(A,b,x)<=1.0001e-8 && r.slot>=0 && r.residual<=1e-8);
        if(s==0)CHECK(r.factorized && r.change==-1);
        if(s && state[s]==0)CHECK(!r.factorized && r.slot==0 && r.iterations<=2 && r.change==0);
        factorized+=r.factorized;
        if(old)lis_matrix_destroy(old);
    }
    CHECK(factorized>=1 && factorized<=6);
    /* unusable input leaves x alone; another size resets the cache */
    for(i=0;i<A->n;i++)x->value[i]=i;
    b->value[1]=NAN;
    CHECK(lis_factor_cache_solve(c,A,b,x,&r)==LIS_ERR_ILL_ARG && x->value[5]==5);
    lis_vector_set_all(0,b);
    CHECK(!lis_factor_cache_solve(c,A,b,x,&r) && x->value[5]==0);
    lis_matrix_destroy(A);lis_vector_destroy(b);lis_vector_destroy(x);
    A=contact(m+1,0,0);b=x=NULL;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    lis_vector_set_all(1,b);
    CHECK(!lis_factor_cache_solve(c,A,b,x,&r) && r.factorized && true_residual(A,b,x)<=1.0001e-8);
    CHECK(!lis_factor_cache_reset(c) && !lis_factor_cache_solve(c,A,b,x,&r) && r.factorized);
    lis_factor_cache_destroy(c);
    lis_matrix_destroy(A);lis_vector_destroy(b);lis_vector_destroy(x);
}

/* A budget too small to finish: the attempt is abandoned, the system is solved
 * by a new factorization and the stored one still works afterwards. */
static void check_abandoned(const char *options)
{
    LIS_FACTOR_CACHE c=NULL;
    LIS_FACTOR_CACHE_REPORT r;
    LIS_MATRIX A=contact(30,0,0),B=contact(30,300,0);
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT i;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    for(i=0;i<A->n;i++)b->value[i]=1+i%7;
    CHECK(!lis_factor_cache_create(options,2,1e-8,&c) && !lis_factor_cache_set_factor_iterations(c,1));
    CHECK(!lis_factor_cache_solve(c,A,b,x,&r) && r.factorized && r.slot==0);
    CHECK(!lis_factor_cache_solve(c,B,b,x,&r) && r.factorized && r.slot==1);
    CHECK(r.abandoned>=20 && r.change>=1 && true_residual(B,b,x)<=1.0001e-8);
    CHECK(!lis_factor_cache_solve(c,A,b,x,&r) && !r.factorized && r.slot==0 && r.iterations<=2);
    CHECK(true_residual(A,b,x)<=1.0001e-8);
    CHECK(!lis_factor_cache_solve(c,B,b,x,&r) && !r.factorized && r.slot==1 && r.iterations<=2);
    lis_factor_cache_destroy(c);
    lis_matrix_destroy(A);lis_matrix_destroy(B);lis_vector_destroy(b);lis_vector_destroy(x);
}

/* The rows of the matrix in reverse order: same results, A stays as it is, and
 * the pattern is recognized again. Duplicate columns are refused. */
static void check_unsorted(const char *options)
{
    static const LIS_INT state[]={0,60,0,3,60,0};
    LIS_FACTOR_CACHE c[2]={NULL,NULL};
    LIS_FACTOR_CACHE_REPORT r[2];
    LIS_INT i,k,s,j,first;
    CHECK(!lis_factor_cache_create(options,2,1e-8,&c[0]) && !lis_factor_cache_create(options,2,1e-8,&c[1]));
    CHECK(!lis_factor_cache_set_factor_iterations(c[0],60) && !lis_factor_cache_set_factor_iterations(c[1],60));
    for(s=0;s<6;s++)
    {
        LIS_MATRIX A=contact(20,state[s],0),B=contact(20,state[s],0);
        LIS_VECTOR b=NULL,x=NULL,y=NULL;
        CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&y));
        for(i=0;i<A->n;i++)
        {
            b->value[i]=1+(i+s)%4;
            for(k=A->ptr[i];k<A->ptr[i+1];k++)
            {
                j=A->ptr[i]+A->ptr[i+1]-1-k;
                B->index[j]=A->index[k];B->value[j]=A->value[k];
            }
        }
        first=B->index[0];
        CHECK(!lis_factor_cache_solve(c[0],A,b,x,&r[0]) && !lis_factor_cache_solve(c[1],B,b,y,&r[1]));
        CHECK(true_residual(B,b,y)<=1.0001e-8 && B->index[0]==first);
        CHECK(r[0].factorized==r[1].factorized && r[0].slot==r[1].slot);
        if(s==5)
        {
            B->index[0]=B->index[1];
            CHECK(lis_factor_cache_solve(c[1],B,b,y,&r[1])==LIS_ERR_ILL_ARG);
        }
        lis_matrix_destroy(A);lis_matrix_destroy(B);
        lis_vector_destroy(b);lis_vector_destroy(x);lis_vector_destroy(y);
    }
    lis_factor_cache_destroy(c[0]);lis_factor_cache_destroy(c[1]);
}

static void check_cache_failure(void)
{
    LIS_FACTOR_CACHE c=NULL;
    LIS_FACTOR_CACHE_REPORT r;
    LIS_MATRIX A=grid(12);
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT i;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    lis_vector_set_all(1,b);
    for(i=0;i<A->n;i++)x->value[i]=i;
    CHECK(lis_factor_cache_create("-i cg -tol 1",2,1e-8,&c)==LIS_ERR_ILL_ARG && !c);
    CHECK(lis_factor_cache_create("-i cg -p ilut",0,1e-8,&c)==LIS_ERR_ILL_ARG && !c);
    /* numerical reuse needs an ordering */
    CHECK(lis_factor_cache_create("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 "
        "-ilutp_symbolic 1 -ilutp_reuse 1",2,1e-8,&c)!=LIS_SUCCESS && !c);
    CHECK(lis_factor_cache_create("-i fgmres -p mfamg",2,1e-8,&c)==LIS_ERR_ILL_ARG && !c);
    CHECK(!lis_factor_cache_create("-i fgmres -p ilut -ilutp 1 -ilut_drop 0.5 -ilut_rate 1 -maxiter 1",2,1e-8,&c));
    CHECK(lis_factor_cache_solve(c,A,b,x,&r)!=0 && r.slot==-1);
    for(i=0;i<A->n;i++)if(x->value[i]!=i)break;
    CHECK(i==A->n);
    lis_factor_cache_destroy(c);
    lis_matrix_destroy(A);lis_vector_destroy(b);lis_vector_destroy(x);
}

int main(int argc, char **argv)
{
    static const char symbolic[]="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 "
        "-ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1 -ilutp_full_limit 1000000 -maxiter 20";
    static const char full[]="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_full_limit 1000000 -maxiter 20";
    if(lis_initialize(&argc,&argv))return 1;
    check_cache(0,0,symbolic);
    check_cache(0,1,symbolic);
    check_cache(1,1,full);
    check_unsorted(symbolic);
    check_unsorted(full);
    check_abandoned(symbolic);
    check_cache_failure();
    lis_finalize();
    printf("FACTOR CACHE %s\n",failures?"FAILED":"PASSED");
    return failures!=0;
}
#else
int main(int argc, char **argv)
{
    LIS_FACTOR_CACHE c=NULL;
    if(lis_initialize(&argc,&argv))return 1;
    CHECK(lis_factor_cache_create("-i fgmres -p ilut",2,1e-8,&c)==LIS_ERR_NOT_IMPLEMENTED && c==NULL);
    lis_finalize();
    return failures!=0;
}
#endif
