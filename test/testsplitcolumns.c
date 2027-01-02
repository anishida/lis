/* lis_split_triangular_from_columns_i32/_i64() against a dense sum. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_matrix_split_view.h"
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
enum { N=23,MOST=4*N*N };

static unsigned seed=7;
static int rnd(int n) { seed=seed*1103515245u+12345u;return (int)((seed>>16)%(unsigned)n); }

#define CHECK_WIDTH(name,index_t,out_t,suffix) \
static int name(index_t origin,int with_diag,double density) \
{ \
    static double a[N][N],b[N][N],val[MOST],diag[N]; \
    static index_t ptr[N+1],idx[MOST]; \
    out_t s; \
    index_t k,m=0; \
    int i,j,r,ok=0; \
    memset(a,0,sizeof(a));memset(b,0,sizeof(b));memset(&s,0,sizeof(s)); \
    for(j=0;j<N;j++) { \
        ptr[j]=m+origin; \
        diag[j]=10+j; \
        if(with_diag)a[j][j]+=diag[j]; \
        for(i=0;i<N;i++)for(r=rnd(1000)<1000*density?1+rnd(3):0;r>0;r--) { \
            idx[m]=i+origin;val[m]=rnd(200)-100;a[i][j]+=val[m++]; \
        } \
    } \
    ptr[N]=m+origin; \
    CHECK(!lis_split_triangular_from_columns_##suffix(N,with_diag?diag:NULL,ptr,idx,val,origin,&s)); \
    CHECK(s.n==N && s.ptr[0]==origin && s.ptr[N]==s.nnz+origin); \
    for(j=0;j<N;j++) { \
        b[j][j]=s.diag[j]; \
        for(k=s.ptr[j]-origin;k<s.ptr[j+1]-origin;k++) { \
            i=(int)(s.index[k]-origin); \
            CHECK(i>j && i<N && (k==s.ptr[j]-origin || s.index[k]>s.index[k-1])); \
            b[i][j]=s.lower[k];b[j][i]=s.upper[k]; \
        } \
    } \
    CHECK(!memcmp(a,b,sizeof(a))); \
    ok=1; \
done: \
    lis_split_triangular_columns_free_##suffix(&s); \
    if(ok && (s.ptr || s.index || s.nnz))ok=0; \
    return ok; \
}
CHECK_WIDTH(check32,int32_t,LIS_SPLIT_TRIANGULAR_COLUMNS_I32,i32)
CHECK_WIDTH(check64,int64_t,LIS_SPLIT_TRIANGULAR_COLUMNS_I64,i64)

static int check_errors(void)
{
    const int64_t zero=0;
    LIS_SPLIT_TRIANGULAR_COLUMNS_I64 large;
    const int32_t ptr[3]={0,2,3},down[3]={1,0,1},outside[3]={0,2,1},bad[3]={0,4,3};
    const double v[3]={1,2,3};
    LIS_SPLIT_TRIANGULAR_COLUMNS_I32 s;
    int ok=0;
    /* An impossible dimension must be rejected before reading ptr[n]. */
    CHECK(lis_split_triangular_from_columns_i64(INT64_MAX,NULL,&zero,NULL,NULL,0,&large)==LIS_ERR_ILL_ARG && !large.ptr);
    CHECK(lis_split_triangular_from_columns_i32(2,NULL,ptr,down,v,0,&s)==LIS_ERR_ILL_ARG && !s.ptr);
    CHECK(lis_split_triangular_from_columns_i32(2,NULL,ptr,outside,v,0,&s)==LIS_ERR_ILL_ARG);
    CHECK(lis_split_triangular_from_columns_i32(2,NULL,bad,down,v,0,&s)==LIS_ERR_ILL_ARG);
    CHECK(lis_split_triangular_from_columns_i32(2,NULL,ptr,down,v,1,&s)==LIS_ERR_ILL_ARG);
    CHECK(lis_split_triangular_from_columns_i32(0,NULL,ptr,down,v,0,&s)==LIS_ERR_ILL_ARG);
    CHECK(lis_split_triangular_from_columns_i32(2,NULL,ptr,down,v,0,NULL)==LIS_ERR_ILL_ARG);
    ok=1;
done:
    return ok;
}

/* Through the import to a LIS matrix. */
static int check_matrix(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    return 1;
#else
    const int32_t ptr[4]={1,3,6,8},idx[7]={1,3,1,2,2,2,3};
    const double val[7]={4,-1,2,5,1,1,6},want[3]={4+2*2,6*2+1*3,-1+6*3};
    LIS_SPLIT_TRIANGULAR_COLUMNS_I32 s;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t=NULL;
    LIS_MATRIX A=NULL;
    LIS_VECTOR x=NULL,y=NULL;
    int i,ok=0;
    CHECK(!lis_split_triangular_from_columns_i32(3,NULL,ptr,idx,val,1,&s) && s.nnz==3);
    CHECK(!lis_matrix_create_split_triangular_topology_i32(s.n,s.nnz,s.ptr,s.index,1,&t));
    CHECK(!lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,t,s.diag,s.lower,s.upper,&A));
    CHECK(!lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&y));
    for(i=0;i<3;i++)CHECK(!lis_vector_set_value(LIS_INS_VALUE,i,i+1,x));
    CHECK(!lis_matvec(A,x,y));
    for(i=0;i<3;i++) { LIS_SCALAR v;CHECK(!lis_vector_get_value(y,i,&v) && v==want[i]); }
    ok=1;
done:
    if(x)lis_vector_destroy(x);
    if(y)lis_vector_destroy(y);
    if(A)lis_matrix_destroy(A);
    if(t)lis_matrix_split_triangular_topology_destroy(t);
    lis_split_triangular_columns_free_i32(&s);
    return ok;
#endif
}

int main(int argc,char **argv)
{
    int i,ok=1;
    if(lis_initialize(&argc,&argv))return 1;
    for(i=0;i<40;i++) {
        ok=check32(i&1,i>>1&1,i%5*.15) && ok;
        ok=check64(i&1,i>>1&1,i%5*.15) && ok;
    }
    ok=check_matrix() && ok;
    ok=check_errors() && ok;
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
