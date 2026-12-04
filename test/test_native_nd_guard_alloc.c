/* Portable allocation fault injection for the guarded ordering selector. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <inttypes.h>
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__LONG)
static int fail_at, calls, live, injected;
static int fail_allocation(void)
{
    if(++calls==fail_at) { injected++; return 1; }
    return 0;
}
static void *fault_malloc(size_t n)
{
    void *p;
    if(fail_allocation()) return NULL;
    p=malloc(n);if(p)live++;
    return p;
}
static void *fault_calloc(size_t n,size_t s)
{
    void *p;
    if(fail_allocation()) return NULL;
    p=calloc(n,s);if(p)live++;
    return p;
}
static void *fault_realloc(void *old,size_t n)
{
    int was_null=old==NULL;
    void *p;
    if(fail_allocation()) return NULL;
    p=realloc(old,n);
    if(p&&was_null)live++;
    return p;
}
static void fault_free(void *p)
{
    if(p) { live--; free(p); }
}
#define malloc fault_malloc
#define calloc fault_calloc
#define realloc fault_realloc
#define free fault_free
#include "../src/precon/lis_ilut_min_degree.inc"
#include "../src/precon/lis_ilut_nested_dissection.inc"
#include "../src/precon/lis_ilut_order_select.inc"
#undef malloc
#undef calloc
#undef realloc
#undef free
#define CHECK(q) do { if(!(q)) { fprintf(stderr,"FAIL %d %s (fault=%d live=%d)\n",__LINE__,#q,fail_at,live); return 1; } } while(0)
static int test_guard(int tree)
{
    enum {w=9,n=w*w};
    struct LIS_MATRIX_STRUCT matrix={0};
    int p[n+1],j[n*5],perm[n],i,k,nz=0,baseline,point,rc;
    uint64_t count;
    for(i=0;i<n;i++) {
        p[i]=nz;
        for(k=0;k<n;k++) {
            int edge=i==k;
            if(tree) edge|=(i==k+1||k==i+1);
            else edge|=(i-k==w||k-i==w||(i/w==k/w&&(i-k==1||k-i==1)));
            if(edge) j[nz++]=k;
        }
    }
    p[n]=nz;
    matrix.n=n;matrix.nnz=nz;matrix.ptr=p;matrix.index=j;
    calls=live=fail_at=injected=0;
    CHECK(!lis_ilut_nd_select(&matrix,perm,100000)&&!live);
    baseline=calls;
    CHECK(baseline>0);
    for(point=1;point<=baseline;point++) {
        calls=injected=0;fail_at=point;
        rc=lis_ilut_nd_select(&matrix,perm,100000);
        CHECK(rc==LIS_SUCCESS&&injected==1&&!live);
        fail_at=0;
        CHECK(!native_nd_count(n,p,j,perm,100000,&count)&&!live);
    }
    printf("PASS guarded ordering %s allocation faults=%d (all recover, no live buffers)\n",tree?"forest":"grid",baseline);
    return 0;
}
#endif
int main(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__LONG)
    return 0;
#else
    (void)native_nd_compressed;
    (void)lis_ilut_md_permute;
    if(sizeof(LIS_INT)!=sizeof(int)||sizeof(LIS_SCALAR)!=8) return 0;
    return test_guard(1)||test_guard(0);
#endif
}
