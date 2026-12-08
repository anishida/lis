/* Portable allocation fault injection for the private ordering implementation. */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
static int fail_at,calls,live,injected;
static void *fault_malloc(size_t n)
{
    void *p;
    if(++calls==fail_at){injected++;return NULL;}
    p=malloc(n);if(p)live++;return p;
}
static void *fault_calloc(size_t n,size_t s)
{
    void *p;
    if(++calls==fail_at){injected++;return NULL;}
    p=calloc(n,s);if(p)live++;return p;
}
static void fault_free(void *p){if(p){live--;free(p);}}
#define malloc fault_malloc
#define calloc fault_calloc
#define free fault_free
#include "lis_ilut_nested_dissection.inc"
#undef malloc
#undef calloc
#undef free
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);return 1;}}while(0)
static int run_case(int twins)
{
    enum {n=192};
    int p[n+1],j[n*12],perm[n],i,k,nz=0,groups,baseline,nderr;
    uint64_t count;
    for(i=0;i<n;i++){
        p[i]=nz;
        for(k=0;k<n;k++)if(i==k||(twins?(abs(i/3-k/3)<=1):abs(i-k)==1))j[nz++]=k;
    }
    p[n]=nz;
    calls=live=fail_at=injected=0;
    CK(!native_nd_compressed(n,nz,p,j,perm,NULL,&groups)&&!live);
    CK(twins?groups<n:groups==n);
    baseline=calls;
    CK(baseline>0);
    for(i=1;i<=baseline;i++){
        calls=injected=0;fail_at=i;
        nderr=native_nd_compressed(n,nz,p,j,perm,NULL,&groups);
        CK(nderr==1&&injected==1&&!live);
    }
    calls=injected=fail_at=0;
    CK(!native_nd_compressed(n,nz,p,j,perm,NULL,&groups)&&!live);
    calls=injected=0;fail_at=1;
    CK(native_nd_count(n,p,j,perm,UINT64_MAX,&count)==1&&injected==1&&!live);
    calls=injected=fail_at=0;
    CK(!native_nd_count(n,p,j,perm,UINT64_MAX,&count)&&!live&&count>0);
    printf("PASS ND allocation faults groups=%d ordering=%d preflight=1\n",groups,baseline);
    return 0;
}
int main(void){return run_case(0)||run_case(1);}
