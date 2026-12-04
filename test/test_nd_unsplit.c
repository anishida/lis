/* Unbalanced graphs must not eliminate high-degree hubs first. */
#define ND_VERIFY_SPLITS 1
#include "lis_ilut_nested_dissection.inc"
#include <stdio.h>
#include <inttypes.h>
static int test(int n,int hubs,int reverse)
{
    int i,j,nz=0,rc=1,groups;
    int *p=malloc(((size_t)n+1)*sizeof(*p));
    int *a=malloc((size_t)2*hubs*(n-hubs)*sizeof(*a));
    int *perm=malloc((size_t)n*sizeof(*perm));
    uint64_t count=0,expected=(uint64_t)2*hubs*(n-hubs)+(uint64_t)hubs*(hubs-1);
    nd_ctx stats;
    if(!p||!a||!perm)goto done;
    for(i=0;i<n;i++){
        int hub=reverse?i>=n-hubs:i<hubs;
        p[i]=nz;
        for(j=0;j<n;j++)if(hub!=(reverse?j>=n-hubs:j<hubs))a[nz++]=j;
    }
    p[n]=nz;
    if(native_nd_compressed(n,nz,p,a,perm,&stats,&groups))goto done;
    if(native_nd_count(n,p,a,perm,UINT64_MAX,&count))goto done;
    printf("%s n=%d hubs=%d reverse=%d unsplit=%" PRIu64 " count=%" PRIu64 " expected=%" PRIu64 "\n",count==expected?"PASS":"FAIL",n,hubs,reverse,stats.unsplit,count,expected);
    rc=count!=expected;
done:
    free(p);free(a);free(perm);return rc;
}
/* A universal hub destroys the BFS layers of an otherwise sparse grid.
 * Shuffled numbering prevents static input-order tie breaks from hiding
 * the problem. Compare with a known feasible row-major grid order with
 * the hub last, rather than a platform-dependent timing threshold. */
static int test_grid_hub(int w)
{
    const int n=w*w;
    int i,j,k,z=0,u,v,hub=-1,groups,rc=1;
    int *p=malloc(((size_t)n+1)*sizeof(*p));
    int *a=malloc((size_t)6*n*sizeof(*a));
    int *perm=malloc((size_t)n*sizeof(*perm));
    int *map=malloc((size_t)n*sizeof(*map));
    uint32_t rng=42;
    uint64_t count,bound;
    if(!p||!a||!perm||!map)goto done;
    for(i=0;i<n;i++)map[i]=i;
    for(i=n-1;i>0;i--){
        rng=rng*UINT32_C(1664525)+UINT32_C(1013904223);
        j=(int)(rng%(uint32_t)(i+1));k=map[i];map[i]=map[j];map[j]=k;
    }
    for(i=0;i<n;i++){
        u=map[i];p[i]=z;
        if(!u)hub=i;
        else perm[u-1]=i;
        for(j=0;j<n;j++){
            v=map[j];
            if(i!=j&&(!u||!v||abs(u%w-v%w)+abs(u/w-v/w)==1)){
                if(z>=6*n)goto done;
                a[z++]=j;
            }
        }
    }
    p[n]=z;perm[n-1]=hub;
    if(hub<0||native_nd_count(n,p,a,perm,UINT64_MAX,&bound))goto done;
    if(native_nd_compressed(n,z,p,a,perm,NULL,&groups))goto done;
    if(native_nd_count(n,p,a,perm,UINT64_MAX,&count))goto done;
    rc=perm[n-1]!=hub||count>bound;
    printf("%s grid_hub n=%d count=%" PRIu64 " feasible_bound=%" PRIu64 "\n",
           rc?"FAIL":"PASS",n,count,bound);
done:
    free(p);free(a);free(perm);free(map);return rc;
}
int main(void)
{
    int rc=0;
    rc|=test(192,1,0);rc|=test(192,1,1);
    rc|=test(192,2,0);rc|=test(192,2,1);
    rc|=test(4096,1,0);rc|=test(4096,4,0);
    rc|=test_grid_hub(32);rc|=test_grid_hub(64);
    return rc;
}
