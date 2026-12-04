/* Self-contained graph regression; no LIS or third-party dependency. */
#define ND_VERIFY_SPLITS 1
#include "lis_ilut_nested_dissection.inc"
#include <stdio.h>
#include <inttypes.h>
#define NMAX 192
#define CK(x) do {if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;}}while(0)
static uint32_t rng=42;
static uint32_t step_rng(void){rng=rng*UINT32_C(1664525)+UINT32_C(1013904223);return rng;}
static int check_case(int n,int mode,int *splits,int *compress)
{
    static unsigned char a[NMAX][NMAX],work[NMAX][NMAX];
    int p[NMAX+1],j[NMAX*NMAX],perm[NMAX],again[NMAX],seen[NMAX]={0};
    int i,k,u,v,z=0,groups,g2,neighbors[NMAX],m,t;uint64_t total,ref=0,over;
    nd_ctx stats;
    memset(a,0,sizeof(a));
    for(i=0;i<n;i++)for(k=i+1;k<n;k++){
        int edge=0;
        if(mode==1)edge=k==i+1;
        if(mode==2)edge=k==i+1||(k-i==8);
        if(mode==3)edge=(i/3==k/3||k/3-i/3==1);
        if(mode==4)edge=i/8==k/8;
        if(mode==5)edge=step_rng()%100<8;
        if(mode==6)edge=1;
        if(edge)a[i][k]=a[k][i]=1;
    }
    for(i=0;i<n;i++){
        p[i]=z;
        for(k=0;k<n;k++)if(a[i][k]||(i==k&&mode%2))j[z++]=k;
    }
    p[n]=z;
    CK(!native_nd_compressed(n,z,p,j,perm,&stats,&groups));
    CK(!native_nd_compressed(n,z,p,j,again,NULL,&g2));
    CK(groups==g2&&!memcmp(perm,again,(size_t)n*sizeof(int)));
    if(stats.splits)(*splits)++;
    if(groups<n)(*compress)++;
    for(i=0;i<n;i++){v=perm[i];CK(v>=0&&v<n&&!seen[v]);seen[v]=1;}
    /* Independent explicit clique elimination, not the reach recurrence. */
    memcpy(work,a,sizeof(a));
    for(i=0;i<n;i++){
        v=perm[i];m=0;
        for(k=0;k<n;k++)if(work[v][k])neighbors[m++]=k;
        ref+=2*(uint64_t)m;
        for(k=0;k<m;k++){
            u=neighbors[k];work[v][u]=work[u][v]=0;
            for(t=k+1;t<m;t++)work[u][neighbors[t]]=work[neighbors[t]][u]=1;
        }
    }
    CK(!native_nd_count(n,p,j,perm,ref,&total)&&total==ref);
    if(ref)CK(native_nd_count(n,p,j,perm,ref-1,&over)==1&&over>ref-1);
    return 0;
}
int main(void)
{
    const int ns[]={1,2,31,64,65,96,129,192};int k,m,tests=0,splits=0,compress=0;
    int p[]={0,1,1},j[]={1},perm[]={-7,-7},groups;
    for(k=0;k<(int)(sizeof(ns)/sizeof(ns[0]));k++)for(m=0;m<7;m++){
        CK(!check_case(ns[k],m,&splits,&compress));tests++;
    }
    CK(splits>0&&compress>0);
    CK(native_nd_compressed(2,1,p,j,perm,NULL,&groups)==3&&perm[0]==-7); /* asymmetric */
    j[0]=2;CK(native_nd_compressed(2,1,p,j,perm,NULL,&groups)==2); /* range */
    p[1]=2;CK(native_nd_compressed(2,1,p,j,perm,NULL,&groups)==2); /* offsets */
    CK(native_nd_compressed(0,0,p,j,perm,NULL,&groups)==2);
    {int pp[]={0,2,2},jj[]={0,0};CK(native_nd_compressed(2,2,pp,jj,perm,NULL,&groups)==2);}
    {int pp[]={0,0,0};uint64_t count;int dup[]={0,0};CK(native_nd_count(2,pp,NULL,dup,10,&count)==2);}
    printf("PASS %d graph cases (splits=%d compressed=%d), six invalid-input cases\n",tests,splits,compress);
    return 0;
}
