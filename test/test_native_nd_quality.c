/* Regression for guarded native ND using the actual LIS ordering kernels.
 * No factor values are allocated. All graph generators are deterministic. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include <inttypes.h>
#include <time.h>
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__LONG)
#include "../src/precon/lis_ilut_min_degree.inc"
#include "../src/precon/lis_ilut_nested_dissection.inc"
#include "../src/precon/lis_ilut_order_select.inc"

typedef struct { int row, col; } Edge;
typedef struct { Edge *edges; size_t len, cap; } Graph;
static uint32_t random_state = 42;
static uint32_t random_step(void)
{
    random_state = random_state*UINT32_C(1664525)+UINT32_C(1013904223);
    return random_state;
}
static int edge_compare(const void *a, const void *b)
{
    const Edge *x=a, *y=b;
    if(x->row!=y->row) return (x->row>y->row)-(x->row<y->row);
    return (x->col>y->col)-(x->col<y->col);
}
static int push(Graph *g, int row, int col)
{
    if(g->len==g->cap) {
        size_t cap=g->cap?g->cap*2:1024;
        Edge *p;
        if(cap<g->cap || cap>SIZE_MAX/sizeof(*p)) return 1;
        p=realloc(g->edges, cap*sizeof(*p));
        if(!p) return 1;
        g->edges=p; g->cap=cap;
    }
    g->edges[g->len++]=(Edge){row,col};
    return 0;
}
static int add(Graph *g, int a, int b)
{
    return push(g,a,b)||(a!=b&&push(g,b,a));
}
static int check_graph(const char *name,int n,int mode,int width,int hubs,int large)
{
    Graph g={0};
    struct LIS_MATRIX_STRUCT matrix={0};
    int *p=NULL,*j=NULL,*perm=NULL,*map=NULL;
    int i,k,u,v,dx,dy,dz,x,y,z,nz=0,groups,rc=1,md_rc,nd_rc,guard_rc;
    size_t pos;
    uint64_t md=0,nd=0,guard=0,best,cap;
    clock_t start;
    double md_s,nd_s,guard_s;
    random_state=42;
    for(i=0;i<n;i++) if(add(&g,i,i)) goto done;
    if(mode==0 || mode==1) {
        for(i=0;i<n;i++) for(k=1;k<=width&&i+k<n;k++)
            if(add(&g,i,i+k)) goto done;
    } else if(mode==2 || mode==3 || mode==7) {
        map=malloc((size_t)n*sizeof(*map));
        if(!map) goto done;
        for(i=0;i<n;i++) map[i]=i;
        if(mode==7) for(i=n-1;i>0;i--) {
            k=(int)(random_step()%(uint32_t)(i+1));
            u=map[i];map[i]=map[k];map[k]=u;
        }
        for(i=1;i<n;i++) if(add(&g,map[i],map[random_step()%(uint32_t)i])) goto done;
        if(mode==3) for(i=0;i<n/10;i++) {
            u=(int)(random_step()%(uint32_t)n);
            v=(int)((random_step()>>8)%(uint32_t)n);
            if(add(&g,u,v)) goto done;
        }
    } else if(mode==6) {
        for(i=0;i<n;i++) {
            for(dx=-1;dx<=1;dx++) for(dy=-1;dy<=1;dy++) for(dz=-1;dz<=1;dz++) {
                x=i%width+dx;y=(i/width)%width+dy;z=i/(width*width)+dz;
                if(x<0||x>=width||y<0||y>=width||z<0||z>=width) continue;
                v=x+width*y+width*width*z;
                if(v>i&&add(&g,i,v)) goto done;
            }
        }
    } else if(mode==8) {
        for(i=0;i<n/2;i++) if(add(&g,i,(i+1)%(n/2))) goto done;
    } else {
        for(i=0;i<n-hubs;i++) {
            if(i%width+1<width && i+1<n-hubs && add(&g,i,i+1)) goto done;
            if((i/width)%width+1<width && i+width<n-hubs && add(&g,i,i+width)) goto done;
            if(mode==5 && i+width*width<n-hubs && add(&g,i,i+width*width)) goto done;
            for(k=0;k<hubs;k++) if((random_step()>>8)%10<4 && add(&g,i,n-hubs+k)) goto done;
        }
    }
    qsort(g.edges,g.len,sizeof(*g.edges),edge_compare);
    if(g.len>INT_MAX) goto done;
    p=calloc((size_t)n+1,sizeof(*p)); j=malloc(g.len*sizeof(*j)); perm=malloc((size_t)n*sizeof(*perm));
    if(!p||!j||!perm) goto done;
    for(pos=0;pos<g.len;pos++) {
        if(pos && !edge_compare(&g.edges[pos],&g.edges[pos-1])) continue;
        p[g.edges[pos].row+1]++; j[nz++]=g.edges[pos].col;
    }
    for(i=0;i<n;i++) p[i+1]+=p[i];
    matrix.n=n; matrix.nnz=nz; matrix.ptr=p; matrix.index=j;
    cap=(uint64_t)nz*20;
    if(cap<(uint64_t)n*4) cap=(uint64_t)n*4;
    if(cap>INT32_MAX) cap=INT32_MAX;
    start=clock(); md_rc=lis_ilut_min_degree(&matrix,perm,UINT64_C(1000000000));
    if(md_rc || native_nd_count(n,p,j,perm,UINT64_MAX,&md)) goto done;
    md_s=(double)(clock()-start)/CLOCKS_PER_SEC;
    start=clock(); nd_rc=native_nd_compressed(n,nz,p,j,perm,NULL,&groups);
    if(nd_rc || native_nd_count(n,p,j,perm,UINT64_MAX,&nd)) goto done;
    nd_s=(double)(clock()-start)/CLOCKS_PER_SEC;
    best=md<nd?md:nd;
    start=clock(); guard_rc=lis_ilut_nd_select(&matrix,perm,cap);
    if(best>cap) { if(guard_rc!=LIS_OUT_OF_MEMORY) goto done; }
    else if(guard_rc || native_nd_count(n,p,j,perm,UINT64_MAX,&guard) || guard>best) goto done;
    guard_s=(double)(clock()-start)/CLOCKS_PER_SEC;
    printf("%s,%d,%d,%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%d,%.6f,%.6f,%.6f\n",name,n,nz,md,nd,guard,cap,(int)guard_rc,md_s,nd_s,guard_s);
    fflush(stdout);
    if(!large) {
        /* Exact cap boundary and one-entry-too-small rejection. */
        uint64_t chosen=guard;
        if(lis_ilut_nd_select(&matrix,perm,chosen) || native_nd_count(n,p,j,perm,chosen,&guard) || guard!=chosen) goto done;
        if(chosen && lis_ilut_nd_select(&matrix,perm,chosen-1)!=LIS_OUT_OF_MEMORY) goto done;
    }
    if(mode==0||mode==2||mode==7) { if(guard!=(uint64_t)nz-(uint64_t)n) goto done; }
    rc=0;
done:
    if(rc) fprintf(stderr,"FAIL ordering quality %s\n",name);
    free(g.edges); free(p); free(j); free(perm); free(map);
    return rc;
}
static int check_asymmetry(void)
{
    struct LIS_MATRIX_STRUCT matrix={0};
    int p[]={0,2,3},j[]={0,1,1},perm[2];
    matrix.n=2;matrix.nnz=3;matrix.ptr=p;matrix.index=j;
    return lis_ilut_min_degree(&matrix,perm,100)!=LIS_ERR_NOT_IMPLEMENTED ||
           lis_ilut_nd_select(&matrix,perm,100)!=LIS_ERR_NOT_IMPLEMENTED;
}
#endif
int main(int argc,char **argv)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__LONG)
    (void)argc; (void)argv; return 0;
#else
    int large=argc==2&&!strcmp(argv[1],"--large");
    int w=large?64:32, cube=large?30:12, dense=large?20:8;
    (void)lis_ilut_md_permute;
    if(sizeof(LIS_INT)!=sizeof(int)||sizeof(LIS_SCALAR)!=8) return 0;
    puts("graph,n,nnz,md_fill,raw_nd_fill,selected_fill,cap,rc,md_cpu_s,nd_cpu_s,selected_cpu_s");
    return check_asymmetry() ||
        check_graph("path",large?20000:1024,0,1,0,large) ||
        check_graph("band",large?64000:1024,1,large?40:12,0,large) ||
        check_graph("tree",large?20000:4096,2,0,0,large) ||
        check_graph("tree_shuffled",large?20000:4096,7,0,0,large) ||
        check_graph("cycle_and_isolates",64,8,0,0,large) ||
        check_graph("near_tree",large?10000:2048,3,0,0,large) ||
        check_graph("grid_hub40",w*w+1,4,w,1,large) ||
        check_graph("grid_two_hubs40",w*w+2,4,w,2,large) ||
        check_graph("grid_3d",cube*cube*cube,5,cube,0,large) ||
        check_graph("grid_3d_27pt",dense*dense*dense,6,dense,0,large);
#endif
}
