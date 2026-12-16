#include "fea_contact_block.h"
#include "../../src/precon/lis_csr_validate_real64.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define FCB_CAP 32
#define FCB_BYTES (UINT64_C(256)*1024*1024)
#define FCB_WORK UINT64_C(10000000000)

typedef struct { int i,j; double score; } edge;
static int cmp_edge(const void *pa,const void *pb)
{
    const edge *a=pa,*b=pb;
    if(a->score!=b->score) return a->score>b->score?-1:1;
    if(a->i!=b->i) return a->i<b->i?-1:1;
    return (a->j>b->j)-(a->j<b->j);
}
static int root(int *p,int i)
{
    while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;
}
void fcb_free(fcb_blocks *b)
{
    if(!b)return;
    free(b->offset);free(b->perm);free(b->factor);free(b->scale);
    memset(b,0,sizeof *b);
}
/* Cyclic Jacobi eigensolver on a small real symmetric block. Scale first;
 * failure to converge is explicit, never silently publish a factor. */
static int spectral(double *a,int stride,int m,int mode,int *clipped)
{
    double q[FCB_CAP*FCB_CAP]={0}, w[FCB_CAP], scale=0, top=0;
    int i,j,k,sweep,done=0;
    for(i=0;i<m;i++)for(j=0;j<m;j++){
        if(!isfinite(a[i*stride+j]))return FCB_NUMERIC;
        scale=fmax(scale,fabs(a[i*stride+j]));
    }
    if(!(scale>0))return FCB_NUMERIC;
    for(i=0;i<m;i++){q[i*m+i]=1;for(j=0;j<m;j++)a[i*stride+j]/=scale;}
    for(sweep=0;sweep<80;sweep++){
        double off=0,diag=0;
        for(i=0;i<m;i++){diag=fmax(diag,fabs(a[i*stride+i]));for(j=i+1;j<m;j++)off=fmax(off,fabs(a[i*stride+j]));}
        if(off<=64*DBL_EPSILON*fmax(diag,1.0)){done=1;break;}
        for(i=0;i<m;i++)for(j=i+1;j<m;j++){
            double ap=a[i*stride+i],aq=a[j*stride+j],v=a[i*stride+j],tau,t,c,s;
            if(fabs(v)<=DBL_EPSILON)continue;
            tau=(aq-ap)/(2*v);t=copysign(1.0,tau)/(fabs(tau)+hypot(1.0,tau));
            c=1/hypot(1.0,t);s=t*c;
            for(k=0;k<m;k++)if(k!=i&&k!=j){
                double x=a[k*stride+i],y=a[k*stride+j];
                a[k*stride+i]=a[i*stride+k]=c*x-s*y;
                a[k*stride+j]=a[j*stride+k]=s*x+c*y;
            }
            a[i*stride+i]=ap-t*v;a[j*stride+j]=aq+t*v;
            a[i*stride+j]=a[j*stride+i]=0;
            for(k=0;k<m;k++){
                double x=q[k*m+i],y=q[k*m+j];q[k*m+i]=c*x-s*y;q[k*m+j]=s*x+c*y;
            }
        }
    }
    if(!done)return FCB_NUMERIC;
    for(i=0;i<m;i++)top=fmax(top,mode==FCB_GRAM?a[i*stride+i]:fabs(a[i*stride+i]));
    if(!(top>0)||!isfinite(top))return FCB_NUMERIC;
    for(i=0;i<m;i++){
        double ev=a[i*stride+i],floorv=0.001*top,power=mode==FCB_GRAM?-0.25:-0.5;
        if(mode==FCB_GRAM&&ev< -1e-10*top)return FCB_NUMERIC;
        if(mode==FCB_ABSOLUTE)ev=fabs(ev);
        if(ev<floorv){ev=floorv;(*clipped)++;}
        w[i]=pow(scale,power)*pow(ev,power);
        if(!(w[i]>0)||!isfinite(w[i]))return FCB_NUMERIC;
    }
    for(i=0;i<m;i++)for(j=i;j<m;j++){
        double v=0;for(k=0;k<m;k++)v+=q[i*m+k]*w[k]*q[j*m+k];
        if(!isfinite(v))return FCB_NUMERIC;
        a[i*stride+j]=a[j*stride+i]=v;
    }
    return FCB_OK;
}
int fcb_build(int n,int nnz,const int *ptr,const int *col,const double *val,
              int cap,int mode,fcb_blocks *out)
{
    fcb_blocks b={0};edge *edges=NULL;double *norm=NULL;
    int *p=NULL,*sz=NULL,*gid=NULL,*pos=NULL,*head=NULL,*next=NULL;
    int i,j,k,l,e=0,g,rc=FCB_INVALID;
    uint64_t bytes,work=0;
    if(!out||out->offset||out->perm||out->factor||out->scale||
       cap<1||cap>FCB_CAP||(mode!=FCB_GRAM&&mode!=FCB_ABSOLUTE)||
       !lis_csr_validate_real64(n,nnz,ptr,col,val,LIS_CSR_MAX_ROWS,
           LIS_CSR_MAX_NNZ,LIS_CSR_SYMMETRIC_STORAGE,0))return rc;
    bytes=(uint64_t)n*cap*sizeof(double)+(uint64_t)(nnz/2+1)*sizeof(edge)+
          (uint64_t)n*(8*sizeof(int)+2*sizeof(double))+sizeof(int);
    if(bytes>FCB_BYTES)return FCB_MEMORY;
    b.n=n;b.cap=cap;rc=FCB_MEMORY;
    b.offset=calloc((size_t)n+1,sizeof(int));b.perm=malloc((size_t)n*sizeof(int));
    b.factor=calloc((size_t)n*cap,sizeof(double));b.scale=malloc((size_t)n*sizeof(double));
    norm=calloc((size_t)n,sizeof(double));edges=malloc((size_t)(nnz/2+1)*sizeof(edge));
    p=malloc((size_t)n*sizeof(int));sz=malloc((size_t)n*sizeof(int));gid=malloc((size_t)n*sizeof(int));
    pos=malloc((size_t)n*sizeof(int));head=malloc((size_t)n*sizeof(int));next=malloc((size_t)n*sizeof(int));
    if(!b.offset||!b.perm||!b.factor||!b.scale||!norm||!edges||!p||!sz||!gid||!pos||!head||!next)goto end;
    rc=FCB_NUMERIC;
    for(i=0;i<n;i++)for(k=ptr[i];k<ptr[i+1];k++)norm[col[k]]=hypot(norm[col[k]],val[k]);
    for(i=0;i<n;i++){
        if(!(norm[i]>0)||!isfinite(norm[i]))goto end;
        b.scale[i]=mode==FCB_GRAM?1/sqrt(norm[i]):1;
        if(!isfinite(b.scale[i])||b.scale[i]<=0)goto end;
        p[i]=i;sz[i]=1;gid[i]=-1;head[i]=-1;
    }
    /* The Gram grouping is the normalized coupling used in the contact
     * experiment. AV shares this grouping, rather than assuming DOF fields. */
    for(i=0;i<n;i++)for(k=ptr[i];k<ptr[i+1];k++)if((j=col[k])>i&&val[k]!=0){
        double a=fabs(val[k]);double score=sqrt(a/norm[i])*sqrt(a/norm[j]);
        if(!isfinite(score))goto end;
        edges[e++]=(edge){i,j,score};
    }
    qsort(edges,(size_t)e,sizeof *edges,cmp_edge);
    for(k=0;k<e;k++){
        i=root(p,edges[k].i);j=root(p,edges[k].j);
        if(i==j||sz[i]+sz[j]>cap)continue;
        if(sz[i]<sz[j]){l=i;i=j;j=l;}p[j]=i;sz[i]+=sz[j];
    }
    for(i=0;i<n;i++){
        j=root(p,i);if(gid[j]<0)gid[j]=b.groups++;
        pos[i]=gid[j];b.offset[pos[i]+1]++;
    }
    for(g=0;g<b.groups;g++){b.offset[g+1]+=b.offset[g];head[g]=b.offset[g];}
    for(i=0;i<n;i++){g=pos[i];j=head[g]++;b.perm[j]=i;gid[i]=j;}
    for(g=0;g<b.groups;g++)head[g]=-1;
    if(mode==FCB_GRAM){
        /* Accumulate full-column Gram blocks, including rows outside each
         * block. Per-row lists ensure at most cap partners per nonzero. */
        for(i=0;i<n;i++){
            for(k=ptr[i];k<ptr[i+1];k++){
                j=col[k];g=pos[j];int row=gid[j],a=row-b.offset[g];
                double v=val[k]/norm[j];b.factor[(size_t)row*cap+a]+=v*v;
                for(l=head[g];l>=0;l=next[l-ptr[i]]){
                    int z=col[l],other=gid[z],c=other-b.offset[g];
                    double t=v*(val[l]/norm[z]);
                    b.factor[(size_t)row*cap+c]+=t;b.factor[(size_t)other*cap+a]+=t;
                }
                next[k-ptr[i]]=head[g];head[g]=k;
            }
            for(k=ptr[i];k<ptr[i+1];k++)head[pos[col[k]]]=-1;
        }
    }else{
        for(i=0;i<n;i++)for(k=ptr[i];k<ptr[i+1];k++)if(pos[i]==pos[(j=col[k])])
            b.factor[(size_t)gid[i]*cap+gid[j]-b.offset[pos[i]]]=val[k];
    }
    for(g=0;g<b.groups;g++){
        int m=b.offset[g+1]-b.offset[g];
        /* Conservative cap on dense block eigensolver work estimate. */
        work+=UINT64_C(80)*m*m*m;
        if(work>FCB_WORK){rc=FCB_MEMORY;goto end;}
        rc=spectral(b.factor+(size_t)b.offset[g]*cap,cap,m,mode,&b.clipped);
        if(rc)goto end;
    }
    *out=b;memset(&b,0,sizeof b);rc=FCB_OK;
end:
    free(norm);free(edges);free(p);free(sz);free(gid);free(pos);free(head);free(next);fcb_free(&b);return rc;
}
int fcb_apply(const fcb_blocks *b,int transpose,const double *x,double *y)
{
    int g,i,j;
    if(!b||!b->factor||!x||!y||x==y)return FCB_INVALID;
    for(g=0;g<b->groups;g++){
        int start=b->offset[g],end=b->offset[g+1];
        for(i=start;i<end;i++){
            double v=0;int r=b->perm[i];
            for(j=start;j<end;j++){
                int c=b->perm[j];double z=x[c];if(transpose)z*=b->scale[c];
                v+=b->factor[(size_t)i*b->cap+j-start]*z;
            }
            if(!transpose)v*=b->scale[r];
            if(!isfinite(v))return FCB_NUMERIC;
            y[r]=v;
        }
    }
    return FCB_OK;
}
