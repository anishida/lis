/* Copyright (C) 2005 The Scalable Software Infrastructure Project. All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
   3. Neither the name of the project nor the names of its contributors 
      may be used to endorse or promote products derived from this software 
      without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE SCALABLE SOFTWARE INFRASTRUCTURE
   PROJECT BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
   OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
*/

/* Dependency-free experimental nested dissection on canonical symmetric CSR.
 * Permutation is new -> old. All workspace is private to the call.
 * No factor values or fill edges are constructed. */
#ifndef LIS_ILUT_NESTED_DISSECTION_INC
#define LIS_ILUT_NESTED_DISSECTION_INC
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

typedef struct {
    const int *p,*j,*weight;
    int *v,*pos,*queue,*dist,*end,*hist,*side,*best;
    uint64_t splits,components,leaves,unsplit;
    int maxdepth,invalid;
} nd_ctx;

static int nd_bfs(nd_ctx *c,int lo,int hi,int root)
{
    int i,k,u,v,head=0,tail=1;
    for(i=lo;i<hi;i++)c->dist[c->v[i]]=-1;
    c->queue[0]=root;c->dist[root]=0;
    while(head<tail){
        u=c->queue[head++];
        for(k=c->p[u];k<c->p[u+1];k++){
            v=c->j[k];i=c->pos[v];
            if(i>=lo&&i<hi&&c->dist[v]<0){
                c->dist[v]=c->dist[u]+1;c->queue[tail++]=v;
            }
        }
    }
    return tail;
}

/* Small leaf: exact induced fill updates, weighted degree plus a static
 * ancestor-boundary penalty. This is a heuristic, not global exact MD. */
static void nd_leaf(nd_ctx *c,int lo,int hi)
{
    const int n=hi-lo;
    uint64_t edges[64]={0};
    uint64_t alive=n==64?UINT64_MAX:(UINT64_C(1)<<n)-1;
    int order[64],boundary[64]={0};
    int i,k,v,best,degree,best_degree,q,z;

    for(i=0;i<n;i++) {
        for(k=c->p[c->v[lo+i]];k<c->p[c->v[lo+i]+1];k++) {
            v=c->pos[c->j[k]]-lo;
            if(v>=0&&v<n&&v!=i)
                edges[i]|=UINT64_C(1)<<v;
            else if(v<0||v>=n)
                boundary[i]+=c->weight?c->weight[c->j[k]]:1;
        }
    }
    for(q=0;q<n;q++) {
        best=-1;
        best_degree=INT_MAX;
        for(i=0;i<n;i++) {
            uint64_t neighbors;
            if(!(alive&(UINT64_C(1)<<i))) continue;
            neighbors=edges[i]&alive;
            degree=0;
            /* Scan the mask once, rather than searching from bit zero
             * separately for each set bit. The leaf has at most 64 groups. */
            for(z=0;neighbors;z++,neighbors>>=1)
                if(neighbors&1)
                    degree+=c->weight?c->weight[c->v[lo+z]]:1;
            if(c->weight) degree+=c->weight[c->v[lo+i]]-1;
            degree+=boundary[i];
            if(degree<best_degree) {
                best_degree=degree;
                best=i;
            }
        }
        order[q]=c->v[lo+best];
        alive&=~(UINT64_C(1)<<best);
        for(i=0;i<n;i++) {
            if(edges[best]&alive&(UINT64_C(1)<<i))
                edges[i]|=(edges[best]&alive)&~(UINT64_C(1)<<i);
        }
    }
    for(i=0;i<n;i++) {
        c->v[lo+i]=order[i];
        c->pos[order[i]]=lo+i;
    }
    c->leaves++;
}

/* An unsplittable component may contain a high-degree hub (e.g. a
 * star). Keeping input order there can create quadratic fill. Order by
 * static weighted degree, including the ancestor boundary, with a
 * deterministic vertex-ID tie break. Reuse the call's existing arrays
 * for a bottom-up merge sort; no extra allocation or fill graph. */
static void nd_unsplit_degree(nd_ctx *c,int lo,int hi)
{
    size_t n=(size_t)(hi-lo),width,start,mid,end,a,b,k;
    int i,j,v,u,d;
    for(i=lo;i<hi;i++){
        v=c->v[i];d=c->weight?c->weight[v]-1:0;
        for(j=c->p[v];j<c->p[v+1];j++){
            u=c->j[j];if(u!=v)d+=c->weight?c->weight[u]:1;
        }
        c->hist[v]=d;
    }
    for(width=1;width<n;width*=2){
        for(start=0;start<n;start+=2*width){
            mid=start+width<n?start+width:n;
            end=mid+width<n?mid+width:n;
            a=start;b=mid;
            for(k=start;k<end;k++){
                if(a==mid)c->queue[k]=c->v[lo+b++];
                else if(b==end)c->queue[k]=c->v[lo+a++];
                else {
                    v=c->v[lo+a];u=c->v[lo+b];
                    if(c->hist[v]<c->hist[u]||(c->hist[v]==c->hist[u]&&v<u)){
                        c->queue[k]=v;a++;
                    } else {c->queue[k]=u;b++;}
                }
            }
        }
        memcpy(c->v+lo,c->queue,n*sizeof(int));
    }
    for(i=lo;i<hi;i++)c->pos[c->v[i]]=i;
}

static void nd_rec(nd_ctx *c,int lo,int hi,int depth)
{
    int i,k,u,v,n=hi-lo,tail=0,head,first,ncomp=0,root,trial,diam,s,left,right,sep,counts[3],w[3],next;
    int bestcut=-1,trialcut,totalweight=0,weights[3];uint64_t score,bscore=UINT64_MAX,trialscore;
    if(depth>c->maxdepth)c->maxdepth=depth;
    if(n<=64){nd_leaf(c,lo,hi);return;}
    /* Extract all connected components in a single traversal. Component
     * boundaries are indexed by their first position, so child calls
     * cannot overwrite a sibling's boundary. */
    for(i=lo;i<hi;i++)c->dist[c->v[i]]=-1;
    for(i=lo;i<hi;i++)if(c->dist[c->v[i]]<0){
        first=head=tail;u=c->v[i];c->queue[tail++]=u;c->dist[u]=0;
        while(head<tail){
            u=c->queue[head++];
            for(k=c->p[u];k<c->p[u+1];k++){
                v=c->j[k];s=c->pos[v];
                if(s>=lo&&s<hi&&c->dist[v]<0){c->dist[v]=0;c->queue[tail++]=v;}
            }
        }
        c->end[lo+first]=lo+tail;ncomp++;
    }
    if(ncomp>1){
        c->components+=ncomp;
        for(i=0;i<n;i++){v=c->queue[i];c->v[lo+i]=v;c->pos[v]=lo+i;}
        for(i=lo;i<hi&&!c->invalid;i=next){next=c->end[i];nd_rec(c,i,next,depth+1);}
        return;
    }
    /* Twelve deterministic BFS sweeps. Prefer small separators and balanced
     * children; both children must contain at least one fifth of vertices. */
    for(i=lo;i<hi;i++)totalweight+=c->weight?c->weight[c->v[i]]:1;
    root=c->v[lo];
    for(i=lo+1;i<hi;i++)if(c->p[c->v[i]+1]-c->p[c->v[i]]<c->p[root+1]-c->p[root])root=c->v[i];
    for(trial=0;trial<12;trial++){
        tail=nd_bfs(c,lo,hi,root);
        if(tail!=n)break; /* unreachable on a connected validated graph */
        diam=c->dist[c->queue[n-1]];
        memset(c->hist,0,(size_t)(diam+1)*sizeof(int));
        for(i=lo;i<hi;i++)c->hist[c->dist[c->v[i]]]+=c->weight?c->weight[c->v[i]]:1;
        left=0;trialcut=-1;trialscore=bscore;
        for(s=0;s<=diam;s++){
            sep=c->hist[s];right=totalweight-left-sep;
            if(left>0&&right>0&&left>=totalweight/5&&right>=totalweight/5){
                score=(uint64_t)sep*8+(uint64_t)(left>right?left-right:right-left);
                if(score<trialscore){trialscore=score;trialcut=s;}
            }
            left+=sep;
        }
        if(trialcut>=0){
            bscore=trialscore;bestcut=trialcut;
            for(i=lo;i<hi;i++){v=c->v[i];c->best[v]=c->dist[v]<trialcut?0:c->dist[v]>trialcut?1:2;}
        }
        if(trial%3==2)root=c->v[lo+(int)(((uint64_t)(trial+1)*UINT64_C(2654435761)+(uint64_t)n*17)%n)];
        else root=c->queue[n-1];
    }
    if(bestcut<0){
        /* A few nearly universal vertices can destroy BFS distances in a
         * sparse graph. Defer them as a one-sided separator, then retry
         * the remainder. Limit the recursion depth and never peel a large
         * fraction of a component. Otherwise use static degree order. */
        int hubs=0,inner_degree;
        if(depth<32){
            for(i=lo;i<hi;i++){
                u=c->v[i];inner_degree=0;
                for(k=c->p[u];k<c->p[u+1];k++){
                    v=c->j[k];s=c->pos[v];
                    if(v!=u&&s>=lo&&s<hi)inner_degree++;
                }
                c->side[u]=inner_degree>=n/2;
                hubs+=c->side[u];
            }
        }
        if(hubs>0&&hubs<=n/8){
            w[0]=0;w[1]=n-hubs;
            for(i=lo;i<hi;i++){v=c->v[i];c->queue[w[c->side[v]]++]=v;}
            for(i=0;i<n;i++){v=c->queue[i];c->v[lo+i]=v;c->pos[v]=lo+i;}
            nd_unsplit_degree(c,hi-hubs,hi);
            nd_rec(c,lo,hi-hubs,depth+1);
            c->unsplit++;
            return;
        }
        nd_unsplit_degree(c,lo,hi);c->unsplit++;return;
    }
    counts[0]=counts[1]=counts[2]=0;weights[0]=weights[1]=weights[2]=0;
    for(i=lo;i<hi;i++){v=c->v[i];c->side[v]=c->best[v];counts[c->side[v]]++;weights[c->side[v]]+=c->weight?c->weight[v]:1;}
    /* Remove redundant separator vertices without creating a cross edge.
     * Keep each side at most 80% of the original component. */
    for(i=lo;i<hi;i++){
        u=c->v[i];if(c->side[u]!=2)continue;
        left=right=0;
        for(k=c->p[u];k<c->p[u+1];k++){
            v=c->j[k];s=c->pos[v];if(s<lo||s>=hi)continue;
            if(c->side[v]==0)left=1;
            if(c->side[v]==1)right=1;
        }
        if(!left&&!right)s=weights[0]<=weights[1]?0:1;
        else if(!left)s=1;else if(!right)s=0;else continue;
        if(weights[s]+(c->weight?c->weight[u]:1)<=(int)((int64_t)totalweight*4/5)){c->side[u]=s;counts[s]++;counts[2]--;weights[s]+=c->weight?c->weight[u]:1;}
    }
#ifdef ND_VERIFY_SPLITS
    /* Test-only proof check before the shared side array is reused. */
    if(counts[0]<=0||counts[1]<=0||counts[2]<=0)c->invalid=1;
    for(i=lo;i<hi;i++){
        u=c->v[i];if(c->side[u]==2)continue;
        for(k=c->p[u];k<c->p[u+1];k++){
            v=c->j[k];s=c->pos[v];
            if(s>=lo&&s<hi&&c->side[v]!=2&&c->side[v]!=c->side[u])c->invalid=1;
        }
    }
    if(c->invalid)return;
#endif
    w[0]=0;w[1]=counts[0];w[2]=counts[0]+counts[1];
    for(i=lo;i<hi;i++){v=c->v[i];c->queue[w[c->side[v]]++]=v;}
    for(i=0;i<n;i++){v=c->queue[i];c->v[lo+i]=v;c->pos[v]=lo+i;}
    c->splits++;
    nd_rec(c,lo,lo+counts[0],depth+1);
    if(!c->invalid)nd_rec(c,lo+counts[0],lo+counts[0]+counts[1],depth+1);
    /* Separator vertices are already at the end of the range. */
}

/* Return 0 success, 1 allocation error, 2 malformed graph,
 * 3 structurally nonsymmetric graph (unsupported). */
static int nd_validate(int n,int nz,const int *p,const int *j)
{
    int i,k,v,l,r,m;
    if(sizeof(int)!=4||n<=0||n>=INT_MAX||nz<0||!p||(!j&&nz)||p[0]||p[n]!=nz)return 2;
    for(i=0;i<n;i++){
        if(p[i]<0||p[i+1]<p[i]||p[i+1]>nz)return 2;
        for(k=p[i];k<p[i+1];k++)if(j[k]<0||j[k]>=n||(k>p[i]&&j[k-1]>=j[k]))return 2;
    }
    for(i=0;i<n;i++)for(k=p[i];k<p[i+1];k++){
        v=j[k];l=p[v];r=p[v+1];while(l<r){m=l+(r-l)/2;if(j[m]<i)l=m+1;else r=m;}
        if(l==p[v+1]||j[l]!=i)return 3;
    }
    return 0;
}
static int native_nd_weighted(int n,int nz,const int *p,const int *j,const int *weights,int *perm,nd_ctx *stats)
{
    nd_ctx c={0};int i,rc=1;int *work=NULL;uint64_t sum=0;
    if(!perm)return 2;
    rc=nd_validate(n,nz,p,j);
    if(rc)return rc;
    rc=1;
    if(weights)for(i=0;i<n;i++){if(weights[i]<=0)return 2;sum+=(uint64_t)weights[i];if(sum>=INT_MAX)return 2;}
    if((size_t)n>SIZE_MAX/sizeof(int)/7)return 1;
    work=malloc((size_t)n*7*sizeof(int));if(!work)return 1;
    c.p=p;c.j=j;c.weight=weights;c.v=perm;c.pos=work;c.queue=work+n;c.dist=work+2*(size_t)n;
    c.end=work+3*(size_t)n;c.hist=work+4*(size_t)n;c.side=work+5*(size_t)n;c.best=work+6*(size_t)n;
    for(i=0;i<n;i++)perm[i]=c.pos[i]=i;
    nd_rec(&c,0,n,0);rc=c.invalid?2:0;
    if(stats){memset(stats,0,sizeof(*stats));stats->splits=c.splits;stats->components=c.components;stats->leaves=c.leaves;stats->unsplit=c.unsplit;stats->maxdepth=c.maxdepth;}
    free(work);return rc;
}
/* Twin compression: adjacent vertices with identical closed neighborhoods
 * are grouped without altering the graph. Every match is verified exactly;
 * the hash is only a candidate filter. */
typedef struct { uint64_t hash; int v; } nd_sig;
static uint64_t nd_hash(uint64_t x){
    x+=UINT64_C(0x9e3779b97f4a7c15);x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);return x^(x>>31);
}
static int nd_sig_cmp(const void *a,const void *b){
    const nd_sig *x=a,*y=b;
    if(x->hash!=y->hash)return x->hash<y->hash?-1:1;
    return (x->v>y->v)-(x->v<y->v);
}
static int nd_int_cmp(const void *a,const void *b){int x=*(const int*)a,y=*(const int*)b;return (x>y)-(x<y);}
static int nd_twins(int a,int b,const int *p,const int *j){
    int i=p[a],k=p[b],x,y;
    for(;;){
        while(i<p[a+1]&&(j[i]==a||j[i]==b))i++;
        while(k<p[b+1]&&(j[k]==a||j[k]==b))k++;
        if(i==p[a+1]||k==p[b+1])return i==p[a+1]&&k==p[b+1];
        x=j[i++];y=j[k++];if(x!=y)return 0;
    }
}
/* Validate before using the graph. The quotient is
 * sorted and duplicate-free, and each true twin class is a clique. */
static int native_nd_compressed_impl(int n,int nz,const int *p,const int *j,int *perm,nd_ctx *stats,int *groups,int validated){
    nd_sig *sig=NULL;int *rep=NULL,*map=NULL,*weight=NULL,*qp=NULL,*qj=NULL,*qperm=NULL,*mark=NULL,*heads=NULL,*next=NULL;
    int i,k,v,r,g=0,nq=0,rc=1,last=-1,found,lo,hi,mid,z,out=0;
    size_t qcap=0;
    if(!perm||!groups)return 2;
    if(!validated) {
        rc=nd_validate(n,nz,p,j);
        if(rc)return rc;
        rc=1;
    }
    if((size_t)n>SIZE_MAX/sizeof(*sig)||(size_t)nz>SIZE_MAX/sizeof(int))return 1;
    sig=malloc((size_t)n*sizeof(*sig));rep=malloc((size_t)n*sizeof(int));map=malloc((size_t)n*sizeof(int));weight=calloc((size_t)n,sizeof(int));
    if(!sig||!rep||!map||!weight)goto done;
    for(i=0;i<n;i++){
        uint64_t h=nd_hash((uint64_t)i);
        for(k=p[i];k<p[i+1];k++)if(j[k]!=i)h+=nd_hash((uint64_t)j[k]);
        sig[i].v=i;sig[i].hash=h;rep[i]=i;
    }
    qsort(sig,(size_t)n,sizeof(*sig),nd_sig_cmp);
    for(i=0;i<n;i++){
        v=sig[i].v;
        if(i==0||sig[i].hash!=sig[i-1].hash){last=v;continue;}
        r=last;found=0;lo=p[v];hi=p[v+1];
        while(lo<hi){mid=lo+(hi-lo)/2;if(j[mid]<r)lo=mid+1;else hi=mid;}
        found=lo<p[v+1]&&j[lo]==r;
        if(found&&nd_twins(v,r,p,j))rep[v]=r;else last=v;
    }
    for(i=0;i<n;i++)if(rep[i]==i)map[i]=g++;
    for(i=0;i<n;i++){map[i]=map[rep[i]];weight[map[i]]++;}
    *groups=g;
    if(g==n){rc=native_nd_weighted(n,nz,p,j,NULL,perm,stats);goto done;}
    for(i=0;i<n;i++)if(rep[i]==i)qcap+=(size_t)(p[i+1]-p[i]);
    qp=malloc(((size_t)g+1)*sizeof(int));qj=malloc((qcap?qcap:1)*sizeof(int));qperm=malloc((size_t)g*sizeof(int));mark=malloc((size_t)g*sizeof(int));heads=malloc((size_t)g*sizeof(int));next=malloc((size_t)n*sizeof(int));
    if(!qp||!qj||!qperm||!mark||!heads||!next)goto done;
    for(i=0;i<g;i++){mark[i]=-1;heads[i]=-1;}
    for(i=n;i-->0;){next[i]=heads[map[i]];heads[map[i]]=i;}
    qp[0]=0;
    for(i=0;i<g;i++){
        v=heads[i];mark[i]=i;
        for(k=p[v];k<p[v+1];k++){z=map[j[k]];if(mark[z]!=i){if((size_t)nq>=qcap){rc=2;goto done;}mark[z]=i;qj[nq++]=z;}}
        qsort(qj+qp[i],(size_t)(nq-qp[i]),sizeof(int),nd_int_cmp);qp[i+1]=nq;
    }
    rc=native_nd_weighted(g,nq,qp,qj,weight,qperm,stats);if(rc)goto done;
    for(i=0;i<g;i++)for(v=heads[qperm[i]];v>=0;v=next[v])perm[out++]=v;
    rc=out==n?0:2;
done:
    free(sig);free(rep);free(map);free(weight);free(qp);free(qj);free(qperm);free(mark);free(heads);free(next);return rc;
}
static inline int native_nd_compressed(int n,int nz,const int *p,const int *j,
        int *perm,nd_ctx *stats,int *groups)
{
    return native_nd_compressed_impl(n,nz,p,j,perm,stats,groups,0);
}

/* Count both factor off-diagonals for a valid symmetric graph and
 * new-to-old permutation, stopping before the caller's entry cap.
 * No factor row storage is allocated. Return 1 on cap/OOM, 2 on invalid
 * permutation. This uses the elimination-tree reach recurrence. */
static int native_nd_count(int n,const int *p,const int *j,const int *perm,
                           uint64_t cap,uint64_t *total)
{
    int *work=NULL,*inv,*parent,*mark,i,v,k,rc=1;
    uint64_t lower=0;
    if(!total||n<=0||!p||!perm)return 2;
    *total=0;
    if((size_t)n>SIZE_MAX/sizeof(int)/3)return 1;
    work=malloc((size_t)n*3*sizeof(int));if(!work)return 1;
    inv=work;parent=work+n;mark=work+2*(size_t)n;
    for(i=0;i<n;i++)inv[i]=parent[i]=mark[i]=-1;
    for(i=0;i<n;i++){
        v=perm[i];if(v<0||v>=n||inv[v]>=0){rc=2;goto done;}inv[v]=i;
    }
    for(i=0;i<n;i++){
        mark[i]=i;
        for(k=p[perm[i]];k<p[perm[i]+1];k++){
            v=inv[j[k]];if(v>=i)continue;
            while(mark[v]!=i){
                mark[v]=i;lower++;
                if(lower>cap/2)goto done;
                if(parent[v]<0)parent[v]=i;
                v=parent[v];
            }
        }
    }
    rc=0;
done:
    *total=2*lower;free(work);return rc;
}
#endif
