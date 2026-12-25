#include "fea_signed_reduce.h"
#include "../../src/precon/lis_csr_validate_real64.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {int n,cap;int *j;double *a;} row;
typedef struct {int i,j;double a,b,c;} pivot;
struct fsr_factor {int n,nc,np,ne,n2,*map;row *r;pivot *pv;uint64_t work,stored,capacity,caplimit;};
void fsr_csr_free(fsr_csr *s){if(s){free(s->p);free(s->j);free(s->a);memset(s,0,sizeof *s);}}
void fsr_free(fsr_factor *f){if(!f)return;if(f->r)for(int i=0;i<f->n;i++){free(f->r[i].j);free(f->r[i].a);}free(f->r);free(f->map);free(f->pv);free(f);}
static int pos(const int *j,int n,int v){int l=0,h=n;while(l<h){int m=l+(h-l)/2;if(j[m]<v)l=m+1;else h=m;}return l;}
static double get(const row *r,int j){int k=pos(r->j,r->n,j);return k<r->n&&r->j[k]==j?r->a[k]:0;}
static int reserve(fsr_factor *f,row *r,int n){
    if(n<=r->cap)return 0;
    int cap=r->cap+r->cap/2+8;if(cap<n)cap=n;
    /* Include old allocation until replacement is complete. */
    if(f->capacity+(uint64_t)cap>f->caplimit)return 1;
    int *j=malloc((size_t)cap*sizeof *j);double *a=malloc((size_t)cap*sizeof *a);
    if(!j||!a){free(j);free(a);return 1;}
    if(r->n){memcpy(j,r->j,(size_t)r->n*sizeof *j);memcpy(a,r->a,(size_t)r->n*sizeof *a);}
    free(r->j);free(r->a);f->capacity+=(uint64_t)(cap-r->cap);r->j=j;r->a=a;r->cap=cap;return 0;
}
static int set(fsr_factor *f,int i,int j,double a){
    row *r=&f->r[i];int k=pos(r->j,r->n,j),has=k<r->n&&r->j[k]==j;
    if(!isfinite(a))return 1;
    if(has){if(a!=0||i==j)r->a[k]=a;else{memmove(r->j+k,r->j+k+1,(size_t)(r->n-k-1)*sizeof(int));memmove(r->a+k,r->a+k+1,(size_t)(r->n-k-1)*sizeof(double));r->n--;f->stored--;}return 0;}
    if(a==0&&i!=j)return 0;
    if(reserve(f,r,r->n+1))return 1;
    memmove(r->j+k+1,r->j+k,(size_t)(r->n-k)*sizeof(int));memmove(r->a+k+1,r->a+k,(size_t)(r->n-k)*sizeof(double));r->j[k]=j;r->a[k]=a;r->n++;f->stored++;return 0;
}
static double off(const row *r,int i){double a=0;for(int k=0;k<r->n;k++)if(r->j[k]!=i)a+=fabs(r->a[k]);return a;}
int fsr_build(int n,int nz,const int *p,const int *j,const double *a,fsr_factor **out,fsr_csr *s){
    if(!out||*out||!s||s->p||s->j||s->a||!lis_csr_validate_real64(n,nz,p,j,a,LIS_CSR_MAX_ROWS,
        LIS_CSR_MAX_NNZ,LIS_CSR_SYMMETRIC_VALUES,0))return 1;
    fsr_factor *f=calloc(1,sizeof *f);fsr_csr t={0};int *order=NULL;
    if(!f)return 2;
    f->n=n;f->caplimit=4*(uint64_t)nz+16*(uint64_t)n;
    /* Hard ceiling for row-array payload; does not include LIS hierarchy. */
    if(f->caplimit>UINT64_C(16000000))f->caplimit=UINT64_C(16000000);
    f->r=calloc((size_t)n,sizeof *f->r);f->map=calloc((size_t)n,sizeof *f->map);f->pv=malloc((size_t)n*sizeof *f->pv);order=malloc((size_t)n*sizeof *order);
    if(!f->r||!f->map||!f->pv||!order)goto fail;
    for(int i=0;i<n;i++){
        row *r=&f->r[i];if(reserve(f,r,p[i+1]-p[i]+1))goto fail;
        for(int k=p[i];k<p[i+1];k++)if(a[k]!=0||j[k]==i){r->j[r->n]=j[k];r->a[r->n++]=a[k];}
        f->stored+=(uint64_t)r->n;if(set(f,i,i,get(r,i)))goto fail;
    }
    const int target=(int)(.65*n);const uint64_t workcap=8*(uint64_t)nz,fillcap=2*((uint64_t)nz+n);
    for(int sweep=0;sweep<4&&f->ne<target;sweep++){
        int count[130]={0},at[130],total=0,before=f->ne;
        for(int i=0;i<n;i++)if(f->map[i]>=0){int k=f->r[i].n;count[k<129?k:129]++;}
        for(int k=0;k<130;k++){at[k]=total;total+=count[k];}
        for(int i=0;i<n;i++)if(f->map[i]>=0){int k=f->r[i].n;order[at[k<129?k:129]++]=i;}
        for(int k=0;k<total&&f->ne<target;k++){
            int i=order[k],h=-1;if(f->map[i]<0)continue;row *ri=&f->r[i];if(ri->n>64)continue;
            double di=get(ri,i),oi=off(ri,i),amp=INFINITY,aa=0,bb=0,cc=0;
            if(fabs(di)>=1e-10*fmax(1.,oi)){aa=1/di;amp=oi/fabs(di);}
            if(f->ne+2<=target)for(int z=0;z<ri->n;z++){
                int v=ri->j[z];if(v==i||f->map[v]<0||f->r[v].n>64)continue;
                double e=ri->a[z],dj=get(&f->r[v],v),sc=fmax(fabs(e),fmax(fabs(di),fabs(dj)));
                if(sc==0||fabs(e)<.5*fmax(fabs(di),fabs(dj)))continue;
                double x=di/sc,y=e/sc,w=dj/sc,det=x*w-y*y;if(det>=-1e-8)continue;
                double a1=(w/det)/sc,b1=(-y/det)/sc,c1=(x/det)/sc;
                double ei=fmax(0.,oi-fabs(e)),ej=fmax(0.,off(&f->r[v],v)-fabs(e));
                double risk=fmax(fabs(a1)*ei+fabs(b1)*ej,fabs(b1)*ei+fabs(c1)*ej);
                if(isfinite(a1)&&isfinite(b1)&&isfinite(c1)&&risk<amp){aa=a1;bb=b1;cc=c1;amp=risk;h=v;}
            }
            if(!isfinite(aa)||!isfinite(amp)||amp>16)continue;
            row *rh=h>=0?&f->r[h]:NULL;int nb[128],nn=0,ii=0,jj=0;double u[128],v[128];
            while(ii<ri->n||(rh&&jj<rh->n)){
                int q=ii<ri->n?ri->j[ii]:INT_MAX;if(rh&&jj<rh->n&&rh->j[jj]<q)q=rh->j[jj];
                double x=0,y=0;if(ii<ri->n&&ri->j[ii]==q)x=ri->a[ii++];if(rh&&jj<rh->n&&rh->j[jj]==q)y=rh->a[jj++];
                if(q==i||q==h)continue;
                if(nn>=128||f->map[q]<0)goto fail;
                nb[nn]=q;u[nn]=x;v[nn++]=y;
            }
            uint64_t cost=(uint64_t)nn*nn;
            if(f->work+cost>workcap||f->stored+cost>fillcap)continue;
            for(int q=0;q<nn;q++){
                double a1=aa*u[q]+bb*v[q],b1=bb*u[q]+cc*v[q];
                for(int l=q;l<nn;l++){
                    int x=nb[q],y=nb[l];double val=get(&f->r[x],y)-a1*u[l]-b1*v[l];
                    if(set(f,x,y,val)||(x!=y&&set(f,y,x,val)))goto fail;
                }
            }
            for(int q=0;q<nn;q++)if(set(f,nb[q],i,0)||(h>=0&&set(f,nb[q],h,0)))goto fail;
            /* Retain pivot rows for forward/back substitution. */
            f->pv[f->np++]=(pivot){i,h,aa,bb,cc};f->map[i]=-1;f->ne++;
            if(h>=0){f->map[h]=-1;f->ne++;f->n2++;}f->work+=cost;
        }
        if(f->ne==before)break;
    }
    f->nc=n-f->ne;int z=0;uint64_t count=0;
    for(int i=0;i<n;i++)if(f->map[i]>=0){f->map[i]=z++;count+=(uint64_t)f->r[i].n;}
    if(count==0||count>INT_MAX)goto fail;
    t.n=f->nc;t.nnz=(int)count;t.p=malloc(((size_t)t.n+1)*sizeof *t.p);t.j=malloc((size_t)t.nnz*sizeof *t.j);t.a=malloc((size_t)t.nnz*sizeof *t.a);
    if(!t.p||!t.j||!t.a)goto fail;
    z=0;for(int i=0;i<n;i++)if(f->map[i]>=0){row *r=&f->r[i];t.p[f->map[i]]=z;
        for(int k=0;k<r->n;k++){if(f->map[r->j[k]]<0||z>=t.nnz)goto fail;t.j[z]=f->map[r->j[k]];t.a[z++]=r->a[k];}
        free(r->j);free(r->a);memset(r,0,sizeof *r);
    }
    t.p[t.n]=z;if(z!=t.nnz)goto fail;
    free(order);*s=t;*out=f;return 0;
fail:free(order);fsr_csr_free(&t);fsr_free(f);return 2;
}
int fsr_retained(const fsr_factor *f,int i){return f&&i>=0&&i<f->n?f->map[i]:-1;}
int fsr_pairs(const fsr_factor *f){return f?f->n2:0;}
int fsr_reduce(const fsr_factor *f,const double *b,double *work,double *r){
    if(!f||!b||!work||!r||b==work||work==r||b==r)return 1;
    for(int i=0;i<f->n;i++){if(!isfinite(b[i]))return 1;work[i]=b[i];}
    for(int k=0;k<f->np;k++){
        pivot p=f->pv[k];double a=work[p.i],b1=p.j>=0?work[p.j]:0,u=p.a*a+p.b*b1,v=p.b*a+p.c*b1;
        if(!isfinite(u)||!isfinite(v))return 1;
        const row *q=&f->r[p.i];for(int t=0;t<q->n;t++)if(q->j[t]!=p.i&&q->j[t]!=p.j)work[q->j[t]]-=q->a[t]*u;
        if(p.j>=0){q=&f->r[p.j];for(int t=0;t<q->n;t++)if(q->j[t]!=p.i&&q->j[t]!=p.j)work[q->j[t]]-=q->a[t]*v;}
    }
    for(int i=0;i<f->n;i++)if(!isfinite(work[i]))return 1;
    for(int i=0;i<f->n;i++)if(f->map[i]>=0)r[f->map[i]]=work[i];
    return 0;
}
int fsr_lift(const fsr_factor *f,const double *work,const double *xc,double *x){
    if(!f||!work||!xc||!x||work==xc||work==x||xc==x)return 1;
    for(int i=0;i<f->n;i++)if(f->map[i]>=0)x[i]=xc[f->map[i]];
    for(int k=f->np-1;k>=0;k--){pivot p=f->pv[k];double a=work[p.i],b=p.j>=0?work[p.j]:0;
        const row *r=&f->r[p.i];for(int t=0;t<r->n;t++)if(r->j[t]!=p.i&&r->j[t]!=p.j)a-=r->a[t]*x[r->j[t]];
        if(p.j>=0){r=&f->r[p.j];for(int t=0;t<r->n;t++)if(r->j[t]!=p.i&&r->j[t]!=p.j)b-=r->a[t]*x[r->j[t]];}
        x[p.i]=p.a*a+p.b*b;if(p.j>=0)x[p.j]=p.b*a+p.c*b;
    }
    for(int i=0;i<f->n;i++)if(!isfinite(x[i]))return 1;
    return 0;
}
