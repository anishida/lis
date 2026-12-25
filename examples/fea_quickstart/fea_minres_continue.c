#include "fea_minres_continue.h"
#include "../../src/precon/lis_csr_validate_real64.h"
#include "fea_contact_block.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#define FMC_MAGIC UINT64_C(0x464d433132303032)
#define FMC_SEED UINT64_C(14695981039346656037)
#define FMC_LIMIT UINT64_C(1000000000)
/* 6 persistent and 6 scratch vectors, bounded by n<=250000. */
struct fmc_state {
    int n,nnz;
    const int *p,*j;
    const double *a,*b;
    fcb_blocks c;
    uint64_t fp,transform_fp,iter;
    double beta,eta,g1,g2,s1,s2,r0,est;
    double *mem;
};
/* Explicit versioned header, zero-initialized padding, no pointers. */
typedef struct {
    uint64_t magic,fp,n,iter;
    double beta,eta,g1,g2,s1,s2,r0,est;
} fmc_header;
static uint64_t hash(uint64_t h,const void *p,size_t n)
{
    const unsigned char *v=p;
    for(size_t i=0;i<n;i++)h=(h^v[i])*UINT64_C(1099511628211);
    return h;
}
static uint64_t fingerprint(const fmc_state *s)
{
    uint64_t h=hash(FMC_SEED,&s->n,sizeof s->n);
    h=hash(h,&s->nnz,sizeof s->nnz);
    h=hash(h,s->p,((size_t)s->n+1)*sizeof *s->p);
    h=hash(h,s->j,(size_t)s->nnz*sizeof *s->j);
    h=hash(h,s->a,(size_t)s->nnz*sizeof *s->a);
    h=hash(h,s->b,(size_t)s->n*sizeof *s->b);
    return hash(h,&s->transform_fp,sizeof s->transform_fp);
}
/* C is internally owned and never exposed or modified after construction.
 * Cache its fingerprint; continue checking all borrowed CSR/RHS bytes. */
static uint64_t transform_fingerprint(const fmc_state *s)
{
    uint64_t h=FMC_SEED;
    h=hash(h,&s->c.cap,sizeof s->c.cap);
    if(s->c.cap){
        h=hash(h,&s->c.groups,sizeof s->c.groups);
        h=hash(h,s->c.offset,((size_t)s->c.groups+1)*sizeof *s->c.offset);
        h=hash(h,s->c.perm,(size_t)s->n*sizeof *s->c.perm);
        h=hash(h,s->c.factor,(size_t)s->n*s->c.cap*sizeof *s->c.factor);
        h=hash(h,s->c.scale,(size_t)s->n*sizeof *s->c.scale);
    }
    return h;
}
static int finitevec(int n,const double *x)
{
    for(int i=0;i<n;i++)if(!isfinite(x[i]))return 0;
    return 1;
}
static double *v(const fmc_state *s,int k){return s->mem+(size_t)k*s->n;}
static long double norm(int n,const double *x)
{
    /* Stable scaled Euclidean norm. */
    long double sc=0,ss=1;
    for(int i=0;i<n;i++){
        long double z=fabsl(x[i]);
        if(z==0)continue;
        if(!isfinite(z))return z;
        if(sc<z){long double q=sc/z;ss=1+ss*q*q;sc=z;}
        else{long double q=z/sc;ss+=q*q;}
    }
    return sc*sqrtl(ss);
}
static long double dot(int n,const double *x,const double *y)
{
    long double z=0;for(int i=0;i<n;i++)z+=(long double)x[i]*y[i];return z;
}
static int mv(const fmc_state *s,const double *x,double *y)
{
    for(int i=0;i<s->n;i++){
        long double z=0;
        for(int k=s->p[i];k<s->p[i+1];k++)z+=(long double)s->a[k]*x[s->j[k]];
        y[i]=(double)z;if(!isfinite(y[i]))return FMC_NUMERIC;
    }
    return FMC_OK;
}
static int transform(const fmc_state *s,int tr,const double *x,double *y)
{
    if(s->c.cap)return fcb_apply(&s->c,tr,x,y)?FMC_NUMERIC:FMC_OK;
    memcpy(y,x,(size_t)s->n*sizeof *y);return FMC_OK;
}
static int unchanged(const fmc_state *s){return s&&fingerprint(s)==s->fp;}
void fmc_free(fmc_state *s)
{
    if(!s)return;
    fcb_free(&s->c);free(s->mem);free(s);
}
int fmc_create(int n,int nnz,const int *p,const int *j,const double *a,
               const double *b,const double *x0,int cap,int mode,fmc_state **out)
{
    if(!out||*out||!b||!lis_csr_validate_real64(n,nnz,p,j,a,
       LIS_CSR_MAX_ROWS,LIS_CSR_MAX_NNZ,LIS_CSR_SYMMETRIC_STORAGE,0)||cap<0||cap>32||
       (cap&&mode!=FCB_GRAM&&mode!=FCB_ABSOLUTE)||!finitevec(n,b)||(x0&&!finitevec(n,x0)))return FMC_INVALID;
    fmc_state *s=calloc(1,sizeof *s);if(!s)return FMC_MEMORY;
    int rc=FMC_MEMORY;
    s->n=n;s->nnz=nnz;s->p=p;s->j=j;s->a=a;s->b=b;
    s->mem=calloc((size_t)12*n,sizeof(double));if(!s->mem)goto fail;
    if(cap){rc=fcb_build(n,nnz,p,j,a,cap,mode,&s->c);if(rc)goto fail;}
    if(x0)memcpy(v(s,0),x0,(size_t)n*sizeof *x0);
    rc=FMC_NUMERIC;
    if(mv(s,v(s,0),v(s,10)))goto fail;
    for(int i=0;i<n;i++)v(s,10)[i]=b[i]-v(s,10)[i];
    if(!finitevec(n,v(s,10))||transform(s,1,v(s,10),v(s,3)))goto fail;
    s->beta=s->eta=s->r0=(double)norm(n,v(s,3));
    if(!isfinite(s->beta))goto fail;
    s->g1=s->g2=1;s->est=s->beta?1:0;
    s->transform_fp=transform_fingerprint(s);
    s->fp=fingerprint(s);*out=s;return FMC_OK;
fail:fmc_free(s);return rc;
}
int fmc_advance(fmc_state *s,uint64_t steps)
{
    if(!unchanged(s)||steps>FMC_LIMIT-s->iter)return FMC_INVALID;
    int n=s->n;size_t bytes=(size_t)n*sizeof(double);
    /* Persistent x0,y,v1,v2,w0,w1. Scratch vn,next,wn,yn,tmp,tmp2. */
    double *y=v(s,1),*v1=v(s,2),*v2=v(s,3),*w0=v(s,4),*w1=v(s,5);
    double *vn=v(s,6),*next=v(s,7),*wn=v(s,8),*yn=v(s,9),*tmp=v(s,10),*tmp2=v(s,11);
    for(uint64_t it=0;it<steps&&s->beta>0;it++){
        for(int i=0;i<n;i++)vn[i]=v2[i]/s->beta;
        if(!finitevec(n,vn)||transform(s,0,vn,tmp)||mv(s,tmp,tmp2)||transform(s,1,tmp2,next))return FMC_NUMERIC;
        double alpha=(double)dot(n,vn,next);if(!isfinite(alpha))return FMC_NUMERIC;
        for(int i=0;i<n;i++)next[i]=(next[i]-alpha*vn[i])-s->beta*v1[i];
        if(!finitevec(n,next))return FMC_NUMERIC;
        double beta3=(double)norm(n,next),delta=s->g2*alpha-s->g1*s->s2*s->beta;
        double rho1=hypot(delta,beta3),rho2=s->s2*alpha+s->g1*s->g2*s->beta,rho3=s->s1*s->beta;
        if(!isfinite(rho1)||rho1<=0||!isfinite(rho2)||!isfinite(rho3))return FMC_NUMERIC;
        double g3=delta/rho1,s3=beta3/rho1,step=g3*s->eta,eta=-s3*s->eta,est=s->est*fabs(s3);
        if(!isfinite(step)||!isfinite(eta)||!isfinite(est))return FMC_NUMERIC;
        for(int i=0;i<n;i++){
            wn[i]=((vn[i]-rho3*w0[i])-rho2*w1[i])/rho1;
            yn[i]=y[i]+step*wn[i];
        }
        if(!finitevec(n,wn)||!finitevec(n,yn))return FMC_NUMERIC;
        memcpy(v1,vn,bytes);memcpy(v2,next,bytes);memcpy(w0,w1,bytes);memcpy(w1,wn,bytes);memcpy(y,yn,bytes);
        s->eta=eta;s->est=est;s->beta=beta3;s->g1=s->g2;s->g2=g3;s->s1=s->s2;s->s2=s3;s->iter++;
    }
    return FMC_OK;
}
int fmc_result(fmc_state *s,double *x,double *relative,uint64_t *iterations)
{
    if(!unchanged(s)||!x||!relative||!iterations||x==s->b||x==s->a)return FMC_INVALID;
    double *trial=v(s,10);int n=s->n;
    if(transform(s,0,v(s,1),trial))return FMC_NUMERIC;
    for(int i=0;i<n;i++)trial[i]+=v(s,0)[i];
    if(!finitevec(n,trial))return FMC_NUMERIC;
    long double rr=0,bb=norm(n,s->b);
    for(int i=0;i<n;i++){
        long double e=s->b[i];
        for(int k=s->p[i];k<s->p[i+1];k++)e-=(long double)s->a[k]*trial[s->j[k]];
        rr=hypotl(rr,e);
    }
    double result=(double)(rr/(bb?bb:1));if(!isfinite(result))return FMC_NUMERIC;
    memcpy(x,trial,(size_t)n*sizeof *x);*relative=result;*iterations=s->iter;return FMC_OK;
}
size_t fmc_checkpoint_size(const fmc_state *s)
{
    return s?sizeof(fmc_header)+(size_t)6*s->n*sizeof(double)+sizeof(uint64_t):0;
}
int fmc_save(const fmc_state *s,void *buf,size_t bytes)
{
    if(!unchanged(s)||!buf||bytes!=fmc_checkpoint_size(s))return FMC_INVALID;
    fmc_header h;memset(&h,0,sizeof h);
    h.magic=FMC_MAGIC;h.fp=s->fp;h.n=(uint64_t)s->n;h.iter=s->iter;
    h.beta=s->beta;h.eta=s->eta;h.g1=s->g1;h.g2=s->g2;h.s1=s->s1;h.s2=s->s2;h.r0=s->r0;h.est=s->est;
    unsigned char *dst=buf;
    memcpy(dst,&h,sizeof h);memcpy(dst+sizeof h,s->mem,(size_t)6*s->n*sizeof(double));
    uint64_t checksum=hash(FMC_SEED,dst,bytes-sizeof checksum);
    memcpy(dst+bytes-sizeof checksum,&checksum,sizeof checksum);return FMC_OK;
}
int fmc_restore(fmc_state *s,const void *buf,size_t bytes)
{
    if(!unchanged(s)||!buf||bytes!=fmc_checkpoint_size(s))return FMC_INVALID;
    fmc_header h;uint64_t checksum;const unsigned char *src=buf;
    memcpy(&h,src,sizeof h);memcpy(&checksum,src+bytes-sizeof checksum,sizeof checksum);
    if(checksum!=hash(FMC_SEED,src,bytes-sizeof checksum)||h.magic!=FMC_MAGIC||h.fp!=s->fp||
       h.n!=(uint64_t)s->n||h.iter>FMC_LIMIT||!isfinite(h.beta)||h.beta<0||!isfinite(h.eta)||
       !isfinite(h.g1)||!isfinite(h.g2)||!isfinite(h.s1)||!isfinite(h.s2)||
       fabs(h.g1)>1+8*DBL_EPSILON||fabs(h.g2)>1+8*DBL_EPSILON||fabs(h.s1)>1+8*DBL_EPSILON||fabs(h.s2)>1+8*DBL_EPSILON||
       !isfinite(h.r0)||h.r0<0||!isfinite(h.est)||h.est<0||h.est>1)return FMC_INVALID;
    for(size_t k=0;k<(size_t)6*s->n;k++){
        double q;memcpy(&q,src+sizeof h+k*sizeof q,sizeof q);if(!isfinite(q))return FMC_INVALID;
    }
    memcpy(s->mem,src+sizeof h,(size_t)6*s->n*sizeof(double));
    s->iter=h.iter;s->beta=h.beta;s->eta=h.eta;s->g1=h.g1;s->g2=h.g2;s->s1=h.s1;s->s2=h.s2;s->r0=h.r0;s->est=h.est;
    return FMC_OK;
}
