#include "fea_minres_continue.h"
#include "fea_contact_block.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 32
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);goto done;}}while(0)
static double residual(int n,const int *p,const int *j,const double *a,const double *b,const double *x)
{
    long double rr=0,bb=0;
    for(int i=0;i<n;i++){
        long double e=b[i];for(int k=p[i];k<p[i+1];k++)e-=(long double)a[k]*x[j[k]];
        rr+=e*e;bb+=(long double)b[i]*b[i];
    }
    return (double)sqrtl(rr/(bb?bb:1));
}
static int one(int seed,int cap,int mode,double *maxrr)
{
    fmc_state *full=NULL,*split=NULL,*resume=NULL,*other=NULL;
    void *checkpoint=NULL,*copy=NULL;int rc=1,p[N+1],j[3*N],nz=0;
    double a[3*N],b[N],exact[N],initial[N],x[N],y[N],z[N],rr=0,ss=0,tt=0;
    uint64_t it=0,jt=0,kt=0;
    for(int i=0;i<N;i++){
        p[i]=nz;double d=(i%2?-1:1)*(1+.01*seed+.02*i);
        if(i){j[nz]=i-1;a[nz++]=.025;}
        j[nz]=i;a[nz++]=d;
        if(i+1<N){j[nz]=i+1;a[nz++]=.025;}
        exact[i]=sin(i+.02*seed)+.1;initial[i]=.01*cos(i+.1*seed);
    }p[N]=nz;
    for(int i=0;i<N;i++){b[i]=0;for(int k=p[i];k<p[i+1];k++)b[i]+=a[k]*exact[j[k]];}
    CHECK(!fmc_create(N,nz,p,j,a,b,initial,cap,mode,&full));
    CHECK(!fmc_create(N,nz,p,j,a,b,initial,cap,mode,&split));
    CHECK(!fmc_create(N,nz,p,j,a,b,NULL,cap,mode,&resume));
    CHECK(!fmc_advance(full,12));CHECK(!fmc_advance(split,5));
    size_t size=fmc_checkpoint_size(split);CHECK(size>6*N*sizeof(double));
    checkpoint=malloc(size);copy=malloc(size);CHECK(checkpoint&&copy);
    CHECK(!fmc_save(split,checkpoint,size));
    CHECK(!fmc_restore(resume,checkpoint,size));
    CHECK(!fmc_advance(split,7));CHECK(!fmc_advance(resume,7));
    CHECK(!fmc_result(full,x,&rr,&it));CHECK(!fmc_result(split,y,&ss,&jt));CHECK(!fmc_result(resume,z,&tt,&kt));
    CHECK(it==12&&jt==12&&kt==12&&rr==ss&&ss==tt);
    CHECK(!memcmp(x,y,sizeof x)&&!memcmp(x,z,sizeof x));
    CHECK(fabs(residual(N,p,j,a,b,x)-rr)<1e-14);
    CHECK(!fmc_save(full,checkpoint,size));CHECK(!fmc_save(resume,copy,size));CHECK(!memcmp(checkpoint,copy,size));
    /* Corruption, truncation, changed RHS and matrix mutation are rejected. */
    ((unsigned char*)checkpoint)[size/2]^=1;
    CHECK(fmc_restore(resume,checkpoint,size)==FMC_INVALID);CHECK(fmc_restore(resume,copy,size-1)==FMC_INVALID);
    CHECK(!fmc_save(resume,checkpoint,size));CHECK(!memcmp(checkpoint,copy,size));
    double b2[N];memcpy(b2,b,sizeof b2);b2[0]+=.01;
    CHECK(!fmc_create(N,nz,p,j,a,b2,initial,cap,mode,&other));
    CHECK(fmc_restore(other,copy,size)==FMC_INVALID);
    double old=a[0];a[0]=old+1;CHECK(fmc_advance(resume,1)==FMC_INVALID);a[0]=old;
    CHECK(!fmc_save(resume,checkpoint,size));CHECK(!memcmp(checkpoint,copy,size));
    CHECK(!fmc_advance(full,40));CHECK(!fmc_result(full,x,&rr,&it));CHECK(rr<1e-10);
    *maxrr=fmax(*maxrr,rr);rc=0;
done:
    fmc_free(full);fmc_free(split);fmc_free(resume);fmc_free(other);free(checkpoint);free(copy);return rc;
}
static int chain(int mode)
{
    enum{M=256};int ptr[M+1],col[5*M],nz=0,rc=1;double a[5*M],scale[M],exact[M],b[M],x[M],y[M],r=0,rr=0;
    fmc_state *s=NULL,*restart=NULL;uint64_t it=0,jt=0;
    for(int i=0;i<M;i++){scale[i]=pow(10.,-1.+2.*i/(M-1));exact[i]=sin(.1*i)+.1;}
    for(int i=0;i<M;i++){
        ptr[i]=nz;
        for(int j=i-2;j<=i+2;j++){
            if(j<0||j>=M)continue;
            double v;
            if(i==j)v=i%2?-.02:.03;
            else if(j==(i^1))v=1;
            else if(j==i-2||j==i+2)v=.02;
            else continue;
            col[nz]=j;a[nz++]=v*(scale[i]*scale[j]);
        }
    }ptr[M]=nz;
    for(int i=0;i<M;i++){b[i]=0;for(int k=ptr[i];k<ptr[i+1];k++)b[i]+=a[k]*exact[col[k]];}
    CHECK(!fmc_create(M,nz,ptr,col,a,b,NULL,32,mode,&s));CHECK(!fmc_advance(s,4));CHECK(!fmc_result(s,x,&r,&it));
    CHECK(!fmc_create(M,nz,ptr,col,a,b,x,32,mode,&restart));CHECK(!fmc_advance(restart,4));CHECK(!fmc_result(restart,y,&rr,&jt));
    CHECK(!fmc_advance(s,4));CHECK(!fmc_result(s,x,&r,&it));
    printf("MINRES_CONTINUE mode=%s steps=%llu continuous_physical=%.17g restarted_physical=%.17g\n",mode==FCB_GRAM?"gram":"absolute",(unsigned long long)it,r,rr);
    CHECK(r<1e-8&&it==8&&jt==4);rc=0;
done:fmc_free(s);fmc_free(restart);return rc;
}
static int zero_case(void)
{
    int p[]={0,1,2},j[]={0,1},rc=1;double a[]={-2,3},b[]={0,0},x[2],rr;uint64_t it;
    fmc_state *s=NULL;
    CHECK(!fmc_create(2,2,p,j,a,b,NULL,0,0,&s));CHECK(!fmc_advance(s,100));CHECK(!fmc_result(s,x,&rr,&it));
    CHECK(rr==0&&it==0&&x[0]==0&&x[1]==0);rc=0;
done:fmc_free(s);return rc;
}
int main(void)
{
    double worst=0;
    for(int seed=0;seed<64;seed++)for(int variant=0;variant<3;variant++)
        if(one(seed,variant?8:0,variant==2?FCB_ABSOLUTE:FCB_GRAM,&worst))return 1;
    if(zero_case()||chain(FCB_GRAM)||chain(FCB_ABSOLUTE))return 1;
    printf("MINRES_CONTINUE PASS cases=192 bitwise=192 guards=768 final_max_physical=%.17g\n",worst);return 0;
}
