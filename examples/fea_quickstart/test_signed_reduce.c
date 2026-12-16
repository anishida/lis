#include "fea_signed_reduce.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 48
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;}}while(0)
static void mul(int n,const double *a,const double *x,double *y){for(int i=0;i<n;i++){long double v=0;for(int j=0;j<n;j++)v+=(long double)a[i*n+j]*x[j];y[i]=(double)v;}}
int main(void){
    int pairs=0;double worst=0;
    for(int seed=0;seed<128;seed++){
        double a[N*N]={0},x[N],b[N],w[N],r[N],xc[N],y[N],ay[N];int p[N+1],j[N*N],nz=0;double v[N*N];
        for(int i=0;i<N;i++){x[i]=sin(i+.1*seed)+.25;a[i*N+i]=i%4<2?0:((i%2)?-2.0:3.0);}
        for(int i=0;i<N-1;i++){double c=i%4==0?1+.01*seed:.03+.001*((i+seed)%7);a[i*N+i+1]=a[(i+1)*N+i]=c;}
        for(int i=0;i<N-3;i+=4){double c=.01*cos(i+seed);a[i*N+i+3]=a[(i+3)*N+i]=c;}
        for(int i=0;i<N;i++){p[i]=nz;for(int k=0;k<N;k++)if(a[i*N+k]!=0||i==k){j[nz]=k;v[nz++]=a[i*N+k];}}p[N]=nz;
        fsr_factor *f=NULL;fsr_csr s={0};CHECK(!fsr_build(N,nz,p,j,v,&f,&s));CHECK(s.n<N&&s.n>0);pairs+=fsr_pairs(f);
        mul(N,a,x,b);CHECK(!fsr_reduce(f,b,w,r));
        for(int i=0;i<N;i++)if(fsr_retained(f,i)>=0)xc[fsr_retained(f,i)]=x[i];
        CHECK(!fsr_lift(f,w,xc,y));for(int i=0;i<N;i++){double e=fabs(y[i]-x[i]);worst=fmax(worst,e);CHECK(e<1e-10);}
        /* Arbitrary retained trial, independent full-row and Schur-row identity. */
        for(int i=0;i<s.n;i++)xc[i]=cos(i+.03*seed);
        CHECK(!fsr_lift(f,w,xc,y));mul(N,a,y,ay);
        for(int i=0;i<N;i++){int g=fsr_retained(f,i);long double ref=b[i];if(g>=0){ref-=r[g];for(int k=s.p[g];k<s.p[g+1];k++)ref+=(long double)s.a[k]*xc[s.j[k]];}double e=fabs(ay[i]-(double)ref);worst=fmax(worst,e);CHECK(e<1e-10);}
        fsr_csr_free(&s);fsr_free(f);
    }
    CHECK(pairs>0);
    {int p[]={0,1},j[]={0};double a[]={2},b[]={3},w[1],r[1],x[1],xc[]={1.5};fsr_factor *f=NULL;fsr_csr s={0};CHECK(!fsr_build(1,1,p,j,a,&f,&s));CHECK(s.n==1&&fsr_pairs(f)==0);CHECK(!fsr_reduce(f,b,w,r)&&!fsr_lift(f,w,xc,x)&&x[0]==1.5);fsr_free(f);fsr_csr_free(&s);}
    {int p[]={0,2,4},j[]={0,1,0,1};double a[]={1,2,3,4};fsr_factor *f=NULL;fsr_csr s={0};CHECK(fsr_build(2,4,p,j,a,&f,&s)&&!f&&!s.p);a[2]=NAN;CHECK(fsr_build(2,4,p,j,a,&f,&s)&&!f&&!s.p);}
    printf("SIGNED_REDUCE PASS 128 cases pairs=%d max_abs_identity_error=%.17g\n",pairs,worst);return 0;
}
