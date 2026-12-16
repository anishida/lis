#include "fea_signed_normal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#define N 32
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;}}while(0)
int main(void)
{
    double worst=0;
    for(int seed=0;seed<128;seed++){
        double a[N*N]={0},v[N*N];int p[N+1],j[N*N],nz=0;
        for(int i=0;i<N;i++){
            a[i*N+i]=(i%2?-1:1)*(1+.01*seed+.1*i);
            for(int k=i+1;k<N;k++)if((i*17+k*13+seed)%7==0)
                a[i*N+k]=a[k*N+i]=.1*sin(i+k+seed);
        }
        for(int i=0;i<N;i++){p[i]=nz;for(int k=0;k<N;k++)if(a[i*N+k]!=0){j[nz]=k;v[nz++]=a[i*N+k];}}p[N]=nz;
        fsr_csr s={N,nz,p,j,v},h={0};CHECK(!fsn_build(&s,&h));
        for(int i=0;i<N;i++)for(int k=0;k<N;k++){
            long double ref=0;double got=0;
            for(int l=0;l<N;l++)ref+=(long double)a[l*N+i]*a[l*N+k];
            if(i==k)ref*=1.00001L;
            for(int l=h.p[i];l<h.p[i+1];l++)if(h.j[l]==k)got=h.a[l];
            double err=(double)(fabsl(ref-got)/fmaxl(1,fabsl(ref)));worst=fmax(worst,err);CHECK(err<1e-13);
        }
        fsr_csr_free(&h);
    }
    {int p[]={0,2,4},j[]={0,1,0,1};double a[]={1,2,3,4};fsr_csr s={2,4,p,j,a},h={0};CHECK(fsn_build(&s,&h)&&!h.p);a[2]=2;a[0]=1e308;CHECK(fsn_build(&s,&h)&&!h.p);}
    {int p[]={0,1},j[]={0};double a[]={0};fsr_csr s={1,1,p,j,a},h={0};CHECK(fsn_build(&s,&h)&&!h.p);}
    {int n=100;int *p=malloc((n+1)*sizeof *p),*j=malloc(n*n*sizeof *j);double *a=malloc(n*n*sizeof *a);CHECK(p&&j&&a);for(int i=0;i<n;i++){p[i]=i*n;for(int k=0;k<n;k++){j[i*n+k]=k;a[i*n+k]=1;}}p[n]=n*n;fsr_csr s={n,n*n,p,j,a},h={0};CHECK(fsn_build(&s,&h)&&!h.p);free(p);free(j);free(a);}
    printf("SIGNED_NORMAL PASS 128 cases max_scaled_error=%.17g guards=4\n",worst);return 0;
}
