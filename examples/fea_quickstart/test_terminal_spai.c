#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
static int allocations,failat,live;
static void *test_alloc(size_t n){if(++allocations==failat)return NULL;void*p=malloc(n);if(p)live++;return p;}
static void *ctest_alloc(size_t n,size_t s){if(++allocations==failat)return NULL;void*p=calloc(n,s);if(p)live++;return p;}
static void test_free(void*p){if(p){live--;free(p);}}
#define LIS_SPAI_MALLOC test_alloc
#define LIS_SPAI_CALLOC ctest_alloc
#define LIS_SPAI_FREE test_free
#include "lis_mfamg_spai.inc"
#undef LIS_SPAI_MALLOC
#undef LIS_SPAI_CALLOC
#undef LIS_SPAI_FREE
int main(void){
 enum{N=24};int p[N+1],j[3*N-2];double a[3*N-2],b[N],x[N],save[N];int z=0;
 for(int i=0;i<N;i++){p[i]=z;if(i){j[z]=i-1;a[z++]=-1;}j[z]=i;a[z++]=4;if(i+1<N){j[z]=i+1;a[z++]=-1;}b[i]=1+.125*(i%7);}p[N]=z;lis_spai_csr A={N,z,p,j,a};lis_spai_csr M={0};double *w=NULL,mean;
 assert(lis_spai_terminal_setup(&A,&M,&w,&mean));int total=allocations;assert(w&&live==4);lis_spai_free(&M);test_free(w);assert(!live);
 for(int i=1;i<=total;i++){failat=i;allocations=0;assert(!lis_spai_terminal_setup(&A,&M,&w,&mean));assert(!live&&!w&&!M.p&&!M.j&&!M.a);}
 failat=0;allocations=0;assert(lis_spai_terminal_setup(&A,&M,&w,&mean));int accept=0,reject=0;long double max_ratio=0;
 for(int k=0;k<64;k++){for(int i=0;i<N;i++)x[i]=sin((k+1)*(i+1)*.19);memcpy(save,x,sizeof x);long double old=0,new=0;for(int i=0;i<N;i++){long double r=b[i];for(int l=p[i];l<p[i+1];l++)r-=(long double)a[l]*x[j[l]];old+=r*r;}assert(lis_spai_terminal_correct(&A,&M,b,x,w));for(int i=0;i<N;i++){long double r=b[i];for(int l=p[i];l<p[i+1];l++)r-=(long double)a[l]*x[j[l]];new+=r*r;}assert(new<old);if(new/old>max_ratio)max_ratio=new/old;accept++;
 // zero input residual (exact representable integer x and b=A*x)
 for(int i=0;i<N;i++)x[i]=1;
 double bz[N];lis_spai_apply(&A,x,bz);memcpy(save,x,sizeof x);assert(!lis_spai_terminal_correct(&A,&M,bz,x,w));assert(!memcmp(save,x,sizeof x));reject++;
 bz[0]=NAN;assert(!lis_spai_terminal_correct(&A,&M,bz,x,w));assert(!memcmp(save,x,sizeof x));reject++;
 // corrupt candidate coefficient to trigger nonfinite rollback
 double temp=M.a[0];M.a[0]=NAN;assert(!lis_spai_terminal_correct(&A,&M,b,x,w));assert(!memcmp(save,x,sizeof x));M.a[0]=temp;reject++;
 }
 lis_spai_free(&M);test_free(w);assert(!live);
 // malformed CSR is rejected before allocations, and quality rejection frees all.
 int orig=p[1];p[1]=-1;allocations=0;assert(!lis_spai_terminal_setup(&A,&M,&w,&mean)&&!live&&!allocations);p[1]=orig;
 orig=j[0];j[0]=-1;assert(!lis_spai_terminal_setup(&A,&M,&w,&mean)&&!live);j[0]=orig;
 double old=a[0];a[0]=INFINITY;assert(!lis_spai_terminal_setup(&A,&M,&w,&mean)&&!live);a[0]=old;
 assert(!lis_spai_validate(10000000,1,p,j,a,8));
 // nonzero rank-one dense 24x24: mean defect=23/24; gate rejection
 int pp[N+1],jj[N*N];double aa[N*N];for(int i=0;i<N;i++){pp[i]=i*N;for(int k=0;k<N;k++){jj[i*N+k]=k;aa[i*N+k]=1;}}pp[N]=N*N;lis_spai_csr B={N,N*N,pp,jj,aa};assert(!lis_spai_terminal_setup(&B,&M,&w,&mean)&&mean>.25&&!live&&!w&&!M.p);
 printf("PASS allocation_failures=%d accept=%d rollback=%d max_squared_ratio=%.17Lg malformed=3 budget=1 quality_rejection=1 mean=%.9g live=%d\n",total,accept,reject,max_ratio,mean,live);return 0;}
