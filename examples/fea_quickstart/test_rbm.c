/* Standalone geometry regression; no LIS build required. */
#include "fea_rbm.h"
#include <stdio.h>
#define CHECK(c) do { if(!(c)){fprintf(stderr,"line %d: %s\n",__LINE__,#c);return 1;} } while(0)
static int orthogonal(const double *q,size_t n,size_t rank){
    size_t i,j,k;
    for(i=0;i<rank;i++)for(j=0;j<rank;j++){
        double s=0;
        for(k=0;k<n;k++)s+=q[i*n+k]*q[j*n+k];
        if(fabs(s-(i==j?1.0:0.0))>1e-12)return 0;
    }
    return 1;
}
int main(void){
    double *q=NULL,*r=NULL;
    size_t rank=0,rank2=0,i;
    double triangle[]={0,0,2,0,0,1};
    double shifted[]={1000,-100,1006,-100,1000,-97};
    int64_t rows2[]={0,1,2,3,4,5};
    double tetra[]={0,0,0,1,0,0,0,1,0,0,0,1};
    int64_t rows3[]={0,1,2,3,4,5,6,7,8,9,10,11};
    double line[]={0,0,0,1,0,0};
    int64_t eliminated[]={-1,-1,-1,-1,-1,-1};
    int64_t reduced[]={-1,-1,1,-1,-1,3};
    int64_t duplicate[]={0,1,0,3,4,5};
    int64_t outside[]={0,1,2,3,4,6};
    CHECK(fea_rbm_build(6,3,2,triangle,rows2,&q,&rank)==0);
    CHECK(rank==3 && orthogonal(q,6,rank));
    CHECK(fea_rbm_build(6,3,2,shifted,rows2,&r,&rank2)==0);
    CHECK(rank2==rank && orthogonal(r,6,rank2));
    for(i=0;i<rank*6;i++)CHECK(fabs(q[i]-r[i])<1e-12);
    free(q);free(r);q=r=NULL;
    CHECK(fea_rbm_build(13,4,3,tetra,rows3,&q,&rank)==0);
    CHECK(rank==6 && orthogonal(q,13,rank));
    for(i=0;i<rank;i++)CHECK(q[i*13+12]==0);
    free(q);q=NULL;
    CHECK(fea_rbm_build(6,2,3,line,rows3,&q,&rank)==0);
    CHECK(rank==5 && orthogonal(q,6,rank));
    free(q);q=NULL;
    CHECK(fea_rbm_build(4,3,2,triangle,reduced,&q,&rank)==0);
    CHECK(rank==2 && orthogonal(q,4,rank));
    for(i=0;i<rank;i++)CHECK(q[i*4]==0 && q[i*4+2]==0);
    free(q);q=NULL;
    CHECK(fea_rbm_build(6,3,2,triangle,eliminated,&q,&rank)==0);
    CHECK(!q && rank==0);
    CHECK(fea_rbm_build(6,3,2,triangle,duplicate,&q,&rank)==1 && !q && !rank);
    CHECK(fea_rbm_build(6,3,2,triangle,outside,&q,&rank)==1 && !q && !rank);
    triangle[0]=NAN;
    CHECK(fea_rbm_build(6,3,2,triangle,rows2,&q,&rank)==1 && !q && !rank);
    puts("FEA RBM tests passed");
    return 0;
}
