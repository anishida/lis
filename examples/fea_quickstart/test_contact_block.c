/* Portable regression for the numerical kernel, independent of LIS. */
#include "fea_contact_block.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#define CHECK(x) do { if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;} } while(0)
int main(void)
{
    const int p[5]={0,4,8,12,16},j[16]={0,1,2,3,0,1,2,3,0,1,2,3,0,1,2,3};
    const double a[16]={0,2,0,0,2,0,0,0,0,0,4,0,0,0,0,-9};
    const double x[4]={1,2,3,4},z[4]={4,-2,1,3};
    double y[4],t[4],bad[16],dot1,dot2;
    int mode,cap,k;
    for(mode=FCB_GRAM;mode<=FCB_ABSOLUTE;mode++)for(cap=1;cap<=32;cap++){
        fcb_blocks b={0};
        int rc=fcb_build(4,16,p,j,a,cap,mode,&b);
        if(mode==FCB_ABSOLUTE&&cap==1){CHECK(rc==FCB_NUMERIC&&!b.factor);continue;}
        CHECK(rc==FCB_OK);
        CHECK(b.groups==(cap==1?4:3));
        CHECK(fcb_apply(&b,0,x,y)==FCB_OK&&fcb_apply(&b,1,z,t)==FCB_OK);
        dot1=dot2=0;
        for(k=0;k<4;k++){
            const double scale[4]={1/sqrt(2.0),1/sqrt(2.0),.5,1.0/3};
            CHECK(fabs(y[k]-scale[k]*x[k])<1e-12);
            dot1+=y[k]*z[k];dot2+=t[k]*x[k];
        }
        CHECK(fabs(dot1-dot2)<1e-12);
        CHECK(fcb_apply(&b,0,y,y)==FCB_INVALID);
        CHECK(fcb_build(4,16,p,j,a,cap,mode,&b)==FCB_INVALID);
        fcb_free(&b);CHECK(!b.factor&&!b.scale);
    }
    {fcb_blocks b={0};memcpy(bad,a,sizeof bad);bad[1]=1;
     CHECK(fcb_build(4,16,p,j,bad,4,FCB_GRAM,&b)==FCB_INVALID&&!b.factor);
     bad[1]=NAN;CHECK(fcb_build(4,16,p,j,bad,4,FCB_GRAM,&b)==FCB_INVALID&&!b.factor);}
    puts("PASS: Gram and absolute-value factors, caps, transpose, invalid input");return 0;
}
