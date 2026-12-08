/* Regression assertions include required calls: keep them active with -DNDEBUG. */
#undef NDEBUG
#define main advanced_main
#include "fea_advanced.c"
#undef main
#include <assert.h>
int main(int argc,char **argv){
    int ac=1,k,level,steps;char *av[]={argv[0],NULL},**args=av;double e[3],rate;size_t i;const struct profile *p;
    (void)argc;
    assert(!lis_initialize(&ac,&args));
    puts("profile,steps,displacement_error,observed_order");
    for(k=0;k<2;k++){
        p=NULL;for(i=0;i<sizeof(profiles)/sizeof(profiles[0]);i++)if(profiles[i].model==(k?NEWMARK:THERMAL))p=&profiles[i];
        assert(p);
        for(level=0;level<3;level++){
            steps=8<<level;assert(!time_demo_impl(p,64,NUMERIC,300,steps,&e[level]));
            assert(e[level]>0&&isfinite(e[level]));
            rate=level?log(e[level-1]/e[level])/log(2.):0;
            printf("%s,%d,%.17g,%.9g\n",p->name,steps,e[level],rate);
            if(level)assert(fabs(rate-(k?2:1))<0.25);
        }
    }
    lis_finalize();return 0;
}
