/* Regression assertions include required calls: keep them active with -DNDEBUG. */
#undef NDEBUG
#define FEA_ADVANCED_TESTING 1
#define main advanced_main
#include "fea_advanced.c"
#undef main
#include <assert.h>
int main(int argc,char **argv){
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_RUIZ_REPORT report;double truth[16]={0},err[16],r,eq,e;
    int ac=1;char *av[]={argv[0],NULL},**args=av;size_t i;const struct profile *p=NULL;
    (void)argc;
    assert(!lis_initialize(&ac,&args));
    assert(portfolio_ratio(0,0)==1&&isinf(portfolio_ratio(1,0))&&portfolio_ratio(10,2)==5);
    assert(!matrix(16,0,NULL,0,&A));assert(!lis_vector_duplicate(A,&b));assert(!lis_vector_duplicate(A,&x));
    assert(!lis_vector_set_all(0,b));assert(!lis_vector_set_all(99,x));
    {char opt[]="-i fgmres -p jacobi -scale none -maxiter 100 -tol 1e-12";
    assert(!lis_solve_ruiz(A,b,x,0,20,0.01,1e-10,opt,&report));}
    assert(portfolio_certificate(A,A,b,b,x,truth,err,&r,&eq,&e)&&r==0&&eq==0&&e==0);
    lis_vector_destroy(x);lis_vector_destroy(b);lis_matrix_destroy(A);
    for(i=0;i<sizeof(profiles)/sizeof(profiles[0]);i++)if(profiles[i].model==AUTO_NATIVE)p=&profiles[i];
    assert(p);portfolio_reject_ruiz=1;assert(!portfolio_demo(p,64,300));assert(!portfolio_reject_ruiz);assert(portfolio_rejected_action==21);
    lis_finalize();return 0;
}
