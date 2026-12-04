/* Optional GNU ld fault-injection regression for the level refresh allocator. */
#include "lis.h"
#include "lis_precon.h"
#include <stdlib.h>
#include <stdio.h>
static int armed, count, fail_at;
extern void *__real_malloc(size_t);
extern void *__real_calloc(size_t,size_t);
void *__wrap_malloc(size_t n) { if(armed && ++count==fail_at)return NULL;return __real_malloc(n); }
void *__wrap_calloc(size_t n,size_t s) { if(armed && ++count==fail_at)return NULL;return __real_calloc(n,s); }
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
int main(int argc,char **argv) {
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;LIS_VECTOR b=NULL,x=NULL;
    int init=0,ret=1;LIS_INT i,j,rc;
    OK(lis_initialize(&argc,&argv));init=1;
#ifndef _OPENMP
    puts("SKIP: OpenMP required");ret=0;goto done;
#else
    CK(omp_get_max_threads()==4);
#endif
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,64));
    for(i=0;i<64;i++)for(j=i&~1;j<=(i|1);j++)OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0:1.0,A));
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 2 -scale none -print none",s));
    OK(lis_solver_set_matrix(A,s));OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_set_all(1,b));
    /* Inverse permutation, level array, offsets, row list, cursor, scratch. */
    for(fail_at=1;fail_at<=6;fail_at++) {
        OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_reuse&&pc->ilutp_symbolic_valid);
        count=0;armed=1;rc=lis_precon_update_ilut_frozen(s,pc);armed=0;
        CK(rc==LIS_OUT_OF_MEMORY&&count>=fail_at&&!pc->ilutp_symbolic_valid);
        s->precon=pc;CK(lis_psolve_ilut_csr(s,b,x)!=LIS_SUCCESS);s->precon=NULL;
        lis_precon_destroy(pc);pc=NULL;
        printf("PASS allocation failure %d (allocations observed %d)\n",fail_at,count);
    }
    OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_reuse);
    OK(lis_precon_update_ilut_frozen(s,pc));CK(pc->ilutp_symbolic_valid);
    /* Cached plan exists: only inverse and scratch are allocated now. */
    fail_at=3;count=0;armed=1;rc=lis_precon_update_ilut_frozen(s,pc);armed=0;
    CK(rc==LIS_SUCCESS&&count==2&&pc->ilutp_symbolic_valid);
    puts("PASS cached plan reused without schedule allocations");
    fail_at=2;count=0;armed=1;rc=lis_precon_update_ilut_frozen(s,pc);armed=0;
    CK(rc==LIS_OUT_OF_MEMORY&&!pc->ilutp_symbolic_valid);
    puts("PASS cached scratch failure invalidates factors");
    ret=0;
done:
    armed=0;if(s)s->precon=NULL;if(pc)lis_precon_destroy(pc);if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);if(A)lis_matrix_destroy(A);if(init)lis_finalize();return ret;
}
