/* Optional GNU ld fault-injection regression for the level refresh allocator.
 * Discover the allocation count instead of requiring a fixed total. */
#include "lis.h"
#include "lis_precon.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
static int armed,count,fail_at,injected,fail_scalar,parallel_allocs;
static size_t rows;
extern void *__real_malloc(size_t);
extern void *__real_calloc(size_t,size_t);
void *__wrap_malloc(size_t n)
{
    if(armed && ++count==fail_at){injected++;return NULL;}
    return __real_malloc(n);
}
void *__wrap_calloc(size_t n,size_t s)
{
    if(armed) {
        count++;
        if(s==sizeof(LIS_SCALAR)&&n>rows)parallel_allocs++;
        if(count==fail_at || (fail_scalar && s==sizeof(LIS_SCALAR)&&n>=rows)){
            injected++;return NULL;
        }
    }
    return __real_calloc(n,s);
}
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
static LIS_INT refresh(LIS_SOLVER s,LIS_PRECON pc,int fault,int all_scalar)
{
    LIS_INT rc;
    count=0;injected=0;parallel_allocs=0;fail_at=fault;fail_scalar=all_scalar;
    armed=1;rc=lis_precon_update_ilut_frozen(s,pc);armed=0;
    return rc;
}
static int usable(LIS_MATRIX A,LIS_SOLVER s,LIS_PRECON pc,LIS_VECTOR b,LIS_VECTOR x,LIS_VECTOR r)
{
    LIS_REAL bn,rn;LIS_INT rc;
    if(!pc->ilutp_symbolic_valid)return 0;
    s->precon=pc;rc=lis_psolve_ilut_csr(s,b,x);s->precon=NULL;
    if(rc||lis_matvec(A,x,r)||lis_vector_axpy(-1,b,r)||lis_vector_nrm2(b,&bn)||lis_vector_nrm2(r,&rn))return 0;
    return bn>0&&isfinite(rn)&&rn/bn<1e-12;
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL,C=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;LIS_VECTOR b=NULL,x=NULL,r=NULL;
    int init=0,ret=1,initial,cached,ierr,fault;
    LIS_INT i,j,rc;
    OK(lis_initialize(&argc,&argv));init=1;
#ifndef _OPENMP
    puts("SKIP: OpenMP required");ret=0;goto done;
#else
    if(omp_get_max_threads()<2||omp_get_max_threads()>16){puts("SKIP: configure 2 to 16 OpenMP threads");ret=0;goto done;}
#endif
    rows=64;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,(LIS_INT)rows));
    for(i=0;i<(LIS_INT)rows;i++)for(j=i&~1;j<=(i|1);j++)OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0:1.0,A));
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 2 -scale none -print none",s));
    OK(lis_solver_set_matrix(A,s));OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&r));OK(lis_vector_set_all(1,b));
    OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_reuse);
    OK(refresh(s,pc,0,0));initial=count;CK(initial>2&&parallel_allocs>0&&usable(A,s,pc,b,x,r));
    OK(refresh(s,pc,0,0));cached=count;CK(cached<initial&&parallel_allocs>0&&usable(A,s,pc,b,x,r));
    printf("PASS cached plan reused initial_allocations=%d cached_allocations=%d\n",initial,cached);
    lis_precon_destroy(pc);pc=NULL;
    /* The inverse permutation is mandatory, subsequent first-use
     * allocations belong to optional parallel setup. Fail each in turn. */
    for(fault=1;fault<=initial;fault++) {
        OK(lis_precon_create(s,&pc));CK(pc&&pc->ilutp_reuse&&pc->ilutp_symbolic_valid);
        for(i=0;i<A->nnz;i++)A->value[i]*=1.001;
        OK(lis_matrix_mark_values_changed(A));
        rc=refresh(s,pc,fault,0);CK(injected==1);
        if(fault==1) {
            CK(rc==LIS_OUT_OF_MEMORY&&!pc->ilutp_symbolic_valid);
            s->precon=pc;ierr=lis_psolve_ilut_csr(s,b,x);s->precon=NULL;CK(ierr!=LIS_SUCCESS);
        } else CK(rc==LIS_SUCCESS&&usable(A,s,pc,b,x,r));
        printf("PASS allocation failure %d %s\n",fault,fault==1?"mandatory invalidation":"serial fallback");
        lis_precon_destroy(pc);pc=NULL;
    }
    OK(lis_precon_create(s,&pc));OK(refresh(s,pc,0,0));
    for(fault=2;fault<=cached;fault++) {
        for(i=0;i<A->nnz;i++)A->value[i]*=1.001;
        OK(lis_matrix_mark_values_changed(A));
        OK(refresh(s,pc,fault,0));CK(injected==1&&usable(A,s,pc,b,x,r));
    }
    puts("PASS cached scratch failure uses serial fallback");
    rc=refresh(s,pc,0,1);CK(rc==LIS_OUT_OF_MEMORY&&injected>=2&&!pc->ilutp_symbolic_valid);
    s->precon=pc;ierr=lis_psolve_ilut_csr(s,b,x);s->precon=NULL;CK(ierr!=LIS_SUCCESS);
    puts("PASS parallel and serial scratch failure invalidates factors");
    lis_precon_destroy(pc);pc=NULL;
    /* A path has no wide levels after MD; mode 2 must not allocate
     * a multi-row scratch buffer or launch a redundant parallel team. */
    OK(lis_matrix_create(LIS_COMM_WORLD,&C));OK(lis_matrix_set_size(C,0,(LIS_INT)rows));
    for(i=0;i<(LIS_INT)rows;i++)for(j=i?i-1:0;j<=i+1&&j<(LIS_INT)rows;j++)
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0:1.0,C));
    OK(lis_matrix_set_type(C,LIS_MATRIX_CSR));OK(lis_matrix_assemble(C));
    OK(lis_solver_set_matrix(C,s));OK(lis_precon_create(s,&pc));
    OK(refresh(s,pc,0,0));CK(!parallel_allocs&&usable(C,s,pc,b,x,r));
    OK(refresh(s,pc,0,0));CK(!parallel_allocs&&usable(C,s,pc,b,x,r));
    puts("PASS narrow graph avoids parallel scratch");
    ret=0;
done:
    armed=0;
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    if(C)lis_matrix_destroy(C);
    if(init)lis_finalize();
    return ret;
}
