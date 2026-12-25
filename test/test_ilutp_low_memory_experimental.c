/* Internal bounded ILUTP/lazy Krylov regressions plus public solve smoke;
   generated matrices only. */
#if defined(__linux__)
#define _POSIX_C_SOURCE 200809L
#endif
#include "lislib.h"
#include "lis_solver_options.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if (defined(__linux__) || (defined(_WIN64) && defined(__MINGW32__))) && defined(_OPENMP) && (defined(__GNUC__) || defined(__clang__)) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG) && !defined(LIS_ENABLE_OPENCL)
typedef struct {
    uint64_t hash, slots;
    LIS_INT iterations, swaps, fill, work_count, lower_slots, upper_slots;
    LIS_SCALAR diag[2];
} RESULT;

/* The exact arbitration function used under the queue mutex must be
   commutative and associative. Ascending order, including all built-in
   statuses and an unexpected hard failure. In particular test OOM versus
   budget and breakdown versus pivot rejection in both arrival orders. */
static int error_priority_case(void)
{
    const int codes[]={LIS_SUCCESS,LIS_ERR_ILUTP_BUDGET,LIS_ERR_NOT_IMPLEMENTED,
        123,LIS_ERR_FILE_IO,LIS_MAXITER,LIS_FAILS,LIS_BREAKDOWN,LIS_ERR_ILL_ARG,LIS_OUT_OF_MEMORY};
    const size_t n=sizeof(codes)/sizeof(codes[0]);
    for(size_t i=0;i<n;i++)for(size_t j=0;j<n;j++){
        int expected=codes[i>j?i:j];
        int ij=lis_ilutp_bounded_preferred_error_internal(codes[i],codes[j]);
        if(ij!=expected)return 1;
        for(size_t k=0;k<n;k++){
            size_t top=i>j?i:j; if(k>top)top=k;
            if(lis_ilutp_bounded_preferred_error_internal(ij,codes[k])!=codes[top])return 1;
        }
    }
    puts("bounded error priority all ordered pairs and triples PASS");
    return 0;
}

/* All test values are short and the test owns its process environment.
 * MinGW's native CRT exposes _putenv instead of POSIX setenv/unsetenv.
 * The CRT copies NAME=value; NAME= removes an entry. Verify round-trip
 * so a silently ineffective environment change cannot pass the test. */
static void test_env(const char *name,const char *value)
{
    int rc;
#if defined(_WIN64) && defined(__MINGW32__)
    char assignment[128];
    int len;
    if(!value && !getenv(name))return;
    len=snprintf(assignment,sizeof(assignment),"%s=%s",name,value?value:"");
    rc=len<0||(size_t)len>=sizeof(assignment)?1:_putenv(assignment);
#else
    rc=value?setenv(name,value,1):unsetenv(name);
#endif
    const char *check=getenv(name);
    if(rc || (value?(!check||strcmp(value,check)):(check!=NULL))){
        fprintf(stderr,"FAIL: cannot update test environment %s\n",name);
        exit(EXIT_FAILURE);
    }
}

static void reset_config(void)
{
    const char *names[] = {
        "ILUTP_EXPERIMENTAL_BUDGET", "ILUTP_EXPERIMENTAL_CONSISTENT_DROP",
        "ILUTP_EXPERIMENTAL_FAST", "ILUTP_EXPERIMENTAL_THREADS",
        "LIS184_DIRECT_CSR", "LIS184_ARENA_TARGET",
        "LIS185_DROP_L", "LIS185_DROP_U", "LIS185_STORE_L",
        "LIS183_LAZY_FGMRES", "LIS186_LAZY_GMRES",
        "LIS_EXPERIMENTAL_TRACE", NULL
    };
    for(int k=0;names[k];k++) test_env(names[k],NULL);
}

static uint64_t hash_word(uint64_t h,uint64_t x)
{
    return (h^x)*UINT64_C(1099511628211);
}

static uint64_t hash_value(uint64_t h,LIS_SCALAR x)
{
    uint64_t bits;
    memcpy(&bits,&x,sizeof(bits));
    return hash_word(h,bits);
}

/* Canonical order: compare numeric values and column indices independent
   of the in-row order in which the implementation stores factors. */
static void factor_stats(LIS_MATRIX A,LIS_PRECON pc,RESULT *out)
{
    out->hash=UINT64_C(14695981039346656037);
    out->slots=A->n;
    out->swaps=pc->ilutp_swap_count;
    if(A->n==2){out->diag[0]=pc->D->value[0];out->diag[1]=pc->D->value[1];}
    for(LIS_INT i=0;i<A->n;i++){
        out->hash=hash_value(out->hash,pc->D->value[i]);
        out->hash=hash_word(out->hash,pc->ilutp_colperm[i]);
        for(int side=0;side<2;side++){
            LIS_MATRIX_ILU F=side?pc->U:pc->L;
            LIS_INT prev=-1;
            out->slots+=F->nnz[i];
            if(side)out->upper_slots+=F->nnz[i];else out->lower_slots+=F->nnz[i];
            out->hash=hash_word(out->hash,F->nnz[i]);
            for(LIS_INT t=0;t<F->nnz[i];t++){
                LIS_INT best=-1;
                for(LIS_INT k=0;k<F->nnz[i];k++)
                    if(F->index[i][k]>prev && (best<0||F->index[i][k]<F->index[i][best]))best=k;
                if(best<0){out->hash=0;return;}
                prev=F->index[i][best];
                out->hash=hash_word(out->hash,prev);
                out->hash=hash_value(out->hash,F->value[i][best]);
                LIS_INT k=A->ptr[i];
                while(k<A->ptr[i+1]&&A->index[k]!=prev)k++;
                if(k==A->ptr[i+1])out->fill++;
            }
        }
    }
}

enum { ROWS=64, THREADS=4 };
static int arena_verify_destroy(LIS_MATRIX_ILU F,int *count_out)
{
    uintptr_t chunks[ROWS];
    int bad=0,count=0;
    for(void *c=F->chunk;c;){
        if(count>=ROWS||!lis_is_malloc(c)){bad=1;break;}
        chunks[count++]=(uintptr_t)c;
        c=*(void **)c;
    }
    if(count!=ROWS)bad=1;
    for(LIS_INT i=0;i<ROWS;i++){
        if(F->nnz[i]!=3){bad=1;continue;}
        for(LIS_INT k=0;k<3;k++)
            if(F->index[i][k]!=k||F->value[i][k]!=(LIS_SCALAR)(3*i+k))bad=1;
    }
    lis_matrix_ilu_destroy(F);
    for(int i=0;i<count;i++)if(lis_is_malloc((void *)chunks[i]))bad=1;
    *count_out=count;
    return bad;
}


/* Small target forces one chunk per row. Exercise ownership transfer
   after a real four-worker team, verify every chunk is reachable once,
   and verify all chunks leave the registry when the factor is destroyed. */
static int arena_case(void)
{
    LIS_MATRIX_ILU F=NULL;
    LIS_ILU_ARENA_CURSOR cursors[THREADS]={{0}};
    int bad=0,count=0,actual=0;
    if(lis_matrix_ilu_create(ROWS,1,&F)||lis_matrix_ilu_setCR(F)){
        if(F)lis_matrix_ilu_destroy(F);
        return 1;
    }
    #pragma omp parallel num_threads(THREADS) reduction(|:bad)
    {
        LIS_ILU_ARENA_CURSOR q={0};
        q.target=4;q.deferred=1;
        #pragma omp single
        actual=omp_get_num_threads();
        #pragma omp for schedule(static)
        for(LIS_INT i=0;i<ROWS;i++){
            if(lis_matrix_ilu_arena_row(F,&q,i,3)){
                bad=1;continue;
            }
            for(LIS_INT k=0;k<3;k++){
                F->index[i][k]=k;
                F->value[i][k]=(LIS_SCALAR)(3*i+k);
            }
        }
        cursors[omp_get_thread_num()]=q;
    }
    if(F->chunk||actual!=THREADS)bad=1;
    for(int t=0;t<THREADS;t++)lis_matrix_ilu_arena_finish(&cursors[t]);
    bad|=arena_verify_destroy(F,&count);
    printf("arena workers=%d chunks=%d released=%s\n",actual,count,bad?"FAIL":"yes");
    return bad;
}

#if defined(LIS_TEST_ARENA_TSAN)
/* Optional GNU ThreadSanitizer diagnostic. This libgomp may be invisible
   to TSan; annotate the existing named critical locks (not replacements)
   at their actual acquire/release boundaries. Use pthread create/join
   for the worker lifetime edges. This tests the real native arena API,
   not the entire OpenMP ILUTP scheduler. Link a fully TSan-instrumented
   static LIS archive with the two --wrap options in the documentation. */
#if !defined(__SANITIZE_THREAD__)
#error LIS_TEST_ARENA_TSAN requires GCC -fsanitize=thread
#endif
#include <pthread.h>
#include <sanitizer/tsan_interface.h>
extern void __real_GOMP_critical_name_start(void **);
extern void __real_GOMP_critical_name_end(void **);
void __wrap_GOMP_critical_name_start(void **lock)
{
    __real_GOMP_critical_name_start(lock);
    __tsan_acquire(lock);
}
void __wrap_GOMP_critical_name_end(void **lock)
{
    __tsan_release(lock);
    __real_GOMP_critical_name_end(lock);
}

typedef struct {
    LIS_MATRIX_ILU F;
    LIS_ILU_ARENA_CURSOR cursor;
    int id,attach,failed;
} ARENA_JOB;

static void *arena_worker(void *arg)
{
    ARENA_JOB *j=arg;
    j->cursor.target=4;
    j->cursor.deferred=1;
    for(LIS_INT i=j->id;i<ROWS;i+=THREADS){
        if(lis_matrix_ilu_arena_row(j->F,&j->cursor,i,3)){
            j->failed=1;break;
        }
        for(LIS_INT k=0;k<3;k++){
            j->F->index[i][k]=k;
            j->F->value[i][k]=(LIS_SCALAR)(3*i+k);
        }
    }
    if(j->attach)lis_matrix_ilu_arena_finish(&j->cursor);
    return NULL;
}

static int arena_tsan_case(void)
{
    for(int repeat=0;repeat<50;repeat++){
        LIS_MATRIX_ILU F=NULL;
        pthread_t threads[THREADS];
        ARENA_JOB jobs[THREADS]={{0}};
        int count,created=0,bad=0;
        if(lis_matrix_ilu_create(ROWS,1,&F)||lis_matrix_ilu_setCR(F)){
            if(F)lis_matrix_ilu_destroy(F);
            return 1;
        }
        for(int i=0;i<THREADS;i++){
            jobs[i].F=F;jobs[i].id=i;jobs[i].attach=repeat%2;
            if(pthread_create(&threads[i],NULL,arena_worker,&jobs[i])){bad=1;break;}
            created++;
        }
        for(int i=0;i<created;i++)pthread_join(threads[i],NULL);
        if(!(repeat%2)&&F->chunk)bad=1;
        for(int i=0;i<created;i++){
            bad|=jobs[i].failed;
            if(!(repeat%2))lis_matrix_ilu_arena_finish(&jobs[i].cursor);
        }
        bad|=arena_verify_destroy(F,&count);
        if(bad)return 1;
    }
    puts("PASS: 50 arena runs, concurrent finish and parent-only finish, 3200 chunks");
    return 0;
}
#endif

static int physical_residual(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,long double *rho)
{
    long double res=0,bs=0;
    for(LIS_INT i=0;i<A->n;i++){
        long double r=-b->value[i];
        for(LIS_INT k=A->ptr[i];k<A->ptr[i+1];k++)r+=(long double)A->value[k]*x->value[A->index[k]];
        if(!isfinite(r))return 1;
        res+=r*r;
        bs+=(long double)b->value[i]*b->value[i];
    }
    if(bs<=0)return 1;
    *rho=sqrtl(res/bs);
    return !(*rho<=1e-8);
}

/* All requests use bounded ILUTP; expected failures must match exactly. */
static int run_case_ex(const char *label,LIS_MATRIX A,LIS_VECTOR b,int flexible,
    int threads,int lazy,int restart,int reject,const char *name,const char *value,
    const char *name2,const char *value2,LIS_INT expected,RESULT *out)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR x=NULL;
    LIS_INT rc=LIS_ERR_ILL_ARG,status=-1;
    char opts[512],budget[40],nth[8];
    int bad=1;
    long double rho=0;
    memset(out,0,sizeof(*out));
    reset_config();
    snprintf(budget,sizeof(budget),"%lld",(long long)(reject?A->n:3*A->nnz));
    snprintf(nth,sizeof(nth),"%d",threads);
    test_env("ILUTP_EXPERIMENTAL_BUDGET",budget);
    test_env("ILUTP_EXPERIMENTAL_CONSISTENT_DROP","1");
    test_env("ILUTP_EXPERIMENTAL_FAST","7");
    test_env("ILUTP_EXPERIMENTAL_THREADS",nth);
    test_env("LIS184_DIRECT_CSR","1");
    test_env("LIS184_ARENA_TARGET","65536");
    if(lazy)test_env(flexible?"LIS183_LAZY_FGMRES":"LIS186_LAZY_GMRES","1");
    if(name)test_env(name,value);
    if(name2)test_env(name2,value2);
    snprintf(opts,sizeof(opts),
        "-i %s -p ilut -ilutp 1 -ilutp_full 0 -ilutp_symbolic 0 "
        "-ilutp_reuse 0 -ilutp_threshold 0.1 -ilut_drop 1e-4 "
        "-ilut_rate 1.6 -ilut_equil 0 -ilut_row_scale 0 "
        "-scale none -restart %d -maxiter 300 -tol 1e-10 -print none",
        flexible?"fgmres":"gmres",restart);
    if(lis_solver_create(&solver)||lis_vector_duplicate(A,&x)||
       lis_solver_set_option(opts,solver)||lis_solver_set_num_threads(solver,1))goto done;
    solver->A=A;
    rc=lis_precon_create(solver,&pc);
    if(expected!=LIS_SUCCESS){bad=(rc!=expected);goto done;}
    if(rc||!pc||!pc->L||!pc->U||!pc->D)goto done;
    factor_stats(A,pc,out);
    if(!out->hash||out->slots>(uint64_t)3*A->nnz)goto done;
    lis_vector_set_all(0,x);
    rc=lis_solve_kernel(A,b,x,solver,pc);
    lis_solver_get_status(solver,&status);
    if(rc||status)goto done;
    out->iterations=solver->iter;
    /* Native lis_solve_kernel deliberately retains its workspace on success.
       Fail before dereferencing if the ownership/lifetime contract changes:
       check the exact layout, registry, every live vector and its values. */
    if(!solver->work||!lis_is_malloc(solver->work)||
       solver->worklen!=(flexible?2*restart+5:restart+5))goto done;
    for(LIS_INT k=0;k<solver->worklen;k++)if(solver->work[k]){
        if(!lis_is_malloc(solver->work[k])||
           !solver->work[k]->value||!lis_is_malloc(solver->work[k]->value))goto done;
        if(k)out->work_count++;
    }
    if(!solver->work[0]||out->work_count<2)goto done;
    if(physical_residual(A,b,x,&rho))goto done;
    /* Explicitly exercise NULL-tolerant destruction of partially populated
       workspace and verify the owner is reset. */
    if(lis_solver_work_destroy(solver)||solver->work||solver->worklen)goto done;
    bad=0;
done:
    /* Keep extended precision in certification, but print a double to
       avoid native MinGW CRT long-double varargs formatting differences. */
    printf("%s rc=%d status=%d rho=%.3g slots=%llu hash=%016llx iter=%d fill=%d swaps=%d work=%d\n",
        label,(int)rc,(int)status,(double)rho,
        (unsigned long long)out->slots,(unsigned long long)out->hash,
        (int)out->iterations,(int)out->fill,(int)out->swaps,(int)out->work_count);
    if(bad)fprintf(stderr,"FAIL: %s expected setup rc=%d\n",label,(int)expected);
    if(solver){solver->precon=NULL;lis_solver_destroy(solver);}
    if(pc)lis_precon_destroy(pc);
    if(x)lis_vector_destroy(x);
    reset_config();
    return bad;
}

static int run_case(const char *label,LIS_MATRIX A,LIS_VECTOR b,int flexible,
    int threads,int lazy,int restart,int reject,const char *name,const char *value,
    LIS_INT expected,RESULT *out)
{
    return run_case_ex(label,A,b,flexible,threads,lazy,restart,reject,name,value,
        NULL,NULL,expected,out);
}

/* Public solve API must scope an explicit solver-thread override even
   when the caller's OpenMP setting is greater than one. */
static int public_solve_case(LIS_MATRIX A,LIS_VECTOR b)
{
    LIS_SOLVER solver=NULL;
    LIS_VECTOR x=NULL;
    LIS_INT status=-1,rc=-1;
    int bad=1,saved=omp_get_max_threads();
    long double rho=0;
    char budget[40];
    reset_config();
    snprintf(budget,sizeof(budget),"%lld",(long long)3*A->nnz);
    test_env("ILUTP_EXPERIMENTAL_BUDGET",budget);
    test_env("ILUTP_EXPERIMENTAL_CONSISTENT_DROP","1");
    test_env("ILUTP_EXPERIMENTAL_FAST","7");
    test_env("ILUTP_EXPERIMENTAL_THREADS","4");
    test_env("LIS184_DIRECT_CSR","1");
    test_env("LIS186_LAZY_GMRES","1");
    if(lis_solver_create(&solver)||lis_vector_duplicate(A,&x)||
       lis_solver_set_option("-i gmres -p ilut -ilutp 1 -ilutp_full 0 -ilutp_symbolic 0 "
          "-ilutp_threshold 0.1 -ilut_drop 1e-4 -ilut_rate 1.6 "
          "-ilut_equil 0 -ilut_row_scale 0 -scale none -restart 80 -maxiter 300 -tol 1e-10 -print none",solver)||
       lis_solver_set_num_threads(solver,1))goto done;
    lis_vector_set_all(0,x);
    omp_set_num_threads(4);
    rc=lis_solve(A,b,x,solver);
    lis_solver_get_status(solver,&status);
    if(rc||status||omp_get_max_threads()!=4||physical_residual(A,b,x,&rho))goto done;
    /* The public solve entry point must propagate the distinct budget
       status, including retcode, and restore the caller's thread scope. */
    test_env("ILUTP_EXPERIMENTAL_BUDGET","1");
    rc=lis_solve(A,b,x,solver);
    lis_solver_get_status(solver,&status);
    if(rc!=LIS_ERR_ILUTP_BUDGET||status!=LIS_ERR_ILUTP_BUDGET||
       omp_get_max_threads()!=4)goto done;
    bad=0;
done:
    omp_set_num_threads(saved);
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    reset_config();
    printf("public-solve certification and budget propagation rc=%d status=%d rho=%.3g %s\n",(int)rc,(int)status,(double)rho,bad?"FAIL":"PASS");
    return bad;
}

/* Keep two independently configured solvers alive at once. The hostile
 * legacy environment is constant during the explicit-policy solves. */
static int live_memory_solve(LIS_SOLVER s,LIS_MATRIX A,LIS_VECTOR b,RESULT *out)
{
    LIS_PRECON pc=NULL;
    LIS_VECTOR x=NULL;
    LIS_INT rc=LIS_ERR_ILL_ARG,status=-1;
    long double rho=0;
    int bad=1;
    memset(out,0,sizeof(*out));
    s->A=A;
    if(lis_vector_duplicate(A,&x))goto done;
    rc=lis_precon_create(s,&pc);
    if(rc)goto done;
    if(!pc->L||!pc->U||!pc->D||!pc->ilutp_colperm)goto done;
    factor_stats(A,pc,out);
    if(!out->hash || lis_vector_set_all(0,x))goto done;
    rc=lis_solve_kernel(A,b,x,s,pc);
    if(rc||lis_solver_get_status(s,&status)||status||
       physical_residual(A,b,x,&rho)||!s->work||!lis_is_malloc(s->work))goto done;
    out->iterations=s->iter;
    for(LIS_INT k=1;k<s->worklen;k++)if(s->work[k])out->work_count++;
    bad=0;
done:
    s->precon=NULL;
    lis_solver_work_destroy(s);
    if(pc)lis_precon_destroy(pc);
    if(x)lis_vector_destroy(x);
    return bad ? (rc?rc:LIS_FAILS) : LIS_SUCCESS;
}

static int per_solver_options_case(LIS_MATRIX A,LIS_VECTOR b,const RESULT *ref)
{
    const char *common="-i gmres -p ilut -ilutp 1 -ilutp_threshold 0.1 "
        "-ilut_drop 1e-4 -ilut_rate 1.6 -scale none -restart 80 "
        "-maxiter 300 -tol 1e-10 -print none";
    const char *invalid[]={
        "-ilutp_budget -1","-ilutp_budget 18446744073709551616",
        "-ilutp_threads 9","-ilutp_threads 2junk","-ilutp_fast 8",
        "-ilutp_consistent_drop 2","-ilutp_direct_csr yes",
        "-ilutp_arena_target 4095","-ilutp_arena_target 262145",
        "-ilutp_drop_l nan","-ilutp_drop_u 1.1","-ilutp_store_l -0.1",
        "-krylov_lazy 2","-ilutp_budget","-krylov_lazy "
    };
    LIS_SOLVER a=NULL,c=NULL,legacy=NULL;
    LIS_VECTOR x=NULL;
    LIS_PRECON cached=NULL;
    RESULT ra,rc,tmp;
    LIS_INT changed,status;
    int bad=1;
    char opts[700],opts_b[700],budget[64];
    reset_config();
    /* This environment would reject any legacy-configured ILUTP. */
    test_env("ILUTP_EXPERIMENTAL_BUDGET","1");
    test_env("ILUTP_EXPERIMENTAL_FAST","7junk");
    test_env("LIS185_DROP_U","bad");
    test_env("LIS186_LAZY_GMRES","1");
    test_env("LIS183_LAZY_FGMRES","1");
    snprintf(opts,sizeof(opts),"%s -ilutp_budget %llu -ilutp_threads 4 "
        "-ilutp_consistent_drop 1 -ilutp_fast 7 -ilutp_direct_csr 1 "
        "-ilutp_arena_target 65536 -krylov_lazy 1",
        common,(unsigned long long)3*A->nnz);
    snprintf(opts_b,sizeof(opts_b),"%s -ilutp_budget %llu -ilutp_threads 2 "
        "-ilutp_consistent_drop 1 -ilutp_fast 7 -ilutp_direct_csr 1 "
        "-ilutp_arena_target 65536 -krylov_lazy 0",
        common,(unsigned long long)3*A->nnz);
    if(lis_solver_create(&a)||lis_solver_create(&c)||lis_solver_create(&legacy)||
       lis_vector_duplicate(A,&x)||lis_solver_set_option_replace(opts,a)||
       lis_solver_set_option_replace(opts_b,c)||
       lis_solver_set_option((char *)common,legacy))goto done;
    for(size_t i=0;i<sizeof(invalid)/sizeof(*invalid);i++){
        if(lis_solver_set_option_replace(invalid[i],a)!=LIS_ERR_ILL_ARG){
            fprintf(stderr,"FAIL: accepted invalid option %s\n",invalid[i]);goto done;
        }
    }
    /* The incremental API retains earlier successfully parsed options;
       replacement validates a complete profile before committing it. */
    if(lis_solver_set_option("-ilutp_budget 123 -ilutp_threads 99",a)!=LIS_ERR_ILL_ARG||
       a->ilutp_memory.budget!=123||a->ilutp_memory.threads!=4||
       lis_solver_set_option_replace("-ilutp_budget 1 -ilutp_threads 99",a)!=LIS_ERR_ILL_ARG||
       a->ilutp_memory.budget!=123||a->ilutp_memory.threads!=4||
       lis_solver_set_option_replace_if_changed(opts,a,&changed)||!changed||
       lis_solver_set_option_replace_if_changed(opts,a,&changed)||changed||
       live_memory_solve(a,A,b,&ra)||live_memory_solve(c,A,b,&rc)||
       ra.hash!=ref->hash||ra.slots!=ref->slots||ra.hash!=rc.hash||
       ra.iterations!=rc.iterations||ra.work_count!=ra.iterations+3||
       rc.work_count!=c->options[LIS_OPTIONS_RESTART]+4)goto done;
    /* Changing only one solver's budget must not affect its neighbor. */
    if(lis_solver_set_option("-ilutp_budget 1",c)||
       live_memory_solve(c,A,b,&tmp)!=LIS_ERR_ILUTP_BUDGET||
       live_memory_solve(a,A,b,&tmp)||tmp.hash!=ra.hash)goto done;
    if(lis_solver_set_option_replace_if_changed(opts_b,c,&changed)||!changed||
       live_memory_solve(c,A,b,&tmp)||tmp.hash!=rc.hash||tmp.work_count!=c->options[LIS_OPTIONS_RESTART]+4)goto done;
    /* The public solve propagates the same explicit budget status. */
    if(lis_solver_set_num_threads(a,1)||lis_solver_set_num_threads(c,1)||
       lis_vector_set_all(0,x)||lis_solve(A,b,x,a)||
       lis_solver_get_status(a,&status)||status||
       lis_solver_set_option("-ilutp_budget 1",c)||
       lis_solve(A,b,x,c)!=LIS_ERR_ILUTP_BUDGET||
       lis_solver_get_status(c,&status)||status!=LIS_ERR_ILUTP_BUDGET||
       lis_solver_set_option_replace(opts_b,c))goto done;
    /* Both FGMRES lazy/eager choices also override the legacy value. */
    if(lis_solver_set_option("-i fgmres",a)||lis_solver_set_option("-i fgmres",c)||
       live_memory_solve(a,A,b,&tmp)||tmp.work_count!=2*tmp.iterations+2||
       live_memory_solve(c,A,b,&tmp)||tmp.work_count!=2*c->options[LIS_OPTIONS_RESTART]+4)goto done;
    /* A changed explicit budget must invalidate an existing sequence factor. */
    if(lis_solver_set_option("-i gmres",a)||
       lis_solver_sequence_prepare_precon(A,a,&cached)||!cached||
       lis_solver_set_option("-ilutp_budget 1",a)||
       lis_solver_sequence_prepare_precon(A,a,&cached)!=LIS_ERR_ILUTP_BUDGET||
       cached||a->sequence_precon)goto done;
    /* Explicit zero disables the whole bounded group, ignoring even a
       malformed legacy budget/drop. The public solve must succeed. */
    if(lis_solver_set_option("-ilutp_budget 0 -krylov_lazy 0",a)||
       lis_vector_set_all(0,x)||lis_solve(A,b,x,a)||
       lis_solver_get_status(a,&status)||status)goto done;
    {
        long double rho=0;
        if(physical_residual(A,b,x,&rho))goto done;
    }
    if(live_memory_solve(legacy,A,b,&tmp)!=LIS_ERR_ILL_ARG)goto done;
    /* Restore a valid legacy environment; default profile still observes it. */
    test_env("ILUTP_EXPERIMENTAL_FAST","7");
    test_env("LIS185_DROP_U",NULL);
    if(live_memory_solve(legacy,A,b,&tmp)!=LIS_ERR_ILUTP_BUDGET)goto done;
    /* A full unsigned 64-bit budget is accepted without truncation. */
    if(lis_solver_set_option("-ilutp_budget 18446744073709551615",c)||
       c->ilutp_memory.budget!=UINT64_MAX)goto done;
    /* Explicit split-drop matches historical numeric policy. */
    snprintf(budget,sizeof(budget),"-ilutp_budget %llu",(unsigned long long)3*A->nnz);
    if(lis_solver_set_option(budget,c)||
       lis_solver_set_option("-i gmres -ilutp_drop_l 0.1 -ilutp_store_l 0.2",c)||
       live_memory_solve(c,A,b,&tmp)||tmp.hash==ref->hash||tmp.slots>=ref->slots||
       lis_solver_set_option("-ILUTP_DROP_L DEFAULT -ilutp_store_l DeFaUlT",c)||
       live_memory_solve(c,A,b,&tmp)||tmp.hash!=ref->hash)goto done;
    /* A valid split-drop policy is never silently replaced by uniform
       dropping when serial setup is selected. Zero pivot threshold and
       incompatible preconditioners also reject the bounded request. */
    if(lis_solver_set_option("-ilutp_threads 1 -ilutp_drop_l 0.1",c)||
       live_memory_solve(c,A,b,&tmp)!=LIS_ERR_NOT_IMPLEMENTED||
       lis_solver_set_option("-ilutp_threads 2 -ilutp_drop_l default -ilutp_threshold 0",c)||
       live_memory_solve(c,A,b,&tmp)!=LIS_ERR_NOT_IMPLEMENTED||
       lis_solver_set_option("-ilutp_threshold 0.1",c))goto done;
    /* Refuse contradictory requests rather than silently using unbounded ILUT. */
    if(lis_solver_set_option("-p jacobi",c)||
       live_memory_solve(c,A,b,&tmp)!=LIS_ERR_NOT_IMPLEMENTED)goto done;
    if(strcmp(getenv("ILUTP_EXPERIMENTAL_BUDGET"),"1")||
       strcmp(getenv("LIS186_LAZY_GMRES"),"1")||
       strcmp(getenv("LIS183_LAZY_FGMRES"),"1"))goto done;
    /* Legacy direct-CSR without its budget must remain a no-op. */
    reset_config();
    if(live_memory_solve(legacy,A,b,&ra))goto done;
    test_env("LIS184_DIRECT_CSR","1");
    if(live_memory_solve(legacy,A,b,&tmp)||tmp.hash!=ra.hash||
       tmp.slots!=ra.slots||tmp.iterations!=ra.iterations)goto done;
    bad=0;
done:
    if(a)lis_solver_destroy(a);
    if(c)lis_solver_destroy(c);
    if(legacy)lis_solver_destroy(legacy);
    if(x)lis_vector_destroy(x);
    reset_config();
    printf("per-solver memory options: isolation, validation, profile reset, sequence rebuild %s\n",bad?"FAIL":"PASS");
    return bad;
}

/* The same option key/value is accepted through direct option2 and the
   actual command-line tokenizer used by lis_initialize. */
static int memory_keyword_case(void)
{
    LIS_SOLVER s=NULL;
    LIS_ARGS args=NULL,p;
    char *argv[]={"test","-ILUTP_DROP_U","DEFAULT","-ILUTP_STORE_L","DeFaUlT"};
    int bad=1;
    if(lis_solver_create(&s)||
       lis_solver_set_option("-ilutp_drop_l 0.1 -ilutp_drop_u 0.2 -ilutp_store_l 0.3",s)||
       lis_solver_set_option2("-ILUTP_DROP_L","DEFAULT",s)||
       s->ilutp_memory.drop_l!=-1.0||
       lis_arg2args((LIS_INT)(sizeof(argv)/sizeof(*argv)),argv,&args))goto done;
    for(p=args->next;p!=args;p=p->next)
        if(lis_solver_set_option2(p->arg1,p->arg2,s))goto done;
    if(s->ilutp_memory.drop_u!=-1.0||s->ilutp_memory.store_l!=-1.0)goto done;
    bad=0;
done:
    if(args)lis_args_free(args);
    if(s)lis_solver_destroy(s);
    printf("memory keyword: mixed-case option2 and CLI %s\n",bad?"FAIL":"PASS");
    return bad;
}

/* Inspect live inner work at construction: eager GMRES allocates m+4
   full vectors (excluding work[0]); lazy initially allocates only 3.
   In both directions, poison the legacy flag with the opposite value. */
static int hybrid_lazy_options_case(LIS_MATRIX A)
{
    LIS_SOLVER s=NULL,inner;
    LIS_PRECON pc=NULL;
    int bad=1;
    reset_config();
    test_env("ILUTP_EXPERIMENTAL_BUDGET","invalid");
    for(int lazy=0;lazy<=1;lazy++){
        LIS_INT count=0;
        test_env("LIS186_LAZY_GMRES",lazy?"0":"1");
        if(lis_solver_create(&s)||
           lis_solver_set_option("-i fgmres -p hybrid -hybrid_i gmres -hybrid_p ilut "
             "-hybrid_maxiter 3 -hybrid_restart 12 -ilutp 1 -ilutp_budget 0 -scale none "
             "-opencl_krylov_lazy_max_bytes 0",s)||
           lis_solver_set_option(lazy?"-krylov_lazy 1":"-krylov_lazy 0",s))goto done;
        s->A=A;
        if(lis_precon_create(s,&pc)||!(inner=pc->solver)||
           inner->krylov_lazy!=lazy||!s->opencl_krylov_lazy_cap_configured||
           inner->opencl_krylov_lazy_cap_configured||inner->opencl_krylov_lazy_max_bytes||
           inner->options[LIS_OPTIONS_RESTART]!=12||
           inner->worklen!=17||!inner->work||!lis_is_malloc(inner->work))goto done;
        for(LIS_INT k=1;k<inner->worklen;k++)if(inner->work[k]){
            if(!lis_is_malloc(inner->work[k]))goto done;
            count++;
        }
        if(count!=(lazy?3:16))goto done;
        lis_precon_destroy(pc);pc=NULL;
        lis_solver_destroy(s);s=NULL;
    }
    bad=0;
done:
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    reset_config();
    printf("Hybrid inner GMRES workspace: eager=16 lazy=3 %s\n",bad?"FAIL":"PASS");
    return bad;
}

/* End-to-end isolation when the outer policy explicitly disables bounded
   ILUTP. A poisoned legacy budget would reject an ILUTP child still reading
   the environment. Exercise both extracted and direct-view RAS paths. */
static int nested_memory_options_case(LIS_MATRIX A,LIS_VECTOR b)
{
    const char *profiles[]={
        "-p hybrid -hybrid_i gmres -hybrid_p ilut -hybrid_maxiter 3",
        "-p ilut -ilut_ras_overlap 1 -ilut_ras_domains 2 -ilut_ras_view 0",
        "-p ilut -ilut_ras_overlap 1 -ilut_ras_domains 2 -ilut_ras_view 1",
        "-p ilut -ilut_ras_overlap 1 -ilut_ras_domains 2 -ilut_schur 1",
        "-p mfamg_ilutp"
    };
    LIS_SOLVER s=NULL;
    LIS_VECTOR x=NULL,basis=NULL;
    int bad=1;
    char opts[512];
    reset_config();
    test_env("ILUTP_EXPERIMENTAL_BUDGET","invalid");
    test_env("LIS185_DROP_U","bad");
    test_env("LIS186_LAZY_GMRES","1");
    test_env("LIS183_LAZY_FGMRES","1");
    if(lis_vector_duplicate(A,&x)||lis_vector_duplicate(A,&basis)||
       lis_vector_set_all(1,basis))goto done;
    for(size_t i=0;i<sizeof(profiles)/sizeof(*profiles);i++){
        for(int explicit_policy=0;explicit_policy<=1;explicit_policy++){
            LIS_INT rc,status=-1;
            long double rho=INFINITY;
            int n=snprintf(opts,sizeof(opts),"-i fgmres -ilutp 1 -ilutp_threshold 0.1 "
                "-ilut_drop 1e-4 -ilut_rate 1.6 -scale none -restart 80 "
                "-maxiter 300 -tol 1e-10 -print none %s %s",profiles[i],
                explicit_policy?"-ilutp_budget 0 -krylov_lazy 0":"");
            if(n<0||(size_t)n>=sizeof(opts)||lis_solver_create(&s)||
               lis_solver_set_option(opts,s)||lis_solver_set_num_threads(s,1)||
               lis_vector_set_all(0,x))goto done;
            if(i==4 && lis_solver_set_near_nullspace(s,1,&basis))goto done;
            rc=lis_solve(A,b,x,s);
            if(lis_solver_get_status(s,&status))goto done;
            if((explicit_policy && (rc||status||physical_residual(A,b,x,&rho)))||
               (!explicit_policy && rc!=LIS_ERR_ILL_ARG)){
                fprintf(stderr,"nested policy FAIL profile=%s explicit=%d rc=%d status=%d rho=%g\n",
                    profiles[i],explicit_policy,(int)rc,(int)status,(double)rho);
                goto done;
            }
            lis_solver_destroy(s);s=NULL;
        }
    }
    bad=0;
done:
    if(s)lis_solver_destroy(s);
    if(x)lis_vector_destroy(x);
    if(basis)lis_vector_destroy(basis);
    reset_config();
    printf("nested memory options: Hybrid, RAS, RAS view, Schur, MFAMG_ILUTP %s\n",bad?"FAIL":"PASS");
    return bad;
}

static int create_matrix(int side,LIS_MATRIX *A,LIS_VECTOR *b)
{
    LIS_INT n=side>0?side*side:2,k=0,*ptr=NULL,*idx=NULL;
    LIS_SCALAR *val=NULL;
    int bad=1;
    if(lis_matrix_create(LIS_COMM_WORLD,A)||lis_matrix_set_size(*A,0,n)||
       lis_matrix_malloc_csr(n,side>0?5*n:4,&ptr,&idx,&val))goto done;
    for(LIS_INT i=0;i<n;i++){
        ptr[i]=k;
        if(side>0){
            if(i>=side){idx[k]=i-side;val[k++]=-1;}
            if(i%side){idx[k]=i-1;val[k++]=-1;}
            idx[k]=i;val[k++]=4.05;
            if(i%side!=side-1){idx[k]=i+1;val[k++]=-1;}
            if(i+side<n){idx[k]=i+side;val[k++]=-1;}
        }else if(side==0){
            idx[k]=0;val[k++]=i?1:1e-14;
            idx[k]=1;val[k++]=i?2:1;
        }else{
            /* Analytic reference: [4,-1;-1,4]. */
            idx[k]=0;val[k++]=i?-1:4;
            idx[k]=1;val[k++]=i?4:-1;
        }
    }
    ptr[n]=k;
    if(lis_matrix_set_csr(k,ptr,idx,val,*A))goto done;
    ptr=NULL;idx=NULL;val=NULL;
    if(lis_matrix_assemble(*A)||lis_vector_duplicate(*A,b))goto done;
    for(LIS_INT i=0;i<n;i++){
        (*b)->value[i]=0;
        for(LIS_INT j=(*A)->ptr[i];j<(*A)->ptr[i+1];j++)
            (*b)->value[i]+=(*A)->value[j]*(1.0+((*A)->index[j]%7)*0.125);
    }
    bad=0;
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(val)lis_free(val);
    return bad;
}
#endif

int main(int argc,char **argv)
{
#if (defined(__linux__) || (defined(_WIN64) && defined(__MINGW32__))) && defined(_OPENMP) && (defined(__GNUC__) || defined(__clang__)) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG) && !defined(LIS_ENABLE_OPENCL)
    LIS_MATRIX A=NULL,P=NULL,S=NULL;
    LIS_VECTOR b=NULL,pb=NULL,sb=NULL;
    RESULT serial,par,eager,lazy,tmp,zero,pivot_serial,split;
    int bad=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8){puts("SKIP");return 77;}
    if(lis_initialize(&argc,&argv))return 1;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    #if defined(LIS_TEST_ARENA_TSAN)
    bad=arena_tsan_case();lis_finalize();return bad;
    #endif
    if(omp_get_thread_limit()<4){lis_finalize();puts("SKIP: requires four setup workers");return 77;}
    if(!lis_ilutp_bounded_profile_supported_internal()||error_priority_case()||
       lis_vector_destroy(NULL)||arena_case()||create_matrix(20,&A,&b)||
       create_matrix(0,&P,&pb)||create_matrix(-1,&S,&sb))goto done;
    if(run_case("serial",A,b,0,1,0,80,0,NULL,NULL,LIS_SUCCESS,&serial)||
       run_case("parallel",A,b,0,4,0,80,0,NULL,NULL,LIS_SUCCESS,&par)||
       run_case("parallel-2",A,b,0,2,0,80,0,NULL,NULL,LIS_SUCCESS,&tmp))goto done;
    if(!par.fill||par.iterations<4||par.slots!=tmp.slots||par.hash!=tmp.hash||
       serial.slots!=par.slots||serial.hash!=par.hash){
        fprintf(stderr,"FAIL: fill-in or canonical factor parity\n");goto done;
    }
    /* Repeatedly wake idle workers, reject limited budgets and build a
       fresh valid factor. A stuck or lost condition wakeup must time out
       in CI. Require the split policy so success cannot be serial fallback. */
    {
        int team=omp_get_thread_limit()>=8?8:4;
        for(int repeat=0;repeat<6;repeat++){
            if(run_case_ex("queue-stress-reject",A,b,0,team,0,20,1,
                "LIS185_DROP_L","0.0001",NULL,NULL,LIS_ERR_ILUTP_BUDGET,&tmp)||
               run_case_ex("queue-stress-split",A,b,0,team,0,80,0,
                "LIS185_DROP_L","0.0001",repeat==0?"LIS_EXPERIMENTAL_TRACE":NULL,
                repeat==0?"1":NULL,LIS_SUCCESS,&tmp)||
               par.slots!=tmp.slots||par.hash!=tmp.hash)goto done;
        }
        printf("bounded queue stress workers=%d repeats=6 PASS\n",team);
    }
    if(run_case("split-parallel",A,b,0,4,0,80,0,"LIS185_DROP_L","0.0001",LIS_SUCCESS,&tmp)||
       par.hash!=tmp.hash||par.slots!=tmp.slots)goto done;
    if(run_case_ex("split-active",A,b,0,4,0,80,0,"LIS185_DROP_L","0.1",
           "LIS185_STORE_L","0.2",LIS_SUCCESS,&split)||
       split.hash==par.hash||split.slots>=par.slots||
       run_case_ex("split-active-2",A,b,0,2,0,80,0,"LIS185_DROP_L","0.1",
           "LIS185_STORE_L","0.2",LIS_SUCCESS,&tmp)||
       split.hash!=tmp.hash||split.slots!=tmp.slots)goto done;
    /* Hand-derived two-row reference: dropping the lower multiplier
       -1/4 BEFORE elimination leaves the second diagonal 4; dropping
       it only at storage retains the Schur-complement diagonal 15/4.
       Both store no L entries, but keep the one U entry. */
    if(run_case("split-reference-eliminate",S,sb,0,4,0,20,0,
           "LIS185_DROP_L","0.3",LIS_SUCCESS,&tmp)||
       tmp.slots!=3||tmp.lower_slots!=0||tmp.upper_slots!=1||fabs(tmp.diag[0]-0.25)>1e-14||fabs(tmp.diag[1]-0.25)>1e-14||
       run_case_ex("split-reference-store",S,sb,0,4,0,20,0,
           "LIS185_DROP_L","0.01","LIS185_STORE_L","0.3",LIS_SUCCESS,&tmp)||
       tmp.slots!=3||tmp.lower_slots!=0||tmp.upper_slots!=1||fabs(tmp.diag[0]-0.25)>1e-14||fabs(tmp.diag[1]-4.0/15.0)>1e-14||
       run_case("split-reference-upper",S,sb,0,4,0,20,0,
           "LIS185_DROP_U","0.9",LIS_SUCCESS,&tmp)||
       tmp.slots!=3||tmp.lower_slots!=1||tmp.upper_slots!=0||fabs(tmp.diag[1]-0.25)>1e-14)goto done;
    if(public_solve_case(A,b)||per_solver_options_case(A,b,&par)||
       memory_keyword_case()||hybrid_lazy_options_case(A)||
       nested_memory_options_case(A,b))goto done;
    for(int flexible=0;flexible<2;flexible++){
        /* At restart 80, work[0] excluded: GMRES m+4, FGMRES 2*m+4. */
        if(run_case(flexible?"fgmres-eager":"gmres-eager",A,b,flexible,4,0,80,0,NULL,NULL,LIS_SUCCESS,&eager)||
           run_case(flexible?"fgmres-lazy":"gmres-lazy",A,b,flexible,4,1,80,0,NULL,NULL,LIS_SUCCESS,&lazy)||
           eager.iterations!=lazy.iterations||eager.hash!=lazy.hash||
           eager.work_count!=(flexible?164:84)||lazy.work_count!=(flexible?2*lazy.iterations+2:lazy.iterations+3)||
           lazy.work_count>=eager.work_count||lazy.iterations<4)goto done;
        if(run_case("lazy-restart",A,b,flexible,4,1,3,0,NULL,NULL,LIS_SUCCESS,&tmp)||
           tmp.iterations<=3||tmp.work_count!=(flexible?8:6))goto done;
    }
    if(run_case("budget-reject-parallel",A,b,0,4,0,20,1,NULL,NULL,LIS_ERR_ILUTP_BUDGET,&tmp)||
       run_case("budget-reject-serial",A,b,0,1,0,20,1,NULL,NULL,LIS_ERR_ILUTP_BUDGET,&tmp)||
       run_case("invalid-fast",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_FAST","7junk",LIS_ERR_ILL_ARG,&tmp)||
       run_case("invalid-threads",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_THREADS","9",LIS_ERR_ILL_ARG,&tmp)||
       run_case("invalid-arena",A,b,0,4,0,20,0,"LIS184_ARENA_TARGET","1",LIS_ERR_ILL_ARG,&tmp)||
       run_case("budget-below-diagonal",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_BUDGET","1",LIS_ERR_ILUTP_BUDGET,&tmp)||
       run_case("invalid-direct",A,b,0,4,0,20,0,"LIS184_DIRECT_CSR","2",LIS_ERR_ILL_ARG,&tmp)||
       run_case("invalid-consistent",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_CONSISTENT_DROP","yes",LIS_ERR_ILL_ARG,&tmp)||
       run_case("split-rejected",A,b,0,1,0,20,0,"LIS185_DROP_L","0.01",LIS_ERR_NOT_IMPLEMENTED,&tmp)||
       run_case("consistent-zero",P,pb,0,4,0,20,0,"ILUTP_EXPERIMENTAL_CONSISTENT_DROP","0",LIS_SUCCESS,&zero)||zero.swaps<1||
       run_case_ex("consistent-zero-split",A,b,0,4,0,20,0,
           "ILUTP_EXPERIMENTAL_CONSISTENT_DROP","0","LIS185_DROP_L","0.01",LIS_ERR_NOT_IMPLEMENTED,&tmp)||
       run_case("pivot-serial",P,pb,0,1,0,20,0,NULL,NULL,LIS_SUCCESS,&pivot_serial)||
       run_case("pivot-fallback",P,pb,0,4,0,20,0,NULL,NULL,LIS_SUCCESS,&tmp)||
       tmp.swaps<1||tmp.swaps!=pivot_serial.swaps||tmp.hash!=pivot_serial.hash||tmp.slots!=pivot_serial.slots||
       run_case("pivot-split-rejected",P,pb,0,4,0,20,0,"LIS185_DROP_L","0.0001",LIS_ERR_NOT_IMPLEMENTED,&tmp))goto done;
    bad=0;
done:
    if(bad)fprintf(stderr,"FAIL: bounded ILUTP regression\n");
    if(b)lis_vector_destroy(b);
    if(pb)lis_vector_destroy(pb);
    if(sb)lis_vector_destroy(sb);
    if(A)lis_matrix_destroy(A);
    if(P)lis_matrix_destroy(P);
    if(S)lis_matrix_destroy(S);
    reset_config();
    lis_finalize();
    return bad;
#else
    (void)argc;(void)argv;puts("SKIP: requires Linux or MinGW-w64 real-double int32 OpenMP");return 77;
#endif
}
