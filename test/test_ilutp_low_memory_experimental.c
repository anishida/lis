/* Native bounded ILUTP/lazy Krylov regressions, no external matrices. */
#if defined(__linux__)
#define _POSIX_C_SOURCE 200809L
#endif
#include "lislib.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__linux__) && defined(_OPENMP) && (defined(__GNUC__) || defined(__clang__)) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG) && !defined(LIS_ENABLE_OPENCL)
typedef struct {
    uint64_t hash, slots;
    LIS_INT iterations, swaps, fill, work_count;
} RESULT;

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
    for(int k=0;names[k];k++) unsetenv(names[k]);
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
    for(LIS_INT i=0;i<A->n;i++){
        out->hash=hash_value(out->hash,pc->D->value[i]);
        out->hash=hash_word(out->hash,pc->ilutp_colperm[i]);
        for(int side=0;side<2;side++){
            LIS_MATRIX_ILU F=side?pc->U:pc->L;
            LIS_INT prev=-1;
            out->slots+=F->nnz[i];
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

/* All requests use bounded ILUTP; expected failures must match exactly. */
static int run_case(const char *label,LIS_MATRIX A,LIS_VECTOR b,int flexible,
    int threads,int lazy,int restart,int reject,const char *name,const char *value,
    LIS_INT expected,RESULT *out)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR x=NULL;
    LIS_INT rc=LIS_ERR_ILL_ARG,status=-1;
    char opts[512],budget[40],nth[8];
    int bad=1;
    long double res=0,bs=0;
    memset(out,0,sizeof(*out));
    reset_config();
    snprintf(budget,sizeof(budget),"%lld",(long long)(reject?A->n:3*A->nnz));
    snprintf(nth,sizeof(nth),"%d",threads);
    setenv("ILUTP_EXPERIMENTAL_BUDGET",budget,1);
    setenv("ILUTP_EXPERIMENTAL_CONSISTENT_DROP","1",1);
    setenv("ILUTP_EXPERIMENTAL_FAST","7",1);
    setenv("ILUTP_EXPERIMENTAL_THREADS",nth,1);
    setenv("LIS184_DIRECT_CSR","1",1);
    setenv("LIS184_ARENA_TARGET","65536",1);
    if(lazy)setenv(flexible?"LIS183_LAZY_FGMRES":"LIS186_LAZY_GMRES","1",1);
    if(name)setenv(name,value,1);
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
    for(LIS_INT k=1;k<solver->worklen;k++)if(solver->work[k])out->work_count++;
    /* Independent residual from original CSR, not solver recurrence. */
    for(LIS_INT i=0;i<A->n;i++){
        long double r=-b->value[i];
        for(LIS_INT k=A->ptr[i];k<A->ptr[i+1];k++)r+=(long double)A->value[k]*x->value[A->index[k]];
        if(!isfinite(r))goto done;
        res+=r*r;
        bs+=(long double)b->value[i]*b->value[i];
    }
    bad=!(sqrtl(res/bs)<=1e-8);
done:
    printf("%s rc=%d status=%d rho=%.3Lg slots=%llu hash=%016llx iter=%d fill=%d swaps=%d work=%d\n",
        label,(int)rc,(int)status,bs?sqrtl(res/bs):0.L,
        (unsigned long long)out->slots,(unsigned long long)out->hash,
        (int)out->iterations,(int)out->fill,(int)out->swaps,(int)out->work_count);
    if(bad)fprintf(stderr,"FAIL: %s expected setup rc=%d\n",label,(int)expected);
    if(solver){solver->precon=NULL;lis_solver_destroy(solver);}
    if(pc)lis_precon_destroy(pc);
    if(x)lis_vector_destroy(x);
    reset_config();
    return bad;
}

static int create_matrix(int side,LIS_MATRIX *A,LIS_VECTOR *b)
{
    LIS_INT n=side?side*side:2,k=0,*ptr=NULL,*idx=NULL;
    LIS_SCALAR *val=NULL;
    int bad=1;
    if(lis_matrix_create(LIS_COMM_WORLD,A)||lis_matrix_set_size(*A,0,n)||
       lis_matrix_malloc_csr(n,side?5*n:4,&ptr,&idx,&val))goto done;
    for(LIS_INT i=0;i<n;i++){
        ptr[i]=k;
        if(side){
            if(i>=side){idx[k]=i-side;val[k++]=-1;}
            if(i%side){idx[k]=i-1;val[k++]=-1;}
            idx[k]=i;val[k++]=4.05;
            if(i%side!=side-1){idx[k]=i+1;val[k++]=-1;}
            if(i+side<n){idx[k]=i+side;val[k++]=-1;}
        }else{
            idx[k]=0;val[k++]=i?1:1e-14;
            idx[k]=1;val[k++]=i?2:1;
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
#if defined(__linux__) && defined(_OPENMP) && (defined(__GNUC__) || defined(__clang__)) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG) && !defined(LIS_ENABLE_OPENCL)
    LIS_MATRIX A=NULL,P=NULL;
    LIS_VECTOR b=NULL,pb=NULL;
    RESULT serial,par,eager,lazy,tmp,zero;
    int bad=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8){puts("SKIP");return 77;}
    if(lis_initialize(&argc,&argv))return 1;
    omp_set_num_threads(1);
    if(create_matrix(20,&A,&b)||create_matrix(0,&P,&pb))goto done;
    if(run_case("serial",A,b,0,1,0,80,0,NULL,NULL,LIS_SUCCESS,&serial)||
       run_case("parallel",A,b,0,4,0,80,0,NULL,NULL,LIS_SUCCESS,&par)||
       run_case("parallel-2",A,b,0,2,0,80,0,NULL,NULL,LIS_SUCCESS,&tmp))goto done;
    if(!par.fill||par.iterations<4||par.slots!=tmp.slots||par.hash!=tmp.hash||
       serial.slots!=par.slots||serial.hash!=par.hash){
        fprintf(stderr,"FAIL: fill-in or canonical factor parity\n");goto done;
    }
    if(run_case("split-parallel",A,b,0,4,0,80,0,"LIS185_DROP_L","0.0001",LIS_SUCCESS,&tmp)||
       par.hash!=tmp.hash||par.slots!=tmp.slots)goto done;
    for(int flexible=0;flexible<2;flexible++){
        if(run_case(flexible?"fgmres-eager":"gmres-eager",A,b,flexible,4,0,80,0,NULL,NULL,LIS_SUCCESS,&eager)||
           run_case(flexible?"fgmres-lazy":"gmres-lazy",A,b,flexible,4,1,80,0,NULL,NULL,LIS_SUCCESS,&lazy)||
           eager.iterations!=lazy.iterations||eager.hash!=lazy.hash||
           lazy.work_count>=eager.work_count||lazy.iterations<4)goto done;
        if(run_case("lazy-restart",A,b,flexible,4,1,3,0,NULL,NULL,LIS_SUCCESS,&tmp)||
           tmp.iterations<=3)goto done;
    }
    if(run_case("budget-OOM",A,b,0,4,0,20,1,NULL,NULL,LIS_OUT_OF_MEMORY,&tmp)||
       run_case("invalid-fast",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_FAST","7junk",LIS_ERR_ILL_ARG,&tmp)||
       run_case("invalid-threads",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_THREADS","9",LIS_ERR_ILL_ARG,&tmp)||
       run_case("invalid-arena",A,b,0,4,0,20,0,"LIS184_ARENA_TARGET","1",LIS_ERR_ILL_ARG,&tmp)||
       run_case("budget-below-diagonal",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_BUDGET","1",LIS_OUT_OF_MEMORY,&tmp)||
       run_case("invalid-direct",A,b,0,4,0,20,0,"LIS184_DIRECT_CSR","2",LIS_ERR_ILL_ARG,&tmp)||
       run_case("invalid-consistent",A,b,0,4,0,20,0,"ILUTP_EXPERIMENTAL_CONSISTENT_DROP","yes",LIS_ERR_ILL_ARG,&tmp)||
       run_case("split-rejected",A,b,0,1,0,20,0,"LIS185_DROP_L","0.01",LIS_ERR_NOT_IMPLEMENTED,&tmp)||
       run_case("consistent-zero",P,pb,0,4,0,20,0,"ILUTP_EXPERIMENTAL_CONSISTENT_DROP","0",LIS_SUCCESS,&zero)||zero.swaps<1||
       run_case("pivot-fallback",P,pb,0,4,0,20,0,NULL,NULL,LIS_SUCCESS,&tmp)||tmp.swaps<1||tmp.slots==zero.slots||
       run_case("pivot-split-rejected",P,pb,0,4,0,20,0,"LIS185_DROP_L","0.0001",LIS_ERR_NOT_IMPLEMENTED,&tmp))goto done;
    bad=0;
done:
    if(b)lis_vector_destroy(b);
    if(pb)lis_vector_destroy(pb);
    if(A)lis_matrix_destroy(A);
    if(P)lis_matrix_destroy(P);
    reset_config();
    lis_finalize();
    return bad;
#else
    (void)argc;(void)argv;puts("SKIP: requires Linux real-double int32 OpenMP");return 77;
#endif
}
