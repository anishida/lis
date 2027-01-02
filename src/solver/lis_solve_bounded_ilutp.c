/* lis_solve_bounded_ilutp(): GMRES with an ILUTP factor of limited size. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "lislib.h"
#include "lis_bounded_ilutp.h"

extern int lis_ilutp_bounded_cpu_supported_internal(void);

LIS_INT lis_bounded_ilutp_supported(void)
{
#if defined(_OPENMP) && !defined(USE_MPI)
    return lis_ilutp_bounded_cpu_supported_internal()!=0;
#else
    return LIS_FALSE;
#endif
}

#if defined(_OPENMP) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_BI_ENABLED
#define LIS_BI_MAX_N 262144   /* of the parallel factorization */

extern LIS_INT lis_ilut_order_select_internal(LIS_MATRIX,LIS_INT *,uint64_t);
extern LIS_INT lis_ilut_permute_internal(LIS_MATRIX,LIS_MATRIX,const LIS_INT *,
    const LIS_INT *,const LIS_SCALAR *,const LIS_SCALAR *);
#ifdef LIS_ENABLE_OPENCL
extern void *lis_opencl_cpu_begin_internal(void);
extern void lis_opencl_solve_end(void *);
#endif

/* External vectors may refer to a subrange of another input buffer. */
static int lis_bi_overlap(const LIS_SCALAR *x,size_t nx,const LIS_SCALAR *a,size_t na)
{
    uintptr_t u=(uintptr_t)x,v=(uintptr_t)a;
    if(!nx || !na)return 0;
    return u<=v ? (v-u)/sizeof(*x)<nx : (u-v)/sizeof(*a)<na;
}

/* 1: ascending columns in every row */
static int lis_bi_sorted(LIS_MATRIX A)
{
    LIS_INT i,k;
    for(i=0;i<A->n;i++)for(k=A->ptr[i]+1;k<A->ptr[i+1];k++)if(A->index[k]<=A->index[k-1])return 0;
    return 1;
}

#define LIS_BI_TRY(e) do { err=(e);if(err)goto done; } while(0)

/* No double entry, finite values, nonzero diagonal and a symmetric pattern.
 * next[j] walks through row j while the rows are visited in order. */
static LIS_INT lis_bi_check(LIS_MATRIX A,LIS_VECTOR b,LIS_INT *next,LIS_SCALAR *scale)
{
    LIS_INT i,k;
    for(i=0;i<A->n;i++)next[i]=A->ptr[i];
    for(i=0;i<A->n;i++) {
        scale[i]=0;
        if(!isfinite(b->value[i]))return LIS_ERR_ILL_ARG;
        for(k=A->ptr[i];k<A->ptr[i+1];k++) {
            const LIS_INT j=A->index[k];
            if(j<0 || j>=A->n || !isfinite(A->value[k]))return LIS_ERR_ILL_ARG;
            if(k>A->ptr[i] && j<=A->index[k-1])return LIS_ERR_NOT_IMPLEMENTED;
            if(next[j]>=A->ptr[j+1] || A->index[next[j]]!=i)return LIS_ERR_NOT_IMPLEMENTED;
            next[j]++;
            if(j==i && A->value[k]!=0)scale[i]=1/sqrt(fabs(A->value[k]));
        }
        if(scale[i]==0)return LIS_ERR_NOT_IMPLEMENTED;
        if(!isfinite(scale[i]))return LIS_ERR_ILL_ARG;
    }
    return LIS_SUCCESS;
}

/* P = D*Q'*A*Q*D and g = D*Q'*b, then x = Q*D*y. */
static LIS_INT lis_bi_permute(LIS_MATRIX A,LIS_VECTOR b,LIS_INT *perm,LIS_INT *inv,
    const LIS_SCALAR *scale,LIS_SCALAR *d,LIS_MATRIX *P,LIS_VECTOR *g)
{
    LIS_INT err,i;
    /* This limit concerns the complete fill, by which LIS compares orderings.
     * The incomplete factor has its own limit. */
    LIS_BI_TRY(lis_ilut_order_select_internal(A,perm,(uint64_t)64*(uint64_t)A->nnz));
    for(i=0;i<A->n;i++)inv[i]=-1;
    for(i=0;i<A->n;i++) {
        const LIS_INT old=perm[i];
        if(old<0 || old>=A->n || inv[old]!=-1){err=LIS_BREAKDOWN;goto done;}
        inv[old]=i;
        d[i]=scale[old];
    }
    LIS_BI_TRY(lis_matrix_create(LIS_COMM_WORLD,P));
    LIS_BI_TRY(lis_matrix_set_size(*P,0,A->n));
    LIS_BI_TRY(lis_matrix_set_type(*P,LIS_MATRIX_CSR));
    LIS_BI_TRY(lis_ilut_permute_internal(A,*P,perm,inv,d,d));
    (*P)->is_sorted=LIS_TRUE;
    LIS_BI_TRY(lis_vector_duplicate(*P,g));
    for(i=0;i<A->n;i++) {
        (*g)->value[i]=d[i]*b->value[perm[i]];
        if(!isfinite((*g)->value[i])){err=LIS_ERR_ILL_ARG;goto done;}
    }
done:
    return err;
}

/* One factorization and solve. *entries is 0 without a factor. */
static LIS_INT lis_bi_attempt(LIS_MATRIX P,LIS_VECTOR g,LIS_VECTOR y,uint64_t limit,
    LIS_INT threads,const char *drop_l,const char *drop_u,LIS_INT maxiter,double tol,
    LIS_INT *iterations,uint64_t *entries,LIS_INT *status)
{
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT err,i;
    char text[768];
    *iterations=0;*entries=0;*status=LIS_BREAKDOWN;
    snprintf(text,sizeof(text),"-i gmres -restart 80 -krylov_lazy 1 -scale none "
        "-p ilut -ilutp 1 -ilutp_threshold 1e-12 -ilut_drop 1e-4 -ilut_rate 4000 "
        "-ilu_pivot_tol 1e-8 -ilutp_consistent_drop 1 -ilutp_fast 7 -ilutp_direct_csr 1 "
        "-ilutp_arena_target 65536 -ilutp_store_l 0 -ilutp_budget %llu -ilutp_threads %d "
        "-ilutp_drop_l %s -ilutp_drop_u %s -maxiter %d -tol %.17g",
        (unsigned long long)limit,(int)threads,drop_l,drop_u,(int)maxiter,tol);
    LIS_BI_TRY(lis_solver_create(&s));
    LIS_BI_TRY(lis_solver_set_option(text,s));
    LIS_BI_TRY(lis_solver_set_num_threads(s,1));
    LIS_BI_TRY(lis_vector_set_all(0,y));
    s->A=P;
    LIS_BI_TRY(lis_precon_create(s,&pc));
    if(!pc->L || !pc->U || !pc->D || pc->ilutp_swap_count){err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
    *entries=(uint64_t)P->n;
    for(i=0;i<P->n;i++)*entries+=(uint64_t)pc->L->nnz[i]+(uint64_t)pc->U->nnz[i];
    err=lis_solve_kernel(P,g,y,s,pc);
    (void)lis_solver_get_iter(s,iterations);
    (void)lis_solver_get_status(s,status);
    if(err==LIS_MAXITER || err==LIS_BREAKDOWN){*status=err;err=LIS_SUCCESS;}
    else if(!err && *status!=LIS_SUCCESS && *status!=LIS_MAXITER)*status=LIS_BREAKDOWN;
done:
    if(s){s->precon=NULL;lis_solver_destroy(s);}
    if(pc)lis_precon_destroy(pc);
    return err;
}

static LIS_REAL lis_bi_residual(LIS_MATRIX A,LIS_VECTOR b,const LIS_SCALAR *x)
{
    long double rr=0,bb=0;
    LIS_INT i,k;
    for(i=0;i<A->n;i++) {
        long double r=b->value[i];
        for(k=A->ptr[i];k<A->ptr[i+1];k++)r-=(long double)A->value[k]*x[A->index[k]];
        rr=hypotl(rr,r);bb=hypotl(bb,b->value[i]);
    }
    return (LIS_REAL)(bb>0?rr/bb:rr);
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_solve_bounded_ilutp"
LIS_INT lis_solve_bounded_ilutp_internal(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,uint64_t max_entries,
    LIS_INT setup_threads,LIS_INT maxiter,LIS_REAL tol,LIS_BOUNDED_ILUTP_REPORT *report,LIS_REAL accept_tol)
{
#ifndef LIS_BI_ENABLED
    (void)A;(void)b;(void)x;(void)max_entries;(void)setup_threads;(void)maxiter;(void)tol;(void)report;(void)accept_tol;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"bounded ILUTP needs a serial real FP64 OpenMP build with 32-bit indices\n");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    /* The first is the smallest factor. A factor with equal tolerances for L
     * and U follows, and a larger one after it only if the limit allows. */
    static const char *const drop[4][2]={{"0.001","0.003"},{"0.0006","0.0006"},
        {"0.001","0.001"},{"0.000697137","0.000697137"}};
    LIS_BOUNDED_ILUTP_REPORT r;
    LIS_MATRIX P=NULL,sorted=NULL;
    LIS_VECTOR g=NULL,y=NULL;
    LIS_INT *perm=NULL,*inv=NULL,err,i,k;
    LIS_SCALAR *scale=NULL,*d=NULL,*best=NULL;
    int threads,dynamic;
#ifdef LIS_ENABLE_OPENCL
    void *cpu;
#endif

    if(!A || !b || !x || b==x || !report || maxiter<1 || setup_threads<2 || setup_threads>8 ||
       !isfinite((double)tol) || !(tol>0))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid bounded ILUTP arguments\n");
        return LIS_ERR_ILL_ARG;
    }
    if(!lis_bounded_ilutp_supported() || A->matrix_type!=LIS_MATRIX_CSR || A->status<=LIS_MATRIX_ASSEMBLING ||
       A->is_scaled || A->is_splited || A->nprocs!=1 || A->n>LIS_BI_MAX_N ||
       b->precision!=LIS_PRECISION_DEFAULT || x->precision!=LIS_PRECISION_DEFAULT ||
       omp_get_level()!=0 || omp_get_thread_limit()<setup_threads)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"bounded ILUTP needs unscaled CSR, a supported build and no parallel region\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(b->n!=A->n || x->n!=A->n || A->n<1)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"the vectors do not fit the matrix\n");
        return LIS_ERR_ILL_ARG;
    }
    if(!x->value || !b->value || x->np<A->n || b->np<A->n ||
       lis_bi_overlap(x->value,A->n,b->value,A->n) ||
       lis_bi_overlap(x->value,A->n,A->value,A->nnz))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"bounded ILUTP needs separate output storage\n");
        return LIS_ERR_ILL_ARG;
    }
    memset(&r,0,sizeof(r));
    r.status=LIS_BREAKDOWN;
    r.relative_residual=NAN;
    r.max_entries=max_entries?max_entries:(uint64_t)6*(uint64_t)A->nnz;
    *report=r;
    if(r.max_entries<(uint64_t)A->n)return LIS_ERR_ILUTP_BUDGET;

#ifdef LIS_ENABLE_OPENCL
    cpu=lis_opencl_cpu_begin_internal();
    if(!cpu)return LIS_ERR_NOT_IMPLEMENTED;
#endif
    /* The factorization has its own team and expects one thread outside. */
    threads=omp_get_max_threads();dynamic=omp_get_dynamic();
    omp_set_num_threads(1);omp_set_dynamic(0);

    perm=(LIS_INT *)lis_malloc((size_t)A->n*sizeof(LIS_INT),"lis_solve_bounded_ilutp::perm");
    inv=(LIS_INT *)lis_malloc((size_t)A->n*sizeof(LIS_INT),"lis_solve_bounded_ilutp::inv");
    scale=(LIS_SCALAR *)lis_malloc((size_t)A->n*sizeof(LIS_SCALAR),"lis_solve_bounded_ilutp::scale");
    d=(LIS_SCALAR *)lis_malloc((size_t)A->n*sizeof(LIS_SCALAR),"lis_solve_bounded_ilutp::d");
    best=(LIS_SCALAR *)lis_malloc((size_t)A->n*sizeof(LIS_SCALAR),"lis_solve_bounded_ilutp::x");
    if(!perm || !inv || !scale || !d || !best){err=LIS_OUT_OF_MEMORY;goto done;}
    if(!lis_bi_sorted(A))
    {
        LIS_BI_TRY(lis_matrix_duplicate(A,&sorted));
        LIS_BI_TRY(lis_matrix_copy(A,sorted));
        LIS_BI_TRY(lis_matrix_sort_csr(sorted));
        A=sorted;
    }
    LIS_BI_TRY(lis_bi_check(A,b,inv,scale));
    LIS_BI_TRY(lis_bi_permute(A,b,perm,inv,scale,d,&P,&g));
    LIS_BI_TRY(lis_vector_duplicate(P,&y));

    for(k=0;k<4;k++)
    {
        LIS_INT iter,status;
        /* GMRES sees the scaled system: a tighter tolerance there costs a few
         * iterations, missing tol for A another factorization. */
        err=lis_bi_attempt(P,g,y,r.max_entries,setup_threads,drop[k][0],drop[k][1],
            k==0 && maxiter>80?80:maxiter,fmin(1e-10,(double)tol),&iter,&r.entries,&status);
        r.attempts++;
        if(iter>0 && iter<=INT_MAX-r.iterations)r.iterations+=iter;
        r.status=status;
        r.relative_residual=NAN;
        if(err)
        {
            /* the third factor is smaller than the second */
            if(err==LIS_ERR_ILUTP_BUDGET && k==1)continue;
            break;
        }
        for(i=0;i<A->n;i++)best[perm[i]]=d[i]*y->value[i];
        r.relative_residual=lis_bi_residual(A,b,best);
        r.status=r.relative_residual<=tol?LIS_SUCCESS:status==LIS_SUCCESS?LIS_MAXITER:status;
        /* Only the FEA session permits a relaxed final iterate. Commit
         * the same vector whose physical residual is reported. */
        if(k==3 && r.status==LIS_MAXITER && r.relative_residual<=accept_tol)
            r.status=LIS_SUCCESS;
        if(r.status==LIS_SUCCESS)
        {
            memcpy(x->value,best,(size_t)A->n*sizeof(LIS_SCALAR));
            break;
        }
    }
done:
    *report=r;
    if(y)lis_vector_destroy(y);
    if(g)lis_vector_destroy(g);
    if(P)lis_matrix_destroy(P);
    if(sorted)lis_matrix_destroy(sorted);
    lis_free(perm);lis_free(inv);lis_free(scale);lis_free(d);lis_free(best);
    omp_set_num_threads(threads);omp_set_dynamic(dynamic);
#ifdef LIS_ENABLE_OPENCL
    lis_opencl_solve_end(cpu);
#endif
    return err;
#endif
}

LIS_INT lis_solve_bounded_ilutp(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,uint64_t max_entries,
    LIS_INT setup_threads,LIS_INT maxiter,LIS_REAL tol,LIS_BOUNDED_ILUTP_REPORT *report)
{
    return lis_solve_bounded_ilutp_internal(A,b,x,max_entries,setup_threads,maxiter,tol,report,tol);
}
