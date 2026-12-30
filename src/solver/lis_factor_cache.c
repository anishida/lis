/* Factorization cache for matrix sequences. See include/lis_factor_cache.h and
 * doc/factor-cache.md. */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lislib.h"
#include "lis_solver_options.h"
#include "lis_factor_cache.h"

#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define FC_ENABLED 1
#endif

#define FC_ITER  150            /* longest attempt with an old factorization */
#define FC_FIRST  20            /* iterations before the first forecast */
#define FC_SEEN   64

typedef struct {
    LIS_SOLVER solver;
    LIS_VECTOR in, out;               /* work vectors of the preconditioner */
    double *rows;                     /* row sums of the factorized matrix */
    LIS_INT valid, uses;
    LIS_MATRIX matrix;                /* compared only, never dereferenced */
    uint64_t pattern;
} FC_SLOT;

struct LIS_FACTOR_CACHE_STRUCT {
    LIS_INT slots, n, seen, factor_iterations;
    char *options;
    LIS_REAL tolerance;
    double factor_seconds;            /* last factorization including its solve */
    FC_SLOT slot[LIS_FACTOR_CACHE_SLOTS];
    double change[FC_SEEN];     /* experience: change and outcome */
    LIS_INT good[FC_SEEN];
    LIS_MATRIX sorted;          /* copy of a matrix with unsorted columns */
};

#ifdef FC_ENABLED
static LIS_INT fc_supported(LIS_MATRIX A)
{
    if(A==NULL)return LIS_ERR_ILL_ARG;
    if(A->status!=LIS_MATRIX_CSR || A->matrix_type!=LIS_MATRIX_CSR ||
       A->is_scaled || A->is_splited || A->nprocs!=1 || A->n<=0 ||
       A->ptr==NULL || A->index==NULL || A->value==NULL)
        return LIS_ERR_NOT_IMPLEMENTED;
    return LIS_SUCCESS;
}

/* Symbolic ILUTP needs ascending column indices, but lis_matrix_assemble() does
 * not sort. *M becomes A itself, or a sorted copy owned by the cache. The object
 * is kept while the pattern stays, so a numerical refresh remains possible. */
static LIS_INT fc_sorted(LIS_FACTOR_CACHE c, LIS_MATRIX A, LIS_MATRIX *M)
{
    const LIS_INT n=A->n,nnz=A->ptr[n];
    LIS_INT i,k,err,bad=0,unsorted=0,*ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static) reduction(+:bad,unsorted)
#endif
    for(i=0;i<n;i++)
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            if(A->index[k]<0 || A->index[k]>=n)bad++;
            if(k>A->ptr[i] && A->index[k]<=A->index[k-1])unsorted++;
        }
    if(bad)return LIS_ERR_ILL_ARG;
    *M=A;
    if(!unsorted)return LIS_SUCCESS;
    err=lis_matrix_malloc_csr(n,nnz,&ptr,&index,&value);
    if(err)return err;
    memcpy(ptr,A->ptr,((size_t)n+1)*sizeof(*ptr));
    memcpy(index,A->index,(size_t)nnz*sizeof(*index));
    memcpy(value,A->value,(size_t)nnz*sizeof(*value));
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static) reduction(+:bad)
#endif
    for(i=0;i<n;i++)
    {
        lis_sort_id(ptr[i],ptr[i+1]-1,index,value);
        for(k=ptr[i]+1;k<ptr[i+1];k++)if(index[k]==index[k-1])bad++;
    }
    if(bad)err=LIS_ERR_ILL_ARG;                    /* duplicate entries */
    else if(c->sorted && c->sorted->nnz==nnz &&
            !memcmp(c->sorted->ptr,ptr,((size_t)n+1)*sizeof(*ptr)) &&
            !memcmp(c->sorted->index,index,(size_t)nnz*sizeof(*index)))
        memcpy(c->sorted->value,value,(size_t)nnz*sizeof(*value));
    else
    {
        if(c->sorted)lis_matrix_destroy(c->sorted);
        c->sorted=NULL;
        err=lis_matrix_create(A->comm,&c->sorted);
        if(!err)err=lis_matrix_set_size(c->sorted,0,n);
        if(!err)err=lis_matrix_set_csr(nnz,ptr,index,value,c->sorted);
        if(!err)
        {
            ptr=index=NULL;value=NULL;             /* owned by the matrix now */
            err=lis_matrix_assemble(c->sorted);
        }
        if(err && c->sorted){lis_matrix_destroy(c->sorted);c->sorted=NULL;}
    }
    lis_free2(3,ptr,index,value);
    if(!err)*M=c->sorted;
    return err;
}

static double fc_row(LIS_MATRIX A, LIS_INT i)
{
    double sum=0;
    LIS_INT k;
    for(k=A->ptr[i];k<A->ptr[i+1];k++)sum+=fabs((double)A->value[k]);
    return sum;
}

static void fc_rows_all(LIS_MATRIX A, double *rows)
{
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(i=0;i<A->n;i++)rows[i]=fc_row(A,i);
}

static double fc_residual(LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x)
{
    LIS_INT i,k;
    double sum=0,norm=0,scale=0;
    /* Scale by max|b| so that neither norm can overflow or underflow. */
    for(i=0;i<A->n;i++)if(fabs((double)b->value[i])>scale)scale=fabs((double)b->value[i]);
    if(!(scale>0) || !isfinite(scale))return HUGE_VAL;
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static) reduction(+:sum,norm)
#endif
    for(i=0;i<A->n;i++)
    {
        long double r=b->value[i];
        double t;
        for(k=A->ptr[i];k<A->ptr[i+1];k++)r-=(long double)A->value[k]*x->value[A->index[k]];
        t=(double)(r/scale);sum+=t*t;
        t=(double)b->value[i]/scale;norm+=t*t;
    }
    sum=sqrt(sum/norm);
    return isfinite(sum)?sum:HUGE_VAL;
}

/* Validate the text on a scratch solver. Scaling changes A and b in place, so
 * the certificate would not refer to the caller's system. ILUT owns its
 * factors; other preconditioners, such as MFAMG, refer to the matrix. */
static LIS_INT fc_check_options(const char *text)
{
    LIS_SOLVER scratch=NULL;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT i,err=lis_solver_create(&scratch);
    if(err)return err;
    err=lis_solver_set_option_replace(text,scratch);
    if(!err && (scratch->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
                scratch->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_ILUT))err=LIS_ERR_ILL_ARG;
    /* ILUT rejects unsupported combinations, such as -ilutp_reuse without
     * -ilutp_md, only when it is built. Find out now, on a 3x3 identity. */
    if(!err)err=lis_solver_set_num_threads(scratch,1);
    if(!err)err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(!err)err=lis_matrix_set_size(A,0,3);
    for(i=0;i<3 && !err;i++)err=lis_matrix_set_value(LIS_INS_VALUE,i,i,1.0,A);
    if(!err)err=lis_matrix_set_type(A,LIS_MATRIX_CSR);
    if(!err)err=lis_matrix_assemble(A);
    if(!err)err=lis_vector_duplicate(A,&b);
    if(!err)err=lis_vector_duplicate(A,&x);
    if(!err)err=lis_vector_set_all(1.0,b);
    if(!err)err=lis_solve(A,b,x,scratch);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    lis_solver_destroy(scratch);
    return err;
}
#endif

LIS_INT lis_factor_cache_reset(LIS_FACTOR_CACHE c)
{
    LIS_INT i;
    if(c==NULL)return LIS_ERR_ILL_ARG;
    for(i=0;i<LIS_FACTOR_CACHE_SLOTS;i++)
    {
        FC_SLOT *t=&c->slot[i];
        if(t->solver)lis_solver_destroy(t->solver);
        if(t->in)lis_vector_destroy(t->in);
        if(t->out)lis_vector_destroy(t->out);
        free(t->rows);
        memset(t,0,sizeof(*t));
    }
    if(c->sorted)lis_matrix_destroy(c->sorted);
    c->sorted=NULL;
    c->n=0;c->seen=0;c->factor_seconds=0;
    return LIS_SUCCESS;
}

LIS_INT lis_factor_cache_destroy(LIS_FACTOR_CACHE c)
{
    if(c){lis_factor_cache_reset(c);free(c->options);free(c);}
    return LIS_SUCCESS;
}

LIS_INT lis_factor_cache_set_factor_iterations(LIS_FACTOR_CACHE c, LIS_INT iterations)
{
    if(c==NULL || iterations<0)return LIS_ERR_ILL_ARG;
    c->factor_iterations=iterations;
    return LIS_SUCCESS;
}

LIS_INT lis_factor_cache_create(const char *options, LIS_INT slots, LIS_REAL tolerance, LIS_FACTOR_CACHE *cache)
{
#ifndef FC_ENABLED
    (void)options;(void)slots;(void)tolerance;(void)cache;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    static const char suffix[]=" -scale none -print none -tol ";
    LIS_FACTOR_CACHE c;
    LIS_INT err;
    size_t length;
    if(options==NULL || cache==NULL || slots<1 || slots>LIS_FACTOR_CACHE_SLOTS ||
       !(tolerance>0) || !(tolerance<1) || strstr(options,"-tol") || strstr(options,"-scale"))
        return LIS_ERR_ILL_ARG;
    c=(LIS_FACTOR_CACHE)calloc(1,sizeof(*c));
    if(c==NULL)return LIS_ERR_OUT_OF_MEMORY;
    length=strlen(options)+sizeof(suffix)+40;
    c->options=(char *)malloc(length);
    if(c->options==NULL){free(c);return LIS_ERR_OUT_OF_MEMORY;}
    snprintf(c->options,length,"%s%s%.17g",options,suffix,0.5*(double)tolerance);
    c->slots=slots;c->tolerance=tolerance;
    err=fc_check_options(c->options);
    if(err){lis_factor_cache_destroy(c);return err;}
    *cache=c;
    return LIS_SUCCESS;
#endif
}

#ifdef FC_ENABLED
static double fc_dot(const double *x, const double *y, LIS_INT n)
{
    double s=0;
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:s)
#endif
    for(i=0;i<n;i++)s+=x[i]*y[i];
    return s;
}

static void fc_axpy(double a, const double *x, double *y, LIS_INT n)
{
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(i=0;i<n;i++)y[i]+=a*x[i];
}

/* Native ILUTP refuses to run with more than one active OpenMP thread. */
static LIS_INT fc_apply(FC_SLOT *t)
{
    LIS_INT err;
#ifdef _OPENMP
    int threads=omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    err=lis_psolve(t->solver,t->in,t->out);
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    return err;
}

static uint64_t fc_pattern(LIS_MATRIX A)
{
    uint64_t h=1469598103934665603u;
    LIS_INT i;
    for(i=0;i<=A->n;i++)h=(h^(uint64_t)A->ptr[i])*1099511628211u;
    for(i=0;i<A->ptr[A->n];i++)h=(h^(uint64_t)A->index[i])*1099511628211u;
    return h;
}

/* Right-preconditioned GMRES without restart. It is separate from the LIS
 * solvers because lis_solve_sequence() replaces the preconditioner after a
 * failure, which is exactly what must not happen to a stored factorization.
 * Returns the iteration count, negative if the attempt was abandoned and 0 if
 * it could not start. */
static LIS_INT fc_gmres(LIS_FACTOR_CACHE c, FC_SLOT *t, LIS_MATRIX A, LIS_VECTOR b, double *solution)
{
    const LIS_INT n=A->n;
    const double target=0.5*(double)c->tolerance;
    double *v[FC_ITER+1]={NULL},*h,*cs,*sn,*g,beta,z,e,r=1,start=lis_wtime(),spent,total,limit;
    LIS_INT i,j,k,it=0,result=0;
#define H(row,col) h[(row)+(size_t)(col)*(FC_ITER+2)]
    h=(double *)calloc((size_t)(FC_ITER+2)*FC_ITER+3*(FC_ITER+2),sizeof(double));
    v[0]=(double *)malloc((size_t)n*sizeof(double));
    if(h==NULL || v[0]==NULL){free(h);free(v[0]);return 0;}
    cs=h+(size_t)(FC_ITER+2)*FC_ITER;sn=cs+FC_ITER+2;g=sn+FC_ITER+2;
    /* The application reads only the size from solver->A, but the matrix that
     * was factorized may no longer exist. */
    t->solver->precon=t->solver->sequence_precon;
    t->solver->A=A;
    /* scaled to avoid overflow for extreme units */
    beta=0;
    for(i=0;i<n;i++)if(fabs(b->value[i])>beta)beta=fabs(b->value[i]);
    for(i=0;i<n;i++)v[0][i]=b->value[i]/beta;
    z=sqrt(fc_dot(v[0],v[0],n));beta*=z;
    for(i=0;i<n;i++)v[0][i]/=z;
    g[0]=1;
    while(r>target)
    {
        if(it==FC_ITER)break;
        v[it+1]=(double *)malloc((size_t)n*sizeof(double));
        if(v[it+1]==NULL)break;
        memcpy(t->in->value,v[it],(size_t)n*sizeof(double));
        if(fc_apply(t))break;
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static)
#endif
        for(i=0;i<n;i++)
        {
            double y=0;
            for(k=A->ptr[i];k<A->ptr[i+1];k++)y+=A->value[k]*t->out->value[A->index[k]];
            v[it+1][i]=y;
        }
        for(k=0;k<2;k++)              /* Gram-Schmidt twice keeps the basis orthogonal */
            for(j=0;j<=it;j++)
            {
                e=fc_dot(v[it+1],v[j],n);H(j,it)+=e;fc_axpy(-e,v[j],v[it+1],n);
            }
        z=sqrt(fc_dot(v[it+1],v[it+1],n));
        if(!isfinite(z))break;
        if(z>0)for(i=0;i<n;i++)v[it+1][i]/=z;
        for(j=0;j<it;j++)
        {
            e=cs[j]*H(j,it)+sn[j]*H(j+1,it);
            H(j+1,it)=-sn[j]*H(j,it)+cs[j]*H(j+1,it);H(j,it)=e;
        }
        e=hypot(H(it,it),z);
        if(!(e>0))break;
        cs[it]=H(it,it)/e;sn[it]=z/e;H(it,it)=e;
        g[it+1]=-sn[it]*g[it];g[it]*=cs[it];
        r=fabs(g[++it]);
        if(r<=target || it<FC_FIRST)continue;
        /* Mean convergence so far. With an old factorization it usually speeds
         * up later, so the forecast is on the cautious side. */
        total=r<1?it*log(target)/log(r):HUGE_VAL;
        spent=c->factor_iterations?it:lis_wtime()-start;
        limit=c->factor_iterations?c->factor_iterations:c->factor_seconds;
        if((total-it)*(spent/it)>limit)break;
    }
    if(it>0 && r<=target)
    {
        for(j=it-1;j>=0;j--)
        {
            for(k=j+1;k<it;k++)g[j]-=H(j,k)*g[k];
            g[j]/=H(j,j);
        }
        memset(t->in->value,0,(size_t)n*sizeof(double));
        for(j=0;j<it;j++)fc_axpy(g[j]*beta,v[j],t->in->value,n);
        if(!fc_apply(t))
        {
            memcpy(solution,t->out->value,(size_t)n*sizeof(double));result=it;
        }
    }
    if(!result)result=-it;
#undef H
    t->solver->precon=NULL;
    t->solver->A=NULL;
    for(i=0;i<=FC_ITER;i++)free(v[i]);
    free(h);
    return result;
}

static double fc_changed_rows(LIS_MATRIX A, const double *rows)
{
    LIS_INT i,count=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:count)
#endif
    for(i=0;i<A->n;i++)
    {
        double now=fc_row(A,i);
        if(!(fabs(now-rows[i])<=0.5*rows[i]))count++;
    }
    return (double)count;
}

/* The most similar earlier case decides. A change smaller than every failure
 * so far is always tried; so is the first one. */
static int fc_promising(const LIS_FACTOR_CACHE c, double change)
{
    LIS_INT i,count=c->seen<FC_SEEN?c->seen:FC_SEEN,best=-1,smaller=1;
    double d,nearest=HUGE_VAL;
    for(i=0;i<count;i++)
    {
        d=fabs(log(1+c->change[i])-log(1+change));
        if(d<nearest || (d==nearest && best>=0 && i>best)){nearest=d;best=i;}
        if(!c->good[i] && change>=c->change[i])smaller=0;
    }
    return best<0 || c->good[best] || smaller;
}

static LIS_INT fc_factorize(LIS_FACTOR_CACHE c, FC_SLOT *t, LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x)
{
    LIS_INT err;
    double start;
    uint64_t pattern;
    if(t->solver==NULL)
    {
        err=lis_solver_create(&t->solver);
        if(err)return err;
        err=lis_solver_set_option_replace(c->options,t->solver);
        if(!err)err=lis_solver_set_num_threads(t->solver,1);      /* native ILUTP */
        if(!err)err=lis_solver_set_sequence_policy(t->solver,LIS_SEQUENCE_POLICY_MANUAL);
        if(!err)err=lis_solver_set_sequence_precon_max_age(t->solver,0);
        if(!err && strstr(c->options,"-ilutp_symbolic"))
            err=lis_solver_set_sequence_precon_refresh_policy(t->solver,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN);
        if(!err && t->in==NULL)err=lis_vector_duplicate(A,&t->in);
        if(!err && t->out==NULL)err=lis_vector_duplicate(A,&t->out);
        if(!err && t->rows==NULL && (t->rows=(double *)malloc((size_t)A->n*sizeof(double)))==NULL)
            err=LIS_ERR_OUT_OF_MEMORY;
        if(err){lis_solver_destroy(t->solver);t->solver=NULL;return err;}
    }
    t->valid=0;t->uses=0;
    /* LIS recognizes a matrix by its address and change counters. A new object
     * at the address of a deleted one can match both, so check the pattern
     * here and always force new values. */
    pattern=fc_pattern(A);
    if(t->solver->sequence_precon)
    {
        if(t->matrix!=A || t->pattern!=pattern)
        {
            err=lis_solver_reset_sequence(t->solver);
            if(err)return err;
        }
        else t->solver->sequence_precon_value_generation=A->value_generation-1;
    }
    t->matrix=A;t->pattern=pattern;
    start=lis_wtime();
    lis_vector_set_all(0,x);
    err=lis_solve_sequence(A,b,x,t->solver);
    c->factor_seconds=lis_wtime()-start;
    if(A->is_splited && lis_matrix_merge(A))return LIS_ERR_NOT_IMPLEMENTED;
    if(err)return err;
    t->valid=t->solver->sequence_precon!=NULL;
    if(t->valid)fc_rows_all(A,t->rows);
    return LIS_SUCCESS;
}
#endif

LIS_INT lis_factor_cache_solve(LIS_FACTOR_CACHE c, LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x, LIS_FACTOR_CACHE_REPORT *report)
{
#ifndef FC_ENABLED
    (void)c;(void)A;(void)b;(void)x;(void)report;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_INT err,i,it,target,zero=1,tried=-1;
    LIS_SCALAR *saved;
    LIS_MATRIX M=NULL;
    double start=lis_wtime(),change=HUGE_VAL,d,attempt;
    if(c==NULL || b==NULL || x==NULL || report==NULL || b==x)return LIS_ERR_ILL_ARG;
    err=fc_supported(A);
    if(err)return err;
    if(b->n!=A->n || x->n!=A->n)return LIS_ERR_ILL_ARG;
    memset(report,0,sizeof(*report));
    report->slot=-1;report->change=-1;report->residual=HUGE_VAL;
    for(i=0;i<A->n;i++)
    {
        if(!isfinite((double)b->value[i]))return LIS_ERR_ILL_ARG;
        if(b->value[i]!=0)zero=0;
    }
    if(zero){report->residual=0;return lis_vector_set_all(0,x);}
    if(c->n!=A->n){lis_factor_cache_reset(c);c->n=A->n;}
    saved=(LIS_SCALAR *)malloc((size_t)A->n*sizeof(*saved));
    if(saved==NULL)return LIS_ERR_OUT_OF_MEMORY;
    err=fc_sorted(c,A,&M);
    if(err){free(saved);return err;}
    memcpy(saved,x->value,(size_t)A->n*sizeof(*saved));

    for(i=0;i<c->slots;i++)
        if(c->slot[i].valid && (d=fc_changed_rows(M,c->slot[i].rows))<change){change=d;tried=i;}
    if(tried>=0)
    {
        report->change=change;
        if(fc_promising(c,change))
        {
            attempt=lis_wtime();
            it=fc_gmres(c,&c->slot[tried],M,b,x->value);
            if(it>0)
            {
                report->residual=fc_residual(A,b,x);
                if(!(report->residual<=c->tolerance)){memcpy(x->value,saved,(size_t)A->n*sizeof(*saved));it=-it;}
            }
            /* A success slower than a new factorization is no recommendation. */
            if(it!=0)                 /* 0: out of memory, says nothing about A */
            {
                i=c->seen++%FC_SEEN;
                c->change[i]=change;
                c->good[i]=it>0 && (c->factor_iterations?it<=c->factor_iterations:
                                    lis_wtime()-attempt<=c->factor_seconds);
            }
            if(it>0)
            {
                c->slot[tried].uses++;
                report->slot=tried;report->iterations=it;
                goto done;
            }
            report->abandoned=-it;
        }
    }
    /* A free slot, else the least used one after the reference (slot 0). A
     * reference that lost its value gives way once another slot is used more. */
    for(target=0;target<c->slots && c->slot[target].valid;target++);
    if(target==c->slots)
        for(target=c->slots-1,i=c->slots-2;i>=0;i--)
            if(c->slot[i].uses<c->slot[target].uses)target=i;
    err=fc_factorize(c,&c->slot[target],M,b,x);
    report->residual=fc_residual(A,b,x);
    if(!err)lis_solver_get_iter(c->slot[target].solver,&report->iterations);
    if(err || !(report->residual<=c->tolerance))
    {
        c->slot[target].valid=0;
        memcpy(x->value,saved,(size_t)A->n*sizeof(*saved));
        if(!err)err=LIS_MAXITER;
        goto done;
    }
    report->slot=target;report->factorized=1;
done:
    free(saved);
    report->seconds=lis_wtime()-start;
    return err;
#endif
}
