/* Conservative, generic AUTO matrix-pair eigensolver session.
 *
 * Both CSR caches belong to one session.  An old eigensolver (including
 * nested linear solvers and borrowed matrix references) is ALWAYS destroyed
 * before either cache is refreshed. No algorithm-specific work reuse is
 * attempted. The public materializer retains its own structural validation.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <string.h>
#include <math.h>
#include <limits.h>
#include "lislib.h"
#include "lis_matrix_materialize.h"

struct LIS_GESOLVE_MATRIX_SESSION_STRUCT
{
    LIS_ESOLVER esolver;
    LIS_MATRIX_CSR_CACHE cache_a,cache_b;
    LIS_VECTOR single_vector;
    LIS_VECTOR array_seed; /* owned until the eigensolver is retired */
    LIS_SCALAR single_evalue;
    LIS_INT computed_nev;
    LIS_INT committed;
    LIS_INT has_report;
    LIS_GESOLVE_SESSION_REPORT report;
};

/*
 * Transfer only user-supplied eigensolver CONFIGURATION to a new instance.
 * Never copy A/B/work/evalue/evector or nested solver ownership.  In
 * particular, option strings are deep-copied using the existing setters.
 */
static LIS_INT
lis_gesolve_session_clone_config(LIS_ESOLVER old,LIS_ESOLVER *out)
{
    LIS_ESOLVER next=NULL;
    LIS_INT err;

    if(out==NULL) return LIS_ERR_ILL_ARG;
    *out=NULL;
    err=lis_esolver_create(&next);
    if(err) return err;
    if(old!=NULL)
    {
        memcpy(next->options,old->options,sizeof(next->options));
        memcpy(next->params,old->params,sizeof(next->params));
        next->nev=old->requested_nev_active ?
            old->requested_nev : old->nev;
        next->requested_nev=old->requested_nev;
        next->requested_nev_active=old->requested_nev_active;
        next->ishift=old->ishift;
        next->transform=old->transform;
        next->feast_emin=old->feast_emin;
        next->feast_emax=old->feast_emax;
        next->feast_ratio=old->feast_ratio;
        next->feast_points=old->feast_points;
        next->feast_solver=old->feast_solver;
        next->feast_interval_mask=old->feast_interval_mask;
        next->block_size=old->block_size;
        next->refine_gap_fraction=old->refine_gap_fraction;
        next->subspace_retry_max=old->subspace_retry_max;
        next->subspace_retry_growth=old->subspace_retry_growth;
        next->subspace_retry_min=old->subspace_retry_min;
        /* Native Krylov controls live outside options[]/params[]. */
        next->krylov_ncv=old->krylov_ncv;
        next->krylov_residual_scale=old->krylov_residual_scale;
        next->krylov_inner_tol=old->krylov_inner_tol;
        next->krylov_allow_semidefinite=old->krylov_allow_semidefinite;
        next->krylov_hard_locking=old->krylov_hard_locking;
        memcpy(next->krylov_which,old->krylov_which,sizeof(next->krylov_which));
        if(old->linear_options!=NULL)
        {
            err=lis_esolver_set_linear_options(old->linear_options,next);
            if(err) goto fail;
        }
        if(old->refine_linear_options!=NULL)
        {
            err=lis_esolver_set_refine_linear_options(
                old->refine_linear_options,next);
            if(err) goto fail;
        }
    }
    *out=next;
    return LIS_SUCCESS;
fail:
    lis_esolver_destroy(next);
    return err;
}

/* Retire all references to A/B BEFORE either cache is changed or freed. */
static LIS_INT
lis_gesolve_session_retire(LIS_GESOLVE_MATRIX_SESSION s,LIS_INT drop_caches)
{
    LIS_ESOLVER next=NULL;
    LIS_INT err;

    err=lis_gesolve_session_clone_config(s->esolver,&next);
    if(err) return err;
    lis_esolver_destroy(s->esolver);
    s->esolver=next;
    if(s->array_seed)
    {
        lis_vector_destroy(s->array_seed);
        s->array_seed=NULL;
    }
    if(s->single_vector)
    {
        lis_vector_destroy(s->single_vector);
        s->single_vector=NULL;
    }
    s->committed=LIS_FALSE;
    s->computed_nev=0;
    if(drop_caches)
    {
        lis_matrix_csr_cache_destroy(s->cache_a);
        lis_matrix_csr_cache_destroy(s->cache_b);
        s->cache_a=NULL;
        s->cache_b=NULL;
    }
    return LIS_SUCCESS;
}

static LIS_INT
lis_gesolve_session_prepare(LIS_MATRIX source,
    LIS_MATRIX_CSR_CACHE *cache,LIS_MATRIX *selected,LIS_INT *policy)
{
    if(source->matrix_type==LIS_MATRIX_USER ||
       source->matrix_type==LIS_MATRIX_OPERATOR)
    {
        LIS_INT action;
        LIS_INT err=lis_matrix_materialize_csr_cached(
            source,cache,selected,&action);
        if(err) return err;
        *policy=LIS_MATRIX_POLICY_CACHED_CSR;
    }
    else
    {
        *selected=source;
        *policy=LIS_MATRIX_POLICY_DIRECT;
    }
    return LIS_SUCCESS;
}

LIS_INT
lis_gesolve_matrix_session_create(LIS_GESOLVE_MATRIX_SESSION *out)
{
    LIS_GESOLVE_MATRIX_SESSION s;
    LIS_INT err;
    if(out==NULL) return LIS_ERR_ILL_ARG;
    *out=NULL;
    s=(LIS_GESOLVE_MATRIX_SESSION)lis_malloc(
        sizeof(*s),"lis_gesolve_matrix_session_create");
    if(s==NULL) return LIS_OUT_OF_MEMORY;
    memset(s,0,sizeof(*s));
    err=lis_esolver_create(&s->esolver);
    if(err)
    {
        lis_free(s);
        return err;
    }
    *out=s;
    return LIS_SUCCESS;
}

LIS_INT
lis_gesolve_matrix_session_get_esolver(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_ESOLVER *esolver)
{
    if(s==NULL || esolver==NULL || s->esolver==NULL)
        return LIS_ERR_ILL_ARG;
    *esolver=s->esolver;
    return LIS_SUCCESS;
}

/* For array callers, transfer ownership only after retirement succeeded.
 * Before transfer, *owned_seed remains the wrapper's responsibility;
 * after transfer, every exit uses the session's normal retirement path. */
static LIS_INT
gesolve_session_solve_impl(
    LIS_GESOLVE_MATRIX_SESSION s,
    LIS_MATRIX A,LIS_MATRIX B,LIS_VECTOR x,
    LIS_INT *policy_A,LIS_INT *policy_B,LIS_VECTOR *owned_seed)
{
    LIS_MATRIX a=NULL,b=NULL;
    LIS_VECTOR single=NULL;
    LIS_SCALAR lambda;
    LIS_INT pa=LIS_MATRIX_POLICY_DIRECT,pb=LIS_MATRIX_POLICY_DIRECT;
    LIS_INT err,count,i;
    LIS_ESOLVER e;
    LIS_GESOLVE_SESSION_REPORT *r;

    if(s==NULL) return LIS_ERR_ILL_ARG;
    r=&s->report;
    memset(r,0,sizeof(*r));
    r->struct_size=(uint32_t)sizeof(*r);
    r->version=LIS_GESOLVE_SESSION_REPORT_VERSION;
    s->has_report=LIS_TRUE;
    r->stage=LIS_GESOLVE_STAGE_VALIDATE;
    r->return_code=LIS_ERR_ILL_ARG;
    r->residual_norm=(LIS_REAL)NAN;

    if(s->esolver==NULL || A==NULL || B==NULL ||
       x==NULL || A->n<=0 || A->gn!=B->gn || A->n!=B->n ||
       A->n!=x->n || A->gn!=x->gn ||
       A->nprocs!=1 || B->nprocs!=1 || x->nprocs!=1)
        return LIS_ERR_ILL_ARG;

    /* Retire old eigensolver and all its nested references even if A/B
     * appear unchanged: algorithm-specific retention has not been audited.
     */
    r->stage=LIS_GESOLVE_STAGE_RETIRE;
    err=lis_gesolve_session_retire(s,LIS_FALSE);
    if(err){r->return_code=err;return err;}
    if(owned_seed)
    {
        s->array_seed=*owned_seed;
        *owned_seed=NULL;
    }
    r->stage=LIS_GESOLVE_STAGE_PREPARE_A;
    err=lis_gesolve_session_prepare(A,&s->cache_a,&a,&pa);
    if(err) goto fail;
    r->stage=LIS_GESOLVE_STAGE_PREPARE_B;
    err=lis_gesolve_session_prepare(B,&s->cache_b,&b,&pb);
    if(err) goto fail;

    memset(&lambda,0,sizeof(lambda));
    r->stage=LIS_GESOLVE_STAGE_SOLVE;
    r->solver_called=LIS_TRUE;
    err=lis_gesolve(a,b,x,&lambda,s->esolver);
    e=s->esolver;
    /* Capture the original status before any cleanup replaces the object.
     * A zero-filled iteration slot on failure does not establish that the
     * numerical loop ran. Preserve positive progress, but mark ambiguous
     * zero counts unavailable. */
    r->solver_api_return=err;
    r->solver_status=e->retcode;
    if(e->iter!=NULL && (e->iter[0]>0 ||
       (e->iter[0]==0 && !err && e->retcode==LIS_SUCCESS)))
    {
        r->iterations=e->iter[0];
        r->iterations_available=LIS_TRUE;
    }
    if(e->resid!=NULL && isfinite((double)e->resid[0]) && e->resid[0]>=0)
    {
        r->residual_norm=e->resid[0];
        r->residual_available=LIS_TRUE;
    }
    if(err) goto fail;
    if(e->retcode!=LIS_SUCCESS)
    {
        err=e->retcode;
        goto fail;
    }

    /*
     * Subspace methods own one stored vector for each available result.
     * Other generalized methods typically return one eigenpair in x.
     */
    r->stage=LIS_GESOLVE_STAGE_STORE;
    count=0;
    if(e->evector!=NULL && e->evalue!=NULL)
    {
        count=e->evector_owned_count;
        if(count>e->options[LIS_EOPTIONS_SUBSPACE])
            count=e->options[LIS_EOPTIONS_SUBSPACE];
        for(i=0;i<count;i++)
            if(e->evector[i]==NULL)
            {
                count=i;
                break;
            }
    }
    if(e->options[LIS_EOPTIONS_ESOLVER]==LIS_ESOLVER_FEAST &&
       e->nev>=0 && count>e->nev)
        count=e->nev;
    if(count==0 && e->options[LIS_EOPTIONS_ESOLVER]!=LIS_ESOLVER_FEAST)
    {
        err=lis_vector_duplicate(x,&single);
        if(err) goto fail;
        err=lis_vector_copy(x,single);
        if(err) goto fail;
        s->single_vector=single;
        single=NULL;
        memcpy(&s->single_evalue,&lambda,sizeof(lambda));
        count=1;
    }
    s->computed_nev=count;
    s->committed=LIS_TRUE;
    r->stage=LIS_GESOLVE_STAGE_COMPLETE;
    r->return_code=LIS_SUCCESS;
    r->computed_nev=count;
    r->results_committed=LIS_TRUE;
    if(policy_A) *policy_A=pa;
    if(policy_B) *policy_B=pb;
    return LIS_SUCCESS;

fail:
    r->return_code=err;
    if(single) lis_vector_destroy(single);
    /* Invalidate BOTH caches after any partial preparation or solve
     * failure. The old esolver must be retired before freeing them. */
    {
        LIS_INT reset_err=lis_gesolve_session_retire(s,LIS_TRUE);
        r->cleanup_return=reset_err;
        if(reset_err)
        {
            lis_esolver_destroy(s->esolver);
            s->esolver=NULL;
            if(s->array_seed)
            {
                lis_vector_destroy(s->array_seed);
                s->array_seed=NULL;
            }
            if(s->single_vector)
            {
                lis_vector_destroy(s->single_vector);
                s->single_vector=NULL;
            }
            lis_matrix_csr_cache_destroy(s->cache_a);
            lis_matrix_csr_cache_destroy(s->cache_b);
            s->cache_a=NULL;
            s->cache_b=NULL;
            s->committed=LIS_FALSE;
            s->computed_nev=0;
        }
    }
    return err;
}

LIS_INT
lis_gesolve_matrix_session_solve(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_MATRIX A,LIS_MATRIX B,LIS_VECTOR x,
    LIS_INT *policy_A,LIS_INT *policy_B)
{
    return gesolve_session_solve_impl(s,A,B,x,policy_A,policy_B,NULL);
}

LIS_INT
lis_gesolve_matrix_session_get_report(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_GESOLVE_SESSION_REPORT *report)
{
    return lis_gesolve_matrix_session_get_report_ex(s,report,
                                      LIS_GESOLVE_SESSION_REPORT_V1_SIZE);
}

LIS_INT
lis_gesolve_matrix_session_get_report_ex(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_GESOLVE_SESSION_REPORT *report,
    size_t report_size)
{
    if(s==NULL || report==NULL || !s->has_report ||
       report_size<LIS_GESOLVE_SESSION_REPORT_V1_SIZE)
        return LIS_ERR_ILL_ARG;
    memcpy(report,&s->report,report_size<sizeof(*report)?report_size:sizeof(*report));
    return LIS_SUCCESS;
}

LIS_INT
lis_gesolve_matrix_session_get_nev(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_INT *computed_nev)
{
    if(s==NULL || computed_nev==NULL || !s->committed)
        return LIS_ERR_ILL_ARG;
    *computed_nev=s->computed_nev;
    return LIS_SUCCESS;
}

LIS_INT
lis_gesolve_matrix_session_get_eigenpair(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_INT mode,
    LIS_SCALAR *eigenvalue,LIS_VECTOR eigenvector_out)
{
    LIS_VECTOR src;
    const LIS_SCALAR *value;
    LIS_INT err;
    if(s==NULL || !s->committed || mode<0 ||
       mode>=s->computed_nev || eigenvalue==NULL ||
       eigenvector_out==NULL)
        return LIS_ERR_ILL_ARG;
    if(s->single_vector!=NULL)
    {
        src=s->single_vector;
        value=&s->single_evalue;
    }
    else
    {
        if(s->esolver==NULL || s->esolver->evector==NULL ||
           s->esolver->evalue==NULL)
            return LIS_ERR_ILL_ARG;
        src=s->esolver->evector[mode];
        value=&s->esolver->evalue[mode];
    }
    if(src==NULL || src->value==NULL ||
       eigenvector_out->value==NULL ||
       src->precision!=LIS_PRECISION_DEFAULT ||
       eigenvector_out->precision!=LIS_PRECISION_DEFAULT ||
       src->n!=eigenvector_out->n ||
       src->gn!=eigenvector_out->gn ||
       src->is!=eigenvector_out->is ||
       src->ie!=eigenvector_out->ie)
        return LIS_ERR_ILL_ARG;

    err=lis_vector_copy(src,eigenvector_out);
    if(err) return err;
    memcpy(eigenvalue,value,sizeof(*eigenvalue));
    return LIS_SUCCESS;
}

LIS_INT
lis_gesolve_matrix_session_solve_real64(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_MATRIX A,LIS_MATRIX B,
    const double *seed,LIS_INT length,LIS_INT *policy_A,LIS_INT *policy_B)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)s; (void)A; (void)B; (void)seed; (void)length;
    (void)policy_A; (void)policy_B;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR x=NULL;
    LIS_INT err;
    if(!s || !s->esolver || !A || !B ||
       A->label!=LIS_LABEL_MATRIX || B->label!=LIS_LABEL_MATRIX ||
       length<=0 || A->n!=length || B->n!=length ||
       A->gn!=length || B->gn!=length)
        return LIS_ERR_ILL_ARG;
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return LIS_ERR_NOT_IMPLEMENTED;
    err=lis_vector_duplicate(A,&x);
    if(err) return err;
    err=seed ? lis_vector_import_real64(x,seed,length,1) :
               lis_vector_set_all((LIS_SCALAR)1,x);
    if(!err)
    {
        LIS_INT init_ones=s->esolver->options[LIS_EOPTIONS_INITGUESS_ONES];
        if(seed)
            s->esolver->options[LIS_EOPTIONS_INITGUESS_ONES]=LIS_FALSE;
        err=gesolve_session_solve_impl(s,A,B,x,policy_A,policy_B,&x);
        /* solve() may replace the configured eigensolver on either
         * success or failure. Restore the surviving object, if any,
         * never the borrowed pointer from before the call. */
        if(s->esolver)
            s->esolver->options[LIS_EOPTIONS_INITGUESS_ONES]=init_ones;
    }
    if(x)
        lis_vector_destroy(x);
    return err;
#endif
}

LIS_INT
lis_gesolve_matrix_session_get_eigenpair_real64(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_INT mode,
    double *eigenvalue,double *eigenvector,LIS_INT length)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)s; (void)mode; (void)eigenvalue; (void)eigenvector; (void)length;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR src;
    double lambda;
    LIS_INT err;
    if(!s || !s->committed || !eigenvalue || !eigenvector ||
       mode<0 || mode>=s->computed_nev || length<=0)
        return LIS_ERR_ILL_ARG;
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return LIS_ERR_NOT_IMPLEMENTED;
    if(s->single_vector)
    {
        src=s->single_vector;
        lambda=(double)s->single_evalue;
    }
    else
    {
        if(!s->esolver || !s->esolver->evector || !s->esolver->evalue)
            return LIS_ERR_ILL_ARG;
        src=s->esolver->evector[mode];
        lambda=(double)s->esolver->evalue[mode];
    }
    if(!src || src->n!=length || src->gn!=length || !isfinite(lambda))
        return LIS_ERR_ILL_ARG;
    err=lis_vector_export_real64(src,eigenvector,length,1,
        LIS_VECTOR_REAL64_REJECT_LOSS);
    if(err) return err;
    *eigenvalue=lambda;
    return LIS_SUCCESS;
#endif
}

LIS_INT
lis_gesolve_matrix_session_reset(LIS_GESOLVE_MATRIX_SESSION s)
{
    LIS_INT err;
    if(s==NULL || s->esolver==NULL) return LIS_ERR_ILL_ARG;
    err=lis_gesolve_session_retire(s,LIS_TRUE);
    if(!err) s->has_report=LIS_FALSE;
    return err;
}

void
lis_gesolve_matrix_session_destroy(LIS_GESOLVE_MATRIX_SESSION s)
{
    if(s==NULL) return;
    lis_esolver_destroy(s->esolver);
    if(s->array_seed) lis_vector_destroy(s->array_seed);
    if(s->single_vector) lis_vector_destroy(s->single_vector);
    lis_matrix_csr_cache_destroy(s->cache_a);
    lis_matrix_csr_cache_destroy(s->cache_b);
    lis_free(s);
}

LIS_INT lis_gesolve_matrix_session_configure_krylov(
    LIS_GESOLVE_MATRIX_SESSION s,const LIS_GESOLVE_KRYLOV_CONFIG *c)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)s;(void)c;return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_ESOLVER next=NULL;
    LIS_INT err;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    if(!s || !c || c->struct_size<LIS_GESOLVE_KRYLOV_CONFIG_V1_SIZE ||
       c->version!=LIS_GESOLVE_KRYLOV_CONFIG_VERSION ||
       (c->transform!=LIS_EIGEN_TRANSFORM_SHIFT_INVERT &&
        c->transform!=LIS_EIGEN_TRANSFORM_BUCKLING) ||
       c->nev<=0 || c->nev>INT_MAX || c->ncv<0 || c->ncv>INT_MAX ||
       (c->ncv && c->ncv<=c->nev) || c->maxiter<=0 || c->maxiter>INT_MAX ||
       (c->allow_semidefinite!=0 && c->allow_semidefinite!=1) ||
       (c->hard_locking!=0 && c->hard_locking!=1) ||
       !isfinite(c->shift) || !isfinite(c->tolerance) || c->tolerance<=0 ||
       !isfinite(c->inner_tolerance) || c->inner_tolerance<0 ||
       !isfinite(c->residual_scale) || c->residual_scale<0 ||
       (c->transform==LIS_EIGEN_TRANSFORM_BUCKLING &&
        (c->shift==0 || c->allow_semidefinite)) ||
       !c->which || (strcmp(c->which,"LM") && strcmp(c->which,"SM") &&
       strcmp(c->which,"LA") && strcmp(c->which,"SA") && strcmp(c->which,"BE")))
        return LIS_ERR_ILL_ARG;
    err=lis_esolver_create(&next);if(err)return err;
    err=lis_esolver_set_option("-e krylov -initx_ones false -eprint none",next);
    if(err)goto fail;
    next->options[LIS_EOPTIONS_SUBSPACE]=c->nev;
    next->options[LIS_EOPTIONS_MAXITER]=c->maxiter;
    next->params[LIS_EPARAMS_RESID-LIS_EOPTIONS_LEN]=(LIS_SCALAR)c->tolerance;
    next->params[LIS_EPARAMS_SHIFT-LIS_EOPTIONS_LEN]=(LIS_SCALAR)c->shift;
    next->nev=next->requested_nev=c->nev;
    next->requested_nev_active=LIS_TRUE;
    next->transform=c->transform;
    next->krylov_ncv=c->ncv;
    next->krylov_residual_scale=(LIS_REAL)c->residual_scale;
    next->krylov_inner_tol=(LIS_REAL)c->inner_tolerance;
    next->krylov_allow_semidefinite=c->allow_semidefinite;
    next->krylov_hard_locking=c->hard_locking;
    memcpy(next->krylov_which,c->which,3);
    if(c->linear_options)
    {
        err=lis_esolver_set_linear_options(c->linear_options,next);
        if(err)goto fail;
    }
    /* New configuration complete: retire old references before storage. */
    if(s->esolver)lis_esolver_destroy(s->esolver);
    s->esolver=next;
    if(s->array_seed)lis_vector_destroy(s->array_seed);
    if(s->single_vector)lis_vector_destroy(s->single_vector);
    s->array_seed=s->single_vector=NULL;
    lis_matrix_csr_cache_destroy(s->cache_a);
    lis_matrix_csr_cache_destroy(s->cache_b);
    s->cache_a=s->cache_b=NULL;
    s->committed=LIS_FALSE;s->computed_nev=0;s->has_report=LIS_FALSE;
    return LIS_SUCCESS;
fail:
    lis_esolver_destroy(next);
    return err;
#endif
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
typedef struct {
    LIS_VECTOR vector;
    double eigenvalue,residual;
    long double norm;
} lis_certified_eigenpair;

/* Scaled sum of squares: no transcendental call per vector entry.
 * Keep intermediate squares in [0,1] even where long double == double. */
typedef struct { long double scale,ssq; } embedding_norm;
static void embedding_norm_add(embedding_norm *n,long double value)
{
    long double a=fabsl(value),r;
    if(!isfinite(a))
    {
        n->scale=a;
        return;
    }
    if(!isfinite(n->scale) || a==0)return;
    if(n->scale<a)
    {
        r=n->scale/a;
        n->ssq=1+n->ssq*r*r;
        n->scale=a;
    }
    else
    {
        r=a/n->scale;
        n->ssq+=r*r;
    }
}
static long double embedding_norm_value(const embedding_norm *n)
{
    return n->scale*sqrtl(n->ssq);
}

static LIS_INT gesolve_physical_residual(LIS_MATRIX A,LIS_MATRIX B,
    LIS_VECTOR x,double lambda,LIS_VECTOR ax,LIS_VECTOR bx,
    double scale,double *relative)
{
    LIS_INT i,err;
    embedding_norm rnorm={0,0},anorm={0,0},bnorm={0,0},xnorm={0,0};
    long double rn,an,bn,xn,den,q;
    err=lis_matvec(A,x,ax);if(err)return err;
    err=lis_matvec(B,x,bx);if(err)return err;
    for(i=0;i<A->n;i++)
    {
        if(!isfinite((double)x->value[i]) ||
           !isfinite((double)ax->value[i]) || !isfinite((double)bx->value[i]))
            return LIS_BREAKDOWN;
        embedding_norm_add(&rnorm,(long double)ax->value[i]-(long double)lambda*bx->value[i]);
        embedding_norm_add(&anorm,(long double)ax->value[i]);
        embedding_norm_add(&bnorm,(long double)bx->value[i]);
        embedding_norm_add(&xnorm,(long double)x->value[i]);
    }
    rn=embedding_norm_value(&rnorm);
    an=embedding_norm_value(&anorm);
    bn=embedding_norm_value(&bnorm);
    xn=embedding_norm_value(&xnorm);
    if(!isfinite(rn) || !isfinite(an) || !isfinite(bn) ||
       !isfinite(xn) || xn==0 || bn==0)return LIS_BREAKDOWN;
    den=fmaxl(an+fabsl((long double)lambda)*bn,(long double)scale*xn);
    if(!isfinite(den))return LIS_BREAKDOWN;
    q=den>0?rn/den:rn;
    if(!isfinite(q) || !isfinite((double)q))return LIS_BREAKDOWN;
    *relative=(double)q;
    return LIS_SUCCESS;
}
#endif

static LIS_INT gesolve_export_checked(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_MATRIX A,LIS_MATRIX B,
    LIS_INT requested,LIS_INT length,size_t ld,LIS_INT flags,
    double tolerance,double residual_scale,double *eigenvalues,
    double *eigenvectors,double *residuals,LIS_INT *available,
    LIS_INT metric,double orth_tol,LIS_INT normalize)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)s;(void)A;(void)B;(void)requested;(void)length;(void)ld;(void)flags;
    (void)tolerance;(void)residual_scale;(void)eigenvalues;(void)eigenvectors;
    (void)residuals;(void)available;(void)metric;(void)orth_tol;(void)normalize;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR src,ax=NULL,bx=NULL;
    lis_certified_eigenpair *pairs=NULL,tmp;
    LIS_INT i,j,k,accepted=0,err=LIS_ERR_ILL_ARG;
    LIS_MATRIX M=NULL;
    long double dot,den,norm,scaled;
    double lambda,relative;
    size_t max=SIZE_MAX/sizeof(double);
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    if(!s || !s->committed || !A || !B ||
       A->label!=LIS_LABEL_MATRIX || B->label!=LIS_LABEL_MATRIX ||
       A->nprocs!=1 || B->nprocs!=1 || A->is_scaled || B->is_scaled ||
       length<=0 || A->n!=length || B->n!=length || A->gn!=length || B->gn!=length ||
       requested<=0 || !eigenvalues || !eigenvectors || !residuals || !available ||
       (flags&~(LIS_GESOLVE_EXPORT_POSITIVE|LIS_GESOLVE_EXPORT_ASCENDING)) ||
       !isfinite(tolerance) || tolerance<=0 ||
       !isfinite(residual_scale) || residual_scale<0 ||
       (metric!=0 && metric!=LIS_GESOLVE_METRIC_A && metric!=LIS_GESOLVE_METRIC_B) ||
       (metric && (!isfinite(orth_tol) || orth_tol<=0 || orth_tol>=1)) ||
       (normalize!=0 && normalize!=1) || (normalize && !metric) ||
       (uintmax_t)length>max || (uintmax_t)requested>max ||
       ld<(size_t)length ||
       (requested>1 && ld>(max-(size_t)length)/(size_t)(requested-1)) ||
       (uintmax_t)s->computed_nev>SIZE_MAX/sizeof(*pairs))
        return LIS_ERR_ILL_ARG;
    if(s->computed_nev==0){*available=0;return LIS_BREAKDOWN;}
    pairs=lis_malloc((size_t)s->computed_nev*sizeof(*pairs),"certified eigenpair selection");
    if(!pairs)return LIS_OUT_OF_MEMORY;
    err=lis_vector_duplicate(A,&ax);if(err)goto done;
    err=lis_vector_duplicate(B,&bx);if(err)goto done;
    for(i=0;i<s->computed_nev;i++)
    {
        if(s->single_vector){src=s->single_vector;lambda=(double)s->single_evalue;}
        else
        {
            if(!s->esolver || !s->esolver->evector || !s->esolver->evalue)
            {err=LIS_ERR_ILL_ARG;goto done;}
            src=s->esolver->evector[i];lambda=(double)s->esolver->evalue[i];
        }
        if(!src || !src->value || src->precision!=LIS_PRECISION_DEFAULT ||
           src->n!=length || src->gn!=length || src->nprocs!=1)
        {err=LIS_ERR_ILL_ARG;goto done;}
        if(!isfinite(lambda) || ((flags&LIS_GESOLVE_EXPORT_POSITIVE) && lambda<=0))
            continue;
        err=gesolve_physical_residual(A,B,src,lambda,ax,bx,residual_scale,&relative);
        if(err==LIS_BREAKDOWN)continue;
        if(err)goto done;
        if(relative>tolerance)continue;
        pairs[accepted].vector=src;
        pairs[accepted].eigenvalue=lambda;
        pairs[accepted].residual=relative;
        accepted++;
    }
    if(accepted<requested){*available=accepted;err=LIS_BREAKDOWN;goto done;}
    if(flags&LIS_GESOLVE_EXPORT_ASCENDING)
    {
        /* Only the requested prefix needs sorting. Stable tie handling. */
        for(i=0;i<requested;i++)
        {
            k=i;
            for(j=i+1;j<accepted;j++)
                if(pairs[j].eigenvalue<pairs[k].eigenvalue)k=j;
            tmp=pairs[k];
            for(j=k;j>i;j--)pairs[j]=pairs[j-1];
            pairs[i]=tmp;
        }
    }
    if(metric)
    {
        M=metric==LIS_GESOLVE_METRIC_A?A:B;
        for(i=0;i<requested;i++)
        {
            src=pairs[i].vector;
            err=lis_matvec(M,src,ax);
            if(err)goto done;
            dot=0;
            for(k=0;k<length;k++)
                dot+=(long double)src->value[k]*(long double)ax->value[k];
            if(!isfinite(dot) || dot<=0)
            {
                *available=i;
                err=LIS_BREAKDOWN;
                goto done;
            }
            norm=sqrtl(dot);
            if(!isfinite(norm) || norm<=0)
            {
                *available=i;
                err=LIS_BREAKDOWN;
                goto done;
            }
            pairs[i].norm=norm;
            for(j=0;j<i;j++)
            {
                dot=0;
                for(k=0;k<length;k++)
                    dot+=(long double)pairs[j].vector->value[k]*(long double)ax->value[k];
                /* Divide in stages to avoid overflowing the norm product. */
                den=(dot/norm)/pairs[j].norm;
                if(!isfinite(den) || fabsl(den)>orth_tol)
                {
                    *available=i;
                err=LIS_BREAKDOWN;
                    goto done;
                }
            }
            if(normalize)
            {
                for(k=0;k<length;k++)
                {
                    scaled=(long double)src->value[k]/norm;
                    if(!isfinite(scaled) || !isfinite((double)scaled))
                    {
                        *available=i;
                err=LIS_BREAKDOWN;
                        goto done;
                    }
                }
            }
        }
    }
    /* Every output element has been validated; no failing work remains. */
    for(i=0;i<requested;i++)
    {
        eigenvalues[i]=pairs[i].eigenvalue;
        residuals[i]=pairs[i].residual;
        if(normalize)
        {
            for(k=0;k<length;k++)
                eigenvectors[(size_t)i*ld+k]=(double)(
                    (long double)pairs[i].vector->value[k]/pairs[i].norm);
        }
        else
            memcpy(eigenvectors+(size_t)i*ld,pairs[i].vector->value,
                   (size_t)length*sizeof(double));
    }
    *available=accepted;err=LIS_SUCCESS;
done:
    if(ax)lis_vector_destroy(ax);
    if(bx)lis_vector_destroy(bx);
    lis_free(pairs);
    return err;
#endif
}

LIS_INT lis_gesolve_matrix_session_export_certified_real64(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_MATRIX A,LIS_MATRIX B,
    LIS_INT requested,LIS_INT length,size_t ld,LIS_INT flags,
    double tolerance,double residual_scale,double *eigenvalues,
    double *eigenvectors,double *residuals,LIS_INT *available)
{
    return gesolve_export_checked(s,A,B,requested,length,ld,flags,tolerance,
        residual_scale,eigenvalues,eigenvectors,residuals,available,0,0,0);
}

LIS_INT lis_gesolve_matrix_session_export_metric_real64(
    LIS_GESOLVE_MATRIX_SESSION s,LIS_MATRIX A,LIS_MATRIX B,
    LIS_INT requested,LIS_INT length,size_t ld,LIS_INT flags,
    double tolerance,double residual_scale,LIS_INT metric,
    double orthogonality_tolerance,LIS_INT normalize,
    double *eigenvalues,double *eigenvectors,double *residuals,LIS_INT *available)
{
    if(metric!=LIS_GESOLVE_METRIC_A && metric!=LIS_GESOLVE_METRIC_B)
        return LIS_ERR_ILL_ARG;
    return gesolve_export_checked(s,A,B,requested,length,ld,flags,tolerance,
        residual_scale,eigenvalues,eigenvectors,residuals,available,metric,
        orthogonality_tolerance,normalize);
}
