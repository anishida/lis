/*
 * Opt-in serial restricted additive Schwarz ILUT with diagonal-approximate
 * interface Schur correction. No MPI exchange: distributed matrices are
 * deliberately rejected, not silently treated as serial subdomains.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "lislib.h"
#include "lis_ilut_ras_export.h"
#include <limits.h>

#define __FUNC__ "lis_precon_ilut_ras"
#if defined(_COMPLEX) || defined(USE_COMPLEX)
/* Explicitly unsupported: never drop imaginary parts in contact-Schur math. */
LIS_INT lis_precon_create_ilut_ras(LIS_SOLVER solver,LIS_PRECON precon)
{
    (void)solver; (void)precon;
    return LIS_ERR_NOT_IMPLEMENTED;
}
LIS_INT lis_psolve_ilut_ras(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x)
{
    (void)solver; (void)b; (void)x;
    return LIS_ERR_NOT_IMPLEMENTED;
}
void lis_precon_ilut_ras_destroy(struct LIS_ILUT_RAS_STRUCT *s)
{
    (void)s;
}
#else
#define LIS_ILUT_RAS_SCHUR_LIMIT 256

struct LIS_ILUT_RAS_PART {
    LIS_INT start,end,nlocal;
    LIS_INT *global;         /* local index -> original row */
    LIS_MATRIX A;
    LIS_SOLVER solver;
    LIS_PRECON pc;
    LIS_VECTOR b,x;
    LIS_INT parallel_error; /* one writer per domain, read after OMP barrier */
};

struct LIS_ILUT_RAS_STRUCT {
    LIS_MATRIX A;            /* borrowed outer serial CSR */
    LIS_INT n,ndomains,overlap;
    LIS_UNSIGNED_INT structure_generation,value_generation;
    struct LIS_ILUT_RAS_PART *parts;
    LIS_INT *owner;
    LIS_INT *gamma,*gamma_of,*pivots;
    LIS_INT ngamma;
    LIS_SCALAR *diag_inv,*schur_lu,*schur_rhs,*schur_delta;
    LIS_VECTOR residual;
};

void lis_precon_ilut_ras_destroy(struct LIS_ILUT_RAS_STRUCT *s)
{
    LIS_INT d;
    if(!s) return;
    if(s->parts)
    for(d=0;d<s->ndomains;d++)
    {
        struct LIS_ILUT_RAS_PART *p=&s->parts[d];
        if(p->pc)
        {
            if(p->solver) p->solver->precon=NULL;
            lis_precon_destroy(p->pc);
        }
        if(p->solver) lis_solver_destroy(p->solver);
        if(p->b) lis_vector_destroy(p->b);
        if(p->x) lis_vector_destroy(p->x);
        if(p->A) lis_matrix_destroy(p->A);
        lis_free(p->global);
    }
    lis_free(s->parts);
    lis_free(s->owner);
    lis_free(s->gamma);
    lis_free(s->gamma_of);
    lis_free(s->pivots);
    lis_free(s->diag_inv);
    lis_free(s->schur_lu);
    lis_free(s->schur_rhs);
    lis_free(s->schur_delta);
    if(s->residual) lis_vector_destroy(s->residual);
    lis_free(s);
}

static LIS_INT
lis_ilut_ras_make_subdomain(LIS_SOLVER outer, struct LIS_ILUT_RAS_STRUCT *s,
                            struct LIS_ILUT_RAS_PART *p)
{
    LIS_MATRIX A=s->A;
    LIS_INT n=s->n, depth,i,k,j,t,count=0,err;
    LIS_INT *selected=NULL,*local=NULL;
    LIS_INT new_start=p->start,new_end=p->end;

    selected=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"RAS selection");
    local=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"RAS global lookup");
    if(!selected || !local) { err=LIS_OUT_OF_MEMORY; goto done; }
    memset(selected,0,(size_t)n*sizeof(LIS_INT));
    for(i=new_start;i<new_end;i++) selected[i]=1;
    for(depth=1;depth<=s->overlap;depth++)
    for(i=0;i<n;i++)
    {
        if(selected[i]!=depth) continue;
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            j=A->index[k];
            if(j<0 || j>=n) { err=LIS_ERR_ILL_ARG; goto done; }
            if(!selected[j]) selected[j]=depth+1;
        }
    }
    for(i=0;i<n;i++) if(selected[i]) count++;
    if(count<=0) { err=LIS_ERR_ILL_ARG; goto done; }
    p->global=(LIS_INT *)lis_malloc((size_t)count*sizeof(LIS_INT),"RAS local rows");
    if(!p->global) { err=LIS_OUT_OF_MEMORY; goto done; }
    p->nlocal=count;
    count=0;
    for(i=0;i<n;i++)
    {
        local[i]=-1;
        if(selected[i]) { local[i]=count; p->global[count++]=i; }
    }

    err=lis_matrix_create(LIS_COMM_WORLD,&p->A);
    if(err) goto done;
    err=lis_matrix_set_size(p->A,0,p->nlocal);
    if(err) goto done;
    err=lis_matrix_set_type(p->A,LIS_MATRIX_CSR);
    if(err) goto done;
    for(i=0;i<p->nlocal;i++)
    {
        t=p->global[i];
        for(k=A->ptr[t];k<A->ptr[t+1];k++)
        {
            j=local[A->index[k]];
            if(j<0) continue;
            err=lis_matrix_set_value(LIS_INS_VALUE,i,j,A->value[k],p->A);
            if(err) goto done;
        }
    }
    err=lis_matrix_assemble(p->A);
    if(err) goto done;

    err=lis_solver_create(&p->solver);
    if(err) goto done;
    err=lis_solver_set_option(
        "-i gmres -p ilut -scale none -print none",p->solver);
    if(err) goto done;
    p->solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN] =
        outer->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
    p->solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN] =
        outer->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
    p->solver->params[LIS_PARAMS_GAMMA-LIS_OPTIONS_LEN] =
        outer->params[LIS_PARAMS_GAMMA-LIS_OPTIONS_LEN];
    p->solver->params[LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN] =
        outer->params[LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];
    /*
     * ILUTP is a local factorization policy, not a global RAS Schur
     * algorithm. Forward it explicitly, including its pivot threshold
     * and bounded full-fill controls; otherwise -ilutp 1 on the outer
     * solver would silently select plain local ILUT.
     */
    p->solver->ilutp_enabled=outer->ilutp_enabled;
    p->solver->ilutp_threshold=outer->ilutp_threshold;
    p->solver->ilutp_full=outer->ilutp_full;
    p->solver->ilutp_full_limit=outer->ilutp_full_limit;
    p->solver->ilut_rcm=outer->ilut_rcm;
    p->solver->ilut_row_scale=outer->ilut_row_scale;
    /* Keep explicit Equil behavior in the extracted local factors too.
     * Otherwise the RAS path would silently ignore -ilut_equil 1. */
    p->solver->ilut_equil=outer->ilut_equil;
    err=lis_solver_set_precon_half(p->solver,outer->precon_half_mode);
    if(err) goto done;
    err=lis_solver_set_matrix(p->A,p->solver);
    if(err) goto done;
    err=lis_precon_create(p->solver,&p->pc);
    if(err) { p->pc=NULL; goto done; }
    p->solver->precon=p->pc;
    err=lis_vector_duplicate(p->A,&p->b);
    if(err) goto done;
    err=lis_vector_duplicate(p->A,&p->x);

done:
    lis_free(selected);
    lis_free(local);
    return err;
}

/* Build S~=A_GG - A_GI diag(A_II)^-1 A_IG, a documented
 * approximate block Schur complement, never the exact Schur matrix.
 */
static LIS_INT
lis_ilut_ras_make_schur(struct LIS_ILUT_RAS_STRUCT *s)
{
    LIS_MATRIX A=s->A;
    LIS_INT i,j,k,g,q,t,p,best,ng=0;
    LIS_REAL val,peak,schur_norm=0.0;
    LIS_SCALAR tmp;
    size_t entries;

    s->gamma_of=(LIS_INT *)lis_malloc((size_t)s->n*sizeof(LIS_INT),
                                      "RAS gamma map");
    s->diag_inv=(LIS_SCALAR *)lis_malloc((size_t)s->n*sizeof(LIS_SCALAR),
                                       "RAS interior diag");
    if(!s->gamma_of || !s->diag_inv) return LIS_OUT_OF_MEMORY;
    for(i=0;i<s->n;i++) { s->gamma_of[i]=-1; s->diag_inv[i]=0.0; }
    for(i=0;i<s->n;i++)
    for(k=A->ptr[i];k<A->ptr[i+1];k++)
    {
        j=A->index[k];
        if(s->owner[i]!=s->owner[j])
        {
            s->gamma_of[i]=0;
            s->gamma_of[j]=0;
        }
    }
    for(i=0;i<s->n;i++) if(s->gamma_of[i]>=0) ++ng;
    if(ng==0) return LIS_SUCCESS;
    if(ng>LIS_ILUT_RAS_SCHUR_LIMIT)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUT RAS Schur interface exceeds 256 rows");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    s->ngamma=ng;
    s->gamma=(LIS_INT *)lis_malloc((size_t)ng*sizeof(LIS_INT),"RAS gamma rows");
    s->pivots=(LIS_INT *)lis_malloc((size_t)ng*sizeof(LIS_INT),"RAS pivot perm");
    s->schur_rhs=(LIS_SCALAR *)lis_malloc((size_t)ng*sizeof(LIS_SCALAR),
                                          "RAS schur rhs");
    s->schur_delta=(LIS_SCALAR *)lis_malloc((size_t)ng*sizeof(LIS_SCALAR),
                                            "RAS schur solution");
    entries=(size_t)ng*(size_t)ng;
    s->schur_lu=(LIS_SCALAR *)lis_malloc(entries*sizeof(LIS_SCALAR),
                                        "RAS Schur LU");
    if(!s->gamma || !s->pivots || !s->schur_rhs ||
       !s->schur_delta || !s->schur_lu) return LIS_OUT_OF_MEMORY;
    memset(s->schur_lu,0,entries*sizeof(LIS_SCALAR));

    ng=0;
    for(i=0;i<s->n;i++)
    {
        if(s->gamma_of[i]>=0)
        {
            s->gamma_of[i]=ng;
            s->gamma[ng]=i;
            s->pivots[ng]=ng;
            ng++;
        }
        else
        {
            /*
             * diag(A_II)^-1 is meaningful only when every interior row
             * has a usable diagonal relative to its own coefficient
             * scale. Quietly dropping a zero/tiny KKT multiplier pivot
             * would create a misleading approximate Schur operator.
             */
            LIS_REAL row_max=0.0,diag_abs=0.0;
            LIS_SCALAR diag=0.0;
            for(k=A->ptr[i];k<A->ptr[i+1];k++)
            {
                LIS_REAL mag=fabs(A->value[k]);
                if(!isfinite((double)mag))
                {
                    LIS_SETERR(LIS_ERR_ILL_ARG,
                        "ILUT RAS Schur interior contains nonfinite entry");
                    return LIS_ERR_ILL_ARG;
                }
                if(mag>row_max) row_max=mag;
                if(A->index[k]==i) { diag=A->value[k]; diag_abs=mag; }
            }
            if(!(row_max>0.0) || !(diag_abs>1.0e-10*row_max))
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "ILUT RAS Schur interior has missing/weak diagonal");
                return LIS_ERR_ILL_ARG;
            }
            s->diag_inv[i]=1.0/diag;
            if(!isfinite((double)s->diag_inv[i]))
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "ILUT RAS Schur interior reciprocal overflows");
                return LIS_ERR_ILL_ARG;
            }
        }
    }

    for(g=0;g<s->ngamma;g++)
    {
        i=s->gamma[g];
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            j=A->index[k];
            if(s->gamma_of[j]>=0)
                s->schur_lu[(size_t)g*s->ngamma+s->gamma_of[j]]+=A->value[k];
            else if(s->diag_inv[j]!=0.0)
                for(q=A->ptr[j];q<A->ptr[j+1];q++)
                {
                    t=A->index[q];
                    if(s->gamma_of[t]>=0)
                        s->schur_lu[(size_t)g*s->ngamma+s->gamma_of[t]]
                          -=A->value[k]*s->diag_inv[j]*A->value[q];
                }
        }
    }
    /*
     * Reject nonfinite or dangerously small pivots relative to the
     * overall approximate Schur scale, not a hard-coded absolute unit.
     * This is a safety gate, NOT a convergence/conditioning guarantee.
     */
    for(i=0;i<s->ngamma*s->ngamma;i++)
    {
        val=fabs(s->schur_lu[i]);
        if(!isfinite((double)val))
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "ILUT RAS approximate Schur has nonfinite coefficients");
            return LIS_ERR_ILL_ARG;
        }
        if(val>schur_norm) schur_norm=val;
    }
    if(!(schur_norm>0.0))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "ILUT RAS approximate Schur is zero");
        return LIS_ERR_ILL_ARG;
    }

    /* Partial-pivot LU: preserve row-permutation for each RHS. */
    for(k=0;k<s->ngamma;k++)
    {
        best=k;peak=fabs(s->schur_lu[(size_t)k*s->ngamma+k]);
        for(i=k+1;i<s->ngamma;i++)
        {
            val=fabs(s->schur_lu[(size_t)i*s->ngamma+k]);
            if(val>peak) { best=i;peak=val; }
        }
        if(!isfinite((double)peak) || peak<=1.0e-12*schur_norm)
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "ILUT RAS approximate Schur complement has singular pivot");
            return LIS_ERR_ILL_ARG;
        }
        if(best!=k)
        {
            for(j=0;j<s->ngamma;j++)
            {
                tmp=s->schur_lu[(size_t)k*s->ngamma+j];
                s->schur_lu[(size_t)k*s->ngamma+j]=
                    s->schur_lu[(size_t)best*s->ngamma+j];
                s->schur_lu[(size_t)best*s->ngamma+j]=tmp;
            }
            p=s->pivots[k]; s->pivots[k]=s->pivots[best]; s->pivots[best]=p;
        }
        for(i=k+1;i<s->ngamma;i++)
        {
            s->schur_lu[(size_t)i*s->ngamma+k] /=
                s->schur_lu[(size_t)k*s->ngamma+k];
            for(j=k+1;j<s->ngamma;j++)
                s->schur_lu[(size_t)i*s->ngamma+j] -=
                    s->schur_lu[(size_t)i*s->ngamma+k]*
                    s->schur_lu[(size_t)k*s->ngamma+j];
        }
    }

    return lis_vector_duplicate(A,&s->residual);
}

LIS_INT
lis_precon_create_ilut_ras(LIS_SOLVER solver, LIS_PRECON precon)
{
    struct LIS_ILUT_RAS_STRUCT *s=NULL;
    LIS_MATRIX A=solver->A;
    LIS_INT n=A->n,d,i,k,err;
#ifdef _OPENMP
    int workers;
#endif
    if(A->nprocs!=1 || A->n!=A->gn || A->is!=0 ||
       A->matrix_type!=LIS_MATRIX_CSR || A->ptr==NULL ||
       A->index==NULL || A->value==NULL ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUT RAS currently supports only serial double CSR");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(solver->ilut_ras_overlap<0 || solver->ilut_ras_overlap>2 ||
       solver->ilut_ras_domains<2 || solver->ilut_ras_domains>16 ||
       solver->ilut_ras_domains>n)
        return LIS_ERR_ILL_ARG;
    if(solver->ilutp_full && !solver->ilutp_enabled)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "ILUT RAS: -ilutp_full requires -ilutp 1");
        return LIS_ERR_ILL_ARG;
    }
    if(solver->ilutp_enabled &&
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP local factors do not support half storage");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    s=(struct LIS_ILUT_RAS_STRUCT *)lis_malloc(sizeof(*s),"ILUT RAS state");
    if(!s) return LIS_OUT_OF_MEMORY;
    memset(s,0,sizeof(*s));
    precon->ilut_ras=s; /* generic preconditioner destruction owns cleanup */
    s->A=A; s->n=n; s->ndomains=solver->ilut_ras_domains;
    s->overlap=solver->ilut_ras_overlap;
    err=lis_matrix_get_generation(A,&s->structure_generation,&s->value_generation);
    if(err) return err;
    s->owner=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"RAS owners");
    s->parts=(struct LIS_ILUT_RAS_PART *)lis_malloc(
        (size_t)s->ndomains*sizeof(*s->parts),"RAS subdomains");
    /*
     * If one of these allocations fails, the generic preconditioner
     * destructor still visits any allocated parts. Initialize them first.
     */
    if(s->parts)
        memset(s->parts,0,(size_t)s->ndomains*sizeof(*s->parts));
    if(!s->owner || !s->parts) return LIS_OUT_OF_MEMORY;
    /*
     * Use identical integer partition boundaries for owner mapping and
     * extracted core domains. floor(i*ndomains/n) is NOT equivalent
     * to the partition intervals [floor(d*n/ndomains), ...); for
     * example n=9, ndomains=2 mislabels row 4 as owner 0.
     * Quotient/remainder arithmetic also avoids double rounding and
     * multiplication overflow for very large LIS_INT.
     */
    {
        LIS_INT block=n/s->ndomains,rem=n%s->ndomains;
        for(d=0;d<s->ndomains;d++)
        {
            struct LIS_ILUT_RAS_PART *p=&s->parts[d];
            p->start=d*block+(d*rem)/s->ndomains;
            p->end=(d+1)*block+((d+1)*rem)/s->ndomains;
            for(i=p->start;i<p->end;i++) s->owner[i]=d;
        }
    }
    /*
     * One complete native ILUTP factorization per independent RAS domain.
     * A single ILUTP factor must remain serial: the dynamic pivot sequence
     * is not safe for the block-parallel triangular kernels. OpenMP
     * parallelism is therefore across domains, not within one LU factor.
     *
     * omp_set_num_threads(1) affects the calling OpenMP task's nested
     * regions, not its siblings. It permits the existing native ILUTP
     * creation guard and preserves serial triangular solves per domain.
     * Restore the task's previous setting before leaving the region.
     */
#ifdef _OPENMP
    workers=omp_get_max_threads();
    if(workers>s->ndomains) workers=(int)s->ndomains;
/* Domain costs differ with pivoting/fill; distribute excess domains
 * to the next available worker instead of binding adjacent heavy blocks. */
#pragma omp parallel for schedule(dynamic,1) num_threads(workers) if(workers>1)
#endif
    for(d=0;d<s->ndomains;d++)
    {
        struct LIS_ILUT_RAS_PART *p=&s->parts[d];
#ifdef _OPENMP
        int previous_threads=omp_get_max_threads();
        omp_set_num_threads(1);
#endif
        p->parallel_error=lis_ilut_ras_make_subdomain(solver,s,p);
#ifdef _OPENMP
        omp_set_num_threads(previous_threads);
#endif
    }
    /* Always drain all workers before reporting failure and destroying
     * partially initialized domains (including OOM paths). */
    for(d=0;d<s->ndomains;d++)
        if(s->parts[d].parallel_error) return s->parts[d].parallel_error;
    if(solver->ilut_schur)
    {
        err=lis_ilut_ras_make_schur(s);
        if(err) return err;
    }
    /* Opt-in structural evidence after all factor workers have completed.
     * No logging within parallel regions and no changes to factor policy. */
    {
        const char *diag=getenv("LIS_ILUT_RAS_DIAG");
        if(diag && !strcmp(diag,"1"))
        {
            fprintf(stderr,"LIS_ILUT_RAS_SETUP rows=%lld domains=%lld overlap=%lld schur=%lld\n",
                    (long long)n,(long long)s->ndomains,(long long)s->overlap,
                    (long long)solver->ilut_schur);
            for(d=0;d<s->ndomains;d++)
            {
                const struct LIS_ILUT_RAS_PART *p=&s->parts[d];
                LIS_PRECON pc=p->pc;
                unsigned long long ln=0,un=0;
                if(pc && pc->L && pc->U)
                {
                    for(i=0;i<pc->L->n;i++) ln+=(unsigned long long)pc->L->nnz[i];
                    for(i=0;i<pc->U->n;i++) un+=(unsigned long long)pc->U->nnz[i];
                }
                fprintf(stderr,"LIS_ILUT_RAS_PART id=%lld start=%lld end=%lld local=%lld matrix_nnz=%lld L=%llu U=%llu pivot=%d rcm=%d row_scale=%d col_scale=%d swaps=%lld\n",
                        (long long)d,(long long)p->start,(long long)p->end,
                        (long long)p->nlocal,(long long)p->A->nnz,ln,un,
                        !!(pc && pc->ilutp_colperm),!!(pc && pc->ilut_perm),
                        !!(pc && pc->ilut_row_scale),!!(pc && pc->ilut_col_scale),
                        pc?(long long)pc->ilutp_swap_count:0LL);
            }
        }
    }
    return LIS_SUCCESS;
}

LIS_INT
lis_psolve_ilut_ras(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
    struct LIS_ILUT_RAS_STRUCT *s=solver->precon->ilut_ras;
    LIS_INT d,i,k,gi,err,ng;
    LIS_SCALAR val;
#ifdef _OPENMP
    int workers;
#endif
    if(!s || !B || !X || B->n!=s->n || X->n!=s->n)
        return LIS_ERR_ILL_ARG;
    err=lis_vector_set_all((LIS_SCALAR)0.0,X);
    if(err) return err;
    /* The owner cores are disjoint, so each worker writes a separate
     * part of X. The overlapping RHS and solve workspaces are per-domain.
     * A single preconditioner instance must not be applied concurrently. */
#ifdef _OPENMP
    workers=omp_get_max_threads();
    if(workers>s->ndomains) workers=(int)s->ndomains;
#pragma omp parallel for schedule(static) private(i,gi,err) num_threads(workers) if(workers>1)
#endif
    for(d=0;d<s->ndomains;d++)
    {
        struct LIS_ILUT_RAS_PART *p=&s->parts[d];
#ifdef _OPENMP
        int previous_threads=omp_get_max_threads();
        omp_set_num_threads(1);
#endif
        for(i=0;i<p->nlocal;i++)
            p->b->value[i]=B->value[p->global[i]];
        err=lis_psolve(p->solver,p->b,p->x);
        p->parallel_error=err;
        if(!err)
        {
            /* RAS restricts each correction to its disjoint owner core. */
            for(i=0;i<p->nlocal;i++)
            {
                gi=p->global[i];
                if(gi>=p->start && gi<p->end)
                    X->value[gi]=p->x->value[i];
            }
        }
#ifdef _OPENMP
        omp_set_num_threads(previous_threads);
#endif
    }
    for(d=0;d<s->ndomains;d++)
        if(s->parts[d].parallel_error) return s->parts[d].parallel_error;
    if(s->ngamma==0) return LIS_SUCCESS;
    ng=s->ngamma;
    err=lis_matvec(s->A,X,s->residual);
    if(err) return err;
    for(i=0;i<ng;i++)
        s->schur_rhs[i] =
            B->value[s->gamma[s->pivots[i]]] -
            s->residual->value[s->gamma[s->pivots[i]]];
    /* Solve factored approximate Schur via pivoted forward/backward solve. */
    for(i=0;i<ng;i++)
    {
        val=s->schur_rhs[i];
        for(k=0;k<i;k++) val-=s->schur_lu[(size_t)i*ng+k]*
                              s->schur_rhs[k];
        s->schur_rhs[i]=val;
    }
    for(i=ng-1;i>=0;i--)
    {
        val=s->schur_rhs[i];
        for(k=i+1;k<ng;k++) val-=s->schur_lu[(size_t)i*ng+k]*
                              s->schur_delta[k];
        s->schur_delta[i]=val/s->schur_lu[(size_t)i*ng+i];
        if(!isfinite((double)s->schur_delta[i])) return LIS_ERR_ILL_ARG;
    }
    for(i=0;i<ng;i++) X->value[s->gamma[i]]+=s->schur_delta[i];
    /* Diagonal-approximate interior back substitution. */
    for(i=0;i<s->n;i++)
    {
        if(s->gamma_of[i]>=0 || s->diag_inv[i]==0.0) continue;
        val=0.0;
        for(k=s->A->ptr[i];k<s->A->ptr[i+1];k++)
        {
            gi=s->gamma_of[s->A->index[k]];
            if(gi>=0) val+=s->A->value[k]*s->schur_delta[gi];
        }
        X->value[i]-=s->diag_inv[i]*val;
    }
    return LIS_SUCCESS;
}


#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
void lis_ilut_ras_export_destroy(LIS_ILUT_RAS_EXPORT *p)
{
    int k;
    if(!p) return;
    for(k=0;k<2;k++) {
        free(p->ptr[k]); free(p->index[k]); free(p->value[k]);
    }
    free(p->perm); free(p->colperm); free(p->diag);
    free(p->row_scale); free(p->col_scale);
    memset(p,0,sizeof(*p));
}

/* Validate all source maps, domain ownership and factor rows before
 * publishing an independent block-diagonal snapshot. No device dispatch. */
int lis_ilut_ras_export(LIS_SOLVER solver,LIS_ILUT_RAS_EXPORT *out)
{
    LIS_ILUT_RAS_EXPORT p={0};
    struct LIS_ILUT_RAS_STRUCT *s;
    LIS_UNSIGNED_INT sg,vg;
    LIS_INT d,i,j,k,offset=0;
    int *seen=NULL,ok=0;
    size_t n;
    if(!out || out->n || !solver || !solver->precon ||
       solver->precon->precon_type!=LIS_PRECON_TYPE_ILUT ||
       !solver->ilutp_enabled || solver->ilut_ras_overlap!=0 ||
       solver->ilut_schur || solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
       sizeof(LIS_SCALAR)!=sizeof(double) || sizeof(LIS_INT)!=sizeof(int))
        return 0;
    s=solver->precon->ilut_ras;
    if(!s || !s->A || s->A!=solver->A || s->n!=s->A->n ||
       s->n<1 || s->n>=INT_MAX || s->overlap || s->ngamma ||
       s->ndomains<2 || s->ndomains>16 || s->ndomains!=solver->ilut_ras_domains ||
       !s->parts || !s->owner ||
       lis_matrix_get_generation(s->A,&sg,&vg)!=LIS_SUCCESS ||
       sg!=s->structure_generation || vg!=s->value_generation) return 0;
    n=(size_t)s->n;
    if(n>=SIZE_MAX/sizeof(int) || n>SIZE_MAX/sizeof(double)) return 0;
    p.n=(int)n; p.domains=(int)s->ndomains;
    p.perm=malloc(n*sizeof(int)); p.colperm=malloc(n*sizeof(int));
    p.diag=malloc(n*sizeof(double)); p.row_scale=malloc(n*sizeof(double));
    p.col_scale=malloc(n*sizeof(double)); seen=calloc(n,sizeof(int));
    for(k=0;k<2;k++) p.ptr[k]=calloc(n+1,sizeof(int));
    if(!p.perm || !p.colperm || !p.diag || !p.row_scale || !p.col_scale ||
       !seen || !p.ptr[0] || !p.ptr[1]) goto done;
    for(d=0;d<s->ndomains;d++) {
        const struct LIS_ILUT_RAS_PART *q=&s->parts[d];
        LIS_PRECON pc=q->pc;
        LIS_INT m=q->nlocal;
        if(q->start!=offset || m<1 || m>s->n-offset || q->end!=offset+m ||
           !q->global || !q->A || q->A->n!=m || !q->solver ||
           q->solver->A!=q->A || q->solver->precon!=pc || !pc ||
           !q->solver->ilutp_enabled || q->solver->ilut_ras_overlap>=0 ||
           pc->precon_type!=LIS_PRECON_TYPE_ILUT || pc->half || pc->ilut_ras ||
           pc->ilutp_symbolic_factor || pc->ilutp_fp32_l || pc->ilutp_fp32_u ||
           pc->ilut_apply_active || !pc->L || !pc->U || !pc->D ||
           !pc->D->value || pc->D->n!=m || !pc->ilut_perm ||
           !pc->ilutp_colperm || !pc->ilut_row_scale ||
           pc->ilutp_swap_count<0 || pc->ilutp_swap_count>INT_MAX-p.swaps) goto done;
        p.swaps+=(int)pc->ilutp_swap_count;
        for(i=0;i<m;i++) {
            LIS_INT a=pc->ilut_perm[i],b=pc->ilutp_colperm[i],g=offset+i;
            double ds=pc->D->value[i],rs=pc->ilut_row_scale[i];
            double cs=pc->ilut_col_scale?pc->ilut_col_scale[i]:1.;
            if(q->global[i]!=g || s->owner[g]!=d ||
               a<0 || a>=m || b<0 || b>=m ||
               !isfinite(ds) || ds==0. || !isfinite(rs) || rs==0. ||
               !isfinite(cs) || cs==0.) goto done;
            if(seen[offset+a]&1 || seen[offset+b]&2) goto done;
            seen[offset+a]|=1; seen[offset+b]|=2;
            p.perm[g]=(int)(offset+a); p.colperm[g]=(int)(offset+b);
            p.diag[g]=ds; p.row_scale[g]=rs; p.col_scale[g]=cs;
        }
        for(k=0;k<2;k++) {
            LIS_MATRIX_ILU t=k?pc->U:pc->L;
            if(t->n!=m || !t->nnz || !t->index || !t->value) goto done;
            for(i=0;i<m;i++) {
                LIS_INT count=t->nnz[i];
                if(count<0 || count>m || count>INT_MAX-p.nnz[k] ||
                   (count && (!t->index[i] || !t->value[i]))) goto done;
                for(j=0;j<count;j++) {
                    LIS_INT col=t->index[i][j];
                    if(col<0 || col>=m || (k?col<=i:col>=i) ||
                       !isfinite((double)t->value[i][j])) goto done;
                }
                p.nnz[k]+=(int)count;
                p.ptr[k][offset+i+1]=p.nnz[k];
            }
        }
        offset+=m;
    }
    if(offset!=s->n) goto done;
    for(k=0;k<2;k++) {
        size_t nz=(size_t)p.nnz[k];
        if(nz>SIZE_MAX/sizeof(int) || nz>SIZE_MAX/sizeof(double)) goto done;
        p.index[k]=malloc((nz?nz:1)*sizeof(int));
        p.value[k]=malloc((nz?nz:1)*sizeof(double));
        if(!p.index[k] || !p.value[k]) goto done;
    }
    for(d=0;d<s->ndomains;d++) {
        const struct LIS_ILUT_RAS_PART *q=&s->parts[d];
        for(k=0;k<2;k++) {
            LIS_MATRIX_ILU t=k?q->pc->U:q->pc->L;
            for(i=0;i<q->nlocal;i++)
                for(j=0;j<t->nnz[i];j++) {
                    int z=p.ptr[k][q->start+i]+(int)j;
                    p.index[k][z]=(int)(q->start+t->index[i][j]);
                    p.value[k][z]=(double)t->value[i][j];
                }
        }
    }
    *out=p; memset(&p,0,sizeof(p)); ok=1;
done:
    free(seen); lis_ilut_ras_export_destroy(&p); return ok;
}

int lis_ilut_ras_export_apply(const LIS_ILUT_RAS_EXPORT *p,
                             const double *rhs,double *out)
{
    int i,j,k,n;
    double *x,*z;
    if(!p || !rhs || !out || p->n<1 ||
       (size_t)p->n>SIZE_MAX/(2*sizeof(double))) return 0;
    n=p->n; x=malloc((size_t)n*2*sizeof(double));
    if(!x) return 0;
    z=x+n;
    for(i=0;i<n;i++) x[i]=rhs[p->perm[i]]*p->row_scale[i];
    for(i=0;i<n;i++)
        for(j=p->ptr[0][i];j<p->ptr[0][i+1];j++)
            x[i]-=p->value[0][j]*x[p->index[0][j]];
    for(i=n-1;i>=0;i--) {
        for(j=p->ptr[1][i];j<p->ptr[1][i+1];j++)
            x[i]-=p->value[1][j]*x[p->index[1][j]];
        x[i]*=p->diag[i];
        k=p->colperm[i]; z[p->perm[k]]=x[i]*p->col_scale[k];
    }
    for(i=0;i<n;i++) if(!isfinite(z[i])) { free(x); return 0; }
    memcpy(out,z,(size_t)n*sizeof(double)); free(x); return 1;
}
#endif

#endif /* real-valued ILUT RAS implementation */
