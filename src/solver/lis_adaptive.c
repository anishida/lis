/* Opt-in adaptive sequence driver. No changes to lis_solve defaults. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>
#include <float.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "lislib.h"
#include "lis_adaptive.h"
#include "lis_condense_lis.h"

#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG) || defined(_QUAD_PRECISION)
LIS_INT lis_adaptive_create(LIS_INT flags,lis_adaptive_session **out)
{
    (void)flags;(void)out;return LIS_ERR_NOT_IMPLEMENTED;
}
LIS_INT lis_adaptive_solve(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR b,
    LIS_VECTOR x,double tol,LIS_INT limit,lis_adaptive_report *r)
{
    (void)s;(void)A;(void)b;(void)x;(void)tol;(void)limit;(void)r;
    return LIS_ERR_NOT_IMPLEMENTED;
}
void lis_adaptive_destroy(lis_adaptive_session *s){(void)s;}
#else

extern uint16_t lis_half_from_double(double);

struct lis_adaptive_session {
    int flags,n,nnz,*ptr,*idx,*perm,*source;
    int last_solver,last_iter,reordered,threads,cooldown;
    LIS_MATRIX work;
    LIS_SOLVER solver;
    lis_sc_lis_session *sc;
    int *blocks,*dofs,nb,full_n,skip_pattern;
};

static void retire(lis_adaptive_session *s)
{
    if(s->solver)lis_solver_destroy(s->solver);
    if(s->work)lis_matrix_destroy(s->work);
    free(s->ptr);free(s->idx);free(s->perm);free(s->source);
    s->solver=NULL;s->work=NULL;s->ptr=s->idx=s->perm=s->source=NULL;
    s->last_solver=s->last_iter=s->cooldown=0;
}

void lis_adaptive_destroy(lis_adaptive_session *s)
{
    if(!s)return;
    retire(s);
    lis_sc_lis_destroy(s->sc);
    free(s->blocks);free(s->dofs);free(s);
}

LIS_INT lis_adaptive_create(LIS_INT flags,lis_adaptive_session **out)
{
    lis_adaptive_session *s;
    if(!out || (flags & ~127) ||
       ((flags&LIS_ADAPT_OFFLOAD) && !(flags&LIS_ADAPT_MIXED)))return LIS_ERR_ILL_ARG;
    s=calloc(1,sizeof(*s));
    if(!s)return LIS_OUT_OF_MEMORY;
    s->flags=flags;*out=s;
    return LIS_SUCCESS;
}

typedef struct {int row,degree;} node;
static int by_degree(const void *p,const void *q)
{
    const node *a=p,*b=q;
    return a->degree==b->degree?a->row-b->row:a->degree-b->degree;
}

/* Degree-ordered breadth-first traversal, reversed. For nonsymmetric
 * operators follow outgoing edges. Keep only a smaller total index span. */
static int order(LIS_MATRIX A,int *perm,int *inv)
{
    int n=A->n,i,j,head=0,tail=0;
    uint64_t before=0,after=0;
    node *roots=malloc((size_t)n*sizeof(node)),*next=malloc((size_t)n*sizeof(node));
    if(!roots || !next){free(roots);free(next);return 0;}
    for(i=0;i<n;i++){
        roots[i].row=i;roots[i].degree=A->ptr[i+1]-A->ptr[i];inv[i]=-1;
    }
    qsort(roots,n,sizeof(node),by_degree);
    for(i=0;i<n;i++){
        int seed=roots[i].row;
        if(inv[seed]>=0)continue;
        perm[tail++]=seed;inv[seed]=0;
        while(head<tail){
            int row=perm[head++],count=0;
            for(j=A->ptr[row];j<A->ptr[row+1];j++){
                int c=A->index[j];
                if(inv[c]>=0)continue;
                inv[c]=0;next[count].row=c;
                next[count++].degree=A->ptr[c+1]-A->ptr[c];
            }
            qsort(next,count,sizeof(node),by_degree);
            for(j=0;j<count;j++)perm[tail++]=next[j].row;
        }
    }
    free(roots);free(next);
    for(i=0;i<n/2;i++){
        int tmp=perm[i];perm[i]=perm[n-1-i];perm[n-1-i]=tmp;
    }
    for(i=0;i<n;i++)inv[perm[i]]=i;
    for(i=0;i<n;i++)for(j=A->ptr[i];j<A->ptr[i+1];j++){
        int c=A->index[j];
        before+=abs(i-c);after+=abs(inv[i]-inv[c]);
    }
    return after<before;
}

/* Retain a symmetric row/column permutation and its nonzero gather map.
 * First-touch the large CSR buffers with the same static row partition. */
static int prepare(lis_adaptive_session *s,LIS_MATRIX A,int *same)
{
    int n=A->n,nz=A->nnz,i,err=LIS_OUT_OF_MEMORY;
    int *rp=NULL,*ci=NULL,*inv=NULL;
    double *v=NULL;
    *same=s->work && n==s->n && nz==s->nnz &&
        !memcmp(A->ptr,s->ptr,((size_t)n+1)*sizeof(int)) &&
        !memcmp(A->index,s->idx,(size_t)nz*sizeof(int));
    if(*same){
        int changed=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(s->flags & LIS_ADAPT_FIRST_TOUCH) reduction(|:changed)
#endif
        for(i=0;i<nz;i++){
            double a=A->value[s->source[i]];
            changed|=s->work->value[i]!=a;
            s->work->value[i]=a;
        }
        return changed?lis_matrix_mark_values_changed(s->work):LIS_SUCCESS;
    }
    retire(s);s->n=n;s->nnz=nz;
    s->ptr=malloc(((size_t)n+1)*sizeof(int));s->idx=malloc((size_t)nz*sizeof(int));
    s->perm=malloc((size_t)n*sizeof(int));s->source=malloc((size_t)nz*sizeof(int));
    inv=malloc((size_t)n*sizeof(int));
    if(!s->ptr || !s->idx || !s->perm || !s->source || !inv)goto fail;
    memcpy(s->ptr,A->ptr,((size_t)n+1)*sizeof(int));
    memcpy(s->idx,A->index,(size_t)nz*sizeof(int));
    s->reordered=(s->flags&LIS_ADAPT_ORDER) && order(A,s->perm,inv);
    if(!s->reordered)for(i=0;i<n;i++)s->perm[i]=inv[i]=i;
    err=lis_matrix_duplicate(A,&s->work);
    if(err)goto fail;
    err=lis_matrix_malloc_csr(n,nz,&rp,&ci,&v);
    if(err)goto fail;
    rp[0]=0;
    for(i=0;i<n;i++){
        int row=s->perm[i];
        rp[i+1]=rp[i]+(A->ptr[row+1]-A->ptr[row]);
    }
    s->threads=1;
#ifdef _OPENMP
#pragma omp parallel if(s->flags & LIS_ADAPT_FIRST_TOUCH)
    {
#pragma omp single
        s->threads=omp_get_num_threads();
#pragma omp for schedule(static)
#endif
    for(i=0;i<n;i++){
        int row=s->perm[i],j,k=rp[i];
        for(j=A->ptr[row];j<A->ptr[row+1];j++,k++){
            ci[k]=inv[A->index[j]];v[k]=A->value[j];s->source[k]=j;
        }
    }
#ifdef _OPENMP
    }
#endif
    err=lis_matrix_set_csr(nz,rp,ci,v,s->work);
    if(err)goto fail;
    rp=ci=NULL;v=NULL;
    err=lis_matrix_assemble(s->work);
    if(err)goto fail;
    free(inv);return LIS_SUCCESS;
fail:
    if(rp)lis_free(rp);
    if(ci)lis_free(ci);
    if(v)lis_free(v);
    free(inv);retire(s);return err;
}

#if defined(_OPENMP) && _OPENMP >= 201511
#pragma omp declare target
#endif
/* Only finite half coefficients are admitted by the host. */
static float coefficient(uint16_t h)
{
    int exp=(h>>10)&31,m=h&1023;
    float a=exp?ldexpf((float)(1024+m),exp-25):ldexpf((float)m,-24);
    return h&32768?-a:a;
}
static float sweep(int row,const int *ptr,const int *idx,const uint16_t *a,
                   const float *rhs,const float *x)
{
    int j;
    float r=rhs[row];
    for(j=ptr[row];j<ptr[row+1];j++)r-=coefficient(a[j])*x[idx[j]];
    return x[row]+.65f*r;
}
#if defined(_OPENMP) && _OPENMP >= 201511
#pragma omp end declare target
#endif

/* Split a Jacobi sweep at a row boundary. The target and host write
 * disjoint outputs. Join before swapping buffers or evaluating a residual. */
static int overlap(int n,int *ptr,int *idx,uint16_t *a,float *rhs,
                   float *x,float *y,int flags)
{
    int i;
#if defined(_OPENMP) && _OPENMP >= 201511
    if((flags&LIS_ADAPT_OFFLOAD) && n>=512 && omp_get_num_devices()>0 &&
       omp_get_default_device()>=0 && omp_get_default_device()<omp_get_num_devices() &&
       omp_get_max_threads()>1){
        int cut=n-n/4,nz=ptr[cut],on_device=0;
#pragma omp parallel
        {
#pragma omp single
            {
#pragma omp target teams distribute parallel for nowait map(to:ptr[0:cut+1],idx[0:nz],a[0:nz],rhs[0:cut],x[0:n]) map(from:y[0:cut],on_device)
                for(i=0;i<cut;i++){
                    if(!i)on_device=!omp_is_initial_device();
                    y[i]=sweep(i,ptr,idx,a,rhs,x);
                }
#pragma omp taskloop
                for(i=cut;i<n;i++)y[i]=sweep(i,ptr,idx,a,rhs,x);
#pragma omp taskwait
            }
        }
        return on_device?cut:0;
    }
#else
    (void)flags;
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>=512)
#endif
    for(i=0;i<n;i++)y[i]=sweep(i,ptr,idx,a,rhs,x);
    return 0;
}

/* Three low precision corrections to the supplied guess. The original
 * FP64 operator decides whether any of this work is used. */
static int mixed(lis_adaptive_session *s,LIS_VECTOR b,LIS_VECTOR x,lis_adaptive_report *r)
{
    LIS_MATRIX A=s->work;
    LIS_VECTOR trial=NULL;
    int i,n=A->n,bad=0,err=0;
    uint16_t *a=malloc((size_t)A->nnz*sizeof(*a));
    float *rhs=malloc((size_t)n*sizeof(float)),*u=malloc((size_t)n*sizeof(float));
    float *v=malloc((size_t)n*sizeof(float));
    double bn,norm;
    if(!a || !rhs || !u || !v)goto done;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:bad) if(s->flags & LIS_ADAPT_FIRST_TOUCH)
#endif
    for(i=0;i<n;i++){
        int j;
        double diag=0,t=b->value[i];
        for(j=A->ptr[i];j<A->ptr[i+1];j++){
            t-=A->value[j]*x->value[A->index[j]];
            if(A->index[j]==i)diag+=A->value[j];
        }
        if(!isfinite(diag) || diag==0 || !isfinite(t/diag) || fabs(t/diag)>FLT_MAX){
            bad=1;continue;
        }
        rhs[i]=(float)(t/diag);u[i]=v[i]=0;
        for(j=A->ptr[i];j<A->ptr[i+1];j++){
            a[j]=lis_half_from_double(A->value[j]/diag);
            if((a[j]&0x7c00)==0x7c00)bad=1;
        }
    }
    if(bad)goto done;
    for(i=0;i<3;i++){
        float *tmp;
        r->device_rows=overlap(n,A->ptr,A->index,a,rhs,u,v,s->flags);
        tmp=u;u=v;v=tmp;
    }
    err=lis_vector_duplicate(A,&trial);
    if(err)goto done;
    for(i=0;i<n;i++){
        trial->value[i]=x->value[i]+u[i];
        if(!isfinite(trial->value[i]))goto done;
    }
    err=lis_solver_compute_true_residual(A,b,x,&norm,&bn);
    if(err)goto done;
    r->initial_residual=norm/(bn>0?bn:1);
    err=lis_solver_compute_true_residual(A,b,trial,&norm,&bn);
    if(err)goto done;
    r->mixed_residual=norm/(bn>0?bn:1);
    if(isfinite(r->mixed_residual) && r->mixed_residual<r->initial_residual){
        err=lis_vector_copy(trial,x);
        r->mixed_accepted=!err;
    }
done:
    if(trial)lis_vector_destroy(trial);
    free(a);free(rhs);free(u);free(v);return err;
}

/* The Schur plan owns a snapshot. Never retain a solver on its borrowed
 * matrix: prepare() copies the reduced operator before any subsequent update. */
static int condense(lis_adaptive_session *s,LIS_MATRIX A,lis_adaptive_report *r)
{
    lis_sc_status st;
    /* A negative discovery result depends only on the pattern. Numerical
     * failures are different: retry those when the values change. */
    if(s->skip_pattern && s->work && s->n==A->n && s->nnz==A->nnz &&
       !memcmp(A->ptr,s->ptr,((size_t)A->n+1)*sizeof(int)) &&
       !memcmp(A->index,s->idx,(size_t)A->nnz*sizeof(int)))return 0;
    s->skip_pattern=0;
    if(s->sc && s->full_n==A->n){
        st=lis_sc_lis_update(s->sc,A,s->nb,s->blocks,s->dofs,1e-12,LIS_SC_REUSE_ALL);
        if(st!=LIS_SC_OK)
            st=lis_sc_lis_update(s->sc,A,s->nb,s->blocks,s->dofs,1e-12,LIS_SC_NUMERIC);
        if(st==LIS_SC_OK){r->condensation_reused=1;return 1;}
    }
    lis_sc_lis_destroy(s->sc);s->sc=NULL;
    free(s->blocks);free(s->dofs);
    s->blocks=malloc(((size_t)A->n+1)*sizeof(int));
    s->dofs=malloc((size_t)A->n*sizeof(int));
    if(!s->blocks || !s->dofs)return 0;
    st=lis_sc_lis_find_blocks(A,1,16,&s->nb,s->blocks,s->dofs);
    if(st!=LIS_SC_OK)return 0;
    if(!s->nb || s->blocks[s->nb]<=A->n/512){
        s->skip_pattern=1;
        return 0;
    }
    st=lis_sc_lis_create(A,s->nb,s->blocks,s->dofs,1e-12,&s->sc);
    if(st!=LIS_SC_OK)return 0;
    s->full_n=A->n;
    return 1;
}

static int strategy(lis_adaptive_session *s,LIS_VECTOR b,LIS_VECTOR x,
                    double tol,int limit,int same,lis_adaptive_report *r)
{
    int methods[3],count=0,i,err=LIS_BREAKDOWN,restart=32;
    int history=(s->flags&LIS_ADAPT_HISTORY) && same && s->last_solver;
    if(history){
        /* Predict a bounded restart length from the last certified cost.
         * Promote a successful general solve to recycling for repeated RHS. */
        int it=s->last_iter;
        restart=it<12?16:it>48?64:it+it/3;
        methods[count++]=s->last_solver==LIS_SOLVER_FGMRES && it>=12 ?
            LIS_SOLVER_GCRODR:s->last_solver;
    }else if(s->flags&LIS_ADAPT_SPD)methods[count++]=LIS_SOLVER_CG;
    else methods[count++]=LIS_SOLVER_FGMRES;
    if(methods[0]!=LIS_SOLVER_FGMRES)methods[count++]=LIS_SOLVER_FGMRES;
    if(methods[0]!=LIS_SOLVER_GCRODR)methods[count++]=LIS_SOLVER_GCRODR;
    r->history_used=history;
    for(i=0;i<count;i++){
        int method=methods[i];
        if(s->solver && s->solver->options[LIS_OPTIONS_SOLVER]!=method){
            lis_solver_destroy(s->solver);s->solver=NULL;
        }
        if(!s->solver){
            err=lis_solver_create(&s->solver);
            if(err)return err;
            s->solver->options[LIS_OPTIONS_SOLVER]=method;
            s->solver->options[LIS_OPTIONS_PRECON]=method==LIS_SOLVER_CG?
                LIS_PRECON_TYPE_JACOBI:LIS_PRECON_TYPE_NONE;
        }
        if(i)lis_vector_set_all(0,x);
        s->solver->options[LIS_OPTIONS_CONV_COND]=method==LIS_SOLVER_CG?
            LIS_CONV_COND_NRM2_B:LIS_CONV_COND_NRM2_R;
        s->solver->options[LIS_OPTIONS_RESTART]=restart;
        s->solver->options[LIS_OPTIONS_MAXITER]=limit;
        s->solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]=tol;
        r->attempts++;r->solver=method;r->restart=method==LIS_SOLVER_CG?0:restart;
        err=lis_solve_sequence(s->work,b,x,s->solver);
        if(!err)err=s->solver->retcode;
        if(!err && (!s->solver->sequence_true_residual_valid ||
           !(s->solver->sequence_true_relative_residual<=tol)))err=LIS_BREAKDOWN;
        if(s->solver->iter>0 && s->solver->iter<=INT_MAX-r->iterations)
            r->iterations+=s->solver->iter;
        if(!err)return LIS_SUCCESS;
        if(err!=LIS_BREAKDOWN && err!=LIS_MAXITER)return err;
    }
    return err;
}

static int attempt(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
                   double tol,int limit,int reduced,lis_adaptive_report *r)
{
    LIS_MATRIX M=reduced?lis_sc_lis_matrix(s->sc):A;
    LIS_VECTOR rhs=NULL,y=NULL,g=NULL,u=NULL,candidate=NULL;
    int i,same,err=prepare(s,M,&same);
    double norm,bn,start,mix_time=0,solve_time;
    if(err)return err;
    r->reordered=s->reordered;r->first_touch_threads=s->threads;
    r->eliminated=A->n-M->n;
    err=lis_vector_duplicate(M,&rhs);
    if(!err)err=lis_vector_duplicate(M,&y);
    if(!err)err=lis_vector_duplicate(A,&candidate);
    if(err)goto done;
    if(reduced){
        err=lis_vector_duplicate(M,&g);
        if(!err)err=lis_vector_duplicate(M,&u);
        if(err)goto done;
        if(lis_sc_lis_rhs(s->sc,b,g)!=LIS_SC_OK ||
           lis_sc_lis_modes(s->sc,1,&x,&u)!=LIS_SC_OK){err=LIS_BREAKDOWN;goto done;}
    }
    for(i=0;i<M->n;i++){
        rhs->value[i]=(reduced?g:b)->value[s->perm[i]];
        y->value[i]=(reduced?u:x)->value[s->perm[i]];
    }
    r->mixed_skipped=s->cooldown>0;
    r->mixed_accepted=r->device_rows=0;
    r->initial_residual=r->mixed_residual=HUGE_VAL;
    if((s->flags&LIS_ADAPT_MIXED) && !r->mixed_skipped){
        start=lis_wtime();
        err=mixed(s,rhs,y,r);
        mix_time=lis_wtime()-start;
        if(err)goto done;
    }
    start=lis_wtime();
    err=strategy(s,rhs,y,tol,limit,same,r);
    solve_time=lis_wtime()-start;
    if(err)goto done;
    for(i=0;i<M->n;i++)(reduced?u:candidate)->value[s->perm[i]]=y->value[i];
    if(reduced && lis_sc_lis_reconstruct(s->sc,u,b,candidate)!=LIS_SC_OK){
        err=LIS_BREAKDOWN;goto done;
    }
    err=lis_solver_compute_true_residual(A,b,candidate,&norm,&bn);
    if(err)goto done;
    r->relative_residual=norm/(bn>0?bn:1);
    if(!isfinite(bn) || !isfinite(r->relative_residual) || r->relative_residual>tol){
        err=LIS_BREAKDOWN;goto done;
    }
    err=lis_vector_copy(candidate,x);
    if(!err){
        s->last_solver=r->solver;
        s->last_iter=s->solver->iter;
        /* Estimate the cost saved by the initial residual reduction
         * assuming geometric convergence. Recheck after four solves. */
        if(s->cooldown)s->cooldown--;
        else if((s->flags&LIS_ADAPT_HISTORY) && (s->flags&LIS_ADAPT_MIXED) &&
                mix_time>0 && solve_time>0){
            double saved=0;
            if(r->mixed_accepted && r->mixed_residual>tol){
                double initial=fmin(r->initial_residual,1.);
                if(initial>r->mixed_residual)
                    saved=solve_time*(log(initial)-log(r->mixed_residual))/
                        (log(r->mixed_residual)-log(tol));
            }
            if((!r->mixed_accepted || r->mixed_residual>tol) && mix_time>saved)
                s->cooldown=4;
        }
    }
done:
    if(rhs)lis_vector_destroy(rhs);
    if(y)lis_vector_destroy(y);
    if(g)lis_vector_destroy(g);
    if(u)lis_vector_destroy(u);
    if(candidate)lis_vector_destroy(candidate);
    return err;
}

LIS_INT lis_adaptive_solve(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR b,
    LIS_VECTOR x,double tol,LIS_INT limit,lis_adaptive_report *r)
{
    int i,reduced,err;
    if(!s || !A || !b || !x || !r || b==x || !b->value || !x->value ||
       b->value==x->value || b->label!=LIS_LABEL_VECTOR || x->label!=LIS_LABEL_VECTOR ||
       A->label!=LIS_LABEL_MATRIX || A->nprocs!=1 || A->n!=A->gn ||
       A->n<=0 || A->n==INT_MAX || A->status<=0 || A->np!=A->n || A->is_splited || A->is_scaled ||
       A->matrix_type!=LIS_MATRIX_CSR || !lis_matrix_is_assembled(A) ||
       b->gn!=A->gn || x->gn!=A->gn || b->n!=A->n || x->n!=A->n || b->np!=A->np || x->np!=A->np ||
       x->precision || b->precision || !(tol>0 && tol<1) || limit<1 || limit==INT_MAX ||
       !A->ptr || !A->index || !A->value || A->nnz<=0 ||
       A->ptr[0]!=0 || A->ptr[A->n]!=A->nnz)return LIS_ERR_ILL_ARG;
    for(i=0;i<A->n;i++)if(A->ptr[i]>A->ptr[i+1] ||
        !isfinite(b->value[i]) || !isfinite(x->value[i]))return LIS_ERR_ILL_ARG;
    for(i=0;i<A->nnz;i++)if(A->index[i]<0 || A->index[i]>=A->n ||
        !isfinite(A->value[i]))return LIS_ERR_ILL_ARG;
    memset(r,0,sizeof(*r));
    r->relative_residual=r->initial_residual=r->mixed_residual=HUGE_VAL;
    reduced=(s->flags&LIS_ADAPT_CONDENSE) && condense(s,A,r);
    err=attempt(s,A,b,x,tol,limit,reduced,r);
    if(reduced && (err==LIS_BREAKDOWN || err==LIS_MAXITER)){
        r->full_retry=1;
        err=attempt(s,A,b,x,tol,limit,0,r);
    }
    if(err){retire(s);s->skip_pattern=0;}
    return err;
}
#endif
