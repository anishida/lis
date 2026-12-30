/* Opt-in adaptive sequence driver. No changes to lis_solve defaults. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <stdio.h>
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
LIS_INT lis_adaptive_set_mfamg(lis_adaptive_session *s,LIS_INT nvec,
    LIS_VECTOR vectors[],LIS_INT block_size,const LIS_INT *node)
{
    (void)s;(void)nvec;(void)vectors;(void)block_size;(void)node;
    return LIS_ERR_NOT_IMPLEMENTED;
}
LIS_INT lis_adaptive_get_tuning(lis_adaptive_session *s,lis_adaptive_tuning_report *r)
{
    (void)s;(void)r;return LIS_ERR_NOT_IMPLEMENTED;
}
void lis_adaptive_destroy(lis_adaptive_session *s){(void)s;}
#else

extern uint16_t lis_half_from_double(double);

struct lis_adaptive_session {
    int flags,n,nnz,*ptr,*idx,*perm,*source;
    int last_solver,last_precon,last_iter,reordered,threads,cooldown,budget;
    /* MFAMG input on the full system and in the ordering of work */
    LIS_VECTOR *modes,*work_modes;
    int nmodes,block,modes_n,*node,*work_node;
    LIS_MATRIX work;
    LIS_SOLVER solver;
    lis_sc_lis_session *sc;
    int *blocks,*dofs,nb,full_n,skip_pattern;
    /* Full-system solution history, independent of the working permutation
     * and Schur layout. Only certified results enter this cache. */
    int *pred_ptr,*pred_idx,pred_n,pred_nnz,pred_count;
    LIS_VECTOR pred_last,pred_prev;
    int ilutp_next,ilutp_easy,active_profile;
    lis_adaptive_tuning_report tuning;
};

static void drop_modes(LIS_VECTOR **v,int count)
{
    int i;
    if(*v)for(i=0;i<count;i++)if((*v)[i])lis_vector_destroy((*v)[i]);
    free(*v);*v=NULL;
}

static void reset_tuning(lis_adaptive_session *s)
{
    memset(&s->tuning,0,sizeof(s->tuning));
    s->tuning.mfamg_age=-1;
    s->tuning.ilutp_profile=-1;
    s->tuning.ilutp_next=(s->flags&LIS_ADAPT_ILUTP)?s->ilutp_next:-1;
    s->tuning.prediction_initial=s->tuning.prediction_residual=HUGE_VAL;
}

LIS_INT lis_adaptive_get_tuning(lis_adaptive_session *s,lis_adaptive_tuning_report *r)
{
    if(!s || !r)return LIS_ERR_ILL_ARG;
    *r=s->tuning;
    return LIS_SUCCESS;
}

static void drop_prediction(lis_adaptive_session *s)
{
    if(s->pred_last)lis_vector_destroy(s->pred_last);
    if(s->pred_prev)lis_vector_destroy(s->pred_prev);
    free(s->pred_ptr);free(s->pred_idx);
    s->pred_last=s->pred_prev=NULL;
    s->pred_ptr=s->pred_idx=NULL;s->pred_count=0;s->pred_n=s->pred_nnz=0;
}

static void retire(lis_adaptive_session *s)
{
    drop_modes(&s->work_modes,s->nmodes);
    free(s->work_node);s->work_node=NULL;
    if(s->solver)lis_solver_destroy(s->solver);
    if(s->work)lis_matrix_destroy(s->work);
    free(s->ptr);free(s->idx);free(s->perm);free(s->source);
    s->solver=NULL;s->work=NULL;s->ptr=s->idx=s->perm=s->source=NULL;
    s->last_solver=s->last_precon=s->last_iter=s->cooldown=0;
    s->ilutp_next=1;s->ilutp_easy=0;s->active_profile=-1;
}

void lis_adaptive_destroy(lis_adaptive_session *s)
{
    if(!s)return;
    retire(s);drop_prediction(s);
    lis_sc_lis_destroy(s->sc);
    drop_modes(&s->modes,s->nmodes);free(s->node);
    free(s->blocks);free(s->dofs);free(s);
}

LIS_INT lis_adaptive_set_mfamg(lis_adaptive_session *s,LIS_INT nvec,
    LIS_VECTOR vectors[],LIS_INT block_size,const LIS_INT *node)
{
    LIS_VECTOR *copy=NULL;
    int *label=NULL,i,n=0,err=LIS_OUT_OF_MEMORY;
    if(!s || nvec<0 || nvec>16 || (nvec && (!vectors || block_size<1 || block_size>16)))
        return LIS_ERR_ILL_ARG;
    for(i=0;i<nvec;i++){
        LIS_VECTOR v=vectors[i];
        int j;
        if(!v || v->label!=LIS_LABEL_VECTOR || !v->value || v->precision ||
           v->n!=v->gn || v->n<1 || v->n!=vectors[0]->n)return LIS_ERR_ILL_ARG;
        for(j=0;j<v->n;j++)if(!isfinite(v->value[j]))return LIS_ERR_ILL_ARG;
    }
    if(nvec){
        n=vectors[0]->n;
        copy=calloc((size_t)nvec,sizeof(*copy));label=malloc((size_t)n*sizeof(int));
        if(!copy || !label)goto fail;
        for(i=0;i<n;i++)label[i]=node?node[i]:i/block_size;
        for(i=0;i<nvec;i++){
            err=lis_vector_duplicate(vectors[i],&copy[i]);
            if(!err)err=lis_vector_copy(vectors[i],copy[i]);
            if(err)goto fail;
        }
    }
    retire(s);drop_prediction(s);reset_tuning(s);
    drop_modes(&s->modes,s->nmodes);free(s->node);
    s->modes=copy;s->node=label;s->nmodes=nvec;s->block=block_size;s->modes_n=n;
    return LIS_SUCCESS;
fail:
    drop_modes(&copy,nvec);free(label);return err;
}

LIS_INT lis_adaptive_create(LIS_INT flags,lis_adaptive_session **out)
{
    lis_adaptive_session *s;
    const int supported=LIS_ADAPT_SPD|LIS_ADAPT_MIXED|LIS_ADAPT_ORDER|
        LIS_ADAPT_FIRST_TOUCH|LIS_ADAPT_OFFLOAD|LIS_ADAPT_CONDENSE|LIS_ADAPT_HISTORY|
        LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT|LIS_ADAPT_MFAMG_FEEDBACK|
        LIS_ADAPT_PREDICT|LIS_ADAPT_ILUTP;
    if(!out || (flags & ~supported) ||
       ((flags&LIS_ADAPT_OFFLOAD) && !(flags&LIS_ADAPT_MIXED)))return LIS_ERR_ILL_ARG;
    s=calloc(1,sizeof(*s));
    if(!s)return LIS_OUT_OF_MEMORY;
    s->flags=flags;s->ilutp_next=1;s->active_profile=-1;reset_tuning(s);*out=s;
    return LIS_SUCCESS;
}

/* Optional cache allocation failure just disables prediction until the
 * next successful solve. Full pattern comparison avoids assuming identity
 * from a reused matrix address or equal row count. The caller still owns
 * the equation numbering contract. */
static int prediction_matches(lis_adaptive_session *s,LIS_MATRIX A)
{
    return s->pred_count && s->pred_n==A->n && s->pred_nnz==A->nnz &&
        !memcmp(s->pred_ptr,A->ptr,((size_t)A->n+1)*sizeof(int)) &&
        !memcmp(s->pred_idx,A->index,(size_t)A->nnz*sizeof(int));
}

static void remember_solution(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR x)
{
    LIS_VECTOR swap;
    if(!(s->flags&LIS_ADAPT_PREDICT))return;
    if(!prediction_matches(s,A)){
        drop_prediction(s);
        s->pred_ptr=malloc(((size_t)A->n+1)*sizeof(int));
        s->pred_idx=malloc((size_t)A->nnz*sizeof(int));
        if(!s->pred_ptr || !s->pred_idx ||
           lis_vector_duplicate(A,&s->pred_last) || lis_vector_duplicate(A,&s->pred_prev)){
            drop_prediction(s);return;
        }
        memcpy(s->pred_ptr,A->ptr,((size_t)A->n+1)*sizeof(int));
        memcpy(s->pred_idx,A->index,(size_t)A->nnz*sizeof(int));
        s->pred_n=A->n;s->pred_nnz=A->nnz;
    }
    swap=s->pred_prev;s->pred_prev=s->pred_last;s->pred_last=swap;
    if(lis_vector_copy(x,s->pred_last)){drop_prediction(s);return;}
    if(s->pred_count<2)s->pred_count++;
}

/* Normal fast norm, with a scale-safe fallback for tiny/huge finite
 * vectors. Do not mistake a sum-of-squares underflow for an exact guess. */
static double prediction_norm(LIS_VECTOR v)
{
    double norm;
    int i;
    if(lis_vector_nrm2(v,&norm))return HUGE_VAL;
    if(isfinite(norm) && norm>=sqrt(DBL_MIN))return norm;
    norm=0.0;
    for(i=0;i<v->n;i++){
        if(!isfinite(v->value[i]))return HUGE_VAL;
        norm=hypot(norm,v->value[i]);
    }
    return norm;
}
static double prediction_residual(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,LIS_VECTOR tmp)
{
    if(lis_matvec(A,x,tmp) || lis_vector_xpay(b,-1.,tmp))return HUGE_VAL;
    return prediction_norm(tmp);
}

/* Compare last and one constant-increment extrapolation with the better
 * of the caller's guess and a zero start, on the *current* full operator.
 * A predicted vector is never installed in the caller's output on failure. */
static LIS_VECTOR predict(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
{
    LIS_VECTOR trial=NULL,tmp=NULL;
    double bn,best,measured;
    int i,which=0;
    if(!(s->flags&LIS_ADAPT_PREDICT))return NULL;
    if(!prediction_matches(s,A)){drop_prediction(s);return NULL;}
    bn=prediction_norm(b);
    if(!isfinite(bn) || bn==0.0)return NULL; /* zero is already exact for zero RHS */
    if(lis_vector_duplicate(A,&tmp) || lis_vector_duplicate(A,&trial))goto done;
    measured=prediction_residual(A,b,x,tmp);
    best=fmin(bn,measured);
    s->tuning.prediction_initial=best/bn;
    s->tuning.prediction_residual=best/bn;
    if(best==0.0)goto done;
    measured=prediction_residual(A,b,s->pred_last,tmp);
    s->tuning.prediction_trials++;
    if(isfinite(measured) && measured<0.9*best){best=measured;which=1;}
    if(s->pred_count==2){
        for(i=0;i<A->n;i++){
            double last=s->pred_last->value[i];
            trial->value[i]=last+(last-s->pred_prev->value[i]);
            if(!isfinite(trial->value[i]))break;
        }
        if(i==A->n){
            measured=prediction_residual(A,b,trial,tmp);
            s->tuning.prediction_trials++;
            if(isfinite(measured) && measured<0.9*best){best=measured;which=2;}
        }
    }
    if(which==1 && lis_vector_copy(s->pred_last,trial))which=0;
    if(which){
        s->tuning.prediction_used=which;
        s->tuning.prediction_residual=best/bn;
    }
done:
    if(tmp)lis_vector_destroy(tmp);
    if(!which && trial){lis_vector_destroy(trial);trial=NULL;}
    return trial;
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

/* Restrict the modes and node labels to the retained unknowns and apply the
 * permutation. Kept as long as the pattern of the working system. */
static int map_modes(lis_adaptive_session *s,LIS_MATRIX M,int reduced)
{
    LIS_VECTOR tmp=NULL;
    int i,k,err=LIS_OUT_OF_MEMORY,*label=NULL;
    s->work_modes=calloc((size_t)s->nmodes,sizeof(LIS_VECTOR));
    s->work_node=malloc((size_t)M->n*sizeof(int));
    label=malloc((size_t)M->n*sizeof(int));
    if(!s->work_modes || !s->work_node || !label)goto fail;
    if(!reduced)memcpy(label,s->node,(size_t)M->n*sizeof(int));
    else if(lis_sc_lis_labels(s->sc,s->node,(size_t)s->modes_n,label,(size_t)M->n)!=LIS_SC_OK){
        err=LIS_ERR_ILL_ARG;goto fail;
    }
    for(i=0;i<M->n;i++)s->work_node[i]=label[s->perm[i]];
    err=lis_vector_duplicate(M,&tmp);
    if(err)goto fail;
    for(k=0;k<s->nmodes;k++){
        err=lis_vector_duplicate(M,&s->work_modes[k]);
        if(err)goto fail;
        if(!reduced)memcpy(tmp->value,s->modes[k]->value,(size_t)M->n*sizeof(double));
        else if(lis_sc_lis_modes(s->sc,1,&s->modes[k],&tmp)!=LIS_SC_OK){
            err=LIS_ERR_ILL_ARG;goto fail;
        }
        for(i=0;i<M->n;i++)s->work_modes[k]->value[i]=tmp->value[s->perm[i]];
    }
    lis_vector_destroy(tmp);free(label);
    return LIS_SUCCESS;
fail:
    if(tmp)lis_vector_destroy(tmp);
    free(label);
    drop_modes(&s->work_modes,s->nmodes);free(s->work_node);s->work_node=NULL;
    return err;
}

typedef struct {int solver,precon,profile;} method;

static int is_feedback(lis_adaptive_session *s,method m)
{
    return (s->flags&LIS_ADAPT_MFAMG_FEEDBACK) && m.precon==LIS_PRECON_TYPE_MFAMG &&
        (m.solver==LIS_SOLVER_CG || m.solver==LIS_SOLVER_FGMRES);
}

static int make_solver(lis_adaptive_session *s,method m)
{
    int err=lis_solver_create(&s->solver);
    if(err)return err;
    s->solver->options[LIS_OPTIONS_SOLVER]=m.solver;
    s->solver->options[LIS_OPTIONS_PRECON]=m.precon;
    if(m.precon==LIS_PRECON_TYPE_MFAMG){
        char text[32];
        sprintf(text,"%d",s->block);
        err=lis_solver_set_option2("-mfamg_block_size",text,s->solver);
        if(!err)err=lis_solver_set_option2("-mfamg_smoothed_aggregation","2",s->solver);
        if(!err && (s->flags&LIS_ADAPT_MFAMG_LOCAL))
            err=lis_solver_set_option2("-mfamg_sa_refresh","2",s->solver);
        if(!err)err=lis_solver_set_amg_coarse_basis(s->solver,s->nmodes,s->work_modes);
        if(!err)err=lis_solver_set_mfamg_node_map(s->solver,s->work->n,s->work_node);
        if(!err && is_feedback(s,m)){
            err=lis_solver_set_sequence_policy(s->solver,LIS_SEQUENCE_POLICY_AUTO);
            if(!err)err=lis_solver_set_sequence_mfamg_adaptive(s->solver,4,50);
            if(!err)err=lis_solver_set_sequence_precon_refresh_policy(s->solver,
                LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK);
        }
    }
    if(!err && m.profile>=0){
        static const char *drop[]={"0.02","0.005","0.001"};
        static const char *rate[]={"3","6","12"};
        err=lis_solver_set_option("-ilutp 1 -ilutp_threshold 0.1 -ilut_equil 1 -scale none",s->solver);
        if(!err)err=lis_solver_set_option2("-ilut_drop",(char *)drop[m.profile],s->solver);
        if(!err)err=lis_solver_set_option2("-ilut_rate",(char *)rate[m.profile],s->solver);
        /* Limited-fill pivoted ILUTP has a single active thread contract.
         * The sequence thread scope also covers preconditioner creation. */
        if(!err)err=lis_solver_set_num_threads(s->solver,1);
    }
    if(err){lis_solver_destroy(s->solver);s->solver=NULL;s->active_profile=-1;}
    else s->active_profile=m.profile;
    return err;
}

static void add_method(method *list,int *count,int solver,int precon,int profile)
{
    int i;
    for(i=0;i<*count;i++)if(list[i].solver==solver && list[i].precon==precon &&
        list[i].profile==profile)return;
    list[*count].solver=solver;list[*count].precon=precon;list[(*count)++].profile=profile;
}

/* Feedback uses a quality proxy, not a timing guarantee. Normalize the
 * iteration count by requested residual reduction so a tight tolerance
 * alone does not force denser factors. Require three easy certified solves
 * before relaxing the profile; react immediately to a slow/failed solve. */
static void ilutp_feedback(lis_adaptive_session *s,int profile,int used,int err,
                           double norm,double bn,double tol)
{
    double decades=-log10(tol);
    if(norm>0.0 && bn>norm)decades+=log10(norm/bn);
    decades=fmax(1.0,decades);
    s->ilutp_next=profile;
    if(err || used>2.0*decades+3.0){
        if(profile<2)s->ilutp_next++;
        s->ilutp_easy=0;
    }else if(used<=decades && profile>0){
        if(++s->ilutp_easy>=3){s->ilutp_next--;s->ilutp_easy=0;}
    }else s->ilutp_easy=0;
    s->tuning.ilutp_next=s->ilutp_next;
}

static int strategy(lis_adaptive_session *s,LIS_VECTOR b,LIS_VECTOR x,
                    double tol,int limit,int same,lis_adaptive_report *r)
{
    method list[12];
    int count=0,i,err=LIS_BREAKDOWN,restart=32,spd=s->flags&LIS_ADAPT_SPD;
    int history=(s->flags&LIS_ADAPT_HISTORY) && same && s->last_solver;
    int bounded=s->flags&(LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_ILUTP|LIS_ADAPT_PREDICT);
    double norm,bn;
    err=lis_solver_compute_true_residual(s->work,b,x,&norm,&bn);
    if(err)return err;
    if(norm<=tol*(bn>0?bn:1)){r->solver=0;return LIS_SUCCESS;}
    if(history){
        int previous=s->last_solver,it=s->last_iter;
        restart=it<12?16:it>48?64:it+it/3;
        if((s->flags&LIS_ADAPT_ILUTP) && s->last_precon==LIS_PRECON_TYPE_ILUT)
            add_method(list,&count,LIS_SOLVER_FGMRES,LIS_PRECON_TYPE_ILUT,s->ilutp_next);
        else{
            /* Feedback requires standalone CG or FGMRES. Keep FGMRES
             * instead of promoting its active hierarchy to GCRO-DR. */
            if(previous==LIS_SOLVER_FGMRES && it>=12 &&
               !((s->flags&LIS_ADAPT_MFAMG_FEEDBACK) && s->last_precon==LIS_PRECON_TYPE_MFAMG))
                previous=LIS_SOLVER_GCRODR;
            add_method(list,&count,previous,s->last_precon,-1);
        }
    }
    if(s->work_modes)add_method(list,&count,spd?LIS_SOLVER_CG:LIS_SOLVER_FGMRES,LIS_PRECON_TYPE_MFAMG,-1);
    if(spd)add_method(list,&count,LIS_SOLVER_CG,LIS_PRECON_TYPE_JACOBI,-1);
    if(s->flags&LIS_ADAPT_ILUTP){
        add_method(list,&count,LIS_SOLVER_FGMRES,LIS_PRECON_TYPE_ILUT,s->ilutp_next);
        if(s->ilutp_next<2)add_method(list,&count,LIS_SOLVER_FGMRES,LIS_PRECON_TYPE_ILUT,s->ilutp_next+1);
    }
    add_method(list,&count,LIS_SOLVER_FGMRES,LIS_PRECON_TYPE_ILUT,-1);
    add_method(list,&count,LIS_SOLVER_GCRODR,LIS_PRECON_TYPE_NONE,-1);
    r->history_used=history;
    for(i=0;i<count;i++){
        /* The first attempt of a call gets the full limit. All others
         * share one more. New tuning modes also charge inner retries
         * against each attempt's remaining budget. */
        int fallback=r->attempts!=0;
        int cap=fallback?(s->budget<limit?s->budget:limit):limit;
        int remaining=cap,used=0,feedback=is_feedback(s,list[i]);
        int rhs_relative=list[i].solver==LIS_SOLVER_CG || feedback || list[i].profile>=0;
        double target=tol;
        if(cap<1)break;
        if(s->solver && (s->solver->options[LIS_OPTIONS_SOLVER]!=list[i].solver ||
                         s->solver->options[LIS_OPTIONS_PRECON]!=list[i].precon ||
                         s->active_profile!=list[i].profile)){
            lis_solver_destroy(s->solver);s->solver=NULL;s->active_profile=-1;
        }
        if(!s->solver){
            err=make_solver(s,list[i]);
            if(err==LIS_OUT_OF_MEMORY)return err;
            if(err)continue;
        }
        if(i)lis_vector_set_all(0,x);
        /* RHS-relative targets survive changes of initial guess and
         * inner feedback refreshes. Retain the old NRM2_R path otherwise. */
        if(!rhs_relative && !i && norm<bn)target=fmin(.5,.999*tol*(bn/norm));
        s->solver->options[LIS_OPTIONS_CONV_COND]=rhs_relative?
            LIS_CONV_COND_NRM2_B:LIS_CONV_COND_NRM2_R;
        /* Preserve the feedback hierarchy's configuration key across
         * Newton corrections; changing restart would discard the cache. */
        s->solver->options[LIS_OPTIONS_RESTART]=feedback?32:restart;
        s->solver->options[LIS_OPTIONS_MAXITER]=cap;
        s->solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]=target;
        r->attempts++;
        if(!bounded && fallback)s->budget-=cap;
        r->solver=list[i].solver;r->precon=list[i].precon;
        r->restart=list[i].solver==LIS_SOLVER_CG?0:(feedback?32:restart);
        if(bounded)err=lis_solve_sequence_bounded(s->work,b,x,s->solver,&remaining);
        else err=lis_solve_sequence(s->work,b,x,s->solver);
        if(!err)err=s->solver->retcode;
        if(!err && (!s->solver->sequence_true_residual_valid ||
           !(s->solver->sequence_true_relative_residual<=tol)))err=LIS_BREAKDOWN;
        used=bounded?cap-remaining:s->solver->iter;
        if(used>0 && used<=INT_MAX-r->iterations)r->iterations+=used;
        else if(bounded && used>0)r->iterations=INT_MAX;
        if(bounded && fallback)s->budget-=used;
        if(!bounded && fallback && err!=LIS_MAXITER && used>=0 && used<cap)
            s->budget+=cap-used;
        if(feedback){
            s->tuning.mfamg_age=s->solver->sequence_precon_age;
            s->tuning.mfamg_attempts+=s->solver->sequence_diag_attempts;
        }
        if(list[i].profile>=0){
            s->tuning.ilutp_profile=list[i].profile;
            s->tuning.ilutp_attempts++;
            if(err!=LIS_OUT_OF_MEMORY)
                ilutp_feedback(s,list[i].profile,used,err,i?bn:norm,bn,tol);
        }
        if(!err)return LIS_SUCCESS;
        if(err==LIS_OUT_OF_MEMORY)return err;
    }
    return err;
}

static int attempt(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
                   LIS_VECTOR guess,double tol,int limit,int reduced,lis_adaptive_report *r)
{
    LIS_MATRIX M=reduced?lis_sc_lis_matrix(s->sc):A;
    LIS_VECTOR rhs=NULL,y=NULL,g=NULL,u=NULL,candidate=NULL;
    int i,same,err=prepare(s,M,&same);
    double norm,bn,start,mix_time=0,solve_time;
    if(err)return err;
    if(s->modes && !s->work_modes){
        err=map_modes(s,M,reduced);
        if(err)return err;
    }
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
           lis_sc_lis_modes(s->sc,1,&guess,&u)!=LIS_SC_OK){err=LIS_BREAKDOWN;goto done;}
    }
    for(i=0;i<M->n;i++){
        rhs->value[i]=(reduced?g:b)->value[s->perm[i]];
        y->value[i]=(reduced?u:guess)->value[s->perm[i]];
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
    if(!err && r->solver){
        s->last_solver=r->solver;s->last_precon=r->precon;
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

/* Try the caller's full-system guess before allocating condensed/permuted
 * working state. Avoid an extra SpMV for ordinary zero starts: a nonzero RHS
 * cannot meet a relative tolerance below one then. Zero RHS uses an absolute
 * residual. Keep the existing session unchanged on an early success. */
static int early_exit(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,double tol,
                      lis_adaptive_report *r,int *accepted)
{
    int i,err;
    LIS_REAL norm,bn;
    *accepted=0;
    for(i=0;i<A->n && x->value[i]==0.0;i++){}
    if(i==A->n){
        for(i=0;i<A->n && b->value[i]==0.0;i++){}
        if(i==A->n){
            r->relative_residual=0.0;
            *accepted=1;
        }
        return LIS_SUCCESS;
    }
    err=lis_solver_compute_true_residual(A,b,x,&norm,&bn);
    if(err)return err;
    if(isfinite(norm) && isfinite(bn)){
        double relative=norm/(bn>0?bn:1);
        if(isfinite(relative) && relative<=tol){
            r->relative_residual=relative;
            *accepted=1;
        }
    }
    return LIS_SUCCESS;
}

LIS_INT lis_adaptive_solve(lis_adaptive_session *s,LIS_MATRIX A,LIS_VECTOR b,
    LIS_VECTOR x,double tol,LIS_INT limit,lis_adaptive_report *r)
{
    int i,reduced,err,accepted;
    LIS_VECTOR guess=NULL;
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
    if(s->modes && s->modes_n!=A->n)return LIS_ERR_ILL_ARG;
    memset(r,0,sizeof(*r));
    reset_tuning(s);
    r->relative_residual=r->initial_residual=r->mixed_residual=HUGE_VAL;
    if(s->flags&LIS_ADAPT_EARLY_EXIT){
        err=early_exit(A,b,x,tol,r,&accepted);
        if(err)return err;
        if(accepted){remember_solution(s,A,x);return LIS_SUCCESS;}
    }
    guess=predict(s,A,b,x);
    if(guess && s->tuning.prediction_residual<=tol){
        /* Prediction already verified the full current FP64 system, so
         * setup and further Krylov work are unnecessary. */
        err=lis_vector_copy(guess,x);
        lis_vector_destroy(guess);
        if(!err){
            r->relative_residual=s->tuning.prediction_residual;
            remember_solution(s,A,x);
        }
        return err;
    }
    s->budget=limit;
    reduced=(s->flags&LIS_ADAPT_CONDENSE) && condense(s,A,r);
    err=attempt(s,A,b,x,guess?guess:x,tol,limit,reduced,r);
    if(reduced && (err==LIS_BREAKDOWN || err==LIS_MAXITER)){
        r->full_retry=1;
        err=attempt(s,A,b,x,guess?guess:x,tol,limit,0,r);
    }
    if(guess)lis_vector_destroy(guess);
    if(err){retire(s);drop_prediction(s);s->skip_pattern=0;}
    else{
        remember_solution(s,A,x);
        if(s->flags&LIS_ADAPT_ILUTP)s->tuning.ilutp_next=s->ilutp_next;
    }
    return err;
}
#endif
