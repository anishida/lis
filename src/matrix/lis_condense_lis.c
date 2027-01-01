#include "lislib.h"
#include "lis_condense_internal.h"
#include "lis_matrix_graph.h"
#include "lis_nullspace_candidates.h"
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

struct lis_sc_lis_session {
    lis_sc_plan *plan;
    LIS_MATRIX S;
};

void lis_sc_lis_destroy(lis_sc_lis_session *s){
    if(!s)return;
    if(s->S)lis_matrix_destroy(s->S);
    lis_sc_free(s->plan);
    free(s);
}
LIS_MATRIX lis_sc_lis_matrix(const lis_sc_lis_session *s){return s?s->S:NULL;}
const lis_sc_plan *lis_sc_plan_internal(const lis_sc_lis_session *s){return s?s->plan:NULL;}

#if defined(USE_COMPLEX) || defined(_COMPLEX) || defined(USE_MPI)
/* Do not silently reinterpret complex scalars / distributed ghost indices. */
lis_sc_status lis_sc_lis_find_blocks(LIS_MATRIX A,LIS_INT min_size,LIS_INT max_size,
                                     LIS_INT *nblocks,LIS_INT *block_ptr,LIS_INT *block_dof){
    (void)A;(void)min_size;(void)max_size;(void)nblocks;(void)block_ptr;(void)block_dof;
    return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_create(LIS_MATRIX A,LIS_INT nblocks,
                                const LIS_INT *block_ptr,const LIS_INT *block_dof,
                                double tol,lis_sc_lis_session **out){
    (void)A;(void)nblocks;(void)block_ptr;(void)block_dof;(void)tol;(void)out;
    return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_update(lis_sc_lis_session *session, LIS_MATRIX A,
                                 LIS_INT nblocks, const LIS_INT *block_ptr,
                                 const LIS_INT *block_dof, double pivot_tolerance,
                                 lis_sc_reuse_mode mode){
    (void)session;(void)A;(void)nblocks;(void)block_ptr;(void)block_dof;
    (void)pivot_tolerance;(void)mode;return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_rhs(const lis_sc_lis_session *s,LIS_VECTOR b,LIS_VECTOR g){
    (void)s;(void)b;(void)g;return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_reconstruct(const lis_sc_lis_session*s,LIS_VECTOR u,LIS_VECTOR b,LIS_VECTOR x){
    (void)s;(void)u;(void)b;(void)x;return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_residual(const lis_sc_lis_session*s,LIS_VECTOR b,LIS_VECTOR x,double *rr){
    (void)s;(void)b;(void)x;(void)rr;return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_labels(const lis_sc_lis_session*s,const LIS_INT *a,
                                 size_t an,LIS_INT *b,size_t bn){
    (void)s;(void)a;(void)an;(void)b;(void)bn;return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_lis_modes(const lis_sc_lis_session*s,LIS_INT nvec,
                                LIS_VECTOR const full_modes[],
                                LIS_VECTOR const reduced_modes[]){
    (void)s;(void)nvec;(void)full_modes;(void)reduced_modes;
    return LIS_SC_UNSUPPORTED;
}
#else

/* This allocator is needed only for the supported serial real-double path. */
static void *sc_lis_calloc(size_t count, size_t elem){
    if (elem && count > SIZE_MAX/elem) return NULL;
    return calloc(count ? count : 1, elem);
}

static int valid_lis_int(size_t v){return (LIS_INT)v >= 0 && (size_t)(LIS_INT)v == v;}

/* Marshal raw LIS CSR to a fully owned portable view. This is required
 * because LIS_INT may have a different width than size_t. No external numeric
 * library is used and the caller's A is never modified. */
/* LIS RCO->CSR assembly preserves insertion order (see
 * lis_matrix_convert_rco2csr); column indices are not necessarily sorted.
 * Normalize a PRIVATE copy of the input, never the caller's matrix.
 * Duplicate columns are combined by summation, matching CSR matvec meaning.
 * The canonical pattern makes FULL/NUMERIC/REUSE_ALL independent of insertion
 * order while preserving every algebraic cross-partition coupling. */
typedef struct { size_t col; double value; } sc_lis_entry;
static int sc_lis_entry_compare(const void *ap,const void *bp){
    const sc_lis_entry *a=(const sc_lis_entry*)ap,*b=(const sc_lis_entry*)bp;
    return (a->col>b->col)-(a->col<b->col);
}
static lis_sc_status read_lis_csr(LIS_MATRIX A, lis_sc_csr *view){
    size_t i,k,n,nnz,maxrow=0,count=0;
    size_t *rp=NULL,*ci=NULL;
    double *v=NULL;
    sc_lis_entry *scratch=NULL;
    lis_sc_status st=LIS_SC_OK;
    if(!A||!view||A->n<=0||A->matrix_type!=LIS_MATRIX_CSR||
       !A->ptr||sizeof(LIS_SCALAR)!=sizeof(double))return LIS_SC_BAD_ARGUMENT;
    /* No assumptions about MPI ownership or split storage. */
    if(A->nprocs!=1 || A->gn!=A->n || A->is_splited)
        return LIS_SC_UNSUPPORTED;
    n=(size_t)A->n;
    if(n==SIZE_MAX||A->ptr[0]!=0||A->ptr[n]<0)return LIS_SC_BAD_CSR;
    nnz=(size_t)A->ptr[n];
    if(nnz&&(!A->index||!A->value))return LIS_SC_BAD_CSR;
    for(i=0;i<n;i++){
        size_t length;
        if(A->ptr[i]<0||A->ptr[i+1]<A->ptr[i]||A->ptr[i+1]>A->ptr[n])
            return LIS_SC_BAD_CSR;
        length=(size_t)(A->ptr[i+1]-A->ptr[i]);
        if(length>maxrow)maxrow=length;
    }
    rp=(size_t*)sc_lis_calloc(n+1,sizeof(*rp));
    ci=(size_t*)sc_lis_calloc(nnz,sizeof(*ci));
    v=(double*)sc_lis_calloc(nnz,sizeof(*v));
    scratch=(sc_lis_entry*)sc_lis_calloc(maxrow,sizeof(*scratch));
    if(!rp||!ci||!v||!scratch){st=LIS_SC_OUT_OF_MEMORY;goto fail;}
    for(i=0;i<n;i++){
        size_t length=(size_t)(A->ptr[i+1]-A->ptr[i]);
        int sorted=1;
        for(k=0;k<length;k++){
            size_t pos=(size_t)A->ptr[i]+k;
            if(A->index[pos]<0 || (size_t)A->index[pos]>=n){
                st=LIS_SC_BAD_CSR;goto fail;
            }
            if(!isfinite((double)A->value[pos])){
                st=LIS_SC_NONFINITE;goto fail;
            }
            scratch[k].col=(size_t)A->index[pos];
            scratch[k].value=(double)A->value[pos];
            if(k && scratch[k].col<=scratch[k-1].col)sorted=0;
        }
        if(!sorted)qsort(scratch,length,sizeof(*scratch),sc_lis_entry_compare);
        for(k=0;k<length;k++){
            if(count>rp[i] && ci[count-1]==scratch[k].col){
                v[count-1]+=scratch[k].value;
                if(!isfinite(v[count-1])){st=LIS_SC_NONFINITE;goto fail;}
            }else{
                ci[count]=scratch[k].col;
                v[count]=scratch[k].value;
                count++;
            }
        }
        rp[i+1]=count;
    }
    free(scratch);
    *view=(lis_sc_csr){n,count,rp,ci,v};
    return LIS_SC_OK;
fail:
    free(scratch);free(rp);free(ci);free(v);
    return st;
}

static void free_lis_csr(lis_sc_csr *view){
    free((void*)view->rowptr);free((void*)view->colind);
    free((void*)view->values);memset(view,0,sizeof(*view));
}

lis_sc_status lis_sc_lis_find_blocks(LIS_MATRIX A,LIS_INT min_size,LIS_INT max_size,
                                     LIS_INT *nblocks,LIS_INT *block_ptr,LIS_INT *block_dof){
    lis_sc_csr view={0};
    size_t *bp=NULL,*bd=NULL,nb=0,i;
    lis_sc_status st;
    if(!nblocks||!block_ptr||!block_dof||min_size<1||max_size<min_size)
        return LIS_SC_BAD_ARGUMENT;
    st=read_lis_csr(A,&view);
    if(st!=LIS_SC_OK)return st;
    bp=(size_t*)sc_lis_calloc(view.n+1,sizeof(*bp));
    bd=(size_t*)sc_lis_calloc(view.n,sizeof(*bd));
    if(!bp||!bd)st=LIS_SC_OUT_OF_MEMORY;
    else st=lis_sc_find_blocks(&view,(size_t)min_size,(size_t)max_size,&nb,bp,bd);
    if(st==LIS_SC_OK){
        /* All values are at most n, which is a LIS_INT. */
        for(i=0;i<=nb;i++)block_ptr[i]=(LIS_INT)bp[i];
        for(i=0;i<bp[nb];i++)block_dof[i]=(LIS_INT)bd[i];
        *nblocks=(LIS_INT)nb;
    }
    free(bp);free(bd);free_lis_csr(&view);
    return st;
}

static lis_sc_status read_lis_blocks(LIS_INT nblocks,
                                     const LIS_INT *block_ptr,
                                     const LIS_INT *block_dof,
                                     size_t n_total,
                                     lis_sc_blocks *blocks){
    size_t nb,nq,i;
    size_t *bp=NULL,*qd=NULL;
    if(!blocks||nblocks<0)return LIS_SC_BAD_ARGUMENT;
    nb=(size_t)nblocks;
    /* Bounds check BEFORE indexing block_ptr[nb]. One internal block needs
     * at least one DOF; at least one physical DOF must survive. */
    if(nb>=n_total || nb==SIZE_MAX ||
       (nb && (!block_ptr||!block_dof)))return LIS_SC_BAD_MAP;
    if(nb && block_ptr[0]!=0)return LIS_SC_BAD_MAP;
    nq=nb?(block_ptr[nb]<0?SIZE_MAX:(size_t)block_ptr[nb]):0;
    if(nq>=n_total || (nb && nq<nb))return LIS_SC_BAD_MAP;
    /* Validate all offsets prior to using the caller's DOF indices. */
    for(i=0;i<nb;i++)
        if(block_ptr[i]<0 || block_ptr[i+1]<=block_ptr[i] ||
           (size_t)block_ptr[i+1]>nq)return LIS_SC_BAD_MAP;
    bp=(size_t*)sc_lis_calloc(nb+1,sizeof(*bp));
    qd=(size_t*)sc_lis_calloc(nq,sizeof(*qd));
    if(!bp||!qd){free(bp);free(qd);return LIS_SC_OUT_OF_MEMORY;}
    for(i=0;i<=nb;i++){
        if(nb && block_ptr[i]<0){free(bp);free(qd);return LIS_SC_BAD_MAP;}
        bp[i]=nb?(size_t)block_ptr[i]:0;
    }
    for(i=0;i<nq;i++){
        if(block_dof[i]<0){free(bp);free(qd);return LIS_SC_BAD_MAP;}
        qd[i]=(size_t)block_dof[i];
    }
    *blocks=(lis_sc_blocks){nb,bp,qd};
    return LIS_SC_OK;
}
static void free_lis_blocks(lis_sc_blocks *b){
    free((void*)b->block_ptr);free((void*)b->block_dof);
    memset(b,0,sizeof(*b));
}

/* Materialize a candidate Schur matrix independently of the live session.
 * On successful LIS set_csr, LIS owns all three arrays. */
static lis_sc_status materialize_schur(const lis_sc_plan *plan,
                                       LIS_MATRIX *matrix){
    const lis_sc_csr *sv=lis_sc_matrix(plan);
    LIS_MATRIX fresh=NULL;
    LIS_INT *rp=NULL,*ci=NULL;
    LIS_SCALAR *values=NULL;
    LIS_INT err;
    size_t i;
    if(matrix)*matrix=NULL;
    if(!matrix||!sv||!valid_lis_int(sv->n)||!valid_lis_int(sv->nnz)||
       sv->n==SIZE_MAX)return LIS_SC_SIZE;
    err=lis_matrix_create(LIS_COMM_WORLD,&fresh);
    if(err)return LIS_SC_OUT_OF_MEMORY;
    err=lis_matrix_set_size(fresh,0,(LIS_INT)sv->n);
    if(err){lis_matrix_destroy(fresh);return LIS_SC_BAD_ARGUMENT;}
    rp=(LIS_INT*)sc_lis_calloc(sv->n+1,sizeof(*rp));
    ci=(LIS_INT*)sc_lis_calloc(sv->nnz,sizeof(*ci));
    values=(LIS_SCALAR*)sc_lis_calloc(sv->nnz,sizeof(*values));
    if(!rp||!ci||!values){free(rp);free(ci);free(values);lis_matrix_destroy(fresh);return LIS_SC_OUT_OF_MEMORY;}
    for(i=0;i<=sv->n;i++){
        if(!valid_lis_int(sv->rowptr[i]))goto size_fail;
        rp[i]=(LIS_INT)sv->rowptr[i];
    }
    for(i=0;i<sv->nnz;i++){
        if(!valid_lis_int(sv->colind[i]))goto size_fail;
        ci[i]=(LIS_INT)sv->colind[i];values[i]=sv->values[i];
    }
    err=lis_matrix_set_csr((LIS_INT)sv->nnz,rp,ci,values,fresh);
    if(err){free(rp);free(ci);free(values);lis_matrix_destroy(fresh);return LIS_SC_BAD_ARGUMENT;}
    /* Ownership transferred to LIS. */
    err=lis_matrix_assemble(fresh);
    if(err){lis_matrix_destroy(fresh);return LIS_SC_BAD_ARGUMENT;}
    *matrix=fresh;
    return LIS_SC_OK;
size_fail:
    free(rp);free(ci);free(values);lis_matrix_destroy(fresh);
    return LIS_SC_SIZE;
}

/* Stage both owned objects; REUSE_ALL leaves both outputs NULL. */
static lis_sc_status sc_lis_stage_update(const lis_sc_lis_session *session,
                                LIS_MATRIX A,LIS_INT nblocks,
                                const LIS_INT *block_ptr,const LIS_INT *block_dof,
                                double pivot_tolerance,lis_sc_reuse_mode mode,
                                lis_sc_plan **candidate,LIS_MATRIX *fresh){
    lis_sc_csr av={0};
    lis_sc_blocks bl={0};
    lis_sc_status st;
    *candidate=NULL;*fresh=NULL;
    if(!session)return LIS_SC_BAD_ARGUMENT;
    st=read_lis_csr(A,&av);if(st!=LIS_SC_OK)return st;
    st=read_lis_blocks(nblocks,block_ptr,block_dof,av.n,&bl);
    if(st==LIS_SC_OK)
        st=lis_sc_stage(candidate,session->plan,&av,&bl,mode,pivot_tolerance);
    if(st==LIS_SC_OK && *candidate)
        st=materialize_schur(*candidate,fresh);
    if(st!=LIS_SC_OK){
        if(*fresh)lis_matrix_destroy(*fresh);
        lis_sc_free(*candidate);*fresh=NULL;*candidate=NULL;
    }
    free_lis_blocks(&bl);free_lis_csr(&av);
    return st;
}
static void sc_lis_commit(lis_sc_lis_session *session,lis_sc_plan *candidate,
                          LIS_MATRIX fresh){
    lis_sc_plan *oldplan=session->plan;
    LIS_MATRIX oldmat=session->S;
    session->plan=candidate;session->S=fresh;
    if(oldmat)lis_matrix_destroy(oldmat);
    lis_sc_free(oldplan);
}

lis_sc_status lis_sc_lis_update(lis_sc_lis_session *session,LIS_MATRIX A,
                                 LIS_INT nblocks,const LIS_INT *block_ptr,
                                 const LIS_INT *block_dof,double pivot_tolerance,
                                 lis_sc_reuse_mode mode){
    lis_sc_plan *candidate=NULL;
    LIS_MATRIX fresh=NULL;
    lis_sc_status st=sc_lis_stage_update(session,A,nblocks,block_ptr,block_dof,
                                       pivot_tolerance,mode,&candidate,&fresh);
    if(st==LIS_SC_OK && candidate)sc_lis_commit(session,candidate,fresh);
    return st;
}

lis_sc_status lis_sc_lis_create(LIS_MATRIX A,LIS_INT nblocks,
                                 const LIS_INT *block_ptr,const LIS_INT *block_dof,
                                 double pivot_tolerance,lis_sc_lis_session **out){
    lis_sc_lis_session *s;
    lis_sc_status st;
    if(out)*out=NULL;
    if(!out)return LIS_SC_BAD_ARGUMENT;
    s=(lis_sc_lis_session*)sc_lis_calloc(1,sizeof(*s));
    if(!s)return LIS_SC_OUT_OF_MEMORY;
    st=lis_sc_lis_update(s,A,nblocks,block_ptr,block_dof,pivot_tolerance,LIS_SC_FULL);
    if(st!=LIS_SC_OK){lis_sc_lis_destroy(s);return st;}
    *out=s;
    return LIS_SC_OK;
}

static int dims(const lis_sc_lis_session *s,LIS_VECTOR v,size_t want){
    return s && v && v->n>=0 && (size_t)v->n==want && v->value!=NULL;
}
lis_sc_status lis_sc_lis_rhs(const lis_sc_lis_session *s,LIS_VECTOR b,LIS_VECTOR g){
    if(!s||!s->plan||!dims(s,b,lis_sc_physical_dofs(s->plan)+lis_sc_internal_dofs(s->plan))||
       !dims(s,g,lis_sc_physical_dofs(s->plan)))return LIS_SC_BAD_ARGUMENT;
    return lis_sc_rhs(s->plan,b->value,g->value);
}
lis_sc_status lis_sc_lis_reconstruct(const lis_sc_lis_session*s,LIS_VECTOR u,LIS_VECTOR b,LIS_VECTOR x){
    if(!s||!s->plan||!dims(s,u,lis_sc_physical_dofs(s->plan))||
       !dims(s,b,lis_sc_physical_dofs(s->plan)+lis_sc_internal_dofs(s->plan))||
       !dims(s,x,lis_sc_physical_dofs(s->plan)+lis_sc_internal_dofs(s->plan)))return LIS_SC_BAD_ARGUMENT;
    return lis_sc_reconstruct(s->plan,u->value,b->value,x->value);
}
lis_sc_status lis_sc_lis_residual(const lis_sc_lis_session*s,LIS_VECTOR b,LIS_VECTOR x,double *rr){
    if(!s||!s->plan||!rr||!dims(s,b,lis_sc_physical_dofs(s->plan)+lis_sc_internal_dofs(s->plan))||
       !dims(s,x,lis_sc_physical_dofs(s->plan)+lis_sc_internal_dofs(s->plan)))return LIS_SC_BAD_ARGUMENT;
    return lis_sc_true_residual(s->plan,b->value,x->value,rr);
}
lis_sc_status lis_sc_lis_labels(const lis_sc_lis_session*s,const LIS_INT *src,
                                 size_t src_count,LIS_INT *out,size_t out_count){
    size_t i,nphys,ninternal;
    const size_t *u2full;
    if(!s||!s->plan||!src||!out)return LIS_SC_BAD_ARGUMENT;
    nphys=lis_sc_physical_dofs(s->plan);
    ninternal=lis_sc_internal_dofs(s->plan);
    if(nphys>SIZE_MAX-ninternal || src_count<nphys+ninternal ||
       out_count<nphys)return LIS_SC_BAD_ARGUMENT;
    u2full=lis_sc_physical_to_full(s->plan);
    if(!u2full)return LIS_SC_BAD_ARGUMENT;
    /* Validate every index before changing the caller's output. */
    for(i=0;i<nphys;i++)
        if(u2full[i]>=src_count)return LIS_SC_BAD_ARGUMENT;
    for(i=0;i<nphys;i++)out[i]=src[u2full[i]];
    return LIS_SC_OK;
}

lis_sc_status lis_sc_lis_modes(const lis_sc_lis_session *s,LIS_INT nvec,
                                LIS_VECTOR const full_modes[],
                                LIS_VECTOR const reduced_modes[]){
    size_t k,i,nfull,nphys;
    const size_t *u2full;
    if(!s||!s->plan||nvec<0)return LIS_SC_BAD_ARGUMENT;
    if(nvec==0)return LIS_SC_OK;
    if(!full_modes||!reduced_modes)return LIS_SC_BAD_ARGUMENT;
    nphys=lis_sc_physical_dofs(s->plan);
    nfull=nphys+lis_sc_internal_dofs(s->plan);
    u2full=lis_sc_physical_to_full(s->plan);
    /* Two-phase validation prevents partial updates on bad dimensions / NaNs. */
    for(k=0;k<(size_t)nvec;k++){
        if(!dims(s,full_modes[k],nfull)||!dims(s,reduced_modes[k],nphys))
            return LIS_SC_BAD_ARGUMENT;
        for(i=0;i<nphys;i++)
            if(!isfinite((double)full_modes[k]->value[u2full[i]]))
                return LIS_SC_NONFINITE;
    }
    for(k=0;k<(size_t)nvec;k++)for(i=0;i<nphys;i++)
        reduced_modes[k]->value[i]=full_modes[k]->value[u2full[i]];
    return LIS_SC_OK;
}
#endif


/* Managed layer deliberately uses the same low-level plan and materializer. */
struct lis_sc_solver_session {
    lis_sc_lis_session *sc;
    LIS_SOLVER solver;
    LIS_VECTOR g,u,full;
    lis_sc_solver_report report;
    LIS_INT has_report;
};

static void sc_solver_free_vectors(LIS_VECTOR g,LIS_VECTOR u,LIS_VECTOR full){
    if(g)lis_vector_destroy(g);
    if(u)lis_vector_destroy(u);
    if(full)lis_vector_destroy(full);
}
static lis_sc_status sc_solver_work(LIS_MATRIX A,LIS_MATRIX S,
                                  LIS_VECTOR *g,LIS_VECTOR *u,LIS_VECTOR *full){
    *g=NULL;*u=NULL;*full=NULL;
    if(lis_vector_duplicate(S,g) || lis_vector_duplicate(S,u) ||
       lis_vector_duplicate(A,full)){
        sc_solver_free_vectors(*g,*u,*full);
        *g=NULL;*u=NULL;*full=NULL;
        return LIS_SC_OUT_OF_MEMORY;
    }
    return LIS_SC_OK;
}
void lis_sc_solver_session_destroy(lis_sc_solver_session *s){
    if(!s)return;
    /* Retire solver and all references before releasing matrix/work storage. */
    if(s->solver)lis_solver_destroy(s->solver);
    sc_solver_free_vectors(s->g,s->u,s->full);
    lis_sc_lis_destroy(s->sc);
    lis_free(s);
}
lis_sc_status lis_sc_solver_session_create(
    LIS_MATRIX A,LIS_INT nblocks,const LIS_INT *block_ptr,
    const LIS_INT *block_dof,double tol,lis_sc_solver_session **out){
    lis_sc_solver_session *s;
    lis_sc_status st;
    LIS_INT err;
    if(!out)return LIS_SC_BAD_ARGUMENT;
    *out=NULL;
    s=(lis_sc_solver_session*)lis_malloc(sizeof(*s),"lis_sc_solver_session_create");
    if(!s)return LIS_SC_OUT_OF_MEMORY;
    memset(s,0,sizeof(*s));
    st=lis_sc_lis_create(A,nblocks,block_ptr,block_dof,tol,&s->sc);
    if(st!=LIS_SC_OK)goto fail;
    err=lis_solver_create(&s->solver);
    if(err){st=LIS_SC_OUT_OF_MEMORY;goto fail;}
    err=lis_solver_set_sequence_policy(s->solver,LIS_SEQUENCE_POLICY_AUTO);
    if(err){st=LIS_SC_SOLVER_ERROR;goto fail;}
    st=sc_solver_work(A,lis_sc_lis_matrix(s->sc),&s->g,&s->u,&s->full);
    if(st!=LIS_SC_OK)goto fail;
    *out=s;return LIS_SC_OK;
fail:
    lis_sc_solver_session_destroy(s);
    return st;
}
LIS_SOLVER lis_sc_solver_session_get_solver(lis_sc_solver_session *s){
    return s?s->solver:NULL;
}
const lis_sc_lis_session *lis_sc_solver_session_get_condensation(
    const lis_sc_solver_session *s){
    return s?s->sc:NULL;
}
lis_sc_status lis_sc_solver_session_update(
    lis_sc_solver_session *s,LIS_MATRIX A,LIS_INT nblocks,
    const LIS_INT *block_ptr,const LIS_INT *block_dof,double tol,
    lis_sc_reuse_mode mode){
#if defined(USE_COMPLEX) || defined(_COMPLEX) || defined(USE_MPI)
    (void)s;(void)A;(void)nblocks;(void)block_ptr;(void)block_dof;(void)tol;(void)mode;
    return LIS_SC_UNSUPPORTED;
#else
    lis_sc_plan *candidate=NULL;
    LIS_MATRIX fresh=NULL;
    LIS_VECTOR g=NULL,u=NULL,full=NULL;
    lis_sc_status st;
    if(!s || !s->solver || !s->sc)return LIS_SC_BAD_ARGUMENT;
    /* A numerical change can invalidate mathematical kernel vectors even
     * when the DOF map stays identical. Require explicit reclassification. */
    if(((mode==LIS_SC_FULL || mode==LIS_SC_NUMERIC) &&
        (s->solver->nullspace_dim || s->solver->left_nullspace_dim)) ||
       (mode==LIS_SC_FULL &&
        (s->solver->near_nullspace_dim || s->solver->amg_coarse_basis_dim ||
         s->solver->mfamg_contact_partition_n)))
        return LIS_SC_REBIND_REQUIRED;
    st=sc_lis_stage_update(s->sc,A,nblocks,block_ptr,block_dof,tol,mode,
                          &candidate,&fresh);
    if(st!=LIS_SC_OK || !candidate)return st; /* including verified REUSE_ALL */
    st=sc_solver_work(A,fresh,&g,&u,&full);
    if(st!=LIS_SC_OK)goto fail;
    /* NUMERIC preserves the reduced DOF map; retain the certified guess.
     * FULL starts from the zero vector initialized by vector_duplicate. */
    if(mode==LIS_SC_NUMERIC && lis_vector_copy(s->u,u)){
        st=LIS_SC_SOLVER_ERROR;goto fail;
    }
    /* No matrix or workspace is released while the solver still borrows it. */
    if(lis_solver_reset_sequence(s->solver)){st=LIS_SC_SOLVER_ERROR;goto fail;}
    sc_solver_free_vectors(s->g,s->u,s->full);
    sc_lis_commit(s->sc,candidate,fresh);
    s->g=g;s->u=u;s->full=full;s->has_report=LIS_FALSE;
    return LIS_SC_OK;
fail:
    sc_solver_free_vectors(g,u,full);
    if(fresh)lis_matrix_destroy(fresh);
    lis_sc_free(candidate);
    return st;
#endif
}
static int sc_solver_vector_compatible(LIS_VECTOR a,LIS_VECTOR b){
    return a && b && a->label==LIS_LABEL_VECTOR &&
        a->precision==LIS_PRECISION_DEFAULT && a->value &&
        a->n==b->n && a->gn==b->gn && a->nprocs==1 &&
        a->is==b->is && a->ie==b->ie;
}
lis_sc_status lis_sc_solver_session_solve(
    lis_sc_solver_session *s,LIS_VECTOR b,LIS_VECTOR x,double tol){
    lis_sc_solver_report *r;
    if(!s || !s->solver || !s->sc)return LIS_SC_BAD_ARGUMENT;
    r=&s->report;
    memset(r,0,sizeof(*r));s->has_report=LIS_TRUE;
    r->struct_size=(uint32_t)sizeof(*r);
    r->version=LIS_SC_SOLVER_REPORT_VERSION;
    r->status=LIS_SC_BAD_ARGUMENT;
    r->full_relative_residual=NAN;
    if(!isfinite(tol) || tol<0 || !sc_solver_vector_compatible(b,s->full) ||
       !sc_solver_vector_compatible(x,s->full))return r->status;
    if(s->solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       s->solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT ||
       s->solver->options[LIS_OPTIONS_STORAGE]!=0 ||
       s->solver->options[LIS_OPTIONS_USE_AT]){
        r->status=LIS_SC_UNSUPPORTED;return r->status;
    }
    r->status=lis_sc_lis_rhs(s->sc,b,s->g);
    if(r->status!=LIS_SC_OK)return r->status;
    r->solver_called=LIS_TRUE;
    r->api_return=lis_solve_sequence(lis_sc_lis_matrix(s->sc),s->g,s->u,s->solver);
    (void)lis_solver_get_status(s->solver,&r->solver_status);
    (void)lis_solver_get_iter(s->solver,&r->iterations);
    if(r->api_return!=LIS_SUCCESS || r->solver_status!=LIS_SUCCESS){
        r->status=LIS_SC_SOLVER_ERROR;goto fail;
    }
    r->status=lis_sc_lis_reconstruct(s->sc,s->u,b,s->full);
    if(r->status!=LIS_SC_OK)goto fail;
    r->status=lis_sc_lis_residual(s->sc,b,s->full,&r->full_relative_residual);
    if(r->status!=LIS_SC_OK)goto fail;
    r->full_residual_valid=LIS_TRUE;
    if(!isfinite(r->full_relative_residual) || r->full_relative_residual>tol){
        r->status=LIS_SC_RESIDUAL_REJECTED;goto fail;
    }
    /* Full output is committed only after independent physical certification. */
    if(lis_vector_copy(s->full,x)){r->status=LIS_SC_SOLVER_ERROR;goto fail;}
    r->solution_committed=LIS_TRUE;
    return r->status;
fail:
    /* Do not warm-start the next attempt with an uncertified iterate. */
    (void)lis_vector_set_all((LIS_SCALAR)0,s->u);
    return r->status;
}
lis_sc_status lis_sc_solver_session_get_report(
    const lis_sc_solver_session *s,lis_sc_solver_report *r){
    return lis_sc_solver_session_get_report_ex(s,r,LIS_SC_SOLVER_REPORT_V1_SIZE);
}
lis_sc_status lis_sc_solver_session_get_report_ex(
    const lis_sc_solver_session *s,lis_sc_solver_report *r,size_t report_size){
    if(!s || !r || !s->has_report || report_size<LIS_SC_SOLVER_REPORT_V1_SIZE)
        return LIS_SC_BAD_ARGUMENT;
    memcpy(r,&s->report,report_size<sizeof(*r)?report_size:sizeof(*r));
    return LIS_SC_OK;
}

/* ---- elastic solids and shells ---- */
#if defined(USE_COMPLEX) || defined(_COMPLEX) || defined(USE_MPI)
lis_sc_status lis_sc_solver_session_create_elastic(
    LIS_MATRIX A,int64_t node_count,const double *xyz,const int64_t *equation_node,
    const int32_t *dof_class,const char *options,lis_sc_solver_session **out,
    lis_sc_elastic_info *info){
    (void)A;(void)node_count;(void)xyz;(void)equation_node;(void)dof_class;(void)options;(void)info;
    if(out)*out=NULL;
    return LIS_SC_UNSUPPORTED;
}
lis_sc_status lis_sc_solver_session_refresh(lis_sc_solver_session *s,LIS_MATRIX A){
    (void)s;(void)A;
    return LIS_SC_UNSUPPORTED;
}
#else
#define SC_NODE_MAX 6           /* unknowns of two joined solid nodes */
#define SC_PIVOT 1e-12

/* Direction and offset from the middle for the two nodes of every group. Normals of
 * groups that share an entry of S are turned to the same side. */
static lis_sc_status sc_shell_director(LIS_MATRIX S,const LIS_INT *group,const LIS_INT *node,
                                      int64_t node_count,const double *xyz,double *normal,double *offset){
    const LIS_INT n=S->n;
    LIS_INT i,k,head=0,tail=0,groups=0;
    LIS_INT *first,*pair,*start=NULL,*row=NULL,*queue=NULL;
    double *d=NULL;
    char *seen=NULL;
    lis_sc_status st=LIS_SC_OUT_OF_MEMORY;
    for(i=0;i<n;i++)if(group[i]>=groups)groups=group[i]+1;
    first=(LIS_INT*)sc_lis_calloc((size_t)groups,sizeof(*first));
    pair=(LIS_INT*)sc_lis_calloc((size_t)groups,sizeof(*pair));
    start=(LIS_INT*)sc_lis_calloc((size_t)groups+1,sizeof(*start));
    row=(LIS_INT*)sc_lis_calloc((size_t)n,sizeof(*row));
    queue=(LIS_INT*)sc_lis_calloc((size_t)groups,sizeof(*queue));
    d=(double*)sc_lis_calloc((size_t)groups,3*sizeof(*d));
    seen=(char*)sc_lis_calloc((size_t)groups,1);
    if(!first||!pair||!start||!row||!queue||!d||!seen)goto done;
    for(i=0;i<groups;i++)first[i]=pair[i]=-1;
    for(i=0;i<node_count;i++)normal[3*(size_t)i+2]=1;    /* a node without a partner */
    for(i=0;i<n;i++){
        const LIS_INT g=group[i];
        start[g+1]++;
        if(node[i]<0)continue;
        if(first[g]<0)first[g]=node[i];
        else if(pair[g]<0 && node[i]!=first[g])pair[g]=node[i];
    }
    for(i=0;i<groups;i++)start[i+1]+=start[i];
    for(i=0;i<n;i++)row[start[group[i]]++]=i;
    for(i=groups;i>0;i--)start[i]=start[i-1];
    start[0]=0;
    for(i=0;i<groups;i++){
        double length=0;
        if(pair[i]<0){seen[i]=1;continue;}
        for(k=0;k<3;k++){
            d[3*(size_t)i+k]=xyz[3*(size_t)pair[i]+k]-xyz[3*(size_t)first[i]+k];
            length=hypot(length,d[3*(size_t)i+k]);
        }
        if(!(length>0)||!isfinite(length)){seen[i]=1;pair[i]=-1;}
    }
    for(i=0;i<groups;i++){
        if(seen[i])continue;
        seen[i]=1;queue[tail++]=i;
        while(head<tail){
            const LIS_INT g=queue[head++];
            LIS_INT r,e;
            for(r=start[g];r<start[g+1];r++)for(e=S->ptr[row[r]];e<S->ptr[row[r]+1];e++){
                const LIS_INT h=group[S->index[e]];
                if(seen[h])continue;
                seen[h]=1;queue[tail++]=h;
                if(d[3*(size_t)g]*d[3*(size_t)h]+d[3*(size_t)g+1]*d[3*(size_t)h+1]+
                   d[3*(size_t)g+2]*d[3*(size_t)h+2]<0){
                    const LIS_INT t=first[h];
                    first[h]=pair[h];pair[h]=t;
                    for(k=0;k<3;k++)d[3*(size_t)h+k]=-d[3*(size_t)h+k];
                }
            }
        }
    }
    for(i=0;i<groups;i++){
        double length;
        if(pair[i]<0)continue;
        length=hypot(hypot(d[3*(size_t)i],d[3*(size_t)i+1]),d[3*(size_t)i+2]);
        for(k=0;k<3;k++)normal[3*(size_t)first[i]+k]=normal[3*(size_t)pair[i]+k]=d[3*(size_t)i+k]/length;
        offset[first[i]]=-.5*length;offset[pair[i]]=.5*length;
    }
    st=LIS_SC_OK;
done:
    free(first);free(pair);free(start);free(row);free(queue);free(d);free(seen);
    return st;
}

static lis_sc_status sc_error(LIS_INT err){
    return !err?LIS_SC_OK:err==LIS_OUT_OF_MEMORY?LIS_SC_OUT_OF_MEMORY:
        err==LIS_ERR_ILL_ARG?LIS_SC_BAD_ARGUMENT:LIS_SC_SOLVER_ERROR;
}

lis_sc_status lis_sc_solver_session_create_elastic(
    LIS_MATRIX A,int64_t node_count,const double *xyz,const int64_t *equation_node,
    const int32_t *dof_class,const char *options,lis_sc_solver_session **out,
    lis_sc_elastic_info *info){
    lis_sc_elastic_info done={0,0,0,0};
    LIS_AMG_BASIS_DIAGNOSTICS diag;
    lis_sc_solver_session *s=NULL;
    LIS_INT *bptr=NULL,*bdof=NULL,*label=NULL,*node=NULL,*group=NULL,i,n,nr,blocks=0;
    int64_t *node64=NULL;
    int32_t *type=NULL;
    double *normal=NULL,*offset=NULL,center[3]={0,0,0};
    LIS_MATRIX S;
    char text[128];
    size_t k,count=0;
    lis_sc_status st;
    if(out)*out=NULL;
    if(!out||!A||!xyz||!equation_node||!dof_class||node_count<1||node_count>INT32_MAX)return LIS_SC_BAD_ARGUMENT;
    n=A->n;
    if(n<1||A->nprocs!=1)return LIS_SC_BAD_ARGUMENT;
    for(i=0;i<n;i++)
        if(dof_class[i]!=LIS_AMG_DOF_EXCLUDED &&
           (dof_class[i]<LIS_AMG_DOF_TX||dof_class[i]>LIS_AMG_DOF_TZ||
            equation_node[i]<0||equation_node[i]>=node_count))return LIS_SC_BAD_ARGUMENT;
    bptr=(LIS_INT*)sc_lis_calloc((size_t)n+1,sizeof(*bptr));
    bdof=(LIS_INT*)sc_lis_calloc((size_t)n,sizeof(*bdof));
    label=(LIS_INT*)sc_lis_calloc((size_t)n,sizeof(*label));
    if(!bptr||!bdof||!label){st=LIS_SC_OUT_OF_MEMORY;goto done;}
    /* from 4: a node that belongs to one element only stays a node */
    st=lis_sc_lis_find_blocks(A,4,32,&blocks,bptr,bdof);
    if(st!=LIS_SC_OK)goto done;
    done.reduced=n;
    if(!blocks)goto done;       /* nothing to eliminate */
    st=lis_sc_solver_session_create(A,blocks,bptr,bdof,SC_PIVOT,&s);
    if(st!=LIS_SC_OK)goto done;
    S=lis_sc_lis_matrix(s->sc);nr=S->n;
    done.reduced=nr;done.eliminated=n-nr;
    node=(LIS_INT*)sc_lis_calloc((size_t)nr,sizeof(*node));
    group=(LIS_INT*)sc_lis_calloc((size_t)nr,sizeof(*group));
    node64=(int64_t*)sc_lis_calloc((size_t)nr,sizeof(*node64));
    type=(int32_t*)sc_lis_calloc((size_t)nr,sizeof(*type));
    normal=(double*)sc_lis_calloc((size_t)node_count,3*sizeof(*normal));
    offset=(double*)sc_lis_calloc((size_t)node_count,sizeof(*offset));
    if(!node||!group||!node64||!type||!normal||!offset){st=LIS_SC_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++)label[i]=dof_class[i];
    st=lis_sc_lis_labels(s->sc,label,(size_t)n,node,(size_t)nr);
    if(st!=LIS_SC_OK)goto done;
    for(i=0;i<nr;i++)type[i]=(int32_t)node[i];
    for(i=0;i<n;i++)label[i]=dof_class[i]==LIS_AMG_DOF_EXCLUDED?-1:(LIS_INT)equation_node[i];
    st=lis_sc_lis_labels(s->sc,label,(size_t)n,node,(size_t)nr);
    if(st!=LIS_SC_OK)goto done;
    for(i=0;i<nr;i++){
        node64[i]=node[i];
        if(node[i]<0)continue;
        for(k=0;k<3;k++)center[k]+=xyz[3*(size_t)node[i]+k];
        count++;
    }
    if(!count){st=LIS_SC_BAD_ARGUMENT;goto done;}
    for(k=0;k<3;k++)center[k]/=(double)count;
    st=sc_error(lis_matrix_find_node_groups(S,3,node,SC_NODE_MAX,group,&done.node_size));
    if(st!=LIS_SC_OK)goto done;
    snprintf(text,sizeof(text),"-i cg -p mfamg -mfamg_smoothed_aggregation 2 -mfamg_block_size %d -conv_cond nrm2_b",(int)done.node_size);
    st=sc_error(lis_solver_set_option(text,s->solver));
    if(st==LIS_SC_OK&&options&&*options)st=sc_error(lis_solver_set_option((char*)options,s->solver));
    if(st!=LIS_SC_OK)goto done;
    memset(&diag,0,sizeof(diag));
    if(done.node_size==SC_NODE_MAX){
        st=sc_shell_director(S,group,node,node_count,xyz,normal,offset);
        if(st!=LIS_SC_OK)goto done;
        st=sc_error(lis_solver_prepare_amg_curved_shell_basis(S,s->solver,node_count,xyz,node64,type,
                                                             normal,offset,center,1e-9,&diag));
    }else st=sc_error(lis_solver_prepare_amg_rigid_body_basis(S,s->solver,node_count,xyz,node64,type,
                                                             center,1e-10,&diag));
    if(st==LIS_SC_OK)st=sc_error(lis_solver_set_mfamg_node_map(s->solver,nr,group));
    done.modes=diag.accepted_count;
done:
    free(bptr);free(bdof);free(label);free(node);free(group);free(node64);free(type);free(normal);free(offset);
    if(st!=LIS_SC_OK){lis_sc_solver_session_destroy(s);return st;}
    if(info)*info=done;
    *out=s;
    return LIS_SC_OK;
}

lis_sc_status lis_sc_solver_session_refresh(lis_sc_solver_session *s,LIS_MATRIX A){
    lis_sc_blocks blocks;
    LIS_INT *bptr,*bdof;
    double tol;
    size_t i,nq;
    lis_sc_status st=LIS_SC_OUT_OF_MEMORY;
    if(!s||!s->sc||!A)return LIS_SC_BAD_ARGUMENT;
    lis_sc_blocks_internal(s->sc->plan,&blocks,&tol);
    nq=blocks.block_ptr[blocks.nblocks];
    bptr=(LIS_INT*)sc_lis_calloc(blocks.nblocks+1,sizeof(*bptr));
    bdof=(LIS_INT*)sc_lis_calloc(nq,sizeof(*bdof));
    if(bptr&&bdof){
        for(i=0;i<=blocks.nblocks;i++)bptr[i]=(LIS_INT)blocks.block_ptr[i];
        for(i=0;i<nq;i++)bdof[i]=(LIS_INT)blocks.block_dof[i];
        st=lis_sc_solver_session_update(s,A,(LIS_INT)blocks.nblocks,bptr,bdof,tol,LIS_SC_NUMERIC);
    }
    free(bptr);free(bdof);
    return st;
}
#endif
