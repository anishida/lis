/* lis_solve_sequence_block(): several right-hand sides for one matrix, such as
 * load cases. Included by lis_solver.c. LIS BSD license. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#include "../precon/lis_mfamg_sa.h"   /* LIS_EACH */
#define LIS_SB_ELIGIBLE 1
#define LIS_SB_MAX 16
#define LIS_SB_PART (2*LIS_SB_MAX*LIS_SB_MAX+16)  /* no cache line in common */
#ifdef _OPENMP
#define LIS_SB_THREAD() omp_get_thread_num()
#else
#define LIS_SB_THREAD() 0
#endif
typedef struct {
    LIS_INT n,nrhs;
    int w,threads;
    const LIS_INT *ptr,*index;
    const double *value;
    LIS_VECTOR *b;
    double *x,*r,*z,*p,*q,*part;
    double sum[2*LIS_SB_MAX*LIS_SB_MAX];
} lis_sb;
#define SB_W 2
#define SB(name) lis_sb_##name##_2
#include "lis_solve_block_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 4
#define SB(name) lis_sb_##name##_4
#include "lis_solve_block_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 8
#define SB(name) lis_sb_##name##_8
#include "lis_solve_block_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 12
#define SB(name) lis_sb_##name##_12
#include "lis_solve_block_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 16
#define SB(name) lis_sb_##name##_16
#include "lis_solve_block_kernel.inc"
#undef SB_W
#undef SB
#define LIS_SB_CALL(t,name,args) do { \
    if((t)->w==2) lis_sb_##name##_2 args; \
    else if((t)->w==4) lis_sb_##name##_4 args; \
    else if((t)->w==8) lis_sb_##name##_8 args; \
    else if((t)->w==12) lis_sb_##name##_12 args; \
    else lis_sb_##name##_16 args; } while(0)

/* From the Gram matrix of p the matrix a with orthonormal p*a, by Cholesky with
 * pivoting of the scaled columns. Columns that depend on others up to a squared
 * sine of drop are left out; returns how many remain, in front. a is w x w, unused columns are zero. */
#define LIS_SB_DIM (3*LIS_SB_MAX)
static int lis_sb_basis(int w,const double *gram,double *a,double drop)
{
    double g[LIS_SB_DIM*LIS_SB_DIM],d[LIS_SB_DIM],l[LIS_SB_DIM*LIS_SB_DIM]={0};
    int at[LIS_SB_DIM],i,j,k,m;
    memset(a,0,(size_t)w*w*sizeof(double));
    for(i=0;i<w;++i) { at[i]=i;d[i]=gram[i*w+i]>0?1/sqrt(gram[i*w+i]):0; }
    for(i=0;i<w;++i) for(j=0;j<w;++j) g[i*w+j]=.5*(gram[i*w+j]+gram[j*w+i])*d[i]*d[j];
    for(m=0;m<w;++m) {
        double best=0;
        int b=-1;
        for(i=m;i<w;++i) {
            double s=g[at[i]*w+at[i]];
            for(k=0;k<m;++k) s-=l[at[i]*w+k]*l[at[i]*w+k];
            if(s>best) { best=s;b=i; }
        }
        if(b<0 || !(best>drop)) break;
        k=at[m];at[m]=at[b];at[b]=k;
        l[at[m]*w+m]=sqrt(best);
        for(i=m+1;i<w;++i) {
            double s=g[at[i]*w+at[m]];
            for(k=0;k<m;++k) s-=l[at[i]*w+k]*l[at[m]*w+k];
            l[at[i]*w+m]=s/l[at[m]*w+m];
        }
    }
    /* a = D Pi L^-T: solve L^T a_j = e_j */
    for(j=0;j<m;++j) for(i=j;i>=0;--i) {
        double s=i==j;
        for(k=i+1;k<=j;++k) s-=l[at[k]*w+i]*a[at[k]*w+j];
        a[at[i]*w+j]=s/l[at[i]*w+i];
    }
    for(i=0;i<w;++i) for(j=0;j<m;++j) a[i*w+j]*=d[i];
    return m;
}
/* Cholesky factor of the leading m x m part of h; 0 if it is not positive. */
static int lis_sb_factor(int w,int m,double *h)
{
    int i,j,k;
    for(j=0;j<m;++j) for(i=j;i<m;++i) {
        double s=.5*(h[i*w+j]+h[j*w+i]);
        if(i>j) s=h[i*w+j];
        for(k=0;k<j;++k) s-=h[i*w+k]*h[j*w+k];
        if(i==j) { if(!(s>0) || !isfinite(s)) return 0;h[j*w+j]=sqrt(s); }
        else h[i*w+j]=s/h[j*w+j];
    }
    return 1;
}
/* c = h^-1 c for w columns; the rows from m on become zero. */
static void lis_sb_solve(int w,int m,const double *h,double *c)
{
    int i,k,e;
    for(i=0;i<m;++i) {
        for(k=0;k<i;++k) for(e=0;e<w;++e) c[i*w+e]-=h[i*w+k]*c[k*w+e];
        for(e=0;e<w;++e) c[i*w+e]/=h[i*w+i];
    }
    for(i=m-1;i>=0;--i) {
        for(k=i+1;k<m;++k) for(e=0;e<w;++e) c[i*w+e]-=h[k*w+i]*c[k*w+e];
        for(e=0;e<w;++e) c[i*w+e]/=h[i*w+i];
    }
    for(i=m*w;i<w*w;++i) c[i]=0;
}

static LIS_INT lis_sb_run(lis_sb *t,void *precon,double tol,LIS_INT maxiter,
    LIS_INT *iterations,LIS_REAL rel[])
{
    const int w=t->w;
    double bn[LIS_SB_MAX]={0},a[LIS_SB_MAX*LIS_SB_MAX],h[LIS_SB_MAX*LIS_SB_MAX],goal=tol;
    LIS_INT i,status=LIS_MAXITER;
    int e,m,done,restarts=0;
    for(e=0;e<t->nrhs;++e) {
        double s=0;
        const double *b=t->b[e]->value;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:s) num_threads(t->threads)
#endif
        for(i=0;i<t->n;++i) s+=b[i]*b[i];
        bn[e]=s>0?sqrt(s):1;    /* absolute for a zero right-hand side */
        if(!isfinite(s)) return LIS_BREAKDOWN;
    }
    *iterations=0;
    /* Keep only initial values that are better than zero. */
    LIS_SB_CALL(t,residual,(t));
    for(e=0,done=0;e<t->nrhs;++e) if(!(sqrt(t->sum[e])<=bn[e])) {
        for(i=0;i<t->n;++i) t->x[(size_t)i*w+e]=0;
        done=1;
    }
    if(done) LIS_SB_CALL(t,residual,(t));
    for(;;) {       /* restarted from the true residual if the recursion drifted */
        double worst=0;
        int first=1;
        for(e=0;e<t->nrhs;++e) {
            rel[e]=sqrt(t->sum[e])/bn[e];
            if(!(rel[e]<=worst)) worst=rel[e];
        }
        if(!isfinite(worst)) return LIS_BREAKDOWN;
        if(worst<=tol) return LIS_SUCCESS;
        if(*iterations>=maxiter || status==LIS_BREAKDOWN) return status;
        if(restarts++>3) return LIS_BREAKDOWN;      /* beyond the attainable accuracy */
        for(;;) {
            lis_precon_mfamg_block_apply(precon,t->r,t->z);
            if(!first) {
                LIS_SB_CALL(t,couple,(t));
                lis_sb_solve(w,m,h,t->sum);
                memcpy(a,t->sum,(size_t)w*w*sizeof(double));
            }
            LIS_SB_CALL(t,extend,(t,first?NULL:a));
            first=0;
            m=lis_sb_basis(w,t->sum,a,1e-11);
            if(!m) { status=LIS_BREAKDOWN;break; }
            LIS_SB_CALL(t,rotate,(t,a));
            LIS_SB_CALL(t,direction,(t));
            memcpy(h,t->sum,(size_t)w*w*sizeof(double));
            if(!lis_sb_factor(w,m,h)) { status=LIS_BREAKDOWN;break; }
            memcpy(a,t->sum+w*w,(size_t)w*w*sizeof(double));
            lis_sb_solve(w,m,h,a);
            LIS_SB_CALL(t,update,(t,a));
            ++*iterations;
            for(e=0,done=1;e<t->nrhs;++e) if(!(sqrt(t->sum[e])<=goal*bn[e])) done=0;
            if(done || *iterations>=maxiter) break;
        }
        LIS_SB_CALL(t,residual,(t));
        goal*=.5;
    }
}

static int lis_sb_vector_ok(LIS_MATRIX A,LIS_VECTOR v)
{
    return v->n==A->n && v->value && v->precision==LIS_PRECISION_DEFAULT && !v->is_scaled;
}
/* CG with smoothed-aggregation MFAMG and nothing that changes the iteration. */
static int lis_sb_supported(LIS_MATRIX A,LIS_INT nrhs,LIS_VECTOR b[],LIS_VECTOR x[],LIS_SOLVER s)
{
    LIS_INT i;
    if(nrhs<2 || A->matrix_type!=LIS_MATRIX_CSR || A->nprocs!=1 || A->is_scaled || A->is_splited ||
       s->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_CG ||
       s->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG || s->mfamg_smoothed_aggregation<=0 ||
       s->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE || s->options[LIS_OPTIONS_ADDS] ||
       s->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
       s->sequence_precon_refresh_policy!=LIS_SEQUENCE_PRECON_REFRESH_SAFE ||
       s->sequence_mfamg_max_age>0 || s->nullspace_dim || s->setup || s->convergence || s->monitor)
        return 0;
    for(i=0;i<nrhs;++i) {
        if(!lis_sb_vector_ok(A,b[i]) || !lis_sb_vector_ok(A,x[i])) return 0;
    }
    return 1;
}
/* Up to LIS_SB_MAX columns. *used tells whether the block method applied. */
static LIS_INT lis_sb_solve_columns(LIS_MATRIX A,LIS_INT nrhs,LIS_VECTOR b[],LIS_VECTOR x[],
    LIS_SOLVER solver,LIS_INT *iterations,LIS_REAL rel[],int *used)
{
    lis_sb t;
    LIS_PRECON precon=NULL;
    void *cycle=NULL;
    double *store=NULL;
    LIS_INT err,i,threads;
    int e;
    size_t n=(size_t)A->n;
    *used=0;
    err=lis_solver_sequence_prepare_precon(A,solver,&precon);
    if(err) return err;
    memset(&t,0,sizeof(t));
    t.n=A->n;t.nrhs=nrhs;t.ptr=A->ptr;t.index=A->index;t.value=A->value;t.b=b;
    t.w=nrhs<=2?2:nrhs<=4?4:nrhs<=8?8:nrhs<=12?12:16;
#ifdef _OPENMP
    threads=omp_get_max_threads();
#else
    threads=1;
#endif
    t.threads=(int)threads;
    if(n>SIZE_MAX/sizeof(double)/5/t.w) return LIS_OUT_OF_MEMORY;
    err=lis_precon_mfamg_block_create(precon,A->n,t.w,&cycle);
    if(err==LIS_ERR_NOT_IMPLEMENTED) return LIS_SUCCESS;
    if(!err) {
        store=lis_malloc(5*n*t.w*sizeof(double),"block CG vectors");
        t.part=lis_malloc((size_t)threads*LIS_SB_PART*sizeof(double),"block CG sums");
        if(!store || !t.part) err=LIS_OUT_OF_MEMORY;
    }
    if(!err) {
        t.x=store;t.r=store+n*t.w;t.z=store+2*n*t.w;t.p=store+3*n*t.w;t.q=store+4*n*t.w;
#ifdef _OPENMP
#pragma omp parallel for private(e) schedule(static)
#endif
        for(i=0;i<A->n;++i) for(e=0;e<t.w;++e) {
            size_t k=(size_t)i*t.w+e;
            t.x[k]=e<nrhs?x[e]->value[i]:0;
            t.r[k]=t.z[k]=t.p[k]=t.q[k]=0;
        }
        solver->retcode=lis_sb_run(&t,cycle,fabs(solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]),
            solver->options[LIS_OPTIONS_MAXITER],iterations,rel);
#ifdef _OPENMP
#pragma omp parallel for private(e) schedule(static)
#endif
        for(i=0;i<A->n;++i) for(e=0;e<nrhs;++e) x[e]->value[i]=t.x[(size_t)i*t.w+e];
        *used=1;
    }
    lis_precon_mfamg_block_free(cycle);
    lis_free(store);lis_free(t.part);
    return err;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_solve_sequence_block"
LIS_INT lis_solve_sequence_block(LIS_MATRIX A,LIS_INT nrhs,LIS_VECTOR b[],LIS_VECTOR x[],
    LIS_SOLVER solver,LIS_INT *iterations,LIS_REAL relative_residual[])
{
    LIS_INT i,j,done=0,err=LIS_SUCCESS,most=0,status=LIS_SUCCESS;
    LIS_REAL worst=0;
    if(A==NULL || b==NULL || x==NULL || solver==NULL || iterations==NULL ||
       relative_residual==NULL || nrhs<1) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid block sequence solve arguments\n");
        return LIS_ERR_ILL_ARG;
    }
    for(i=0;i<nrhs;i++) if(b[i]==NULL || x[i]==NULL) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"block sequence solve contains a null vector\n");
        return LIS_ERR_ILL_ARG;
    }
    for(i=0;i<nrhs;i++) for(j=0;j<nrhs;j++) if(x[i]==b[j] || (i!=j && x[i]==x[j])) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"solutions of a block sequence solve must be separate vectors\n");
        return LIS_ERR_ILL_ARG;
    }
    *iterations=0;
#ifdef LIS_SB_ELIGIBLE
    if(lis_sb_supported(A,nrhs,b,x,solver)) {
        LIS_INT threads,changed;
        int used=1;
        err=lis_solver_thread_scope_begin(solver,&threads,&changed);
        if(err) return err;
        while(done<nrhs && used && !err) {
            LIS_INT k=nrhs-done,iter=0;
            if(k>LIS_SB_MAX) k=LIS_SB_MAX;
            if(k<2) break;
            err=lis_sb_solve_columns(A,k,b+done,x+done,solver,&iter,relative_residual+done,&used);
            if(err || !used) break;
            if(solver->retcode!=LIS_SUCCESS) status=solver->retcode;
            if(iter>most) most=iter;
            done+=k;
        }
        lis_solver_thread_scope_end(threads,changed);
    }
#endif
    for(;done<nrhs && !err;done++) {    /* one after another */
        err=lis_solve_sequence(A,b[done],x[done],solver);
        if(err) break;
        relative_residual[done]=solver->sequence_true_relative_residual;
        if(solver->retcode!=LIS_SUCCESS) status=solver->retcode;
        if(solver->iter>most) most=solver->iter;
    }
    if(err) { solver->retcode=err;return err; }
    for(i=0;i<nrhs;i++) if(!(relative_residual[i]<=worst)) worst=relative_residual[i];
    solver->retcode=status;solver->iter=most;solver->resid=worst;
    *iterations=most;
    return LIS_SUCCESS;
}
