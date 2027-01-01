/* lis_gesolve_buckling(): smallest positive factors of (K + factor*G) x = 0 for
 * SPD K, by a locally optimal block method in the inner product of K (LOBPCG for
 * -G x = mu K x, factor = 1/mu). Included by lis_solver.c. LIS BSD license. */
#ifdef LIS_SB_ELIGIBLE
#define LIS_SM_DIM LIS_SB_DIM
typedef struct {
    LIS_INT n;
    int w,threads;
    double *part;
    double *v[3],*k[3],*g[3];   /* x, w, p and their products with K and G */
    const lis_sc_plan *plan;    /* eliminated unknowns of K, or NULL */
    double *zq,*rs,*zs;         /* these and the rest, before and after the cycle */
} lis_sm;
#define SB_W 4
#define SB(name) lis_sb_##name##_4
#include "lis_solve_modes_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 8
#define SB(name) lis_sb_##name##_8
#include "lis_solve_modes_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 12
#define SB(name) lis_sb_##name##_12
#include "lis_solve_modes_kernel.inc"
#undef SB_W
#undef SB
#define SB_W 16
#define SB(name) lis_sb_##name##_16
#include "lis_solve_modes_kernel.inc"
#undef SB_W
#undef SB
#define LIS_SM_CALL(t,name,args) do { \
    if((t)->w==4) lis_sb_modes_##name##_4 args; \
    else if((t)->w==8) lis_sb_modes_##name##_8 args; \
    else if((t)->w==12) lis_sb_modes_##name##_12 args; \
    else lis_sb_modes_##name##_16 args; } while(0)

/* z = cycle(r), or block elimination of K with the cycle for the rest. */
static LIS_INT lis_sm_precondition(lis_sm *t,void *cycle,const double *r,double *z)
{
    lis_sc_status st;
    if(!t->plan) { lis_precon_mfamg_block_apply(cycle,r,z);return LIS_SUCCESS; }
    st=lis_sc_block_forward_internal(t->plan,t->w,r,t->zq,t->rs);
    if(st==LIS_SC_OK) {
        lis_precon_mfamg_block_apply(cycle,t->rs,t->zs);
        st=lis_sc_block_backward_internal(t->plan,t->w,t->zs,t->zq,z);
    }
    return st==LIS_SC_OK?LIS_SUCCESS:st==LIS_SC_OUT_OF_MEMORY?LIS_OUT_OF_MEMORY:LIS_BREAKDOWN;
}

/* Eigenvalues of the symmetric m x m matrix a in descending order, vectors in the
 * columns of v; cyclic Jacobi. Both have rows of ld entries. a is destroyed. */
static int lis_sm_eigen(int ld,int m,double *a,double *v,double *d)
{
    int i,j,k,sweep;
    double all=0;
    for(i=0;i<m;++i) for(j=0;j<m;++j) { v[i*ld+j]=i==j;all+=a[i*ld+j]*a[i*ld+j]; }
    if(!isfinite(all)) return 0;
    for(sweep=0;sweep<60;++sweep) {
        double off=0;
        for(i=0;i<m;++i) for(j=0;j<i;++j) off+=a[i*ld+j]*a[i*ld+j];
        if(off<=1e-32*all) break;
        for(i=0;i<m;++i) for(j=i+1;j<m;++j) {
            double p=a[i*ld+j],h,t,c,s;
            if(p==0) continue;
            h=(a[j*ld+j]-a[i*ld+i])/(2*p);
            t=(h>=0?1:-1)/(fabs(h)+hypot(1.,h));c=1/sqrt(1+t*t);s=t*c;
            for(k=0;k<m;++k) { double x=a[k*ld+i],y=a[k*ld+j];a[k*ld+i]=c*x-s*y;a[k*ld+j]=s*x+c*y; }
            for(k=0;k<m;++k) { double x=a[i*ld+k],y=a[j*ld+k];a[i*ld+k]=c*x-s*y;a[j*ld+k]=s*x+c*y; }
            for(k=0;k<m;++k) { double x=v[k*ld+i],y=v[k*ld+j];v[k*ld+i]=c*x-s*y;v[k*ld+j]=s*x+c*y; }
        }
    }
    if(sweep==60) {
        double off=0;
        for(i=0;i<m;++i) for(j=0;j<i;++j) off+=a[i*ld+j]*a[i*ld+j];
        if(!(off<=1e-24*all)) return 0;
    }
    for(i=0;i<m;++i) d[i]=a[i*ld+i];
    for(i=0;i<m;++i) {
        for(k=i,j=i+1;j<m;++j) if(d[j]>d[k]) k=j;
        if(k!=i) {
            double x=d[i];d[i]=d[k];d[k]=x;
            for(j=0;j<m;++j) { x=v[j*ld+i];v[j*ld+i]=v[j*ld+k];v[j*ld+k]=x; }
        }
    }
    return 1;
}

/* Rayleigh-Ritz in the first blocks of x, w, p. mu receives w values. The new x
 * is K-orthonormal; the new p is its part outside the old x. */
static int lis_sm_ritz(lis_sm *t,int blocks,double *mu)
{
    const int w=t->w,N=blocks*w;
    double kk[LIS_SM_DIM*LIS_SM_DIM],gg[LIS_SM_DIM*LIS_SM_DIM],a[LIS_SM_DIM*LIS_SM_DIM];
    double h[LIS_SM_DIM*LIS_SM_DIM],q[LIS_SM_DIM*LIS_SM_DIM],d[LIS_SM_DIM],b[LIS_SB_MAX*LIS_SB_MAX];
    double c[3][LIS_SB_MAX*LIS_SB_MAX];
    int i,j,k,l,m;
    memset(c,0,sizeof(c));
    for(i=0;i<blocks;++i) for(j=i;j<blocks;++j) for(l=0;l<2;++l) {
        double *to=l?gg:kk;
        LIS_SM_CALL(t,gram,(t,t->v[i],l?t->g[j]:t->k[j],b));
        for(k=0;k<w*w;++k) to[(i*w+k/w)*N+j*w+k%w]=to[(j*w+k%w)*N+i*w+k/w]=b[k];
    }
    m=lis_sb_basis(N,kk,a,1e-9);
    if(m<w) return 0;
    for(i=0;i<N;++i) for(j=0;j<m;++j) for(q[i*N+j]=0,k=0;k<N;++k)
        q[i*N+j]-=.5*(gg[i*N+k]+gg[k*N+i])*a[k*N+j];
    for(i=0;i<m;++i) for(j=0;j<m;++j) for(h[i*N+j]=0,k=0;k<N;++k) h[i*N+j]+=a[k*N+i]*q[k*N+j];
    for(i=0;i<m;++i) for(j=0;j<i;++j) h[i*N+j]=h[j*N+i]=.5*(h[i*N+j]+h[j*N+i]);
    if(!lis_sm_eigen(N,m,h,q,d)) return 0;
    for(l=0;l<blocks;++l) for(i=0;i<w;++i) for(j=0;j<w;++j)
        for(k=0;k<m;++k) c[l][i*w+j]+=a[(l*w+i)*N+k]*q[k*N+j];
    memcpy(mu,d,(size_t)w*sizeof(double));
    LIS_SM_CALL(t,update,(t,t->v[0],t->v[1],t->v[2],c[0],c[1],c[2]));
    LIS_SM_CALL(t,update,(t,t->k[0],t->k[1],t->k[2],c[0],c[1],c[2]));
    LIS_SM_CALL(t,update,(t,t->g[0],t->g[1],t->g[2],c[0],c[1],c[2]));
    return 1;
}
/* Makes w K-orthogonal to x and orthonormal, with its products. */
static int lis_sm_orthogonalize(lis_sm *t,int block)
{
    double a[LIS_SB_MAX*LIS_SB_MAX],b[LIS_SB_MAX*LIS_SB_MAX],c[LIS_SB_MAX*LIS_SB_MAX];
    int i,j,k,w=t->w,m;
    double *v=t->v[block],*kv=t->k[block],*gv=t->g[block];
    memset(a,0,sizeof(a));
    for(i=0;i<w;++i) a[i*w+i]=1;
    LIS_SM_CALL(t,gram,(t,t->v[0],kv,b));
    LIS_SM_CALL(t,mix,(t,v,t->v[0],a,b));
    LIS_SM_CALL(t,mix,(t,kv,t->k[0],a,b));
    LIS_SM_CALL(t,mix,(t,gv,t->g[0],a,b));
    LIS_SM_CALL(t,gram,(t,v,kv,b));
    m=lis_sb_basis(w,b,a,1e-11);
    LIS_SM_CALL(t,gram,(t,t->v[0],kv,c));       /* what rounding left */
    for(i=0;i<w;++i) for(j=0;j<w;++j) for(b[i*w+j]=0,k=0;k<w;++k) b[i*w+j]+=c[i*w+k]*a[k*w+j];
    LIS_SM_CALL(t,mix,(t,v,t->v[0],a,b));
    LIS_SM_CALL(t,mix,(t,kv,t->k[0],a,b));
    LIS_SM_CALL(t,mix,(t,gv,t->g[0],a,b));
    return m;
}

static LIS_INT lis_sm_run(lis_sm *t,LIS_MATRIX K,LIS_MATRIX G,void *cycle,LIS_INT nmodes,
    LIS_INT maxiter,double tol,double *mu,LIS_REAL residual[],LIS_INT *iterations,int *valid)
{
    const int w=t->w;
    double b[LIS_SB_MAX*LIS_SB_MAX],worst;
    LIS_INT i;
    int j;
    *valid=0;
    for(j=0;j<nmodes;++j) residual[j]=NAN;
    for(*iterations=0;;++*iterations) {
        int fresh=*iterations%25==0;
        /* w = cycle(-G x - mu K x). Refresh the actual matrix products
         * at a prospective convergence, not only every 25 iterations. */
        if(fresh) {
            LIS_SM_CALL(t,product,(t,K,t->v[0],t->k[0]));
            LIS_SM_CALL(t,product,(t,G,t->v[0],t->g[0]));
            LIS_SM_CALL(t,product,(t,K,t->v[2],t->k[2]));
            LIS_SM_CALL(t,product,(t,G,t->v[2],t->g[2]));
            if(!*iterations) {
                if(!lis_sm_ritz(t,1,mu)) {
                    /* Duplicate or otherwise dependent warm starts:
                     * retry once from the already prepared random block. */
                    memcpy(t->v[0],t->g[1],(size_t)t->n*w*sizeof(double));
                    LIS_SM_CALL(t,product,(t,K,t->v[0],t->k[0]));
                    LIS_SM_CALL(t,product,(t,G,t->v[0],t->g[0]));
                    if(!lis_sm_ritz(t,1,mu)) return LIS_BREAKDOWN;
                }
                *valid=1;
                /* The Ritz transformation updates the products by the
                 * same basis change, so certify from direct products. */
                LIS_SM_CALL(t,product,(t,K,t->v[0],t->k[0]));
                LIS_SM_CALL(t,product,(t,G,t->v[0],t->g[0]));
            }
        }
certify:
#ifdef _OPENMP
#pragma omp parallel for private(j) schedule(static) num_threads(t->threads)
#endif
        for(i=0;i<t->n;++i) for(j=0;j<w;++j)
            t->k[1][(size_t)i*w+j]=-t->g[0][(size_t)i*w+j]-mu[j]*t->k[0][(size_t)i*w+j];
        {
            LIS_INT rc=lis_sm_precondition(t,cycle,t->k[1],t->v[1]);
            if(rc)return rc;
        }
        LIS_SM_CALL(t,gram,(t,t->v[1],t->k[1],b));
        for(worst=0,j=0;j<nmodes;++j) {
            double e=b[j*w+j];
            residual[j]=isfinite(e) && e>=0 && isfinite(mu[j]) && mu[j]!=0?
                sqrt(e)/fabs(mu[j]):HUGE_VAL;
            if(!isfinite(residual[j])) worst=HUGE_VAL;
            else if(residual[j]>worst) worst=residual[j];
        }
        if(!isfinite(worst)) return LIS_BREAKDOWN;
        if(worst<=tol || *iterations>=maxiter) {
            if(fresh) return worst<=tol?LIS_SUCCESS:LIS_MAXITER;
            fresh=1;
            LIS_SM_CALL(t,product,(t,K,t->v[0],t->k[0]));
            LIS_SM_CALL(t,product,(t,G,t->v[0],t->g[0]));
            goto certify;
        }
        LIS_SM_CALL(t,product,(t,K,t->v[1],t->k[1]));
        LIS_SM_CALL(t,product,(t,G,t->v[1],t->g[1]));
        if(!lis_sm_orthogonalize(t,1)) return LIS_BREAKDOWN;
        if(*iterations) (void)lis_sm_orthogonalize(t,2);
        if(!lis_sm_ritz(t,3,mu)) return LIS_BREAKDOWN;
    }
}

static LIS_INT lis_sm_solve(LIS_MATRIX K,LIS_MATRIX G,const lis_sc_lis_session *sc,LIS_INT nmodes,LIS_VECTOR x[],LIS_SOLVER solver,
    LIS_INT maxiter,double tol,LIS_SCALAR factor[],LIS_REAL residual[],LIS_INT *iterations,LIS_INT *status)
{
    lis_sm t;
    LIS_PRECON precon=NULL;
    void *cycle=NULL;
    double *store=NULL,mu[LIS_SB_MAX]={0};
    LIS_INT err,i;
    int j,valid=0,start[LIS_SB_MAX]={0};
    size_t n=(size_t)K->n,size;
    unsigned seed=1;
    LIS_MATRIX S=sc?lis_sc_lis_matrix(sc):K;
    size_t inner=0;
    err=lis_solver_sequence_prepare_precon(S,solver,&precon);
    if(err) return err;
    memset(&t,0,sizeof(t));
    t.n=K->n;
    /* Spare columns speed up the last wanted ones, which often come in pairs. */
    t.w=nmodes<=2?4:nmodes<=6?8:nmodes<=10?12:16;
#ifdef _OPENMP
    t.threads=omp_get_max_threads();
#else
    t.threads=1;
#endif
    if(n>SIZE_MAX/sizeof(double)/9/t.w || t.threads<=0 ||
       (size_t)t.threads>SIZE_MAX/sizeof(double)/LIS_SB_PART) return LIS_OUT_OF_MEMORY;
    size=n*t.w;
    err=lis_precon_mfamg_block_create(precon,S->n,t.w,&cycle);
    if(err) {
        if(err==LIS_ERR_NOT_IMPLEMENTED)
            LIS_SETERR(err,"buckling modes need -p mfamg with -mfamg_smoothed_aggregation\n");
        return err;
    }
    store=lis_malloc(9*size*sizeof(double),"block mode vectors");
    t.part=lis_malloc((size_t)t.threads*LIS_SB_PART*sizeof(double),"block mode sums");
    if(!store || !t.part) { err=LIS_OUT_OF_MEMORY;goto done; }
    if(sc) {
        t.plan=lis_sc_plan_internal(sc);
        inner=lis_sc_internal_dofs(t.plan)*t.w;
        t.zq=lis_malloc((inner+2*(size_t)S->n*t.w)*sizeof(double),"condensed mode vectors");
        if(!t.zq) { err=LIS_OUT_OF_MEMORY;goto done; }
        t.rs=t.zq+inner;t.zs=t.rs+(size_t)S->n*t.w;
    }
    for(j=0;j<3;++j) { t.v[j]=store+3*j*size;t.k[j]=t.v[j]+size;t.g[j]=t.k[j]+size; }
#ifdef _OPENMP
#pragma omp parallel for private(j) schedule(static)
#endif
    for(i=0;i<K->n;++i) for(j=0;j<9;++j) memset(store+j*size+(size_t)i*t.w,0,(size_t)t.w*sizeof(double));
    /* Start from the given vectors; smoothed noise fills in for zero ones. */
    for(j=0;j<nmodes;++j) for(i=0;i<K->n;++i) if(x[j]->value[i]!=0) { start[j]=1;break; }
    for(i=0;i<K->n;++i) for(j=0;j<t.w;++j) {
        seed=seed*1103515245u+12345u;
        t.k[0][(size_t)i*t.w+j]=(double)((seed>>16)&0x7fff)/16384.-1;
    }
    *status=lis_sm_precondition(&t,cycle,t.k[0],t.v[0]);
    if(*status!=LIS_SUCCESS)goto done;
    memcpy(t.g[1],t.v[0],size*sizeof(double)); /* backup if the warm starts are dependent */
    for(j=0;j<nmodes;++j) if(start[j]) for(i=0;i<K->n;++i) t.v[0][(size_t)i*t.w+j]=x[j]->value[i];
    *status=lis_sm_run(&t,K,G,cycle,nmodes,maxiter,tol,mu,residual,iterations,&valid);
    if(*status==LIS_OUT_OF_MEMORY)goto done;
    for(j=0;valid && j<nmodes;++j) {
        factor[j]=mu[j]!=0?1/mu[j]:HUGE_VAL;
        if(!isfinite((double)factor[j])) *status=LIS_BREAKDOWN;
        for(i=0;i<K->n;++i) x[j]->value[i]=t.v[0][(size_t)i*t.w+j];
    }
done:
    if(*status==LIS_OUT_OF_MEMORY)err=LIS_OUT_OF_MEMORY;
    lis_precon_mfamg_block_free(cycle);
    lis_free(store);lis_free(t.part);lis_free(t.zq);
    return err;
}
static int lis_sm_matrix_ok(LIS_MATRIX A)
{
    return A->matrix_type==LIS_MATRIX_CSR && A->nprocs==1 && !A->is_scaled && !A->is_splited &&
        A->status>LIS_MATRIX_ASSEMBLING && A->n==A->gn;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_gesolve_buckling"
static LIS_INT lis_sm_gesolve(LIS_MATRIX K,LIS_MATRIX G,const lis_sc_lis_session *sc,LIS_INT nmodes,LIS_VECTOR x[],LIS_SOLVER solver,
    LIS_INT maxiter,LIS_REAL tol,LIS_SCALAR factor[],LIS_REAL residual[],LIS_INT *iterations)
{
#ifndef LIS_SB_ELIGIBLE
    (void)K;(void)G;(void)sc;(void)nmodes;(void)x;(void)solver;(void)maxiter;(void)tol;
    (void)factor;(void)residual;(void)iterations;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"buckling modes need a serial real FP64 build with 32-bit indices\n");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_INT err,i,j,threads,changed,status=LIS_SUCCESS;
    if(!K || !G || !x || !solver || !factor || !residual || !iterations || nmodes<1 ||
       nmodes>LIS_BUCKLING_MAX_MODES || maxiter<0 || !isfinite((double)tol) || !(tol>0) || K->n!=G->n || K->n<4*LIS_SB_DIM) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid buckling arguments\n");
        return LIS_ERR_ILL_ARG;
    }
    for(i=0;i<nmodes;++i) for(j=0;j<=i;++j)
        if(!x[i] || !lis_sb_vector_ok(K,x[i]) || (i!=j && (x[i]==x[j] || lis_sb_overlap(x[i],x[j])))) {
            LIS_SETERR(LIS_ERR_ILL_ARG,"buckling modes must be separate vectors of the size of K\n");
            return LIS_ERR_ILL_ARG;
        }
    if(!lis_sm_matrix_ok(K) || !lis_sm_matrix_ok(G) || solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE) {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"buckling modes need unscaled CSR in one process\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    *iterations=0;
    for(i=0;i<nmodes;++i) {factor[i]=NAN;residual[i]=NAN;}
    err=lis_solver_thread_scope_begin(solver,&threads,&changed);
    if(err) return err;
    err=lis_sm_solve(K,G,sc,nmodes,x,solver,maxiter,(double)tol,factor,residual,iterations,&status);
    lis_solver_thread_scope_end(threads,changed);
    solver->retcode=err?err:status;
    if(!err) {
        LIS_REAL worst=0;
        for(i=0;i<nmodes;++i) {
            if(!isfinite((double)residual[i])) worst=HUGE_VAL;
            else if(residual[i]>worst) worst=residual[i];
        }
        solver->iter=*iterations;solver->resid=worst;
    }
    return err;
#endif
}

LIS_INT lis_gesolve_buckling(LIS_MATRIX K,LIS_MATRIX G,LIS_INT nmodes,LIS_VECTOR x[],LIS_SOLVER solver,
    LIS_INT maxiter,LIS_REAL tol,LIS_SCALAR factor[],LIS_REAL residual[],LIS_INT *iterations)
{
    return lis_sm_gesolve(K,G,NULL,nmodes,x,solver,maxiter,tol,factor,residual,iterations);
}

#undef __FUNC__
#define __FUNC__ "lis_gesolve_buckling_condensed"
LIS_INT lis_gesolve_buckling_condensed(LIS_MATRIX K,LIS_MATRIX G,LIS_INT nmodes,LIS_VECTOR x[],
    lis_sc_solver_session *session,LIS_INT maxiter,LIS_REAL tol,LIS_SCALAR factor[],LIS_REAL residual[],
    LIS_INT *iterations)
{
    const lis_sc_lis_session *sc=lis_sc_solver_session_get_condensation(session);
    const lis_sc_plan *plan=lis_sc_plan_internal(sc);
    if(!K || !plan || K->n<1 || (size_t)K->n!=lis_sc_physical_dofs(plan)+lis_sc_internal_dofs(plan)) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"the session does not belong to K\n");
        return LIS_ERR_ILL_ARG;
    }
    return lis_sm_gesolve(K,G,sc,nmodes,x,lis_sc_solver_session_get_solver(session),maxiter,tol,
                          factor,residual,iterations);
}
