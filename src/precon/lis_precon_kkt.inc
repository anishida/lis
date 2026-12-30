/* Native, opt-in diagonal/triangular Schur approximation for
 * real symmetric saddle-point systems [K G^T; G -C].
 * Included by lis_precon.c; no registration or application callbacks.
 * The context owns all numerical data used by the apply functions. */
#include <float.h>
#include <limits.h>

struct LIS_KKT_STRUCT
{
    LIS_INT n,np,triangular;
    LIS_SCALAR *inv;
    LIS_INT *ptr,*index;
    LIS_SCALAR *value;
    /* Mode 2: strict lower K, dense Schur Cholesky, primal scratch. */
    LIS_INT *lptr,*lindex;
    LIS_SCALAR *lvalue,*chol,*work;
    void *amg;   /* mode 3 */
};

static void lis_kkt_destroy(struct LIS_KKT_STRUCT *ctx)
{
    if(!ctx)return;
    lis_free(ctx->inv);
    lis_free(ctx->ptr);
    lis_free(ctx->index);
    lis_free(ctx->value);
    lis_free(ctx->lptr);lis_free(ctx->lindex);lis_free(ctx->lvalue);
    lis_free(ctx->chol);lis_free(ctx->work);
    lis_mfamg_sa_part_free(ctx->amg);
    lis_free(ctx);
}

#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define LIS_KKT_DENSE_MAX 64
/* Q=(D+L)^-T D (D+L)^-1; in-place forward and backward sweeps.
 * Lower K is owned by the snapshot; no reads of the current A. */
static void lis_kkt_sgs(const struct LIS_KKT_STRUCT *ctx,LIS_SCALAR *v)
{
    LIS_INT i,k,j;
    for(i=0;i<ctx->np;i++)
    {
        for(k=ctx->lptr[i];k<ctx->lptr[i+1];k++)
            v[i]-=ctx->lvalue[k]*v[ctx->lindex[k]];
        v[i]*=ctx->inv[i];
    }
    for(i=ctx->np;i-->0;)
        for(k=ctx->lptr[i];k<ctx->lptr[i+1];k++)
        {
            j=ctx->lindex[k];
            v[j]-=ctx->inv[j]*ctx->lvalue[k]*v[i];
        }
}

/* Check the supplied symmetric block matrix without sorting or changing
 * caller CSR. Incoming adjacency lists and reusable row-position markers
 * give O(n+nnz) work, including unsorted input. A missing counterpart is
 * equivalent to zero. Entries agree if their difference is small against
 * themselves or against the largest entries of both rows: contributions that
 * cancel in the assembly leave rounding errors of no fixed relative size. */
static LIS_INT lis_kkt_check_symmetry(LIS_MATRIX a,LIS_INT *seen)
{
    LIS_INT i,j,k,p,err=LIS_SUCCESS;
    LIS_INT *head=NULL,*next=NULL,*source=NULL;
    LIS_SCALAR *big=NULL;
    const double tol=64.0*DBL_EPSILON,noise=1e-12;
    if((size_t)a->nnz>SIZE_MAX/sizeof(LIS_INT))return LIS_OUT_OF_MEMORY;
    head=lis_malloc((size_t)a->n*sizeof(*head),"KKT symmetry column heads");
    if(!head){err=LIS_OUT_OF_MEMORY;goto done;}
    big=lis_malloc((size_t)a->n*sizeof(*big),"KKT symmetry row scales");
    if(!big){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<a->n;i++)for(big[i]=0.0,k=a->ptr[i];k<a->ptr[i+1];k++)
        if(fabs(a->value[k])>big[i])big[i]=fabs(a->value[k]);
    if(a->nnz){
        next=lis_malloc((size_t)a->nnz*sizeof(*next),"KKT symmetry links");
        if(!next){err=LIS_OUT_OF_MEMORY;goto done;}
        source=lis_malloc((size_t)a->nnz*sizeof(*source),"KKT symmetry rows");
        if(!source){err=LIS_OUT_OF_MEMORY;goto done;}
    }
    for(i=0;i<a->n;i++)head[i]=seen[i]=-1;
    for(i=0;i<a->n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
    {
        j=a->index[k];source[k]=i;next[k]=head[j];head[j]=k;
    }
    for(i=0;i<a->n;i++)
    {
        for(k=a->ptr[i];k<a->ptr[i+1];k++)seen[a->index[k]]=k;
        for(k=head[i];k>=0;k=next[k])
        {
            double u=a->value[k],v,scale;
            p=seen[source[k]];v=p<0?0.0:a->value[p];
            scale=fmax(fabs(u),fabs(v));
            if(scale>0 && fabs(u/scale-v/scale)>tol &&
               !(fabs(u-v)<=noise*fmin(big[i],big[source[k]]))){err=LIS_ERR_ILL_ARG;goto done;}
        }
        for(k=a->ptr[i];k<a->ptr[i+1];k++)seen[a->index[k]]=-1;
    }
done:
    lis_free(head);lis_free(next);lis_free(source);lis_free(big);
    return err;
}

/* Build and factor S=C+G Q G^T, for bounded constraint count.
 * Assumes symmetric K and C; reject inconsistent Schur symmetry and
 * nonpositive/numerically rank-deficient Schur pivots. */
static LIS_INT lis_kkt_dense_setup(struct LIS_KKT_STRUCT *ctx,LIS_MATRIX a)
{
    LIS_INT i,j,k,m=ctx->n-ctx->np,np=ctx->np,nl=0,p=0;
    LIS_SCALAR *s,*v;
    double d,tol,diagonal[LIS_KKT_DENSE_MAX],root[LIS_KKT_DENSE_MAX];
    for(i=0;i<np;i++)
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
            if(a->index[k]<i)nl++;
    if((size_t)nl>SIZE_MAX/sizeof(LIS_INT) ||
       (size_t)nl>SIZE_MAX/sizeof(LIS_SCALAR))return LIS_OUT_OF_MEMORY;
    /* Stop at the first allocation failure; the caller owns cleanup
     * of the partially initialized context. */
    ctx->lptr=lis_malloc(((size_t)np+1)*sizeof(*ctx->lptr),"KKT SGS row pointers");
    if(!ctx->lptr)return LIS_OUT_OF_MEMORY;
    if(nl)
    {
        ctx->lindex=lis_malloc((size_t)nl*sizeof(*ctx->lindex),"KKT SGS indices");
        if(!ctx->lindex)return LIS_OUT_OF_MEMORY;
        ctx->lvalue=lis_malloc((size_t)nl*sizeof(*ctx->lvalue),"KKT SGS values");
        if(!ctx->lvalue)return LIS_OUT_OF_MEMORY;
    }
    ctx->chol=lis_malloc((size_t)m*m*sizeof(*ctx->chol),"KKT dense Schur");
    if(!ctx->chol)return LIS_OUT_OF_MEMORY;
    ctx->work=lis_malloc((size_t)np*sizeof(*ctx->work),"KKT SGS scratch");
    if(!ctx->work)return LIS_OUT_OF_MEMORY;
    ctx->lptr[0]=0;
    for(i=0;i<np;i++)
    {
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
            if(a->index[k]<i)
            {
                ctx->lindex[p]=a->index[k];
                ctx->lvalue[p++]=a->value[k];
            }
        ctx->lptr[i+1]=p;
    }
    s=ctx->chol;v=ctx->work;
    memset(s,0,(size_t)m*m*sizeof(*s));
    for(i=0;i<m;i++)
        for(k=a->ptr[np+i];k<a->ptr[np+i+1];k++)
            if(a->index[k]>=np)s[i*m+a->index[k]-np]=-a->value[k];
    for(j=0;j<m;j++)
    {
        memset(v,0,(size_t)np*sizeof(*v));
        for(k=ctx->ptr[j];k<ctx->ptr[j+1];k++)
            v[ctx->index[k]]=ctx->value[k];
        lis_kkt_sgs(ctx,v);
        for(i=0;i<m;i++)
            for(k=ctx->ptr[i];k<ctx->ptr[i+1];k++)
                s[i*m+j]+=ctx->value[k]*v[ctx->index[k]];
    }
    tol=64.0*DBL_EPSILON*m;
    for(i=0;i<m*m;i++)if(!isfinite((double)s[i]))return LIS_BREAKDOWN;
    for(i=0;i<m;i++)
    {
        diagonal[i]=s[i*m+i];
        if(!(diagonal[i]>0.0))return LIS_BREAKDOWN;
        root[i]=sqrt(diagonal[i]);
    }
    /* Test symmetry before overwriting either triangle. Normalize by
     * sqrt(S_ii S_jj), dividing by the larger root first to avoid
     * avoidable overflow in the product or the first quotient. */
    for(i=0;i<m;i++)for(j=0;j<i;j++)
    {
        double hi=fmax(root[i],root[j]),lo=fmin(root[i],root[j]);
        double u=(s[i*m+j]/hi)/lo,vv=(s[j*m+i]/hi)/lo;
        if(!isfinite(u)||!isfinite(vv)||fabs(u-vv)>tol)return LIS_BREAKDOWN;
    }
    for(i=0;i<m;i++)
        for(j=0;j<=i;j++)
        {
            d=0.5*s[i*m+j]+0.5*s[j*m+i];
            for(k=0;k<j;k++)d-=s[i*m+k]*s[j*m+k];
            if(i==j)
            {
                if(!isfinite(d) || !(d/diagonal[i]>tol))return LIS_BREAKDOWN;
                s[i*m+j]=sqrt(d);
            }
            else
            {
                d/=s[j*m+j];
                if(!isfinite(d))return LIS_BREAKDOWN;
                s[i*m+j]=d;
            }
        }
    return LIS_SUCCESS;
}

static void lis_kkt_dense_apply(const struct LIS_KKT_STRUCT *ctx,LIS_SCALAR *v)
{
    LIS_INT i,j,k,np=ctx->np,m=ctx->n-np;
    LIS_SCALAR *s=ctx->chol,*w=ctx->work,*lambda=v+np;
    lis_kkt_sgs(ctx,v);
    for(i=0;i<m;i++)
    {
        lambda[i]=-lambda[i];
        for(k=ctx->ptr[i];k<ctx->ptr[i+1];k++)
            lambda[i]+=ctx->value[k]*v[ctx->index[k]];
    }
    for(i=0;i<m;i++)
    {
        for(j=0;j<i;j++)lambda[i]-=s[i*m+j]*lambda[j];
        lambda[i]/=s[i*m+i];
    }
    for(i=m;i-->0;)
    {
        for(j=i+1;j<m;j++)lambda[i]-=s[j*m+i]*lambda[j];
        lambda[i]/=s[i*m+i];
    }
    memset(w,0,(size_t)np*sizeof(*w));
    for(i=0;i<m;i++)
        for(k=ctx->ptr[i];k<ctx->ptr[i+1];k++)
            w[ctx->index[k]]+=ctx->value[k]*lambda[i];
    lis_kkt_sgs(ctx,w);
    for(i=0;i<np;i++)v[i]-=w[i];
}

/* Mode 3: the constraints are relaxed to G u-(C+E)lambda=g with a diagonal E, a
 * fraction of the Schur complement diagonal. Eliminating lambda leaves the penalty
 * system K+G^T W G, which is positive definite for positive semidefinite K
 * if the constraints eliminate every null mode of K (and W is positive). */
#define LIS_KKT_RELAX 0.2
#define LIS_KKT_ROW_MAX 512
static int lis_kkt_entry_cmp(const void *p,const void *q)
{
    LIS_INT a=*(const LIS_INT *)p,b=*(const LIS_INT *)q;
    return (a>b)-(a<b);
}
static LIS_INT lis_kkt_amg_setup(struct LIS_KKT_STRUCT *ctx,LIS_SOLVER solver,struct LIS_KKT_STRUCT *old)
{
    LIS_MATRIX a=solver->A;
    LIS_INT i,j,k,l,p,np=ctx->np,m=ctx->n-np,err=LIS_OUT_OF_MEMORY;
    LIS_INT *ptr=NULL,*index=NULL,*tptr=NULL,*trow=NULL,*mark=NULL;
    LIS_SCALAR *value=NULL,*tval=NULL,*sum=NULL;
    size_t nz=0,limit=(size_t)INT_MAX;
    /* Check every array product before allocation, including the extra slots.
     * The optional cap counts actual entries of H, not contributions. */
    if((size_t)np>SIZE_MAX/sizeof(*tptr)-2 ||
       (size_t)ctx->ptr[m]>SIZE_MAX/sizeof(*tval)-1 ||
       (size_t)ctx->ptr[m]>SIZE_MAX/sizeof(*trow)-1)
        return LIS_OUT_OF_MEMORY;
    if(solver->kkt_max_nnz && (size_t)solver->kkt_max_nnz<limit)
        limit=(size_t)solver->kkt_max_nnz;
    for(i=0;i<m;i++)if(ctx->ptr[i+1]-ctx->ptr[i]>LIS_KKT_ROW_MAX)
        return LIS_ERR_NOT_IMPLEMENTED;
    ctx->work=lis_malloc((size_t)np*sizeof(*ctx->work),"KKT scratch");
    ptr=lis_malloc(((size_t)np+1)*sizeof(*ptr),"KKT primal row pointers");
    tptr=lis_malloc(((size_t)np+2)*sizeof(*tptr),"KKT G^T pointers");
    mark=lis_malloc((size_t)np*sizeof(*mark),"KKT markers");
    if(!ctx->work || !ptr || !tptr || !mark)goto done;
    memset(tptr,0,((size_t)np+2)*sizeof(*tptr));
    for(k=0;k<ctx->ptr[m];k++)tptr[ctx->index[k]+2]++;
    for(i=0;i<np;i++)tptr[i+2]+=tptr[i+1];
    trow=lis_malloc(((size_t)ctx->ptr[m]+1)*sizeof(*trow),"KKT G^T rows");
    tval=lis_malloc(((size_t)ctx->ptr[m]+1)*sizeof(*tval),"KKT G^T values");
    sum=lis_malloc((size_t)np*sizeof(*sum),"KKT row values");
    if(!trow || !tval || !sum)goto done;
    for(i=0;i<m;i++)for(k=ctx->ptr[i];k<ctx->ptr[i+1];k++)
    {
        p=tptr[ctx->index[k]+1]++;
        trow[p]=i;tval[p]=ctx->value[k];
    }
    /* Two passes: count, then fill with sorted columns. */
    for(l=0;l<2;l++)
    {
        size_t at=0;
        for(i=0;i<np;i++)mark[i]=-1;
        for(i=0;i<np;i++)
        {
            size_t start=at;
            for(k=a->ptr[i];k<a->ptr[i+1];k++)if((j=a->index[k])<np)
            {
                if(at==limit)goto cap;
                mark[j]=i;
                if(l){index[at]=j;sum[j]=a->value[k];}
                at++;
            }
            for(p=tptr[i];p<tptr[i+1];p++)
            {
                LIS_INT row=trow[p];
                LIS_SCALAR root=l?sqrt(ctx->inv[np+row]):0.0;
                LIS_SCALAR w=l?tval[p]*root:0.0;
                for(k=ctx->ptr[row];k<ctx->ptr[row+1];k++)
                {
                    j=ctx->index[k];
                    if(mark[j]!=i){
                        if(at==limit)goto cap;
                        mark[j]=i;if(l){index[at]=j;sum[j]=0.0;}at++;
                    }
                    if(l)sum[j]+=w*(root*ctx->value[k]);
                }
            }
            if(l)
            {
                qsort(index+start,at-start,sizeof(*index),lis_kkt_entry_cmp);
                for(k=(LIS_INT)start;k<(LIS_INT)at;k++) {
                    if(!isfinite(sum[index[k]])){err=LIS_BREAKDOWN;goto done;}
                    value[k]=sum[index[k]];
                }
            }
            if(!l)ptr[i+1]=(LIS_INT)at;
        }
        if(l)break;
        ptr[0]=0;nz=at;
        if(nz>SIZE_MAX/sizeof(*value)-1 || nz>SIZE_MAX/sizeof(*index)-1)goto done;
        index=lis_malloc((nz+1)*sizeof(*index),"KKT primal indices");
        value=lis_malloc((nz+1)*sizeof(*value),"KKT primal values");
        if(!index || !value)goto done;
    }
    if(old && old->amg && old->n==ctx->n && old->np==np &&
       old->triangular==3 && solver->mfamg_sa_refresh)
    {
        if(lis_mfamg_sa_part_refresh(solver,np,ptr,index,value,old->amg)){
            ctx->amg=old->amg;old->amg=NULL;
            err=LIS_SUCCESS;goto done;
        }
        /* Refresh may have changed levels before refusing. Never use that
         * hierarchy again, even if a subsequent fresh setup fails. */
        lis_mfamg_sa_part_free(old->amg);old->amg=NULL;
    }
    err=lis_mfamg_sa_part_create(solver,np,ptr,index,value,&ctx->amg);
    goto done;
cap:
    err=solver->kkt_max_nnz && limit==(size_t)solver->kkt_max_nnz ?
        LIS_ERR_NOT_IMPLEMENTED : LIS_OUT_OF_MEMORY;
done:
    lis_free(ptr);lis_free(index);lis_free(value);lis_free(mark);
    lis_free(tptr);lis_free(trow);lis_free(tval);lis_free(sum);
    return err;
}

/* One cycle for the penalty system, then lambda from the relaxed constraints. */
static void lis_kkt_amg_apply(const struct LIS_KKT_STRUCT *ctx,LIS_SCALAR *v)
{
    LIS_INT i,k,np=ctx->np,m=ctx->n-np;
    LIS_SCALAR *w=ctx->work,*lambda=v+np,t;
    const LIS_SCALAR *inv=ctx->inv+np;
    memcpy(w,v,(size_t)np*sizeof(*w));
    for(i=0;i<m;i++)
        for(t=inv[i]*lambda[i],k=ctx->ptr[i];k<ctx->ptr[i+1];k++)
            w[ctx->index[k]]+=ctx->value[k]*t;
    lis_mfamg_sa_part_apply(ctx->amg,w,v);
    for(i=0;i<m;i++)
    {
        for(t=-lambda[i],k=ctx->ptr[i];k<ctx->ptr[i+1];k++)
            t+=ctx->value[k]*v[ctx->index[k]];
        lambda[i]=inv[i]*t;
    }
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_precon_create_kkt"
static LIS_INT lis_kkt_build(LIS_SOLVER solver,LIS_PRECON pc,int update)
{
#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX)
    (void)solver;(void)pc;(void)update;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"KKT Schur requires a non-MPI real build");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX a=solver->A;
    struct LIS_KKT_STRUCT *ctx=NULL,*old=pc->kkt;
    LIS_INT i,j,k,n,np,ng=0,pos=0,mode,method,err=LIS_ERR_ILL_ARG;
    LIS_INT *seen=NULL;
    const char *reason="invalid CSR";
    double d,g,s,c,w;

    if(!a || (!update && old) || (update && !old))return LIS_ERR_ILL_ARG;
    /* Other modes retain the legacy destroy/rebuild path. Only AUTO mode 3
     * transfers the hierarchy on a generation-preserving numeric update. */
    if(update && (old->triangular!=3 || solver->kkt_triangular!=3 ||
       !solver->mfamg_sa_refresh || solver->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO ||
       pc!=solver->sequence_precon || a!=solver->sequence_precon_matrix))
        return LIS_ERR_NOT_IMPLEMENTED;
    n=a->n; np=solver->kkt_primal; mode=solver->kkt_triangular;
    method=solver->options[LIS_OPTIONS_SOLVER];
    if(sizeof(LIS_SCALAR)!=8 || a->nprocs!=1 || a->gn!=n || a->is!=0 ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
       solver->options[LIS_OPTIONS_ADDS] ||
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
       (method!=LIS_SOLVER_GMRES && method!=LIS_SOLVER_FGMRES &&
        method!=LIS_SOLVER_GCRODR && method!=LIS_SOLVER_FGCRODR))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "KKT Schur requires unscaled real-double serial CSR, GMRES/FGMRES/GCRODR/FGCRODR and no ADDS/FP16");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(a->status<=LIS_MATRIX_ASSEMBLING)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"KKT Schur requires an assembled matrix");
        return LIS_ERR_ILL_ARG;
    }
    if(np<=0 || np>=n || mode<0 || mode>3 ||
       !a->ptr || !a->index || !a->value || a->nnz<0 ||
       a->ptr[0]!=0 || a->ptr[n]!=a->nnz)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"KKT Schur requires 0 < -kkt_primal < n and valid CSR");
        return LIS_ERR_ILL_ARG;
    }
    if((size_t)n>SIZE_MAX/sizeof(LIS_INT) ||
       (size_t)n>SIZE_MAX/sizeof(LIS_SCALAR))
    {
        LIS_SETERR(LIS_OUT_OF_MEMORY,"KKT Schur allocation size overflow");
        return LIS_OUT_OF_MEMORY;
    }

    if(mode==3 && (sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"KKT mode 3 requires real FP64 with 32-bit indices");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(mode==3 && (lis_solver_amg_basis_dim(solver)<1 ||
       lis_solver_amg_basis_dim(solver)>16 || !lis_solver_amg_basis_vectors(solver)))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"KKT mode 3 requires 1 to 16 AMG near-nullspace modes");
        return LIS_ERR_ILL_ARG;
    }
    if(mode==2 && n-np>LIS_KKT_DENSE_MAX)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"KKT SGS/dense Schur supports at most 64 constraints");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    /* Validate CSR, including duplicates (which would alter squared G
     * entries), and count the strict lower-left block before allocation. */
    seen=(LIS_INT*)lis_malloc((size_t)n*sizeof(*seen),"KKT row markers");
    if(!seen)
    {
        LIS_SETERR(LIS_OUT_OF_MEMORY,"KKT Schur row marker allocation failed");
        return LIS_OUT_OF_MEMORY;
    }
    for(i=0;i<n;i++)seen[i]=-1;
    for(i=0;i<n;i++)
    {
        if(a->ptr[i]<0 || a->ptr[i+1]<a->ptr[i] || a->ptr[i+1]>a->nnz)
        {reason="invalid row pointers";goto done;}
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
        {
            j=a->index[k];
            if(j<0 || j>=n){reason="column index out of range";goto done;}
            if(seen[j]==i){reason="duplicate CSR column";goto done;}
            if(!isfinite((double)a->value[k])){reason="nonfinite matrix coefficient";goto done;}
            seen[j]=i;
            if(i>=np && j<np)ng++;
        }
    }
    if(mode>=2)
    {
        err=lis_kkt_check_symmetry(a,seen);
        if(err){reason="modes 2 and 3 require symmetric K, C and matching G transpose";goto done;}
        /* Subsequent validation errors must retain the invalid-argument code. */
        err=LIS_ERR_ILL_ARG;
    }
    if((size_t)ng>SIZE_MAX/sizeof(LIS_INT) ||
       (size_t)ng>SIZE_MAX/sizeof(LIS_SCALAR))
    {err=LIS_OUT_OF_MEMORY;goto done;}
    ctx=(struct LIS_KKT_STRUCT*)lis_malloc(sizeof(*ctx),"KKT context");
    if(!ctx){err=LIS_OUT_OF_MEMORY;goto done;}
    memset(ctx,0,sizeof(*ctx));
    ctx->n=n;ctx->np=np;ctx->triangular=mode;
    ctx->inv=(LIS_SCALAR*)lis_malloc((size_t)n*sizeof(*ctx->inv),"KKT inverse diagonal");
    if(!ctx->inv){err=LIS_OUT_OF_MEMORY;goto done;}
    if(mode)
    {
        ctx->ptr=(LIS_INT*)lis_malloc(((size_t)(n-np)+1)*sizeof(*ctx->ptr),"KKT G row pointers");
        if(!ctx->ptr){err=LIS_OUT_OF_MEMORY;goto done;}
        if(ng)
        {
            ctx->index=(LIS_INT*)lis_malloc((size_t)ng*sizeof(*ctx->index),"KKT G indices");
            if(!ctx->index){err=LIS_OUT_OF_MEMORY;goto done;}
            ctx->value=(LIS_SCALAR*)lis_malloc((size_t)ng*sizeof(*ctx->value),"KKT G values");
            if(!ctx->value){err=LIS_OUT_OF_MEMORY;goto done;}
        }
        ctx->ptr[0]=0;
    }
    for(i=0;i<np;i++)
    {
        d=0.0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
            if(a->index[k]==i)d=(double)a->value[k];
        if(!(d>0.0) || !isfinite(d))
        {reason="missing or nonpositive primal diagonal";goto done;}
        d=1.0/d;
        if(!(d>0.0) || !isfinite(d))
        {reason="unrepresentable inverse primal diagonal";goto done;}
        ctx->inv[i]=(LIS_SCALAR)d;
    }
    for(i=np;i<n;i++)
    {
        s=0.0;c=0.0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
        {
            j=a->index[k];g=(double)a->value[k];
            if(j<np)
            {
                /* Scale before squaring to avoid avoidable g*g overflow. */
                if(mode!=2){
                    /* Fold 0.2 into each square before summing in mode 3. */
                    w=g*(sqrt((double)ctx->inv[j])*(mode==3?sqrt(LIS_KKT_RELAX):1.0));
                    s+=w*w;
                }
                if(mode)
                {
                    ctx->index[pos]=j;
                    ctx->value[pos++]=(LIS_SCALAR)g;
                }
            }
            else if(j==i)c=-g;
        }
        /* Do not silently clamp a negative C diagonal: the caller's
         * sign convention and Schur approximation would be altered. */
        if(c<0.0 || !isfinite(c))
        {reason="negative or nonfinite C diagonal";goto done;}
        if(mode==2){ctx->ptr[i-np+1]=pos;continue;}
        s+=c;
        if(!(s>0.0) || !isfinite(s))
        {reason="nonpositive or nonfinite Schur diagonal";goto done;}
        s=1.0/s;
        if(!(s>0.0) || !isfinite(s))
        {reason="unrepresentable inverse Schur diagonal";goto done;}
        ctx->inv[i]=(LIS_SCALAR)s;
        if(mode)ctx->ptr[i-np+1]=pos;
    }
    if(mode==2)
    {
        err=lis_kkt_dense_setup(ctx,a);
        if(err)goto done;
    }
    if(mode==3)
    {
        err=lis_kkt_amg_setup(ctx,solver,old);
        if(err)
        {
            if(err==LIS_ERR_NOT_IMPLEMENTED)
                LIS_SETERR(err,"KKT mode 3 exceeds the constraint length (512) or -kkt_max_nnz limit");
            else if(err==LIS_BREAKDOWN)
                LIS_SETERR(err,"KKT mode 3 penalty matrix is nonfinite or AMG setup broke down");
            else if(err==LIS_OUT_OF_MEMORY)
                LIS_SETERR(err,"KKT mode 3 penalty storage exhausted or size overflow");
            else
                LIS_SETERR(err,"KKT mode 3 invalid AMG configuration or basis");
            lis_free(seen);lis_kkt_destroy(ctx);
            return err;
        }
    }
    pc->kkt=ctx;ctx=NULL;lis_kkt_destroy(old);err=LIS_SUCCESS;
done:
    lis_free(seen);
    lis_kkt_destroy(ctx);
    if(err==LIS_ERR_ILL_ARG)
        LIS_SETERR2(err,"KKT Schur row %D: %s\n",i,reason);
    else if(err==LIS_OUT_OF_MEMORY)
        LIS_SETERR(err,"KKT Schur snapshot allocation failed or size overflow\n");
    else if(err==LIS_BREAKDOWN)
        LIS_SETERR(err,"KKT dense Schur is nonfinite, nonsymmetric or not numerically SPD\n");
    return err;
#endif
}

static LIS_INT lis_precon_create_kkt(LIS_SOLVER solver,LIS_PRECON pc)
{
    return lis_kkt_build(solver,pc,0);
}

static LIS_INT lis_precon_psd_update_kkt(LIS_SOLVER solver,LIS_PRECON pc)
{
    return lis_kkt_build(solver,pc,1);
}

LIS_INT lis_precon_kkt_sa_refreshes(LIS_PRECON pc)
{
    return pc && pc->kkt?lis_mfamg_sa_part_refreshes(pc->kkt->amg):-1;
}

LIS_INT lis_precon_kkt_sa_local_rows(LIS_PRECON pc)
{
    return pc && pc->kkt?lis_mfamg_sa_part_local_rows(pc->kkt->amg):-1;
}

#undef __FUNC__
#define __FUNC__ "lis_kkt_apply"
static LIS_INT lis_kkt_apply(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x,LIS_INT transpose)
{
#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX)
    (void)solver;(void)b;(void)x;(void)transpose;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    const struct LIS_KKT_STRUCT *ctx;
    LIS_INT i,k,n,np;
    LIS_SCALAR *v,t;
    if(!solver || !solver->precon || !solver->A || !b || !x)
        return LIS_ERR_ILL_ARG;
    ctx=solver->precon->kkt;
    if(!ctx || !b->value || !x->value || b->n!=ctx->n || x->n!=ctx->n ||
       solver->A->n!=ctx->n || b->precision!=LIS_PRECISION_DEFAULT ||
       x->precision!=LIS_PRECISION_DEFAULT)
        return LIS_ERR_ILL_ARG;
    n=ctx->n;np=ctx->np;v=x->value;
    /* Exact in-place input/output is supported. No borrowed A values
     * are used, so bounded manual stale-factor reuse is coherent. */
    memmove(v,b->value,(size_t)n*sizeof(*v));
    if(ctx->triangular==2)
    {
        /* Symmetric factorized inverse: identical transpose action. */
        lis_kkt_dense_apply(ctx,v);
    }
    else if(ctx->triangular==3)
    {
        /* Symmetric as well. */
        lis_kkt_amg_apply(ctx,v);
    }
    else if(!ctx->triangular)
    {
        for(i=0;i<n;i++)v[i]*=ctx->inv[i];
    }
    else if(!transpose)
    {
        for(i=0;i<np;i++)v[i]*=ctx->inv[i];
        for(i=np;i<n;i++)
        {
            t=-v[i];
            for(k=ctx->ptr[i-np];k<ctx->ptr[i-np+1];k++)
                t+=ctx->value[k]*v[ctx->index[k]];
            v[i]=ctx->inv[i]*t;
        }
    }
    else
    {
        for(i=np;i<n;i++)
        {
            v[i]*=-ctx->inv[i];
            for(k=ctx->ptr[i-np];k<ctx->ptr[i-np+1];k++)
                v[ctx->index[k]]-=ctx->value[k]*v[i];
        }
        for(i=0;i<np;i++)v[i]*=ctx->inv[i];
    }
    for(i=0;i<n;i++)
        if(!isfinite((double)v[i]))
        {
            LIS_SETERR(LIS_BREAKDOWN,"KKT Schur produced a nonfinite output");
            return LIS_BREAKDOWN;
        }
    return LIS_SUCCESS;
#endif
}

static LIS_INT lis_psolve_kkt(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x)
{
    return lis_kkt_apply(solver,b,x,0);
}

static LIS_INT lis_psolveh_kkt(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x)
{
    return lis_kkt_apply(solver,b,x,1);
}
