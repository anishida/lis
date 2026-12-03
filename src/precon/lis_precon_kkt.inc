/* Native, opt-in diagonal/triangular Schur approximation for
 * real symmetric saddle-point systems [K G^T; G -C].
 * Included by lis_precon.c; no registration or application callbacks.
 * The context owns all numerical data used by the apply functions. */
struct LIS_KKT_STRUCT
{
    LIS_INT n,np,triangular;
    LIS_SCALAR *inv;
    LIS_INT *ptr,*index;
    LIS_SCALAR *value;
};

static void lis_kkt_destroy(struct LIS_KKT_STRUCT *ctx)
{
    if(!ctx)return;
    lis_free(ctx->inv);
    lis_free(ctx->ptr);
    lis_free(ctx->index);
    lis_free(ctx->value);
    lis_free(ctx);
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create_kkt"
static LIS_INT lis_precon_create_kkt(LIS_SOLVER solver,LIS_PRECON pc)
{
#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX)
    (void)solver;(void)pc;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"KKT Schur requires a non-MPI real build");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX a=solver->A;
    struct LIS_KKT_STRUCT *ctx=NULL;
    LIS_INT i,j,k,n,np,ng=0,pos=0,mode,method,err=LIS_ERR_ILL_ARG;
    LIS_INT *seen=NULL;
    const char *reason="invalid CSR";
    double d,g,s,c,w;

    if(!a || pc->kkt)return LIS_ERR_ILL_ARG;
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
    if(np<=0 || np>=n || (mode!=0 && mode!=1) ||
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
                w=g*sqrt((double)ctx->inv[j]);
                s+=w*w;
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
        s+=c;
        if(!(s>0.0) || !isfinite(s))
        {reason="nonpositive or nonfinite Schur diagonal";goto done;}
        s=1.0/s;
        if(!(s>0.0) || !isfinite(s))
        {reason="unrepresentable inverse Schur diagonal";goto done;}
        ctx->inv[i]=(LIS_SCALAR)s;
        if(mode)ctx->ptr[i-np+1]=pos;
    }
    pc->kkt=ctx;ctx=NULL;err=LIS_SUCCESS;
done:
    lis_free(seen);
    lis_kkt_destroy(ctx);
    if(err==LIS_ERR_ILL_ARG)
        LIS_SETERR2(err,"KKT Schur row %D: %s\n",i,reason);
    else if(err==LIS_OUT_OF_MEMORY)
        LIS_SETERR(err,"KKT Schur snapshot allocation failed or size overflow\n");
    return err;
#endif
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
    if(!ctx->triangular)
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
