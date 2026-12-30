/* Block conjugate gradients for SB_W interleaved vectors, included for every width.
 * Breakdown-free form of H. Ji and Y. Li, A breakdown-free block conjugate gradient
 * method, BIT 57 (2017): the search directions are made orthogonal in every step
 * and dependent ones are dropped, so equal, zero or converged columns do no harm.
 * LIS BSD license. */
/* Adds the sums of all threads in a fixed order. */
#define SB_SUM(t,size,out) do { int i_,e_; \
    for(e_=0;e_<(size);++e_) (out)[e_]=0; \
    for(i_=0;i_<(t)->active_threads;++i_) for(e_=0;e_<(size);++e_) (out)[e_]+=(t)->part[(size_t)i_*LIS_SB_PART+e_]; } while(0)

/* q = A p, h = p^T q, g = p^T r */
static void SB(direction)(lis_sb *t)
{
#ifdef _OPENMP
#pragma omp parallel num_threads(t->threads)
#endif
    {
        double *s=t->part+(size_t)LIS_SB_THREAD()*LIS_SB_PART,h[SB_W*SB_W]={0},g[SB_W*SB_W]={0};
        LIS_INT i,k;
        int c,e;
        if(LIS_SB_THREAD()==0) t->active_threads=LIS_SB_TEAM();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<t->n;++i) {
            const double *p=t->p+(size_t)i*SB_W,*r=t->r+(size_t)i*SB_W;
            double a[SB_W]={0};
            for(k=t->ptr[i];t->ptr[i+1]-k>=3;k+=3) {    /* fewer loads of a */
                const double *v=t->value+k,*x=t->p+(size_t)t->index[k]*SB_W;
                const double *y=t->p+(size_t)t->index[k+1]*SB_W,*z=t->p+(size_t)t->index[k+2]*SB_W;
                LIS_EACH(e,SB_W) a[e]+=v[0]*x[e]+v[1]*y[e]+v[2]*z[e];
            }
            for(;k<t->ptr[i+1];++k) {
                const double v=t->value[k],*x=t->p+(size_t)t->index[k]*SB_W;
                LIS_EACH(e,SB_W) a[e]+=v*x[e];
            }
            LIS_EACH(e,SB_W) t->q[(size_t)i*SB_W+e]=a[e];
            for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) h[c*SB_W+e]+=p[c]*a[e];
            for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) g[c*SB_W+e]+=p[c]*r[e];
        }
        memcpy(s,h,sizeof(h));memcpy(s+SB_W*SB_W,g,sizeof(g));
    }
    SB_SUM(t,2*SB_W*SB_W,t->sum);
}

/* x += p a, r -= q a; sum: squared norms of r */
static void SB(update)(lis_sb *t,const double *a)
{
#ifdef _OPENMP
#pragma omp parallel num_threads(t->threads)
#endif
    {
        double *s=t->part+(size_t)LIS_SB_THREAD()*LIS_SB_PART,m[SB_W]={0};
        LIS_INT i;
        int c,e;
        if(LIS_SB_THREAD()==0) t->active_threads=LIS_SB_TEAM();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<t->n;++i) {
            const double *p=t->p+(size_t)i*SB_W,*q=t->q+(size_t)i*SB_W;
            double u[SB_W],w[SB_W];
            LIS_EACH(e,SB_W) { u[e]=t->x[(size_t)i*SB_W+e];w[e]=t->r[(size_t)i*SB_W+e]; }
            for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) { u[e]+=p[c]*a[c*SB_W+e];w[e]-=q[c]*a[c*SB_W+e]; }
            LIS_EACH(e,SB_W) { t->x[(size_t)i*SB_W+e]=u[e];t->r[(size_t)i*SB_W+e]=w[e];m[e]+=w[e]*w[e]; }
        }
        memcpy(s,m,sizeof(m));
    }
    SB_SUM(t,SB_W,t->sum);
}

/* sum = q^T z */
static void SB(couple)(lis_sb *t)
{
#ifdef _OPENMP
#pragma omp parallel num_threads(t->threads)
#endif
    {
        double *s=t->part+(size_t)LIS_SB_THREAD()*LIS_SB_PART,m[SB_W*SB_W]={0};
        LIS_INT i;
        int c,e;
        if(LIS_SB_THREAD()==0) t->active_threads=LIS_SB_TEAM();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<t->n;++i) {
            const double *q=t->q+(size_t)i*SB_W,*z=t->z+(size_t)i*SB_W;
            for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) m[c*SB_W+e]+=q[c]*z[e];
        }
        memcpy(s,m,sizeof(m));
    }
    SB_SUM(t,SB_W*SB_W,t->sum);
}

/* p = z - p b; sum = p^T p */
static void SB(extend)(lis_sb *t,const double *b)
{
#ifdef _OPENMP
#pragma omp parallel num_threads(t->threads)
#endif
    {
        double *s=t->part+(size_t)LIS_SB_THREAD()*LIS_SB_PART,m[SB_W*SB_W]={0};
        LIS_INT i;
        int c,e;
        if(LIS_SB_THREAD()==0) t->active_threads=LIS_SB_TEAM();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<t->n;++i) {
            double *p=t->p+(size_t)i*SB_W,u[SB_W];
            LIS_EACH(e,SB_W) u[e]=t->z[(size_t)i*SB_W+e];
            if(b) for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) u[e]-=p[c]*b[c*SB_W+e];
            LIS_EACH(e,SB_W) p[e]=u[e];
            for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) m[c*SB_W+e]+=u[c]*u[e];
        }
        memcpy(s,m,sizeof(m));
    }
    SB_SUM(t,SB_W*SB_W,t->sum);
}

/* p = p a */
static void SB(rotate)(lis_sb *t,const double *a)
{
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(t->threads)
#endif
    for(i=0;i<t->n;++i) {
        double *p=t->p+(size_t)i*SB_W,u[SB_W]={0};
        int c,e;
        for(c=0;c<SB_W;++c) LIS_EACH(e,SB_W) u[e]+=p[c]*a[c*SB_W+e];
        LIS_EACH(e,SB_W) p[e]=u[e];
    }
}

/* r = b - A x; sum: its squared norms */
static void SB(residual)(lis_sb *t)
{
#ifdef _OPENMP
#pragma omp parallel num_threads(t->threads)
#endif
    {
        double *s=t->part+(size_t)LIS_SB_THREAD()*LIS_SB_PART,m[SB_W]={0};
        LIS_INT i,k;
        int e;
        if(LIS_SB_THREAD()==0) t->active_threads=LIS_SB_TEAM();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<t->n;++i) {
            double a[SB_W]={0};
            LIS_EACH(e,t->nrhs) a[e]=t->b[e]->value[i]/t->scale[e];
            for(k=t->ptr[i];k<t->ptr[i+1];++k) {
                const double v=t->value[k],*x=t->x+(size_t)t->index[k]*SB_W;
                LIS_EACH(e,SB_W) a[e]-=v*x[e];
            }
            LIS_EACH(e,SB_W) { t->r[(size_t)i*SB_W+e]=a[e];m[e]+=a[e]*a[e]; }
        }
        memcpy(s,m,sizeof(m));
    }
    SB_SUM(t,SB_W,t->sum);
}
#undef SB_SUM
