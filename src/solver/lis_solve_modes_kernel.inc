/* Kernels of lis_gesolve_buckling() for SB_W interleaved vectors, included for
 * every width. LIS BSD license. */
/* y = A x */
static void SB(modes_product)(const lis_sm *t,LIS_MATRIX A,const double *x,double *y)
{
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(t->threads)
#endif
    for(i=0;i<t->n;++i) {
        double a[SB_W]={0};
        LIS_INT k;
        int e;
        for(k=A->ptr[i];A->ptr[i+1]-k>=3;k+=3) {
            const double *v=A->value+k,*p=x+(size_t)A->index[k]*SB_W;
            const double *q=x+(size_t)A->index[k+1]*SB_W,*r=x+(size_t)A->index[k+2]*SB_W;
            LIS_EACH(e,SB_W) a[e]+=v[0]*p[e]+v[1]*q[e]+v[2]*r[e];
        }
        for(;k<A->ptr[i+1];++k) {
            const double v=A->value[k],*p=x+(size_t)A->index[k]*SB_W;
            LIS_EACH(e,SB_W) a[e]+=v*p[e];
        }
        LIS_EACH(e,SB_W) y[(size_t)i*SB_W+e]=a[e];
    }
}
/* g = u^T v */
static void SB(modes_gram)(const lis_sm *t,const double *u,const double *v,double *g)
{
    int i,e,active_threads=1;
#ifdef _OPENMP
#pragma omp parallel num_threads(t->threads)
#endif
    {
        double *s=t->part+(size_t)LIS_SB_THREAD()*LIS_SB_PART,m[SB_W*SB_W]={0};
        LIS_INT j;
        int c,f;
        if(LIS_SB_THREAD()==0) active_threads=LIS_SB_TEAM();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(j=0;j<t->n;++j) {
            const double *p=u+(size_t)j*SB_W,*q=v+(size_t)j*SB_W;
            for(c=0;c<SB_W;++c) LIS_EACH(f,SB_W) m[c*SB_W+f]+=p[c]*q[f];
        }
        memcpy(s,m,sizeof(m));
    }
    for(e=0;e<SB_W*SB_W;++e) for(g[e]=0,i=0;i<active_threads;++i) g[e]+=t->part[(size_t)i*LIS_SB_PART+e];
}
/* x -> x a + w b + p c, p -> w b + p c */
static void SB(modes_update)(const lis_sm *t,double *x,const double *w,double *p,
    const double *a,const double *b,const double *c)
{
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(t->threads)
#endif
    for(i=0;i<t->n;++i) {
        double *u=x+(size_t)i*SB_W,*q=p+(size_t)i*SB_W,s[SB_W]={0},r[SB_W]={0};
        const double *v=w+(size_t)i*SB_W;
        int k,e;
        for(k=0;k<SB_W;++k) LIS_EACH(e,SB_W) {
            s[e]+=u[k]*a[k*SB_W+e];
            r[e]+=v[k]*b[k*SB_W+e]+q[k]*c[k*SB_W+e];
        }
        LIS_EACH(e,SB_W) { u[e]=s[e]+r[e];q[e]=r[e]; }
    }
}
/* w -> w a - x b */
static void SB(modes_mix)(const lis_sm *t,double *w,const double *x,const double *a,const double *b)
{
    LIS_INT i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(t->threads)
#endif
    for(i=0;i<t->n;++i) {
        double *u=w+(size_t)i*SB_W,s[SB_W]={0};
        const double *v=x+(size_t)i*SB_W;
        int k,e;
        for(k=0;k<SB_W;++k) LIS_EACH(e,SB_W) s[e]+=u[k]*a[k*SB_W+e]-v[k]*b[k*SB_W+e];
        LIS_EACH(e,SB_W) u[e]=s[e];
    }
}
