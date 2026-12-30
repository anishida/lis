/* V-cycle of the smoothed-aggregation hierarchy for SA_W vectors at once. Vectors
 * are interleaved: entry e of vector s is v[e*SA_W+s]. Included for every width
 * and precision; the constant width lets compilers vectorize over the vectors.
 * The arithmetic is that of lis_mfamg_sa_cycle.inc. LIS BSD license. */
static void SAB(product)(const lis_sa_bsr *m,const SA_REAL *val,SA_REAL c,const SA_REAL *u,
    SA_REAL s,const SA_REAL *x,SA_REAL *y)
{
    int i,br=m->br,bc=m->bc;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if((long)m->nr*br*SA_W>4096)
#endif
    for(i=0;i<m->nr;++i) {
        SA_REAL t[16*SA_W];
        int k,p,q,e;
        LIS_EACH(e,br*SA_W) t[e]=0;
        for(k=m->ptr[i];k<m->ptr[i+1];++k) {
            const SA_REAL *v=val+(size_t)br*bc*k,*w=x+(size_t)bc*SA_W*m->idx[k];
            for(p=0;p<br;++p,v+=bc) {
                SA_REAL a[SA_W];
                LIS_EACH(e,SA_W) a[e]=t[p*SA_W+e];
                for(q=0;q+3<=bc;q+=3) LIS_EACH(e,SA_W)
                    a[e]+=v[q]*w[q*SA_W+e]+v[q+1]*w[(q+1)*SA_W+e]+v[q+2]*w[(q+2)*SA_W+e];
                for(;q<bc;++q) LIS_EACH(e,SA_W) a[e]+=v[q]*w[q*SA_W+e];
                LIS_EACH(e,SA_W) t[p*SA_W+e]=a[e];
            }
        }
        {
            SA_REAL *z=y+(size_t)i*br*SA_W;
            const SA_REAL *g=u+(size_t)i*br*SA_W;
            if(c!=0) LIS_EACH(e,br*SA_W) z[e]=c*g[e]+s*t[e];
            else LIS_EACH(e,br*SA_W) z[e]=s*t[e];
        }
    }
}

/* w = inverse of the zone submatrix times r, w in FP64 */
static void SAB(zone_solve)(const lis_sa_zone *z,const SA_REAL *r,double *w)
{
    int n=z->n,bs=z->bs,s2=bs*bs,i,j,p,q,e;
    double t[16*SA_W];
    for(i=0;i<n;++i) LIS_EACH(e,bs*SA_W) w[(size_t)i*bs*SA_W+e]=r[(size_t)z->node[i]*bs*SA_W+e];
    for(i=0;i<n;++i) for(j=z->ptr[i];j<z->ptr[i+1];++j) {
        const double *v=z->val+(size_t)j*s2,*a=w+(size_t)i*bs*SA_W;
        double *b=w+(size_t)z->idx[j]*bs*SA_W;
        for(p=0;p<bs;++p) for(q=0;q<bs;++q) LIS_EACH(e,SA_W) b[p*SA_W+e]-=v[p*bs+q]*a[q*SA_W+e];
    }
    for(i=n-1;i>=0;--i) {
        double *a=w+(size_t)i*bs*SA_W;
        const double *d=z->dinv+(size_t)i*s2;
        LIS_EACH(e,bs*SA_W) t[e]=0;
        for(p=0;p<bs;++p) for(q=0;q<bs;++q) LIS_EACH(e,SA_W) t[p*SA_W+e]+=d[p*bs+q]*a[q*SA_W+e];
        for(j=z->ptr[i];j<z->ptr[i+1];++j) {
            const double *v=z->val+(size_t)j*s2,*b=w+(size_t)z->idx[j]*bs*SA_W;
            for(p=0;p<bs;++p) for(q=0;q<bs;++q) LIS_EACH(e,SA_W) t[q*SA_W+e]-=v[p*bs+q]*b[p*SA_W+e];
        }
        memcpy(a,t,(size_t)bs*SA_W*sizeof(double));
    }
}

static void SAB(patch_solve)(const lis_sa_patch *t,const SA_REAL *inv,int bs,const SA_REAL *r,
    SA_REAL c1,SA_REAL c2,SA_REAL *z)
{
    int g;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if((long)t->n*SA_W>256)
#endif
    for(g=0;g<t->n;++g) {
        const int *node=t->node+t->ptr[g];
        int c=t->ptr[g+1]-t->ptr[g],i,j,p,q,e;
        const SA_REAL *v=inv+t->at[g];
        for(i=0;i<c;++i) for(p=0;p<bs;++p) {
            SA_REAL s[SA_W],*y=z+((size_t)node[i]*bs+p)*SA_W;
            LIS_EACH(e,SA_W) s[e]=0;
            for(j=0;j<c;++j) {
                const SA_REAL *a=r+(size_t)node[j]*bs*SA_W;
                for(q=0;q<bs;++q,++v) LIS_EACH(e,SA_W) s[e]+=*v*a[q*SA_W+e];
            }
            if(c1==0) LIS_EACH(e,SA_W) y[e]=c2*s[e];
            else LIS_EACH(e,SA_W) y[e]=c1*y[e]+c2*s[e];
        }
    }
}

static void SAB(smooth)(const lis_mfamg_sa *h,const lis_sa_level *l,const SA(values) *v,double *zone,int zero)
{
    int i,k,bs=l->A.br;
    for(i=1;i<=h->degree;++i) {
        double w1,w2,w3;
        SA_REAL c1,c2,beta;
        lis_sa_chebyshev(h->degree,i,l->patch?l->patch->rho:l->rho,&w1,&w2,&w3);
        c1=i==1?0:(SA_REAL)w1;c2=(SA_REAL)w2;beta=(SA_REAL)w3;
        if(l->zone) SAB(zone_solve)(l->zone,v->r,zone);
        if(l->patch) SAB(patch_solve)(l->patch,v->group,bs,v->r,c1,c2,v->z);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if((long)l->A.nr*bs*SA_W>4096)
#endif
        for(k=0;k<l->A.nr;++k) {
            const SA_REAL *d=v->dinv+(size_t)k*bs*bs,*r=v->r+(size_t)k*bs*SA_W;
            SA_REAL *z=v->z+(size_t)k*bs*SA_W,*x=v->x+(size_t)k*bs*SA_W;
            const double *w=l->zone && l->zone->at[k]>=0?zone+(size_t)l->zone->at[k]*bs*SA_W:NULL;
            int p,q,e;
            if(!l->patch || !l->patch->in[k]) for(p=0;p<bs;++p) {
                SA_REAL s[SA_W],*y=z+p*SA_W;
                if(w) LIS_EACH(e,SA_W) s[e]=(SA_REAL)w[p*SA_W+e];
                else {
                    LIS_EACH(e,SA_W) s[e]=0;
                    for(q=0;q<bs;++q) LIS_EACH(e,SA_W) s[e]+=d[p*bs+q]*r[q*SA_W+e];
                }
                if(c1==0) LIS_EACH(e,SA_W) y[e]=c2*s[e];
                else LIS_EACH(e,SA_W) y[e]=c1*y[e]+c2*s[e];
            }
            if(zero && i==1) LIS_EACH(e,bs*SA_W) x[e]=beta*z[e];
            else LIS_EACH(e,bs*SA_W) x[e]+=beta*z[e];
        }
        if(i<h->degree) SAB(product)(&l->A,v->A,1,v->r,-1,v->z,v->r);
    }
}

static void SAB(cycle)(const lis_mfamg_sa *h,const SA(values) *v,const SA_REAL *inv,double *zone,
    const double *b,double *x)
{
    int k,i,j,e,n=h->level[0].A.nr*h->level[0].A.br,top=h->nlevels-1;
    double scale[SA_W],back[SA_W];
    LIS_EACH(e,SA_W) scale[e]=back[e]=1;
    if(sizeof(SA_REAL)<sizeof(double)) {
        double t[SA_W]={0};
#ifdef _OPENMP
#pragma omp parallel private(e) if(n>4096)
#endif
        {
            double u[SA_W]={0};
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for(i=0;i<h->n;++i) for(e=0;e<SA_W;++e) {
                double a=fabs(b[(size_t)i*SA_W+e]);
                u[e]=a>u[e]?a:u[e];
            }
#ifdef _OPENMP
#pragma omp critical(lis_sa_block_scale)
#endif
            for(e=0;e<SA_W;++e) if(u[e]>t[e]) t[e]=u[e];
        }
        for(e=0;e<SA_W;++e) if(t[e]>0) { back[e]=t[e];scale[e]=1/t[e]; }
        for(e=0;e<SA_W;++e) if(!isfinite(scale[e])) scale[e]=back[e]=1;
    }
    if(h->pos) memset(v[0].b,0,(size_t)n*SA_W*sizeof(SA_REAL));
#ifdef _OPENMP
#pragma omp parallel for private(e) schedule(static) if(n>4096)
#endif
    for(i=0;i<h->n;++i) {
        SA_REAL *y=v[0].b+(size_t)(h->pos?h->pos[i]:i)*SA_W;
        LIS_EACH(e,SA_W) y[e]=(SA_REAL)(b[(size_t)i*SA_W+e]*scale[e]);
    }
    for(k=0;k<top;++k) {
        const lis_sa_level *l=&h->level[k];
        memcpy(v[k].r,v[k].b,(size_t)l->A.nr*l->A.br*SA_W*sizeof(SA_REAL));
        SAB(smooth)(h,l,&v[k],zone,1);
        SAB(product)(&l->A,v[k].A,1,v[k].b,-1,v[k].x,v[k].r);
        SAB(product)(&l->R,v[k].R,0,v[k].r,1,v[k].r,v[k+1].b);
    }
    n=h->nd;
    for(i=0;i<n;++i) {
        SA_REAL s[SA_W]={0};
        for(j=0;j<n;++j) LIS_EACH(e,SA_W) s[e]+=inv[(size_t)i*n+j]*v[top].b[(size_t)j*SA_W+e];
        LIS_EACH(e,SA_W) v[top].x[(size_t)i*SA_W+e]=s[e];
    }
    for(k=top-1;k>=0;--k) {
        const lis_sa_level *l=&h->level[k];
        SAB(product)(&l->P,v[k].P,1,v[k].x,1,v[k+1].x,v[k].x);
        SAB(product)(&l->A,v[k].A,1,v[k].b,-1,v[k].x,v[k].r);
        SAB(smooth)(h,l,&v[k],zone,0);
    }
#ifdef _OPENMP
#pragma omp parallel for private(e) schedule(static) if(h->n>4096)
#endif
    for(i=0;i<h->n;++i) {
        const SA_REAL *y=v[0].x+(size_t)(h->pos?h->pos[i]:i)*SA_W;
        LIS_EACH(e,SA_W) x[(size_t)i*SA_W+e]=back[e]*y[e];
    }
}
