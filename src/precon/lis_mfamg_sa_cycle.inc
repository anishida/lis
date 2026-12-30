/* V-cycle of the smoothed-aggregation hierarchy for one precision. Included once
 * with SA_REAL double and once with float; SA(name) adds the suffix _d or _s.
 * LIS BSD license. */
/* y = c*u + s*A*x; u may be y, and is not read when c is zero. */
static void SA(product)(const lis_sa_bsr *m,const SA_REAL *val,SA_REAL c,const SA_REAL *u,
    SA_REAL s,const SA_REAL *x,SA_REAL *y)
{
    int i,br=m->br,bc=m->bc;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if((long)m->nr*br>4096)
#endif
    for(i=0;i<m->nr;++i) {
        SA_REAL t[16]={0};
        int k,p,q;
        if(br==3 && bc==3) {
            SA_REAL a=0,b=0,d=0;
            for(k=m->ptr[i];k<m->ptr[i+1];++k) {
                const SA_REAL *v=val+9*(size_t)k,*w=x+3*(size_t)m->idx[k];
                a+=v[0]*w[0]+v[1]*w[1]+v[2]*w[2];
                b+=v[3]*w[0]+v[4]*w[1]+v[5]*w[2];
                d+=v[6]*w[0]+v[7]*w[1]+v[8]*w[2];
            }
            t[0]=a;t[1]=b;t[2]=d;
        } else if((br==3 || br==6) && (bc==3 || bc==6)) {
            /* The levels below solids with six modes, unrolled for speed. */
            SA_REAL a=0,b=0,d=0,e=0,f=0,g=0;
#define DOT3(o) v[o]*w[0]+v[(o)+1]*w[1]+v[(o)+2]*w[2]
#define DOT6(o) DOT3(o)+v[(o)+3]*w[3]+v[(o)+4]*w[4]+v[(o)+5]*w[5]
#define ROWS for(k=m->ptr[i];k<m->ptr[i+1];++k)
#define BLOCK const SA_REAL *v=val+(size_t)br*bc*k,*w=x+(size_t)bc*m->idx[k]
            if(bc==3) ROWS {
                BLOCK;
                a+=DOT3(0);b+=DOT3(3);d+=DOT3(6);
                e+=DOT3(9);f+=DOT3(12);g+=DOT3(15);
            } else if(br==3) ROWS {
                BLOCK;
                a+=DOT6(0);b+=DOT6(6);d+=DOT6(12);
            } else ROWS {
                BLOCK;
                a+=DOT6(0);b+=DOT6(6);d+=DOT6(12);
                e+=DOT6(18);f+=DOT6(24);g+=DOT6(30);
            }
            t[0]=a;t[1]=b;t[2]=d;t[3]=e;t[4]=f;t[5]=g;
        } else if(bc==3) ROWS {
            BLOCK;
            for(p=0;p<br;++p,v+=3) t[p]+=DOT3(0);
        } else if(bc==12) ROWS {
            BLOCK;
            for(p=0;p<br;++p,v+=12) t[p]+=(DOT6(0))+(v[6]*w[6]+v[7]*w[7]+v[8]*w[8]+
                v[9]*w[9]+v[10]*w[10]+v[11]*w[11]);
        } else ROWS {
            BLOCK;
            for(p=0;p<br;++p) for(q=0;q<bc;++q) t[p]+=v[p*bc+q]*w[q];
        }
#undef DOT3
#undef DOT6
#undef ROWS
#undef BLOCK
        for(p=0;p<br;++p) {
            size_t e=(size_t)i*br+p;
            y[e]=c!=0?c*u[e]+s*t[p]:s*t[p];
        }
    }
}

/* w = inverse of the zone submatrix times r; FP64 in both precisions */
static void SA(zone_solve)(const lis_sa_zone *z,const SA_REAL *r)
{
    int n=z->n,bs=z->bs,s2=bs*bs,i,j,p,q;
    double *w=z->w,t[16];
    for(i=0;i<n;++i) for(p=0;p<bs;++p) w[(size_t)i*bs+p]=r[(size_t)z->node[i]*bs+p];
    for(i=0;i<n;++i) for(j=z->ptr[i];j<z->ptr[i+1];++j) {
        const double *v=z->val+(size_t)j*s2,*a=w+(size_t)i*bs;
        double *b=w+(size_t)z->idx[j]*bs;
        for(p=0;p<bs;++p) for(q=0;q<bs;++q) b[p]-=v[p*bs+q]*a[q];
    }
    for(i=n-1;i>=0;--i) {
        double *a=w+(size_t)i*bs;
        for(p=0;p<bs;++p) { t[p]=0;for(q=0;q<bs;++q) t[p]+=z->dinv[(size_t)i*s2+p*bs+q]*a[q]; }
        for(j=z->ptr[i];j<z->ptr[i+1];++j) {
            const double *v=z->val+(size_t)j*s2,*b=w+(size_t)z->idx[j]*bs;
            for(p=0;p<bs;++p) for(q=0;q<bs;++q) t[q]-=v[p*bs+q]*b[p];
        }
        memcpy(a,t,(size_t)bs*sizeof(double));
    }
}

/* z = c1*z + c2*inverse*r for the nodes in groups */
static void SA(patch_solve)(const lis_sa_patch *t,const SA_REAL *inv,int bs,const SA_REAL *r,
    SA_REAL c1,SA_REAL c2,SA_REAL *z)
{
    int g;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(t->n>256)
#endif
    for(g=0;g<t->n;++g) {
        const int *node=t->node+t->ptr[g];
        int c=t->ptr[g+1]-t->ptr[g],i,j,p,q;
        const SA_REAL *v=inv+t->at[g];
        for(i=0;i<c;++i) for(p=0;p<bs;++p) {
            SA_REAL s=0,*y=z+(size_t)node[i]*bs+p;
            for(j=0;j<c;++j) {
                const SA_REAL *a=r+(size_t)node[j]*bs;
                for(q=0;q<bs;++q) s+=*v++*a[q];
            }
            *y=c1==0?c2*s:c1**y+c2*s;
        }
    }
}

/* degree steps on l->x; r must hold b-A*x on entry, and is stale on return. */
static void SA(smooth)(const lis_mfamg_sa *h,const lis_sa_level *l,const SA(values) *v,int zero)
{
    int i,e,n=l->A.nr*l->A.br,bs=l->A.br;
    for(i=1;i<=h->degree;++i) {
        double w1,w2,w3;
        SA_REAL c1,c2,beta;
        lis_sa_chebyshev(h->degree,i,l->patch?l->patch->rho:l->rho,&w1,&w2,&w3);
        c1=(SA_REAL)w1;c2=(SA_REAL)w2;beta=(SA_REAL)w3;
        if(l->zone) SA(zone_solve)(l->zone,v->r);
        if(l->patch) SA(patch_solve)(l->patch,v->group,bs,v->r,i==1?0:c1,c2,v->z);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
        for(e=0;e<l->A.nr;++e) {
            const SA_REAL *d=v->dinv+(size_t)e*bs*bs,*r=v->r+(size_t)e*bs;
            SA_REAL *z=v->z+(size_t)e*bs,*x=v->x+(size_t)e*bs;
            const double *w=l->zone && l->zone->at[e]>=0?l->zone->w+(size_t)l->zone->at[e]*bs:NULL;
            int p,q;
            if(l->patch && l->patch->in[e]) {
                for(p=0;p<bs;++p) x[p]=zero && i==1?beta*z[p]:x[p]+beta*z[p];
                continue;
            }
            for(p=0;p<bs;++p) {
                SA_REAL s=0;
                if(w) s=(SA_REAL)w[p];else for(q=0;q<bs;++q) s+=d[p*bs+q]*r[q];
                z[p]=i==1?c2*s:c1*z[p]+c2*s;
                x[p]=zero && i==1?beta*z[p]:x[p]+beta*z[p];
            }
        }
        if(i<h->degree) SA(product)(&l->A,v->A,1,v->r,-1,v->z,v->r);
    }
}

/* One V-cycle, x = M*b. In binary32 b is scaled to at most one, so that the
 * small residuals of late iterations keep their precision. */
static void SA(cycle)(const lis_mfamg_sa *h,const SA(values) *v,const SA_REAL *inv,
    const double *b,double *x)
{
    int k,i,j,n=h->level[0].A.nr*h->level[0].A.br,top=h->nlevels-1;
    double scale=1;
    if(sizeof(SA_REAL)<sizeof(double)) {
        double t=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:t) if(n>4096)
#endif
        for(i=0;i<h->n;++i) if(fabs(b[i])>t) t=fabs(b[i]);
        if(t>0) scale=t;
    }
    if(h->pos) memset(v[0].b,0,(size_t)n*sizeof(SA_REAL));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
    for(i=0;i<h->n;++i) v[0].b[h->pos?h->pos[i]:i]=(SA_REAL)(b[i]/scale);
    for(k=0;k<top;++k) {
        const lis_sa_level *l=&h->level[k];
        memcpy(v[k].r,v[k].b,(size_t)l->A.nr*l->A.br*sizeof(SA_REAL));
        SA(smooth)(h,l,&v[k],1);
        SA(product)(&l->A,v[k].A,1,v[k].b,-1,v[k].x,v[k].r);
        SA(product)(&l->R,v[k].R,0,NULL,1,v[k].r,v[k+1].b);
    }
    n=h->nd;
    for(i=0;i<n;++i) {
        SA_REAL s=0;
        for(j=0;j<n;++j) s+=inv[(size_t)i*n+j]*v[top].b[j];
        v[top].x[i]=s;
    }
    for(k=top-1;k>=0;--k) {
        const lis_sa_level *l=&h->level[k];
        SA(product)(&l->P,v[k].P,1,v[k].x,1,v[k+1].x,v[k].x);
        SA(product)(&l->A,v[k].A,1,v[k].b,-1,v[k].x,v[k].r);
        SA(smooth)(h,l,&v[k],0);
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(h->n>4096)
#endif
    for(i=0;i<h->n;++i) x[i]=scale*v[0].x[h->pos?h->pos[i]:i];
}
