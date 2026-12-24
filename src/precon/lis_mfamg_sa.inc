/* Smoothed aggregation for MFAMG (-mfamg_smoothed_aggregation 1..4).
 * Included by lis_precon_mfamg.c; serial real FP64 CSR with 32-bit indices.
 * Needs only lis_malloc and lis_free, so the device test can include it too.
 *
 * Nodes of the finest level are blocks of mfamg_block_size unknowns, nodes of
 * every coarser level carry one unknown per near-nullspace mode. A mode that
 * is dependent inside an aggregate gives an empty column of P; its coarse
 * unknown is kept, decoupled, with a unit diagonal, so blocks stay uniform. */
#define LIS_SA_COARSE 600   /* stop coarsening at this many unknowns */
#define LIS_SA_DENSE 2000   /* largest accepted last level */
#define LIS_SA_THETA 0.08   /* strength threshold, halved on each level */
#ifdef _OPENMP
#include <omp.h>
#define LIS_SA_THREADS() omp_get_max_threads()
#define LIS_SA_THREAD() omp_get_thread_num()
#else
#define LIS_SA_THREADS() 1
#define LIS_SA_THREAD() 0
#endif

static void *lis_sa_malloc(size_t n) { return lis_malloc(n?n:1,"MFAMG smoothed aggregation"); }
static void lis_sa_free(void *p) { if(p) lis_free(p); }
static void lis_sa_bsr_free(lis_sa_bsr *m)
{
    lis_sa_free(m->ptr);lis_sa_free(m->idx);lis_sa_free(m->val);
    memset(m,0,sizeof(*m));
}
static void lis_mfamg_sa_free(lis_mfamg_sa *h)
{
    int k;
    if(!h) return;
    for(k=0;k<LIS_MFAMG_SA_MAX_LEVELS;++k) {
        lis_sa_level *l=&h->level[k];
        lis_sa_bsr_free(&l->A);lis_sa_bsr_free(&l->P);lis_sa_bsr_free(&l->R);
        lis_sa_bsr_free(&l->T);lis_sa_free(l->dinv);lis_sa_free(l->b);lis_sa_free(l->x);
        lis_sa_free(l->r);lis_sa_free(l->z);
        lis_sa_free(l->ap_ptr);lis_sa_free(l->ap_idx);lis_sa_free(l->dead);
    }
    lis_sa_free(h->inv);lis_sa_free(h->pos);
    lis_free(h);
}
/* ptr holds row lengths in ptr[i+1]; returns 0 on overflow or no memory. */
static int lis_sa_bsr_reserve(lis_sa_bsr *m)
{
    int i;
    long long sum=0;
    m->ptr[0]=0;
    for(i=0;i<m->nr;++i) {
        sum+=m->ptr[i+1];
        if(sum*m->br*m->bc>INT_MAX) return 0;
        m->ptr[i+1]=(int)sum;
    }
    m->idx=lis_sa_malloc((size_t)sum*sizeof(int));
    m->val=lis_sa_malloc((size_t)sum*m->br*m->bc*sizeof(double));
    return m->idx && m->val;
}
static int lis_sa_int_compare(const void *a,const void *b)
{
    int x=*(const int *)a,y=*(const int *)b;
    return (x>y)-(x<y);
}

/* y = c*u + s*A*x; u may be y, and is not read when c is zero. */
static void lis_sa_product(const lis_sa_bsr *m,double c,const double *u,double s,
    const double *x,double *y)
{
    int i,br=m->br,bc=m->bc;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if((long)m->nr*br>4096)
#endif
    for(i=0;i<m->nr;++i) {
        double t[16]={0};
        int k,p,q;
        if(br==3 && bc==3) {
            double a=0,b=0,d=0;
            for(k=m->ptr[i];k<m->ptr[i+1];++k) {
                const double *v=m->val+9*(size_t)k,*w=x+3*(size_t)m->idx[k];
                a+=v[0]*w[0]+v[1]*w[1]+v[2]*w[2];
                b+=v[3]*w[0]+v[4]*w[1]+v[5]*w[2];
                d+=v[6]*w[0]+v[7]*w[1]+v[8]*w[2];
            }
            t[0]=a;t[1]=b;t[2]=d;
        } else for(k=m->ptr[i];k<m->ptr[i+1];++k) {
            const double *v=m->val+(size_t)br*bc*k,*w=x+(size_t)bc*m->idx[k];
            for(p=0;p<br;++p) for(q=0;q<bc;++q) t[p]+=v[p*bc+q]*w[q];
        }
        for(p=0;p<br;++p) {
            size_t e=(size_t)i*br+p;
            y[e]=c!=0.?c*u[e]+s*t[p]:s*t[p];
        }
    }
}

/* Values of row i of out = a*b, whose pattern is known. */
static inline void lis_sa_multiply_row_sized(const lis_sa_bsr *a,const lis_sa_bsr *b,
    lis_sa_bsr *out,int i,int *seen,int br,int m,int bc)
{
    int start=out->ptr[i],end=out->ptr[i+1],j,k,p,q,r;
    for(k=start;k<end;++k) seen[out->idx[k]]=k;
    memset(out->val+(size_t)start*br*bc,0,(size_t)(end-start)*br*bc*sizeof(double));
    for(j=a->ptr[i];j<a->ptr[i+1];++j) for(k=b->ptr[a->idx[j]];k<b->ptr[a->idx[j]+1];++k) {
        const double *u=a->val+(size_t)j*br*m,*v=b->val+(size_t)k*m*bc;
        double *w=out->val+(size_t)seen[b->idx[k]]*br*bc;
        for(p=0;p<br;++p) {
            double t[16];
            for(q=0;q<bc;++q) t[q]=w[p*bc+q];
            for(r=0;r<m;++r) {
                double c=u[p*m+r];
                for(q=0;q<bc;++q) t[q]+=c*v[r*bc+q];
            }
            for(q=0;q<bc;++q) w[p*bc+q]=t[q];
        }
    }
}
/* Constant sizes for solids: 3 unknowns per node, 3 or 6 modes. */
static void lis_sa_multiply_row(const lis_sa_bsr *a,const lis_sa_bsr *b,lis_sa_bsr *out,
    int i,int *seen)
{
    int br=a->br,m=a->bc,bc=b->bc;
    if(bc==6 && m==3 && br==3) lis_sa_multiply_row_sized(a,b,out,i,seen,3,3,6);
    else if(bc==6 && m==6 && br==6) lis_sa_multiply_row_sized(a,b,out,i,seen,6,6,6);
    else if(bc==6 && m==3 && br==6) lis_sa_multiply_row_sized(a,b,out,i,seen,6,3,6);
    else if(bc==3 && m==3 && br==3) lis_sa_multiply_row_sized(a,b,out,i,seen,3,3,3);
    else lis_sa_multiply_row_sized(a,b,out,i,seen,br,m,bc);
}
/* out = a*b into an existing pattern that covers the product. */
static int lis_sa_multiply_values(const lis_sa_bsr *a,const lis_sa_bsr *b,lis_sa_bsr *out)
{
    int threads=LIS_SA_THREADS();
    int *mark=lis_sa_malloc((size_t)threads*b->nc*sizeof(int));
    if(!mark) return 0;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
        int *seen=mark+(size_t)LIS_SA_THREAD()*b->nc,i;
#ifdef _OPENMP
#pragma omp for schedule(dynamic,256)
#endif
        for(i=0;i<a->nr;++i) lis_sa_multiply_row(a,b,out,i,seen);
    }
    lis_sa_free(mark);
    return 1;
}

/* out = a*b, block pattern only structural. */
static int lis_sa_multiply(const lis_sa_bsr *a,const lis_sa_bsr *b,lis_sa_bsr *out)
{
    int threads=LIS_SA_THREADS(),pass,ok=1;
    int *mark=lis_sa_malloc((size_t)threads*b->nc*sizeof(int));
    size_t e;
    out->nr=a->nr;out->nc=b->nc;out->br=a->br;out->bc=b->bc;
    out->ptr=lis_sa_malloc(((size_t)a->nr+1)*sizeof(int));
    if(!mark || !out->ptr) { lis_sa_free(mark);return 0; }
    for(pass=0;pass<2 && ok;++pass) {
        for(e=0;e<(size_t)threads*b->nc;++e) mark[e]=-1;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
        {
            int *seen=mark+(size_t)LIS_SA_THREAD()*b->nc,i,j,k;
#ifdef _OPENMP
#pragma omp for schedule(dynamic,256)
#endif
            for(i=0;i<a->nr;++i) {
                int start=pass?out->ptr[i]:0,count=start;
                for(j=a->ptr[i];j<a->ptr[i+1];++j) for(k=b->ptr[a->idx[j]];k<b->ptr[a->idx[j]+1];++k) {
                    int col=b->idx[k];
                    if(!pass) { if(seen[col]!=i) { seen[col]=i;++count; } }
                    else if(seen[col]<start || seen[col]>=count || out->idx[seen[col]]!=col) {
                        seen[col]=count;out->idx[count++]=col;
                    }
                }
                if(!pass) { out->ptr[i+1]=count;continue; }
                qsort(out->idx+start,(size_t)(count-start),sizeof(int),lis_sa_int_compare);
                lis_sa_multiply_row(a,b,out,i,seen);
            }
        }
        if(!pass) ok=lis_sa_bsr_reserve(out);
    }
    lis_sa_free(mark);
    return ok;
}

/* The arrays of t are kept when it already is the transpose of a's pattern. */
static int lis_sa_transpose(const lis_sa_bsr *a,lis_sa_bsr *t)
{
    int i,k,p,q,*next=lis_sa_malloc((size_t)a->nc*sizeof(int));
    if(!next) return 0;
    if(!t->val) {
        t->nr=a->nc;t->nc=a->nr;t->br=a->bc;t->bc=a->br;
        t->ptr=lis_sa_malloc(((size_t)t->nr+1)*sizeof(int));
        if(!t->ptr) { lis_sa_free(next);return 0; }
        memset(t->ptr,0,((size_t)t->nr+1)*sizeof(int));
        for(k=0;k<a->ptr[a->nr];++k) ++t->ptr[a->idx[k]+1];
        if(!lis_sa_bsr_reserve(t)) { lis_sa_free(next);return 0; }
    }
    memcpy(next,t->ptr,(size_t)t->nr*sizeof(int));
    for(i=0;i<a->nr;++i) for(k=a->ptr[i];k<a->ptr[i+1];++k) {
        int e=next[a->idx[k]]++;
        const double *v=a->val+(size_t)k*a->br*a->bc;
        double *w=t->val+(size_t)e*a->br*a->bc;
        t->idx[e]=i;
        for(p=0;p<a->br;++p) for(q=0;q<a->bc;++q) w[q*a->br+p]=v[p*a->bc+q];
    }
    lis_sa_free(next);
    return 1;
}

/* Slots of nodes. Unknowns with equal labels share blocks of bs, numbered by
 * first appearance; a negative label is a node of its own. A node with more
 * unknowns takes several blocks. Returns the number of blocks, 0 on failure. */
static int lis_sa_node_slots(int n,const int *node,int bs,int *pos)
{
    int *label=lis_sa_malloc((size_t)n*sizeof(int)),*open=lis_sa_malloc((size_t)n*sizeof(int));
    int i,m=0,next=0;
    if(!label || !open) { lis_sa_free(label);lis_sa_free(open);return 0; }
    for(i=0;i<n;++i) if(node[i]>=0) label[m++]=node[i];
    qsort(label,(size_t)m,sizeof(int),lis_sa_int_compare);
    { int k=0;for(i=0;i<m;++i) if(!k || label[i]!=label[k-1]) label[k++]=label[i];m=k; }
    for(i=0;i<m;++i) open[i]=0; /* next free slot of the open block, 0: none */
    for(i=0;i<n;++i) {
        int *at;
        if(node[i]<0) {
            if(next>=INT_MAX/bs-1) { next=0;break; }
            pos[i]=next++*bs;continue;
        }
        at=open+((int *)bsearch(node+i,label,(size_t)m,sizeof(int),lis_sa_int_compare)-label);
        if(!(*at%bs)) {
            if(next>=INT_MAX/bs-1) { next=0;break; }
            *at=next++*bs;
        }
        pos[i]=(*at)++;
    }
    lis_sa_free(label);lis_sa_free(open);
    return next;
}

/* Values of block row i of m from the CSR rows; from is the inverse of pos.
 * Returns 0 when an entry lies outside the pattern. */
static int lis_sa_csr_row(const int *ptr,const int *index,const double *value,
    const int *pos,const int *from,lis_sa_bsr *m,int i,int *seen)
{
    int start=m->ptr[i],end=m->ptr[i+1],bs=m->br,j,k;
    for(k=start;k<end;++k) seen[m->idx[k]]=k;
    memset(m->val+(size_t)start*bs*bs,0,(size_t)(end-start)*bs*bs*sizeof(double));
    for(k=0;k<bs;++k) {
        int row=from?from[i*bs+k]:i*bs+k;
        if(row<0) { m->val[(size_t)seen[i]*bs*bs+k*bs+k]=1;continue; }
        for(j=ptr[row];j<ptr[row+1];++j) {
            int col=pos?pos[index[j]]:index[j],e=seen[col/bs];
            if(e<start || e>=end || m->idx[e]!=col/bs) return 0;
            m->val[(size_t)e*bs*bs+k*bs+col%bs]+=value[j];
        }
    }
    return 1;
}
static int *lis_sa_inverse_slots(int n,int slots,const int *pos)
{
    int i,*from=lis_sa_malloc((size_t)slots*sizeof(int));
    if(!from) return NULL;
    for(i=0;i<slots;++i) from[i]=-1;
    for(i=0;i<n;++i) from[pos[i]]=i;
    return from;
}

/* pos maps system unknowns to slots (NULL: identity). Empty slots become
 * decoupled unit rows, which never see a nonzero right-hand side. */
static int lis_sa_from_csr(int n,const int *ptr,const int *index,const double *value,
    int bs,int nn,const int *pos,lis_sa_bsr *m)
{
    int *from=NULL,threads=LIS_SA_THREADS(),pass,ok=1;
    size_t e;
    int *mark=lis_sa_malloc((size_t)threads*nn*sizeof(int));
    m->nr=m->nc=nn;m->br=m->bc=bs;
    m->ptr=lis_sa_malloc(((size_t)nn+1)*sizeof(int));
    if(pos) from=lis_sa_inverse_slots(n,nn*bs,pos);
    if(!mark || !m->ptr || (pos && !from)) { lis_sa_free(mark);lis_sa_free(from);return 0; }
    for(pass=0;pass<2 && ok;++pass) {
        for(e=0;e<(size_t)threads*nn;++e) mark[e]=-1;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
        {
            int *seen=mark+(size_t)LIS_SA_THREAD()*nn,i,j,p;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for(i=0;i<nn;++i) {
                int start=pass?m->ptr[i]:0,count=start;
                for(p=0;p<bs;++p) {
                  int row=from?from[i*bs+p]:i*bs+p;
                  for(j=row<0?0:ptr[row];j<(row<0?1:ptr[row+1]);++j) {
                    int col=row<0?i:(pos?pos[index[j]]:index[j])/bs;
                    if(!pass) { if(seen[col]!=i) { seen[col]=i;++count; } }
                    else if(seen[col]<start || seen[col]>=count || m->idx[seen[col]]!=col) {
                        seen[col]=count;m->idx[count++]=col;
                    }
                  }
                }
                if(!pass) { m->ptr[i+1]=count;continue; }
                qsort(m->idx+start,(size_t)(count-start),sizeof(int),lis_sa_int_compare);
                (void)lis_sa_csr_row(ptr,index,value,pos,from,m,i,seen);
            }
        }
        if(!pass) ok=lis_sa_bsr_reserve(m);
    }
    lis_sa_free(mark);lis_sa_free(from);
    return ok;
}

/* New values in the pattern of m. 0 if an entry has no place, or no memory. */
static int lis_sa_refill(int n,const int *ptr,const int *index,const double *value,
    const int *pos,lis_sa_bsr *m)
{
    int threads=LIS_SA_THREADS(),bad=0,*from=NULL;
    size_t e;
    int *mark=lis_sa_malloc((size_t)threads*m->nr*sizeof(int));
    if(pos) from=lis_sa_inverse_slots(n,m->nr*m->br,pos);
    if(!mark || (pos && !from)) { lis_sa_free(mark);lis_sa_free(from);return 0; }
    for(e=0;e<(size_t)threads*m->nr;++e) mark[e]=-1;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(+:bad)
#endif
    {
        int *seen=mark+(size_t)LIS_SA_THREAD()*m->nr,i;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<m->nr;++i) if(!bad && !lis_sa_csr_row(ptr,index,value,pos,from,m,i,seen)) ++bad;
    }
    lis_sa_free(mark);lis_sa_free(from);
    return !bad;
}

/* 1 when m holds exactly the CSR matrix, entry by entry. */
static int lis_sa_matches_csr(const lis_sa_bsr *m,int n,const int *ptr,const int *index,
    const double *value)
{
    int i,bs=m->br,bad=0;
    if(m->bc!=bs || n!=m->nr*bs || m->nc!=m->nr) return 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:bad)
#endif
    for(i=0;i<m->nr;++i) {
        int j,k,p,q,balance=0;
        for(p=0;p<bs && !bad;++p) {
            k=m->ptr[i];
            for(j=ptr[i*bs+p];j<ptr[i*bs+p+1];++j) {
                int c=index[j]/bs;
                if(k==m->ptr[i+1] || m->idx[k]>c) k=m->ptr[i];
                while(k<m->ptr[i+1] && m->idx[k]<c) ++k;
                if(k==m->ptr[i+1] || m->idx[k]!=c ||
                   m->val[((size_t)k*bs+p)*bs+index[j]%bs]!=value[j]) { ++bad;break; }
                balance+=value[j]!=0;
            }
        }
        for(k=m->ptr[i];k<m->ptr[i+1] && !bad;++k)
            for(q=0;q<bs*bs;++q) balance-=m->val[(size_t)k*bs*bs+q]!=0;
        if(balance) ++bad;
    }
    return !bad;
}

/* Gauss-Jordan with partial pivoting; a is destroyed. */
static int lis_sa_invert(double *a,double *inv,int n)
{
    int i,j,k,p;
    double top=0;
    for(i=0;i<n*n;++i) { if(!isfinite(a[i])) return 0;if(fabs(a[i])>top) top=fabs(a[i]);inv[i]=0; }
    for(i=0;i<n;++i) inv[i*n+i]=1;
    for(k=0;k<n;++k) {
        for(p=k,i=k+1;i<n;++i) if(fabs(a[i*n+k])>fabs(a[p*n+k])) p=i;
        if(!(fabs(a[p*n+k])>1e-14*top)) return 0;
        if(p!=k) for(j=0;j<n;++j) {
            double t=a[k*n+j];a[k*n+j]=a[p*n+j];a[p*n+j]=t;
            t=inv[k*n+j];inv[k*n+j]=inv[p*n+j];inv[p*n+j]=t;
        }
        { double d=1/a[k*n+k];for(j=0;j<n;++j) { a[k*n+j]*=d;inv[k*n+j]*=d; } }
#ifdef _OPENMP
#pragma omp parallel for private(j) schedule(static) if(n>128)
#endif
        for(i=0;i<n;++i) if(i!=k && a[i*n+k]!=0) {
            double f=a[i*n+k];
            for(j=k;j<n;++j) a[i*n+j]-=f*a[k*n+j];
            for(j=0;j<n;++j) inv[i*n+j]-=f*inv[k*n+j];
        }
    }
    return 1;
}

/* 3x3 by cofactors. Returns 0 when that may be inaccurate. */
static int lis_sa_invert3(const double *a,double *v)
{
    double top=0,det;
    int i;
    for(i=0;i<9;++i) if(fabs(a[i])>top) top=fabs(a[i]);
    v[0]=a[4]*a[8]-a[5]*a[7];v[1]=a[2]*a[7]-a[1]*a[8];v[2]=a[1]*a[5]-a[2]*a[4];
    v[3]=a[5]*a[6]-a[3]*a[8];v[4]=a[0]*a[8]-a[2]*a[6];v[5]=a[2]*a[3]-a[0]*a[5];
    v[6]=a[3]*a[7]-a[4]*a[6];v[7]=a[1]*a[6]-a[0]*a[7];v[8]=a[0]*a[4]-a[1]*a[3];
    det=a[0]*v[0]+a[1]*v[3]+a[2]*v[6];
    if(!(fabs(det)>1e-6*top*top*top) || !isfinite(det) || !isfinite(1/det)) return 0;
    for(i=0;i<9;++i) v[i]/=det;
    return 1;
}
static int lis_sa_diagonal(lis_sa_level *l)
{
    int i,bad=0,bs=l->A.br,s2=bs*bs;
    if(!l->dinv) l->dinv=lis_sa_malloc((size_t)l->A.nr*s2*sizeof(double));
    if(!l->dinv) return 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:bad)
#endif
    for(i=0;i<l->A.nr;++i) {
        double t[256];
        int k,found=0;
        for(k=l->A.ptr[i];k<l->A.ptr[i+1] && !found;++k) if(l->A.idx[k]==i) {
            memcpy(t,l->A.val+(size_t)k*s2,(size_t)s2*sizeof(double));found=1;
        }
        if(!found || (!(bs==3 && lis_sa_invert3(t,l->dinv+(size_t)i*s2)) && !lis_sa_invert(t,l->dinv+(size_t)i*s2,bs))) ++bad;
    }
    return !bad;
}
/* z = dinv*r */
static void lis_sa_scale(const lis_sa_level *l,const double *r,double *z)
{
    int i,bs=l->A.br;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if((long)l->A.nr*bs>4096)
#endif
    for(i=0;i<l->A.nr;++i) {
        const double *d=l->dinv+(size_t)i*bs*bs,*u=r+(size_t)i*bs;
        double *v=z+(size_t)i*bs;
        int p,q;
        for(p=0;p<bs;++p) { double s=0;for(q=0;q<bs;++q) s+=d[p*bs+q]*u[q];v[p]=s; }
    }
}
static double lis_sa_dot(const double *a,const double *b,int n)
{
    int i;double s=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:s) if(n>4096)
#endif
    for(i=0;i<n;++i) s+=a[i]*b[i];
    return s;
}
/* Largest eigenvalue of dinv*A by preconditioned Lanczos, with a margin.
 * Returns 0 unless the diagonal blocks act as positive definite. */
static double lis_sa_spectrum(const lis_sa_level *l)
{
    enum { STEPS=15 };
    int n=l->A.nr*l->A.br,i,j,steps=0;
    double alpha[STEPS],beta[STEPS+1],old=0,lo,hi;
    double *w=lis_sa_malloc((size_t)n*4*sizeof(double)),*v,*z,*u;
    unsigned seed=12345;
    if(!w) return 0;
    v=w+n;z=v+n;u=z+n;
    for(i=0;i<n;++i) { seed=seed*1103515245u+12345u;w[i]=(double)((seed>>16)&0x7fff)/16384.-1;v[i]=0; }
    for(j=0;j<STEPS;++j) {
        double b2;
        lis_sa_scale(l,w,z);
        b2=lis_sa_dot(w,z,n);
        if(!(b2>=0) || !isfinite(b2)) { lis_sa_free(w);return 0; }
        beta[j]=sqrt(b2);
        if(beta[j]<=1e-12*(j?beta[0]:0) || beta[j]==0) break;
        /* v_old in v; new v = w/beta, z scaled, then w = A z - beta v_old - alpha v */
        lis_sa_product(&l->A,0,NULL,1/beta[j],z,u);
        old=beta[j];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
        for(i=0;i<n;++i) { double t=w[i]/old;u[i]-=(j?old:0)*v[i];v[i]=t; }
        alpha[j]=lis_sa_dot(u,z,n)/old;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
        for(i=0;i<n;++i) w[i]=u[i]-alpha[j]*v[i];
        ++steps;
    }
    lis_sa_free(w);
    if(!steps) return 0;
    lo=0;hi=0;
    for(j=0;j<steps;++j) {
        double g=fabs(alpha[j])+(j?beta[j]:0)+(j+1<steps?beta[j+1]:0);
        if(g>hi) hi=g;
    }
    for(i=0;i<60;++i) { /* bisection on the Sturm count */
        double mid=.5*(lo+hi),d=1;int above=0;
        for(j=0;j<steps;++j) {
            d=alpha[j]-mid-(j?beta[j]*beta[j]/(d==0?1e-300:d):0);
            if(d>0) above=1;
        }
        if(above) lo=mid;else hi=mid;
    }
    return hi>0 && isfinite(hi)?1.1*hi:0;
}

/* Standard aggregation of nodes. agg[i]=-1 for nodes without neighbours,
 * which the smoother handles alone. */
static int lis_sa_aggregate(const lis_sa_bsr *A,double theta,int *agg,int *count)
{
    int n=A->nr,i,k,na=0,s2=A->br*A->br;
    double *norm=lis_sa_malloc((size_t)A->ptr[n]*sizeof(double)),*diag=lis_sa_malloc((size_t)n*sizeof(double));
    int *old=lis_sa_malloc((size_t)n*sizeof(int));
    if(!norm || !diag || !old) { lis_sa_free(norm);lis_sa_free(diag);lis_sa_free(old);return 0; }
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static)
#endif
    for(i=0;i<n;++i) {
        diag[i]=0;agg[i]=-2;
        for(k=A->ptr[i];k<A->ptr[i+1];++k) {
            const double *v=A->val+(size_t)k*s2;double s=0;int e;
            for(e=0;e<s2;++e) s+=v[e]*v[e];
            norm[k]=s;
            if(A->idx[k]==i) diag[i]=sqrt(s);
        }
    }
#define STRONG(i,k) (A->idx[k]!=(i) && norm[k]>0 && norm[k]>theta*theta*diag[i]*diag[A->idx[k]])
    for(i=0;i<n;++i) { /* roots whose strong neighbourhood is free */
        int any=0,free_=1,linked=0;
        for(k=A->ptr[i];k<A->ptr[i+1];++k) {
            if(A->idx[k]!=i && norm[k]>0) linked=1;
            if(STRONG(i,k)) { any=1;if(agg[A->idx[k]]>=0) free_=0; }
        }
        if(!linked) { agg[i]=-1;continue; }
        if(agg[i]!=-2 || !any || !free_) continue;
        agg[i]=na;
        for(k=A->ptr[i];k<A->ptr[i+1];++k) if(STRONG(i,k) && agg[A->idx[k]]==-2) agg[A->idx[k]]=na;
        ++na;
    }
    memcpy(old,agg,(size_t)n*sizeof(int));
    for(i=0;i<n;++i) if(old[i]==-2) { /* join the strongest neighbour */
        double best=0;
        for(k=A->ptr[i];k<A->ptr[i+1];++k) if(STRONG(i,k) && old[A->idx[k]]>=0) {
            double s=norm[k]/(diag[A->idx[k]]>0?diag[A->idx[k]]:1);
            if(s>best) { best=s;agg[i]=old[A->idx[k]]; }
        }
    }
    for(i=0;i<n;++i) if(agg[i]==-2) { /* leftovers with whatever is free */
        double best=0;int size=1;
        agg[i]=na;
        for(k=A->ptr[i];k<A->ptr[i+1];++k) if(STRONG(i,k) && agg[A->idx[k]]==-2) { agg[A->idx[k]]=na;++size; }
        if(size==1) for(k=A->ptr[i];k<A->ptr[i+1];++k)
            if(A->idx[k]!=i && norm[k]>best && agg[A->idx[k]]>=0 && agg[A->idx[k]]!=na) { best=norm[k];agg[i]=agg[A->idx[k]]; }
        if(agg[i]==na) ++na;
    }
#undef STRONG
    lis_sa_free(norm);lis_sa_free(diag);lis_sa_free(old);
    *count=na;
    return 1;
}

/* Orthonormal local modes: T is filled with one block per aggregated node,
 * coarse receives the triangular factors (na x m x m). */
static int lis_sa_tentative(int nn,int bs,int m,const int *agg,int na,
    const double *modes,lis_sa_bsr *T,double *coarse)
{
    int i,*start=NULL,*list=NULL,bad=0;
    T->nr=nn;T->nc=na;T->br=bs;T->bc=m;
    T->ptr=lis_sa_malloc(((size_t)nn+1)*sizeof(int));
    start=lis_sa_malloc(((size_t)na+2)*sizeof(int));list=lis_sa_malloc((size_t)nn*sizeof(int));
    if(!T->ptr || !start || !list) goto fail;
    memset(start,0,((size_t)na+2)*sizeof(int));
    for(i=0;i<nn;++i) { T->ptr[i+1]=agg[i]>=0;if(agg[i]>=0) ++start[agg[i]+2]; }
    if(!lis_sa_bsr_reserve(T)) goto fail;
    for(i=0;i<na;++i) start[i+2]+=start[i+1];
    for(i=0;i<nn;++i) if(agg[i]>=0) { list[start[agg[i]+1]++]=i;T->idx[T->ptr[i]]=agg[i]; }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,64) reduction(+:bad)
#endif
    for(i=0;i<na;++i) {
        int cnt=start[i+1]-start[i],rows=cnt*bs,p,q,e,pass;
        double *Q=malloc((size_t)rows*m*sizeof(double)),*R=coarse+(size_t)i*m*m;
        if(!Q) { ++bad;continue; }
        for(e=0;e<rows;++e) for(q=0;q<m;++q)
            Q[e*m+q]=modes[((size_t)list[start[i]+e/bs]*bs+e%bs)*m+q];
        memset(R,0,(size_t)m*m*sizeof(double));
        for(q=0;q<m;++q) {
            double before=0,after=0;
            for(e=0;e<rows;++e) before+=Q[e*m+q]*Q[e*m+q];
            for(pass=0;pass<2;++pass) for(p=0;p<q;++p) {
                double s=0;
                for(e=0;e<rows;++e) s+=Q[e*m+p]*Q[e*m+q];
                for(e=0;e<rows;++e) Q[e*m+q]-=s*Q[e*m+p];
                R[p*m+q]+=s;
            }
            for(e=0;e<rows;++e) after+=Q[e*m+q]*Q[e*m+q];
            if(after>1e-16*before && after>0) {
                R[q*m+q]=sqrt(after);
                for(e=0;e<rows;++e) Q[e*m+q]/=R[q*m+q];
            } else for(e=0;e<rows;++e) Q[e*m+q]=0;
        }
        for(e=0;e<cnt;++e)
            memcpy(T->val+(size_t)T->ptr[list[start[i]+e]]*bs*m,Q+(size_t)e*bs*m,(size_t)bs*m*sizeof(double));
        free(Q);
    }
    if(bad) goto fail;
    lis_sa_free(start);lis_sa_free(list);
    return 1;
fail:
    lis_sa_free(start);lis_sa_free(list);
    return 0;
}

/* Nodes without a strong coupling inside their aggregate, by the rule of
 * lis_sa_aggregate(). -1 without memory. */
static int lis_sa_stranded(const lis_sa_level *l,double theta)
{
    const lis_sa_bsr *A=&l->A,*T=&l->T;
    int i,s2=A->br*A->br,count=0;
    double *diag=lis_sa_malloc((size_t)A->nr*sizeof(double));
    if(!diag) return -1;
#define NORM2(k) double s=0;{const double *v=A->val+(size_t)(k)*s2;int e;for(e=0;e<s2;++e) s+=v[e]*v[e];}
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        int k;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<A->nr;++i) {
            diag[i]=0;
            for(k=A->ptr[i];k<A->ptr[i+1];++k) if(A->idx[k]==i) { NORM2(k) diag[i]=sqrt(s);break; }
        }
#ifdef _OPENMP
#pragma omp for schedule(static) reduction(+:count)
#endif
        for(i=0;i<A->nr;++i) {
            int found=0;
            if(T->ptr[i]==T->ptr[i+1]) continue;
            for(k=A->ptr[i];k<A->ptr[i+1] && !found;++k) {
                int j=A->idx[k];
                if(j==i || T->ptr[j]==T->ptr[j+1] || T->idx[T->ptr[j]]!=T->idx[T->ptr[i]]) continue;
                { NORM2(k) found=s>theta*theta*diag[i]*diag[j]; }
            }
            count+=!found;
        }
    }
#undef NORM2
    lis_sa_free(diag);
    return count;
}

/* P = (I - w dinv A) T with P holding A T on entry; its pattern covers T. */
static void lis_sa_smooth_prolongator(lis_sa_level *l)
{
    int i,b=l->A.br,m=l->P.bc;
    double w=4./3./(l->rho/1.1);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(i=0;i<l->A.nr;++i) {
        const double *d=l->dinv+(size_t)i*b*b;
        int j,p,c,e,at=l->T.ptr[i]<l->T.ptr[i+1]?l->T.idx[l->T.ptr[i]]:-1;
        for(j=l->P.ptr[i];j<l->P.ptr[i+1];++j) {
            double *v=l->P.val+(size_t)j*b*m,t[256];
            for(p=0;p<b;++p) for(c=0;c<m;++c) {
                double s=0;
                for(e=0;e<b;++e) s+=d[p*b+e]*v[e*m+c];
                t[p*m+c]=-w*s;
            }
            if(l->P.idx[j]==at) {
                const double *u=l->T.val+(size_t)l->T.ptr[i]*b*m;
                for(e=0;e<b*m;++e) t[e]+=u[e];
            }
            memcpy(v,t,(size_t)b*m*sizeof(double));
        }
    }
}

/* A mode that vanished on its aggregate leaves a zero row: make it a unit row. */
static void lis_sa_pin_dead(lis_sa_level *l)
{
    int i,j,q,m=l->A.br;
    for(i=0;i<l->A.nr;++i) for(q=0;q<m;++q) if(l->dead[(size_t)i*m+q])
        for(j=l->A.ptr[i];j<l->A.ptr[i+1];++j) if(l->A.idx[j]==i) l->A.val[((size_t)j*m+q)*m+q]=1;
}
/* Explicit inverse of the last level. */
static int lis_sa_coarse_inverse(lis_mfamg_sa *h,const char **why)
{
    const lis_sa_bsr *c=&h->level[h->nlevels-1].A;
    int n=c->nr*c->br,i,j,p,q,ok;
    double *dense=lis_sa_malloc((size_t)n*n*sizeof(double));
    h->nd=n;
    if(!h->inv) h->inv=lis_sa_malloc((size_t)n*n*sizeof(double));
    if(!dense || !h->inv) { lis_sa_free(dense);return 0; }
    memset(dense,0,(size_t)n*n*sizeof(double));
    for(i=0;i<c->nr;++i) for(j=c->ptr[i];j<c->ptr[i+1];++j) for(p=0;p<c->br;++p) for(q=0;q<c->br;++q)
        dense[((size_t)i*c->br+p)*n+(size_t)c->idx[j]*c->br+q]=c->val[((size_t)j*c->br+p)*c->br+q];
    ok=lis_sa_invert(dense,h->inv,n);
    if(!ok) *why="singular coarse matrix";
    lis_sa_free(dense);
    return ok;
}

/* node: label of the mesh node of every unknown, or NULL for consecutive
 * blocks of bs. why describes a refusal; NULL there means out of memory. */
static lis_mfamg_sa *lis_mfamg_sa_create(int rows,const int *ptr,const int *index,
    const double *value,int bs,const int *node,int m,const double *const *basis,
    int degree,const char **why)
{
    lis_mfamg_sa *h=lis_sa_malloc(sizeof(*h));
    double *modes=NULL,*next=NULL,theta=LIS_SA_THETA,total=0,first=0;
    int *agg=NULL,i,j,k,q,na,blocks=rows/bs;
    *why=NULL;
    if(!h) return NULL;
    memset(h,0,sizeof(*h));
    h->degree=degree;h->modes=m;h->n=rows;
    if(node) {
        h->pos=lis_sa_malloc((size_t)rows*sizeof(int));
        if(!h->pos || !(blocks=lis_sa_node_slots(rows,node,bs,h->pos))) goto fail;
        for(i=0;i<rows && h->pos[i]==i;++i);
        if(i==rows && blocks*bs==rows) { lis_sa_free(h->pos);h->pos=NULL; }
    }
    modes=lis_sa_malloc((size_t)blocks*bs*m*sizeof(double));
    if(!modes) goto fail;
    memset(modes,0,(size_t)blocks*bs*m*sizeof(double));
    for(q=0;q<m;++q) for(i=0;i<rows;++i) modes[(size_t)(h->pos?h->pos[i]:i)*m+q]=basis[q][i];
    if(!lis_sa_from_csr(rows,ptr,index,value,bs,blocks,h->pos,&h->level[0].A)) goto fail;
    for(k=0;;++k) {
        lis_sa_level *l=&h->level[k];
        lis_sa_bsr AP={0};
        int n=l->A.nr*l->A.br,ok;
        size_t bytes=(size_t)n*sizeof(double);
        h->nlevels=k+1;
        total+=(double)l->A.ptr[l->A.nr]*l->A.br*l->A.bc;
        if(!k) first=total;
        l->b=lis_sa_malloc(bytes);l->x=lis_sa_malloc(bytes);
        l->r=lis_sa_malloc(bytes);l->z=lis_sa_malloc(bytes);
        if(!l->b || !l->x || !l->r || !l->z) goto fail;
        if(n<=LIS_SA_COARSE) break;
        agg=lis_sa_malloc((size_t)l->A.nr*sizeof(int));
        if(!agg || !lis_sa_aggregate(&l->A,theta,agg,&na)) goto fail;
        theta*=.5;
        if(na<1 || (double)na*m>.8*n || k+1==LIS_MFAMG_SA_MAX_LEVELS) {
            if(n<=LIS_SA_DENSE) break;
            *why="coarsening stalled";goto fail;
        }
        if(!lis_sa_diagonal(l)) { *why="singular diagonal block";goto fail; }
        l->rho=lis_sa_spectrum(l);
        if(!(l->rho>0)) { *why="matrix is not positive definite";goto fail; }
        next=lis_sa_malloc((size_t)na*m*m*sizeof(double));
        if(!next || !lis_sa_tentative(l->A.nr,l->A.br,m,agg,na,modes,&l->T,next) ||
           !lis_sa_multiply(&l->A,&l->T,&l->P)) goto fail;
        l->theta=2*theta;
        if((l->stranded=lis_sa_stranded(l,l->theta))<0) goto fail;
        lis_sa_smooth_prolongator(l);
        ok=lis_sa_transpose(&l->P,&l->R) && lis_sa_multiply(&l->A,&l->P,&AP) &&
           lis_sa_multiply(&l->R,&AP,&h->level[k+1].A);
        l->ap_ptr=AP.ptr;l->ap_idx=AP.idx;lis_sa_free(AP.val);
        if(!ok) goto fail;
        h->level[k+1].dead=lis_sa_malloc((size_t)na*m);
        if(!h->level[k+1].dead) goto fail;
        for(i=0;i<na;++i) for(q=0;q<m;++q)
            h->level[k+1].dead[(size_t)i*m+q]=next[((size_t)i*m+q)*m+q]==0;
        lis_sa_pin_dead(&h->level[k+1]);
        lis_sa_free(modes);modes=next;next=NULL;
        lis_sa_free(agg);agg=NULL;
    }
    if(!lis_sa_coarse_inverse(h,why)) goto fail;
    h->complexity=total/first;
    lis_sa_free(modes);lis_sa_free(agg);
    return h;
fail:
    lis_sa_free(modes);lis_sa_free(next);lis_sa_free(agg);
    lis_mfamg_sa_free(h);
    return NULL;
}

/* New matrix values in an existing hierarchy. The aggregates, their local
 * modes and all patterns stay; the smoothed P, the level operators, diagonal
 * blocks, spectra and the coarse inverse follow the new values. Refused when
 * the new couplings cut a node off from its aggregate, as a closing contact or
 * a stiffness jump does; coarse levels may lose a few to rounding or drift.
 * After a refusal the hierarchy is partly updated and has to be replaced. */
static int lis_mfamg_sa_refresh(lis_mfamg_sa *h,const int *ptr,const int *index,const double *value)
{
    const char *why;
    int k;
    if(!lis_sa_refill(h->n,ptr,index,value,h->pos,&h->level[0].A)) return 0;
    for(k=0;k<h->nlevels-1;++k) {
        lis_sa_level *l=&h->level[k],*c=l+1;
        lis_sa_bsr AP;
        int ok=lis_sa_stranded(l,l->theta);
        if(ok<0 || ok>l->stranded+(k?l->A.nr/20:0) || !lis_sa_diagonal(l) || !((l->rho=lis_sa_spectrum(l))>0) ||
           !lis_sa_multiply_values(&l->A,&l->T,&l->P)) return 0;
        lis_sa_smooth_prolongator(l);
        AP.nr=l->A.nr;AP.nc=l->P.nc;AP.br=l->A.br;AP.bc=l->P.bc;
        AP.ptr=l->ap_ptr;AP.idx=l->ap_idx;
        AP.val=lis_sa_malloc((size_t)AP.ptr[AP.nr]*AP.br*AP.bc*sizeof(double));
        ok=AP.val && lis_sa_transpose(&l->P,&l->R) &&
           lis_sa_multiply_values(&l->A,&l->P,&AP) && lis_sa_multiply_values(&l->R,&AP,&c->A);
        lis_sa_free(AP.val);
        if(!ok) return 0;
        lis_sa_pin_dead(c);
    }
    return lis_sa_coarse_inverse(h,&why);
}

/* degree steps on l->x; r must hold b-A*x on entry, and is stale on return. */
static void lis_sa_smooth(const lis_mfamg_sa *h,lis_sa_level *l,int zero)
{
    int i,e,n=l->A.nr*l->A.br,bs=l->A.br;
    for(i=1;i<=h->degree;++i) {
        double c1,c2,beta;
        lis_sa_chebyshev(h->degree,i,l->rho,&c1,&c2,&beta);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
        for(e=0;e<l->A.nr;++e) {
            const double *d=l->dinv+(size_t)e*bs*bs,*r=l->r+(size_t)e*bs;
            double *z=l->z+(size_t)e*bs,*x=l->x+(size_t)e*bs;
            int p,q;
            for(p=0;p<bs;++p) {
                double s=0;
                for(q=0;q<bs;++q) s+=d[p*bs+q]*r[q];
                z[p]=i==1?c2*s:c1*z[p]+c2*s;
                x[p]=zero && i==1?beta*z[p]:x[p]+beta*z[p];
            }
        }
        if(i<h->degree) lis_sa_product(&l->A,1,l->r,-1,l->z,l->r);
    }
}
static void lis_mfamg_sa_apply(lis_mfamg_sa *h,const double *b,double *x)
{
    int k,i,j,n=h->level[0].A.nr*h->level[0].A.br;
    if(h->pos) {
        memset(h->level[0].b,0,(size_t)n*sizeof(double));
        for(i=0;i<h->n;++i) h->level[0].b[h->pos[i]]=b[i];
    } else memcpy(h->level[0].b,b,(size_t)n*sizeof(double));
    for(k=0;k<h->nlevels-1;++k) {
        lis_sa_level *l=&h->level[k];
        memcpy(l->r,l->b,(size_t)l->A.nr*l->A.br*sizeof(double));
        lis_sa_smooth(h,l,1);
        lis_sa_product(&l->A,1,l->b,-1,l->x,l->r);
        lis_sa_product(&l->R,0,NULL,1,l->r,h->level[k+1].b);
    }
    {
        lis_sa_level *l=&h->level[k];
        n=h->nd;
        for(i=0;i<n;++i) { double s=0;for(j=0;j<n;++j) s+=h->inv[(size_t)i*n+j]*l->b[j];l->x[i]=s; }
    }
    for(k=h->nlevels-2;k>=0;--k) {
        lis_sa_level *l=&h->level[k];
        lis_sa_product(&l->P,1,l->x,1,h->level[k+1].x,l->x);
        lis_sa_product(&l->A,1,l->b,-1,l->x,l->r);
        lis_sa_smooth(h,l,0);
    }
    if(h->pos) for(i=0;i<h->n;++i) x[i]=h->level[0].x[h->pos[i]];
    else memcpy(x,h->level[0].x,(size_t)h->n*sizeof(double));
}
