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
static void lis_mfamg_sa_single_free(lis_mfamg_sa *h);
static void lis_sa_zone_free(lis_sa_zone *z);
static void lis_sa_patch_free(lis_sa_patch *p);
static void lis_mfamg_sa_free(lis_mfamg_sa *h)
{
    int k;
    if(!h) return;
    for(k=0;k<LIS_MFAMG_SA_MAX_LEVELS;++k) {
        lis_sa_level *l=&h->level[k];
        lis_sa_bsr_free(&l->A);lis_sa_bsr_free(&l->P);lis_sa_bsr_free(&l->R);
        lis_sa_bsr_free(&l->T);lis_sa_free(l->dinv);lis_sa_free(l->b);lis_sa_free(l->x);
        lis_sa_free(l->r);lis_sa_free(l->z);lis_sa_free(l->top[0]);lis_sa_free(l->top[1]);
        lis_sa_free(l->ap_ptr);lis_sa_free(l->ap_idx);lis_sa_free(l->dead);
        lis_sa_free(l->group);lis_sa_zone_free(l->zone);
        lis_sa_patch_free(l->patch);
    }
    lis_mfamg_sa_single_free(h);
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

#define SA_REAL double
#define SA(name) lis_sa_##name##_d
#include "lis_mfamg_sa_cycle.inc"
#undef SA_REAL
#undef SA
#define SA_REAL float
#define SA(name) lis_sa_##name##_s
#include "lis_mfamg_sa_cycle.inc"
#undef SA_REAL
#undef SA
static void lis_sa_product(const lis_sa_bsr *m,double c,const double *u,double s,
    const double *x,double *y)
{
    lis_sa_product_d(m,m->val,c,u,s,x,y);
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
/* Constant sizes for solids: 3 unknowns per node, 3, 6 or, for shells, 12 modes. */
static void lis_sa_multiply_row(const lis_sa_bsr *a,const lis_sa_bsr *b,lis_sa_bsr *out,
    int i,int *seen)
{
    int br=a->br,m=a->bc,bc=b->bc;
    if(bc==6 && m==3 && br==3) lis_sa_multiply_row_sized(a,b,out,i,seen,3,3,6);
    else if(bc==6 && m==6 && br==6) lis_sa_multiply_row_sized(a,b,out,i,seen,6,6,6);
    else if(bc==6 && m==3 && br==6) lis_sa_multiply_row_sized(a,b,out,i,seen,6,3,6);
    else if(bc==3 && m==3 && br==3) lis_sa_multiply_row_sized(a,b,out,i,seen,3,3,3);
    else if(bc==12 && m==3 && br==3) lis_sa_multiply_row_sized(a,b,out,i,seen,3,3,12);
    else if(bc==12 && m==3 && br==12) lis_sa_multiply_row_sized(a,b,out,i,seen,12,3,12);
    else lis_sa_multiply_row_sized(a,b,out,i,seen,br,m,bc);
}
/* out = a*b into an existing pattern that covers the product. */
static int lis_sa_multiply_masked(const lis_sa_bsr *a,const lis_sa_bsr *b,lis_sa_bsr *out,const char *rows)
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
        for(i=0;i<a->nr;++i) if(!rows || rows[i]) lis_sa_multiply_row(a,b,out,i,seen);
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
    const int *pos,lis_sa_bsr *m,char *dirty)
{
    int threads=LIS_SA_THREADS(),bad=0,*from=NULL;
    size_t e,width=0;
    double *scratch=NULL;
    int *mark=lis_sa_malloc((size_t)threads*m->nr*sizeof(int));
    if(pos) from=lis_sa_inverse_slots(n,m->nr*m->br,pos);
    if(!mark || (pos && !from)) { lis_sa_free(mark);lis_sa_free(from);return 0; }
    if(dirty) {
        int i;
        for(i=0;i<m->nr;++i) {
            size_t len=(size_t)(m->ptr[i+1]-m->ptr[i])*m->br*m->br;
            if(len>width) width=len;
        }
        if(width>0 && width<=((size_t)-1)/sizeof(double)/threads)
            scratch=lis_sa_malloc(width*threads*sizeof(double));
        if(!scratch) memset(dirty,1,(size_t)m->nr);
    }
    for(e=0;e<(size_t)threads*m->nr;++e) mark[e]=-1;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(+:bad)
#endif
    {
        int *seen=mark+(size_t)LIS_SA_THREAD()*m->nr,i;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(i=0;i<m->nr;++i) {
            size_t bytes=(size_t)(m->ptr[i+1]-m->ptr[i])*m->br*m->br*sizeof(double);
            double *row=m->val+(size_t)m->ptr[i]*m->br*m->br;
            double *old=scratch?scratch+width*LIS_SA_THREAD():NULL;
            if(old) memcpy(old,row,bytes);
            if(!lis_sa_csr_row(ptr,index,value,pos,from,m,i,seen)) ++bad;
            if(old) dirty[i]=memcmp(old,row,bytes)!=0;
        }
    }
    lis_sa_free(mark);lis_sa_free(from);
    lis_sa_free(scratch);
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

static void lis_sa_eliminate(double *a,double *inv,int n,int k,int i)
{
    double f=a[i*n+k];
    int j;
    if(i==k || f==0) return;
    for(j=k;j<n;++j) a[i*n+j]-=f*a[k*n+j];
    for(j=0;j<n;++j) inv[i*n+j]-=f*inv[k*n+j];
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
        /* No region at all for the small blocks inverted within one: even a
         * team of one thread is set up and torn down at every pivot. */
        if(n>128 && !omp_in_parallel()) {
#pragma omp parallel for schedule(static)
            for(i=0;i<n;++i) lis_sa_eliminate(a,inv,n,k,i);
            continue;
        }
#endif
        for(i=0;i<n;++i) lis_sa_eliminate(a,inv,n,k,i);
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
static int lis_sa_diagonal(lis_sa_level *l,const char *dirty)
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
        if(dirty && !dirty[i]) continue;
        for(k=l->A.ptr[i];k<l->A.ptr[i+1] && !found;++k) if(l->A.idx[k]==i) {
            memcpy(t,l->A.val+(size_t)k*s2,(size_t)s2*sizeof(double));found=1;
        }
        if(!found || (!(bs==3 && lis_sa_invert3(t,l->dinv+(size_t)i*s2)) && !lis_sa_invert(t,l->dinv+(size_t)i*s2,bs))) ++bad;
    }
    return !bad;
}
/* Contact zone. A penalty spring adds a stiff block of low rank to two nodes.
 * Pointwise smoothers then need many steps for the motion that leaves the
 * springs unstrained, so the nodes joined by them are smoothed together, with
 * an exact solve on their submatrix. Couplings within a material stay below
 * the stiffness of their nodes unless the elements are very thin; the
 * threshold rises until at most a quarter of the nodes is in the zone. */
#define LIS_SA_STIFF 1.     /* coupling over the softest stiffness of its nodes */
static void lis_sa_zone_free(lis_sa_zone *z)
{
    if(!z) return;
    lis_sa_free(z->node);lis_sa_free(z->at);lis_sa_free(z->ptr);lis_sa_free(z->idx);
    lis_sa_free(z->val);lis_sa_free(z->dinv);lis_sa_free(z->w);lis_free(z);
}

/* Minimum degree elimination of the zone graph. The neighbours left at the
 * elimination of a node are its column of L. 0: no memory or too much fill. */
static int lis_sa_zone_order(const lis_sa_bsr *A,lis_sa_zone *z,const int *list,long long limit)
{
    int n=z->n,i,j,k,v,low=0,count=0,ok=0,*work=NULL,*head=NULL,*next=NULL,*prev=NULL,*rank=NULL;
    int *len=NULL,*mark=NULL,**adj=NULL,*size=NULL;
    long long fill=0;
    adj=lis_sa_malloc((size_t)n*sizeof(*adj));
    if(!adj) return 0;
    for(i=0;i<n;++i) adj[i]=NULL;
    work=lis_sa_malloc((size_t)n*7*sizeof(int));
    if(!work) goto done;
    head=work;next=head+n;prev=next+n;rank=prev+n;len=rank+n;mark=len+n;size=mark+n;
    for(i=0;i<n;++i) { head[i]=-1;rank[i]=-1;mark[i]=-1; }
#define UNLINK(v) do { if(prev[v]>=0) next[prev[v]]=next[v];else head[len[v]]=next[v]; \
    if(next[v]>=0) prev[next[v]]=prev[v]; } while(0)
#define LINK(v) do { prev[v]=-1;next[v]=head[len[v]];if(next[v]>=0) prev[next[v]]=v;head[len[v]]=v; } while(0)
    for(i=0;i<n;++i) {
        int row=list[i];
        size[i]=A->ptr[row+1]-A->ptr[row];len[i]=0;
        adj[i]=lis_sa_malloc((size_t)size[i]*sizeof(int));
        if(!adj[i]) goto done;
        for(k=A->ptr[row];k<A->ptr[row+1];++k) {
            j=z->at[A->idx[k]];
            if(j>=0 && j!=i) adj[i][len[i]++]=j;
        }
        LINK(i);
    }
    while(count<n) {
        int *c;
        while(low<n && head[low]<0) ++low;
        v=head[low];c=adj[v];UNLINK(v);
        rank[v]=count;z->node[count++]=v;fill+=len[v];
        if(fill>limit) goto done;
        for(i=0;i<len[v];++i) {     /* the neighbours become a clique */
            int u=c[i],m=0;
            UNLINK(u);
            for(j=0;j<len[u];++j) if(adj[u][j]!=v) { adj[u][m]=adj[u][j];mark[adj[u][m++]]=u; }
            mark[u]=u;
            if(m+len[v]>size[u]) {
                int *t=lis_sa_malloc((size_t)(m+len[v])*2*sizeof(int));
                if(!t) goto done;
                memcpy(t,adj[u],(size_t)m*sizeof(int));lis_sa_free(adj[u]);
                adj[u]=t;size[u]=2*(m+len[v]);
            }
            for(j=0;j<len[v];++j) if(mark[c[j]]!=u) { mark[c[j]]=u;adj[u][m++]=c[j]; }
            len[u]=m;
            LINK(u);
            if(m<low) low=m;
        }
        for(i=0;i<len[v];++i) mark[c[i]]=-1;
    }
#undef LINK
#undef UNLINK
    if(!(z->idx=lis_sa_malloc((size_t)fill*sizeof(int)))) goto done;
    z->ptr[0]=0;
    for(i=0;i<n;++i) {
        v=z->node[i];
        for(j=0;j<len[v];++j) z->idx[z->ptr[i]+j]=rank[adj[v][j]];
        z->ptr[i+1]=z->ptr[i]+len[v];
        qsort(z->idx+z->ptr[i],(size_t)len[v],sizeof(int),lis_sa_int_compare);
    }
    for(i=0;i<n;++i) z->node[i]=list[z->node[i]];
    for(i=0;i<n;++i) z->at[z->node[i]]=i;
    ok=1;
done:
    for(i=0;i<n;++i) lis_sa_free(adj[i]);
    lis_sa_free(adj);lis_sa_free(work);
    return ok;
}

static int lis_sa_zone_factor(const lis_sa_bsr *A,lis_sa_zone *z)
{
    int n=z->n,bs=z->bs,s2=bs*bs,i,j,k,p,q,e,ok=0;
    int *seen=lis_sa_malloc((size_t)n*sizeof(int));
    double *d=z->dinv,t[256],*u=NULL;
    if(!seen) return 0;
    for(i=0,j=1;i<n;++i) if(z->ptr[i+1]-z->ptr[i]>j) j=z->ptr[i+1]-z->ptr[i];
    if(!(u=lis_sa_malloc((size_t)j*s2*sizeof(double)))) goto done;
    memset(z->val,0,(size_t)z->ptr[n]*s2*sizeof(double));
    for(k=0;k<n;++k) {              /* column k of the submatrix */
        int row=z->node[k];
        for(j=z->ptr[k];j<z->ptr[k+1];++j) seen[z->idx[j]]=j;
        for(e=A->ptr[row];e<A->ptr[row+1];++e) {
            const double *v=A->val+(size_t)e*s2;
            i=z->at[A->idx[e]];
            if(i==k) memcpy(d+(size_t)k*s2,v,(size_t)s2*sizeof(double));
            else if(i>k) {
                double *w=z->val+(size_t)seen[i]*s2;
                for(p=0;p<bs;++p) for(q=0;q<bs;++q) w[p*bs+q]=v[q*bs+p];
            }
        }
    }
    for(k=0;k<n;++k) {
        memcpy(t,d+(size_t)k*s2,(size_t)s2*sizeof(double));
        if(!lis_sa_invert(t,d+(size_t)k*s2,bs)) goto done;
        for(p=0;p<bs;++p) if(!(d[(size_t)k*s2+p*bs+p]>0)) goto done;
        for(i=z->ptr[k];i<z->ptr[k+1];++i) {    /* L = B dinv, u = B */
            double *w=z->val+(size_t)i*s2,*b=u+(size_t)(i-z->ptr[k])*s2;
            memcpy(b,w,(size_t)s2*sizeof(double));
            for(p=0;p<bs;++p) for(q=0;q<bs;++q) {
                double s=0;
                for(e=0;e<bs;++e) s+=b[p*bs+e]*d[(size_t)k*s2+e*bs+q];
                w[p*bs+q]=s;
            }
        }
        for(j=z->ptr[k];j<z->ptr[k+1];++j) {    /* column c -= L(.,k) B(c,k)^T */
            int c=z->idx[j];
            const double *b=u+(size_t)(j-z->ptr[k])*s2;
            for(i=z->ptr[c];i<z->ptr[c+1];++i) seen[z->idx[i]]=i;
            for(i=j;i<z->ptr[k+1];++i) {
                const double *a=z->val+(size_t)i*s2;
                double *w=i==j?d+(size_t)c*s2:z->val+(size_t)seen[z->idx[i]]*s2;
                for(p=0;p<bs;++p) for(q=0;q<bs;++q) {
                    double s=0;
                    for(e=0;e<bs;++e) s+=a[p*bs+e]*b[q*bs+e];
                    w[p*bs+q]-=s;
                }
            }
        }
    }
    ok=1;
done:
    lis_sa_free(seen);lis_sa_free(u);
    return ok;
}


/* Finds and factors the zone of l; dinv must be current. Without stiff
 * springs, with too many of them, or without memory there is no zone and the
 * block diagonal smooths alone. */
static void lis_sa_zone_setup(const lis_mfamg_sa *h,lis_sa_level *l)
{
    const lis_sa_bsr *A=&l->A;
    lis_sa_zone *z;
    int n=A->nr,bs=A->br,s2=bs*bs,i,k,m=0,*list=NULL,*from=NULL,ok=0;
    double *soft,limit;
    lis_sa_zone_free(l->zone);l->zone=NULL;
    if(bs==1) return;
    soft=lis_sa_malloc((size_t)n*sizeof(double));
    z=lis_sa_malloc(sizeof(*z));
    if(z) { memset(z,0,sizeof(*z));z->bs=bs;z->at=lis_sa_malloc((size_t)n*sizeof(int)); }
    if(!soft || !z || !z->at || (h->pos && !(from=lis_sa_inverse_slots(h->n,n*bs,h->pos)))) goto done;
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static)
#endif
    for(i=0;i<n;++i) {  /* about the smallest eigenvalue of the diagonal block */
        double s=0;
        for(k=0;k<s2;++k) if(!from || from[i*bs+k/bs]>=0)  /* not the unit rows of empty slots */
            s+=l->dinv[(size_t)i*s2+k]*l->dinv[(size_t)i*s2+k];
        soft[i]=1/sqrt(s);
    }
    for(limit=LIS_SA_STIFF;limit<1e6;limit*=10) {
        m=0;
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static) reduction(+:m)
#endif
        for(i=0;i<n;++i) for(z->at[i]=-1,k=A->ptr[i];k<A->ptr[i+1];++k) if(A->idx[k]!=i) {
            const double *v=A->val+(size_t)k*s2;
            double s=0;
            int e;
            for(e=0;e<s2;++e) s+=v[e]*v[e];
            if(s>limit*limit*soft[i]*soft[A->idx[k]]) { z->at[i]=0;++m;break; }
        }
        if(m<=n/4) break;
    }
    if(!m || m>n/4 || !(list=lis_sa_malloc((size_t)m*sizeof(int)))) goto done;
    for(i=0,k=0;i<n;++i) if(!z->at[i]) { z->at[i]=k;list[k++]=i; }
    z->n=m;
    z->node=lis_sa_malloc((size_t)m*sizeof(int));z->ptr=lis_sa_malloc(((size_t)m+1)*sizeof(int));
    for(i=0;i<m;++i) for(k=A->ptr[list[i]];k<A->ptr[list[i]+1];++k) {
        const double *v=A->val+(size_t)k*s2;
        double s=0;
        int e;
        for(e=0;e<s2;++e) s+=v[e]*v[e];
        s=sqrt(s)/soft[list[i]];
        if(!isfinite(s)) z->stiff=HUGE_VAL;
        else if(s>z->stiff) z->stiff=s;
    }
    if(!z->node || !z->ptr || !lis_sa_zone_order(A,z,list,A->ptr[n])) goto done;
    z->val=lis_sa_malloc((size_t)z->ptr[m]*s2*sizeof(double));
    z->dinv=lis_sa_malloc((size_t)m*s2*sizeof(double));z->w=lis_sa_malloc((size_t)m*bs*sizeof(double));
    ok=z->val && z->dinv && z->w && lis_sa_zone_factor(A,z);
done:
    lis_sa_free(soft);lis_sa_free(list);lis_sa_free(from);
    if(ok) l->zone=z;else lis_sa_zone_free(z);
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
    if(l->patch) lis_sa_patch_solve_d(l->patch,l->patch->inv,bs,r,0,1,z);
    if(l->zone) {
        lis_sa_zone_solve_d(l->zone,r);
        for(i=0;i<l->zone->n;++i)
            memcpy(z+(size_t)l->zone->node[i]*bs,l->zone->w+(size_t)i*bs,(size_t)bs*sizeof(double));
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
 * Returns 0 unless the diagonal blocks act as positive definite. top, if
 * given, receives the leading vector; with warm set it also starts from it,
 * together with a random part that finds a mode the old one does not have. */
#define LIS_SA_LANCZOS 15
#define LIS_SA_LANCZOS_WARM 5
static double lis_sa_lanczos(const lis_sa_level *l,double *top,int warm)
{
    int n=l->A.nr*l->A.br,i,j,steps=0,limit=warm?LIS_SA_LANCZOS_WARM:LIS_SA_LANCZOS;
    double alpha[LIS_SA_LANCZOS],beta[LIS_SA_LANCZOS+1],s[LIS_SA_LANCZOS],lo,hi;
    double *w=lis_sa_malloc((size_t)n*(3+limit)*sizeof(double)),*z,*u,*V;
    unsigned seed=12345;
    if(!w) return 0;
    z=w+n;u=z+n;V=u+n;
    for(i=0;i<n;++i) { seed=seed*1103515245u+12345u;w[i]=(double)((seed>>16)&0x7fff)/16384.-1; }
    if(warm) {
        double a,b,c;           /* equal parts in the inner product of dinv */
        lis_sa_scale(l,w,z);a=lis_sa_dot(w,z,n);
        lis_sa_scale(l,top,z);b=lis_sa_dot(top,z,n);
        c=a>0 && b>0?sqrt(b/a):1;
        for(i=0;i<n;++i) w[i]=top[i]+c*w[i];
    }
    for(j=0;j<limit;++j) {
        double b2,*v=V+(size_t)j*n,*old=j?v-n:NULL;
        lis_sa_scale(l,w,z);
        b2=lis_sa_dot(w,z,n);
        if(!(b2>=0) || !isfinite(b2)) { lis_sa_free(w);return 0; }
        beta[j]=sqrt(b2);
        if(beta[j]<=1e-12*(j?beta[0]:0) || beta[j]==0) break;
        /* v = w/beta, then w = A z - beta v_old - alpha v */
        lis_sa_product(&l->A,0,NULL,1/beta[j],z,u);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
        for(i=0;i<n;++i) { v[i]=w[i]/beta[j];if(old) u[i]-=beta[j]*old[i]; }
        alpha[j]=lis_sa_dot(u,z,n)/beta[j];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n>4096)
#endif
        for(i=0;i<n;++i) w[i]=u[i]-alpha[j]*v[i];
        ++steps;
    }
    if(!steps) { lis_sa_free(w);return 0; }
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
    if(top && hi>0 && isfinite(hi)) {
        for(j=0;j<steps;++j)
            s[j]=j?((hi-alpha[j-1])*s[j-1]-(j>1?beta[j-1]*s[j-2]:0))/beta[j]:1;
#ifdef _OPENMP
#pragma omp parallel for private(j) schedule(static) if(n>4096)
#endif
        for(i=0;i<n;++i) {
            double t=0;
            for(j=0;j<steps;++j) t+=s[j]*V[(size_t)j*n+i];
            top[i]=t;
        }
    }
    lis_sa_free(w);
    return hi>0 && isfinite(hi)?1.1*hi:0;
}
/* A short run from the previous vector is enough while the estimate stays
 * near that of the last full run. */
static double lis_sa_spectrum(lis_sa_level *l)
{
    int w=l->patch!=NULL;
    double rho=0;
    if(!l->top[w]) { l->last[w]=0;l->top[w]=lis_sa_malloc((size_t)l->A.nr*l->A.br*sizeof(double)); }
    if(l->top[w] && l->last[w]>0) {
        rho=lis_sa_lanczos(l,l->top[w],1);
        if(rho>=.98*l->last[w] && rho<=1.05*l->last[w]) return rho;
    }
    return l->last[w]=lis_sa_lanczos(l,l->top[w],0);
}

/* Tight groups. Nodes through a thin wall are coupled to each other far more
 * than to the rest, and pointwise smoothers damp their common motion slowly.
 * Nodes whose unknowns share a coupling above LIS_SA_TIGHT, relative to their
 * diagonal entries, are joined strongest first and smoothed as one block, on
 * the finest level only. Nodes of the contact zone stay out. A refresh may only
 * split the groups of the setup: they determine the pattern of P. */
#define LIS_SA_TIGHT .5
#define LIS_SA_GROUP 8      /* nodes in a group at most */
static void lis_sa_patch_free(lis_sa_patch *t)
{
    if(!t) return;
    lis_sa_free(t->ptr);lis_sa_free(t->node);lis_sa_free(t->in);
    lis_sa_free(t->at);lis_sa_free(t->inv);lis_free(t);
}
typedef struct { double s;int a,b; } lis_sa_edge;
static int lis_sa_edge_compare(const void *a,const void *b)
{
    const lis_sa_edge *p=a,*q=b;
    if(p->s!=q->s) return p->s<q->s?1:-1;
    if(p->a!=q->a) return p->a<q->a?-1:1;
    return (p->b>q->b)-(p->b<q->b);
}
/* Couplings above LIS_SA_TIGHT between nodes i<j. NULL without any or without
 * memory. d holds the diagonal entries of A. */
static lis_sa_edge *lis_sa_tight_edges(const lis_sa_level *l,const double *d,size_t *count)
{
    const lis_sa_bsr *A=&l->A;
    int i,k,p,q,bs=A->br;
    size_t n=0,room=0;
    lis_sa_edge *e=NULL;
    for(i=0;i<A->nr;++i) for(k=A->ptr[i];k<A->ptr[i+1];++k) {
        const double *v=A->val+(size_t)k*bs*bs;
        int j=A->idx[k];
        double s=0;
        if(j<=i || (l->group && l->group[i]!=l->group[j]) ||
           (l->zone && (l->zone->at[i]>=0 || l->zone->at[j]>=0))) continue;
        for(p=0;p<bs;++p) for(q=0;q<bs;++q) {
            double t=d[(size_t)i*bs+p]*d[(size_t)j*bs+q],u=v[p*bs+q]*v[p*bs+q];
            if(t>0 && u>s*t) s=u/t;
        }
        if(!(s>LIS_SA_TIGHT*LIS_SA_TIGHT) || !isfinite(s)) continue;
        if(n==room) {
            lis_sa_edge *w=lis_sa_malloc((room=room?2*room:1024)*sizeof(*w));
            if(w && n) memcpy(w,e,n*sizeof(*w));
            lis_sa_free(e);e=w;
            if(!e) return NULL;
        }
        e[n].s=s;e[n].a=i;e[n++].b=j;
    }
    *count=n;
    return e;
}
static int lis_sa_root(int *up,int i)
{
    while(up[i]!=i) i=up[i]=up[up[i]];
    return i;
}
/* Finds the groups of l and inverts their submatrices. l->rho has to be
 * current; it keeps describing the block diagonal, which also smooths P. */
static void lis_sa_patch_setup(lis_sa_level *l)
{
    const lis_sa_bsr *A=&l->A;
    int n=A->nr,bs=A->br,s2=bs*bs,i,k,p,g,bad=0;
    int *up=NULL,*size=NULL,*local=NULL;
    double *d=NULL,*dense=NULL;
    size_t edges=0,m;
    lis_sa_edge *e=NULL;
    lis_sa_patch *t=NULL;
    lis_sa_patch_free(l->patch);l->patch=NULL;
    if(bs==1) return;
    d=lis_sa_malloc((size_t)n*bs*sizeof(double));
    if(!d) return;
    memset(d,0,(size_t)n*bs*sizeof(double));
    for(i=0;i<n;++i) for(k=A->ptr[i];k<A->ptr[i+1];++k) if(A->idx[k]==i)
        for(p=0;p<bs;++p) d[(size_t)i*bs+p]=A->val[((size_t)k*bs+p)*bs+p];
    e=lis_sa_tight_edges(l,d,&edges);
    lis_sa_free(d);
    if(!e) return;
    qsort(e,edges,sizeof(*e),lis_sa_edge_compare);
    up=lis_sa_malloc((size_t)n*sizeof(int));size=lis_sa_malloc((size_t)n*sizeof(int));
    local=lis_sa_malloc((size_t)n*sizeof(int));t=lis_sa_malloc(sizeof(*t));
    if(t) memset(t,0,sizeof(*t));
    if(!up || !size || !local || !t) goto done;
    for(i=0;i<n;++i) { up[i]=i;size[i]=1; }
    for(m=0;m<edges;++m) {
        int a=lis_sa_root(up,e[m].a),b=lis_sa_root(up,e[m].b),c=a<b?a:b;
        if(a==b || size[a]+size[b]>LIS_SA_GROUP) continue;
        up[a+b-c]=c;size[c]=size[a]+size[b];
    }
    for(i=0,k=0;i<n;++i) if(up[i]==i && size[i]>1) { ++t->n;k+=size[i]; }
    t->ptr=lis_sa_malloc(((size_t)t->n+1)*sizeof(int));t->node=lis_sa_malloc((size_t)k*sizeof(int));
    t->in=lis_sa_malloc((size_t)n*sizeof(int));t->at=lis_sa_malloc(((size_t)t->n+1)*sizeof(size_t));
    if(!t->ptr || !t->node || !t->in || !t->at) goto done;
    t->ptr[0]=0;t->at[0]=0;
    for(i=0,g=0;i<n;++i) if(up[i]==i && size[i]>1) {
        t->ptr[g+1]=t->ptr[g]+size[i];t->at[g+1]=t->at[g]+(size_t)size[i]*size[i]*s2;
        size[i]=-g-1;local[i]=0;++g;            /* root: group number and nodes so far */
    }
    for(i=0;i<n;++i) {                          /* a root comes before its nodes */
        int a=lis_sa_root(up,i);
        t->in[i]=size[a]<0;
        if(t->in[i]) { k=local[a]++;t->node[t->ptr[-size[a]-1]+k]=i; }
    }
    for(g=0;g<t->n;++g) for(i=t->ptr[g];i<t->ptr[g+1];++i) local[t->node[i]]=i;
    t->inv=lis_sa_malloc(t->at[t->n]*sizeof(double));dense=lis_sa_malloc(t->at[t->n]*sizeof(double));
    if(!t->inv || !dense) goto done;
#ifdef _OPENMP
#pragma omp parallel for private(i,k,p) schedule(static) reduction(+:bad)
#endif
    for(g=0;g<t->n;++g) {
        int first=t->ptr[g],last=t->ptr[g+1],w=(last-first)*bs,q;
        double *u=dense+t->at[g],*v=t->inv+t->at[g];
        memset(u,0,(size_t)w*w*sizeof(double));
        for(i=first;i<last;++i) for(k=A->ptr[t->node[i]];k<A->ptr[t->node[i]+1];++k) {
            int j=A->idx[k],c=local[j];
            if(!t->in[j] || c<first || c>=last) continue;
            for(p=0;p<bs;++p) for(q=0;q<bs;++q)
                u[((i-first)*bs+p)*w+(c-first)*bs+q]=A->val[((size_t)k*bs+p)*bs+q];
        }
        if(!lis_sa_invert(u,v,w)) { ++bad;continue; }
        for(p=0;p<w;++p) if(!(v[p*w+p]>0)) { ++bad;break; }
    }
    if(bad) goto done;
    l->patch=t;t=NULL;
    l->patch->rho=lis_sa_spectrum(l);
    if(!(l->patch->rho>0)) { t=l->patch;l->patch=NULL; }
done:
    lis_sa_free(up);lis_sa_free(size);lis_sa_free(local);lis_sa_free(e);lis_sa_free(dense);
    lis_sa_patch_free(t);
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

/* Aggregates that keep the groups of l whole: a wall is then coarsened like a
 * surface. The matrix of the groups is the sum of their blocks, as if every group
 * were one node: the stiffness inside a group cancels and does not make the
 * couplings between groups look weak. l->group receives the group of every node. */
static int lis_sa_aggregate_groups(lis_sa_level *l,double theta,int *agg,int *count)
{
    const lis_sa_bsr *A=&l->A;
    const lis_sa_patch *t=l->patch;
    lis_sa_bsr Q={0};
    int n=A->nr,s2=A->br*A->br,i,j,k,g,ng=0,ok=0;
    int *id=NULL,*start=NULL,*list=NULL,*seen=NULL;
    if(!t) return lis_sa_aggregate(A,theta,agg,count);
    id=l->group=lis_sa_malloc((size_t)n*sizeof(int));start=lis_sa_malloc(((size_t)n+1)*sizeof(int));
    list=lis_sa_malloc((size_t)n*sizeof(int));seen=lis_sa_malloc((size_t)n*sizeof(int));
    if(!id || !start || !list || !seen) goto done;
    /* numbered by the first node, which leads the list of its group */
    for(i=0;i<n;++i) id[i]=-1;
    for(g=0;g<t->n;++g) seen[t->node[t->ptr[g]]]=g;
    for(i=0,k=0;i<n;++i) if(id[i]<0) {
        start[ng]=k;
        if(t->in[i]) for(g=seen[i],j=t->ptr[g];j<t->ptr[g+1];++j) list[k++]=t->node[j];
        else list[k++]=i;
        for(j=start[ng];j<k;++j) id[list[j]]=ng;
        ++ng;
    }
    start[ng]=k;
    Q.nr=Q.nc=ng;Q.br=Q.bc=A->br;
    /* Count the quotient graph before allocating its blocks. A large group
     * may collapse many fine-grid entries; do not reserve a whole extra A. */
    Q.ptr=lis_sa_malloc(((size_t)ng+1)*sizeof(int));
    if(!Q.ptr) goto done;
    for(i=0;i<ng;++i) seen[i]=-1;
    for(g=0;g<ng;++g) {
        int entries=0;
        for(i=start[g];i<start[g+1];++i) for(k=A->ptr[list[i]];k<A->ptr[list[i]+1];++k) {
            int c=id[A->idx[k]];
            if(seen[c]!=g) {seen[c]=g;++entries;}
        }
        Q.ptr[g+1]=entries;
    }
    if(!lis_sa_bsr_reserve(&Q)) goto done;
    for(i=0;i<ng;++i) seen[i]=-1;
    for(g=0;g<ng;++g) {
        int at=Q.ptr[g];
        for(i=start[g];i<start[g+1];++i) for(k=A->ptr[list[i]];k<A->ptr[list[i]+1];++k) {
            const double *v=A->val+(size_t)k*s2;
            double *w;
            int e,c=id[A->idx[k]];
            if(seen[c]<Q.ptr[g]) {
                if(at>=Q.ptr[g+1]) goto done;
                seen[c]=at;Q.idx[at]=c;
                memset(Q.val+(size_t)at++*s2,0,(size_t)s2*sizeof(double));
            }
            w=Q.val+(size_t)seen[c]*s2;
            for(e=0;e<s2;++e) w[e]+=v[e];
        }
        /* The counted pattern must cover every contribution. */
        if(at!=Q.ptr[g+1]) goto done;
    }
    ok=lis_sa_aggregate(&Q,theta,list,count);
    if(ok) for(i=0;i<n;++i) agg[i]=list[id[i]];
done:
    lis_sa_bsr_free(&Q);
    lis_sa_free(start);lis_sa_free(list);lis_sa_free(seen);
    return ok;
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

/* The same with the inverses of the groups, which spread over all their nodes.
 * AT holds A T. The pattern of P is found at the first call. */
static int lis_sa_smooth_groups(lis_sa_level *l,const lis_sa_bsr *AT)
{
    const lis_sa_patch *t=l->patch;
    lis_sa_bsr G={0};
    int n=l->A.nr,bs=l->A.br,s2=bs*bs,i,j,g,p,q,m=AT->bc;
    double w=4./3./(t->rho/1.1);
    G.nr=G.nc=n;G.br=G.bc=bs;G.ptr=lis_sa_malloc(((size_t)n+1)*sizeof(int));
    if(!G.ptr) return 0;
    for(i=0;i<n;++i) G.ptr[i+1]=1;
    for(g=0;g<t->n;++g) for(i=t->ptr[g];i<t->ptr[g+1];++i) G.ptr[t->node[i]+1]=t->ptr[g+1]-t->ptr[g];
    if(!lis_sa_bsr_reserve(&G)) { lis_sa_bsr_free(&G);return 0; }
    for(i=0;i<n;++i) if(!t->in[i]) {
        G.idx[G.ptr[i]]=i;memcpy(G.val+(size_t)G.ptr[i]*s2,l->dinv+(size_t)i*s2,(size_t)s2*sizeof(double));
    }
    for(g=0;g<t->n;++g) {
        int c=t->ptr[g+1]-t->ptr[g];const double *v=t->inv+t->at[g];
        for(i=0;i<c;++i) for(j=0;j<c;++j) {
            int k=G.ptr[t->node[t->ptr[g]+i]]+j;
            G.idx[k]=t->node[t->ptr[g]+j];
            for(p=0;p<bs;++p) for(q=0;q<bs;++q) G.val[((size_t)k*bs+p)*bs+q]=v[((size_t)i*bs+p)*c*bs+j*bs+q];
        }
    }
    i=l->P.ptr?lis_sa_multiply_masked(&G,AT,&l->P,NULL):lis_sa_multiply(&G,AT,&l->P);
    lis_sa_bsr_free(&G);
    if(!i) return 0;
#ifdef _OPENMP
#pragma omp parallel for private(j,p) schedule(static)
#endif
    for(i=0;i<n;++i) {
        int at=l->T.ptr[i]<l->T.ptr[i+1]?l->T.idx[l->T.ptr[i]]:-1;
        for(j=l->P.ptr[i];j<l->P.ptr[i+1];++j) {
            double *v=l->P.val+(size_t)j*bs*m;
            for(p=0;p<bs*m;++p) v[p]*=-w;
            if(l->P.idx[j]==at) for(p=0;p<bs*m;++p) v[p]+=l->T.val[(size_t)l->T.ptr[i]*bs*m+p];
        }
    }
    return 1;
}

/* P from A and T, also with new values of A in its pattern. */
static int lis_sa_prolongator(lis_sa_level *l)
{
    lis_sa_bsr AT={0};
    int ok;
    if(!l->group || !l->patch) {
        if(!(l->P.ptr?lis_sa_multiply_masked(&l->A,&l->T,&l->P,NULL):lis_sa_multiply(&l->A,&l->T,&l->P))) return 0;
        lis_sa_smooth_prolongator(l);
        return 1;
    }
    ok=lis_sa_multiply(&l->A,&l->T,&AT) && lis_sa_smooth_groups(l,&AT);
    lis_sa_bsr_free(&AT);
    return ok;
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
static int lis_sa_smoother(const lis_mfamg_sa *h,lis_sa_level *l,const char **why)
{
    int first=l==h->level;
    if(!lis_sa_diagonal(l,NULL)) { *why="singular diagonal block";return 0; }
    if(first) lis_sa_zone_setup(h,l);
    l->rho=lis_sa_spectrum(l);
    if(!(l->rho>0)) { *why="matrix is not positive definite";return 0; }
    if(first) lis_sa_patch_setup(l);
    return 1;
}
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
        if(!agg) goto fail;
        if(!k) {
            if(!lis_sa_smoother(h,l,why)) goto fail;
            if(!lis_sa_aggregate_groups(l,theta,agg,&na)) goto fail;
        } else if(!lis_sa_aggregate(&l->A,theta,agg,&na)) goto fail;
        theta*=.5;
        if(na<1 || (double)na*m>.8*n || k+1==LIS_MFAMG_SA_MAX_LEVELS) {
            if(n<=LIS_SA_DENSE) break;
            *why="coarsening stalled";goto fail;
        }
        if(k && !lis_sa_smoother(h,l,why)) goto fail;
        next=lis_sa_malloc((size_t)na*m*m*sizeof(double));
        if(!next || !lis_sa_tentative(l->A.nr,l->A.br,m,agg,na,modes,&l->T,next) ||
           !lis_sa_prolongator(l)) goto fail;
        l->theta=2*theta;
        if((l->stranded=lis_sa_stranded(l,l->theta))<0) goto fail;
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
/* Keep the fine transfer fixed for sparse changes. A row of R A P can
 * change only if its R row references a changed A row. Compute every AP
 * row needed by those outputs, including unchanged neighbours. */
static int lis_sa_local_product(lis_sa_level *l,lis_sa_bsr *ap,lis_sa_bsr *coarse,
                                char *dirty,char *affected)
{
    int i,j;
    for(i=0;i<l->R.nr;++i) {
        affected[i]=0;
        for(j=l->R.ptr[i];j<l->R.ptr[i+1];++j)
            if(dirty[l->R.idx[j]]) { affected[i]=1;break; }
    }
    for(i=0;i<l->R.nr;++i) if(affected[i])
        for(j=l->R.ptr[i];j<l->R.ptr[i+1];++j) dirty[l->R.idx[j]]=1;
    return lis_sa_multiply_masked(&l->A,&l->P,ap,dirty) &&
           lis_sa_multiply_masked(&l->R,ap,coarse,affected);
}

static int lis_mfamg_sa_refresh_mode(lis_mfamg_sa *h,const int *ptr,const int *index,
                                     const double *value,int local)
{
    const char *why;
    int k,ok=0,n=h->level[0].A.nr;
    char *mask=NULL;
    h->local_rows=-1;
    if(local && h->nlevels>1 && h->refreshes%8!=7)
        mask=lis_sa_malloc((size_t)n+h->level[0].R.nr);
    if(!lis_sa_refill(h->n,ptr,index,value,h->pos,&h->level[0].A,mask)) goto done;
    if(mask) {
        int count=0;
        for(k=0;k<n;++k) count+=mask[k]!=0;
        if(count<=n/4) h->local_rows=count;
    }
    for(k=0;k<h->nlevels-1;++k) {
        lis_sa_level *l=&h->level[k],*c=l+1;
        char *dirty=(!k && h->local_rows>=0)?mask:NULL;
        lis_sa_bsr AP;
        int stranded=lis_sa_stranded(l,l->theta),product;
        if(stranded<0 || stranded>l->stranded+(k?l->A.nr/20:0) ||
           !lis_sa_diagonal(l,dirty)) goto done;
        if(!k) lis_sa_zone_setup(h,l);
        lis_sa_patch_free(l->patch);l->patch=NULL;
        if(!((l->rho=lis_sa_spectrum(l))>0)) goto done;
        if(!k) lis_sa_patch_setup(l);
        if(!dirty) {
            if(!lis_sa_prolongator(l) || !lis_sa_transpose(&l->P,&l->R)) goto done;
        }
        AP.nr=l->A.nr;AP.nc=l->P.nc;AP.br=l->A.br;AP.bc=l->P.bc;
        AP.ptr=l->ap_ptr;AP.idx=l->ap_idx;
        AP.val=lis_sa_malloc((size_t)AP.ptr[AP.nr]*AP.br*AP.bc*sizeof(double));
        if(!AP.val) goto done;
        product=dirty?lis_sa_local_product(l,&AP,&c->A,dirty,mask+n):
            (lis_sa_multiply_masked(&l->A,&l->P,&AP,NULL) &&
             lis_sa_multiply_masked(&l->R,&AP,&c->A,NULL));
        lis_sa_free(AP.val);
        if(!product) goto done;
        lis_sa_pin_dead(c);
    }
    ok=lis_sa_coarse_inverse(h,&why);
done:
    lis_sa_free(mask);
    return ok;
}

static int lis_mfamg_sa_refresh(lis_mfamg_sa *h,const int *ptr,const int *index,const double *value)
{
    return lis_mfamg_sa_refresh_mode(h,ptr,index,value,0);
}

/* fp32 1: copy the values now, -1: not before the native cycle needs them, which
 * never happens while a device does the work. */
static void lis_mfamg_sa_single_setup(lis_mfamg_sa *h);
static void lis_mfamg_sa_single_policy(lis_mfamg_sa *h,int fp32)
{
    lis_mfamg_sa_single_free(h);
    h->want_single=fp32<0;
    if(fp32>0) lis_mfamg_sa_single_setup(h);
}
/* Binary32 copy of the values for the cycle; the patterns are shared. Setup and
 * refresh stay in FP64. Without memory, or with values far outside the range of
 * binary32, there is no copy and the cycle uses FP64. So it does with very stiff
 * contact springs: residuals along them cancel to about eps*stiffness, and above
 * the limit CG can stop converging. Methods that rely on an exactly linear
 * preconditioner, such as GMRES, suffer earlier. The factors of the zone stay in
 * FP64. */
#define LIS_SA_SINGLE_STIFF 1e5
static void lis_mfamg_sa_single_free(lis_mfamg_sa *h)
{
    int k;
    if(!h->single) return;
    for(k=0;k<h->nlevels;++k) {
        lis_sa_values_s *v=&h->single[k];
        lis_sa_free(v->A);lis_sa_free(v->P);lis_sa_free(v->R);lis_sa_free(v->dinv);
        lis_sa_free(v->group);lis_sa_free(v->b);lis_sa_free(v->x);lis_sa_free(v->r);lis_sa_free(v->z);
    }
    lis_sa_free(h->single);lis_sa_free(h->inv_s);
    h->single=NULL;h->inv_s=NULL;
}
static float *lis_sa_single(const double *a,size_t n)
{
    float *s=lis_sa_malloc(n*sizeof(float));
    double top=0;
    long long i;
    if(!s) return NULL;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:top)
#endif
    for(i=0;i<(long long)n;++i) {
        double v=fabs(a[i]);
        s[i]=(float)a[i];
        if(!(v<=top)) top=v;
    }
    if(top<=1e30 && (top>=1e-30 || top==0)) return s;
    lis_sa_free(s);
    return NULL;
}
static void lis_mfamg_sa_single_setup(lis_mfamg_sa *h)
{
    int k,ok;
    lis_mfamg_sa_single_free(h);
    if(h->level[0].zone && (!h->rounding || !(h->level[0].zone->stiff<=LIS_SA_SINGLE_STIFF))) return;
    h->single=lis_sa_malloc((size_t)h->nlevels*sizeof(*h->single));
    if(!h->single) return;
    memset(h->single,0,(size_t)h->nlevels*sizeof(*h->single));
    ok=(h->inv_s=lis_sa_single(h->inv,(size_t)h->nd*h->nd))!=NULL;
    for(k=0;k<h->nlevels && ok;++k) {
        const lis_sa_level *l=&h->level[k];
        lis_sa_values_s *v=&h->single[k];
        size_t n=(size_t)l->A.nr*l->A.br;
        v->b=lis_sa_malloc(n*sizeof(float));v->x=lis_sa_malloc(n*sizeof(float));
        ok=v->b && v->x;
        if(k==h->nlevels-1) break;
        v->r=lis_sa_malloc(n*sizeof(float));v->z=lis_sa_malloc(n*sizeof(float));
        ok=ok && v->r && v->z &&
           (v->A=lis_sa_single(l->A.val,(size_t)l->A.ptr[l->A.nr]*l->A.br*l->A.bc)) &&
           (v->P=lis_sa_single(l->P.val,(size_t)l->P.ptr[l->P.nr]*l->P.br*l->P.bc)) &&
           (v->R=lis_sa_single(l->R.val,(size_t)l->R.ptr[l->R.nr]*l->R.br*l->R.bc)) &&
           (v->dinv=lis_sa_single(l->dinv,n*l->A.br)) &&
           (!l->patch || (v->group=lis_sa_single(l->patch->inv,l->patch->at[l->patch->n])));
    }
    if(!ok) lis_mfamg_sa_single_free(h);
}

static void lis_mfamg_sa_apply(lis_mfamg_sa *h,const double *b,double *x)
{
    lis_sa_values_d v[LIS_MFAMG_SA_MAX_LEVELS];
    int k;
    if(h->want_single) { h->want_single=0;lis_mfamg_sa_single_setup(h); }
    if(h->single) { lis_sa_cycle_s(h,h->single,h->inv_s,b,x);return; }
    for(k=0;k<h->nlevels;++k) {
        const lis_sa_level *l=&h->level[k];
        v[k].A=l->A.val;v[k].P=l->P.val;v[k].R=l->R.val;v[k].dinv=l->dinv;
        v[k].group=l->patch?l->patch->inv:NULL;
        v[k].b=l->b;v[k].x=l->x;v[k].r=l->r;v[k].z=l->z;
    }
    lis_sa_cycle_d(h,v,h->inv,b,x);
}

/* Cycles for several vectors, see lis_mfamg_sa_block.inc. */
#define SA_REAL double
#define SA(name) lis_sa_##name##_d
#define SA_W 2
#define SAB(name) lis_sa_##name##_d2
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 4
#define SAB(name) lis_sa_##name##_d4
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 8
#define SAB(name) lis_sa_##name##_d8
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 12
#define SAB(name) lis_sa_##name##_d12
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 16
#define SAB(name) lis_sa_##name##_d16
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#undef SA
#undef SA_REAL
#define SA_REAL float
#define SA(name) lis_sa_##name##_s
#define SA_W 2
#define SAB(name) lis_sa_##name##_s2
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 4
#define SAB(name) lis_sa_##name##_s4
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 8
#define SAB(name) lis_sa_##name##_s8
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 12
#define SAB(name) lis_sa_##name##_s12
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#define SA_W 16
#define SAB(name) lis_sa_##name##_s16
#include "lis_mfamg_sa_block.inc"
#undef SA_W
#undef SAB
#undef SA
#undef SA_REAL

/* Work vectors for cycles of width w: 2, 4, 8, 12 or 16. The values stay those of h,
 * which must not be refreshed or freed before the last cycle. */
typedef struct {
    lis_mfamg_sa *h;
    int w,single;
    lis_sa_values_d d[LIS_MFAMG_SA_MAX_LEVELS];
    lis_sa_values_s s[LIS_MFAMG_SA_MAX_LEVELS];
    void *store;
    double *zone;
} lis_sa_block;
static void lis_mfamg_sa_block_free(lis_sa_block *t)
{
    if(!t) return;
    lis_sa_free(t->store);lis_sa_free(t->zone);lis_free(t);
}
static lis_sa_block *lis_mfamg_sa_block_create(lis_mfamg_sa *h,int w,int force_double)
{
    lis_sa_block *t=lis_sa_malloc(sizeof(*t));
    const lis_sa_zone *z=h->level[0].zone;
    size_t n=0,size,at=0;
    int k;
    if(!t) return NULL;
    memset(t,0,sizeof(*t));
    if(h->want_single) { h->want_single=0;lis_mfamg_sa_single_setup(h); }
    t->h=h;t->w=w;t->single=!force_double && h->single!=NULL;
    size=t->single?sizeof(float):sizeof(double);
    for(k=0;k<h->nlevels;++k) {
        size_t rows=(size_t)h->level[k].A.nr,cols=(size_t)h->level[k].A.br*w;
        if(!cols || rows>(SIZE_MAX-n)/cols) {lis_mfamg_sa_block_free(t);return NULL;}
        n+=rows*cols;
    }
    if(n<=SIZE_MAX/(4*size)) t->store=lis_sa_malloc(4*n*size);
    if(z && (size_t)z->n<=SIZE_MAX/sizeof(double)/z->bs/w)
        t->zone=lis_sa_malloc((size_t)z->n*z->bs*w*sizeof(double));
    if(!t->store || (z && !t->zone)) { lis_mfamg_sa_block_free(t);return NULL; }
    for(k=0;k<h->nlevels;++k) {
        const lis_sa_level *l=&h->level[k];
        n=(size_t)l->A.nr*l->A.br*w;
        if(t->single) {
            float *a=(float *)t->store+at;
            t->s[k]=h->single[k];
            t->s[k].b=a;t->s[k].x=a+n;t->s[k].r=a+2*n;t->s[k].z=a+3*n;
        } else {
            double *a=(double *)t->store+at;
            t->d[k].A=l->A.val;t->d[k].P=l->P.val;t->d[k].R=l->R.val;t->d[k].dinv=l->dinv;
            t->d[k].group=l->patch?l->patch->inv:NULL;
            t->d[k].b=a;t->d[k].x=a+n;t->d[k].r=a+2*n;t->d[k].z=a+3*n;
        }
        at+=4*n;
    }
    return t;
}
static void lis_mfamg_sa_block_apply(lis_sa_block *t,const double *b,double *x)
{
#define CYCLE(k) if(t->w==k) { \
    if(t->single) lis_sa_cycle_s##k(t->h,t->s,t->h->inv_s,t->zone,b,x); \
    else lis_sa_cycle_d##k(t->h,t->d,t->h->inv,t->zone,b,x); }
    CYCLE(2) CYCLE(4) CYCLE(8) CYCLE(12) CYCLE(16)
#undef CYCLE
}
