#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis_condense_core.h"
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* The first numerical refresh records CSR positions in traversal order:
 * per block, nu*m Kuq sources (UINT32_MAX means absent), then nu*nu Schur
 * destinations. The map contains no pointers into either matrix. */
#ifndef LIS_SC_PARALLEL_GRAIN
/* Least work of one thread between two barriers, in units of block_work. */
#define LIS_SC_PARALLEL_GRAIN 20000.0
#endif
#ifndef LIS_SC_SCATTER_MAX_BYTES
#define LIS_SC_SCATTER_MAX_BYTES (64u * 1024u * 1024u)
#endif
#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#define LIS_SC_SHARED_MAP 1
#endif
typedef struct {
#ifdef LIS_SC_SHARED_MAP
    atomic_size_t refs;
#else
    size_t bytes;
#endif
    uint32_t pos[];
} scatter_map;

static void release_map(scatter_map *map){
    if(!map)return;
#ifdef LIS_SC_SHARED_MAP
    if(atomic_fetch_sub_explicit(&map->refs,1,memory_order_acq_rel)!=1)return;
#endif
    free(map);
}

/* Memory belonging to a plan is kept fully independent of caller-owned CSR. */
struct lis_sc_plan {
    lis_sc_csr a, s;
    size_t nphys, nq, nb;
    size_t *u2full, *full2u, *block_of, *local_of;
    size_t *block_ptr, *block_dof;
    size_t *neighbors_ptr, *neighbors;
    size_t *lu_ptr, *piv_r, *piv_c;
    double *lu;
    double pivot_tol;
    scatter_map *scatter;
};

static int size_mul(size_t a, size_t b, size_t *out) {
    if (a && b > SIZE_MAX/a) return 0;
    *out = a*b;
    return 1;
}
static int size_add(size_t a, size_t b, size_t *out) {
    if (b > SIZE_MAX-a) return 0;
    *out=a+b;
    return 1;
}
#ifdef LIS_TEST_OOM
static long lis_sc_alloc_fail_index = -1;
static long lis_sc_alloc_counter = 0;
void lis_sc_test_fail_after(long index){
    lis_sc_alloc_fail_index=index;
    lis_sc_alloc_counter=0;
}
#endif
static void *calloc_n(size_t n, size_t item) {
    size_t bytes;
    if (!size_mul(n,item,&bytes) || bytes>PTRDIFF_MAX) return NULL;
#ifdef LIS_TEST_OOM
    if(lis_sc_alloc_fail_index>=0 &&
       lis_sc_alloc_counter++==lis_sc_alloc_fail_index)return NULL;
#endif
    return calloc(n ? n : 1, item);
}
static int compare_size(const void *ap, const void *bp) {
    const size_t a=*(const size_t*)ap, b=*(const size_t*)bp;
    return (a>b)-(a<b);
}

static lis_sc_status check_csr(const lis_sc_csr *a) {
    size_t i,k;
    if(!a || !a->n || a->n==SIZE_MAX || !a->rowptr ||
       (a->nnz && (!a->colind || !a->values)))
        return LIS_SC_BAD_ARGUMENT;
    if(a->rowptr[0]!=0 || a->rowptr[a->n]!=a->nnz) return LIS_SC_BAD_CSR;
    for(i=0;i<a->n;i++) {
        if(a->rowptr[i]>a->rowptr[i+1] || a->rowptr[i+1]>a->nnz)
            return LIS_SC_BAD_CSR;
        for(k=a->rowptr[i];k<a->rowptr[i+1];k++) {
            if(a->colind[k]>=a->n || (k>a->rowptr[i] && a->colind[k-1]>=a->colind[k]))
                return LIS_SC_BAD_CSR;
            if(!isfinite(a->values[k])) return LIS_SC_NONFINITE;
        }
    }
    return LIS_SC_OK;
}

/* Rows ordered by a hash of their pattern, then by index. */
typedef struct { uint64_t hash; size_t row; } pattern_key;
static int compare_pattern(const void *ap,const void *bp){
    const pattern_key *a=ap,*b=bp;
    if(a->hash!=b->hash)return (a->hash>b->hash)-(a->hash<b->hash);
    return (a->row>b->row)-(a->row<b->row);
}
static size_t row_length(const lis_sc_csr *a,size_t i){return a->rowptr[i+1]-a->rowptr[i];}

lis_sc_status lis_sc_find_blocks(const lis_sc_csr *a,size_t min_size,size_t max_size,
                                 size_t *nblocks,size_t *block_ptr,size_t *block_dof){
    /* first[i]: smallest row with the pattern of row i. size[first]: number of such
     * rows, 0 once the set is ruled out. mark/seen hold row index+1 of the last visit. */
    size_t *first=NULL,*size=NULL,*mark=NULL,*seen=NULL;
    pattern_key *key=NULL;
    size_t n,i,j,k,nb=0,nq=0;
    lis_sc_status st=check_csr(a);
    if(st!=LIS_SC_OK)return st;
    if(!nblocks||!block_ptr||!block_dof||!min_size||min_size>max_size)
        return LIS_SC_BAD_ARGUMENT;
    n=a->n;
    key=(pattern_key*)calloc_n(n,sizeof(*key));
    first=(size_t*)calloc_n(n,sizeof(*first));size=(size_t*)calloc_n(n,sizeof(*size));
    mark=(size_t*)calloc_n(n,sizeof(*mark));seen=(size_t*)calloc_n(n,sizeof(*seen));
    if(!key||!first||!size||!mark||!seen){st=LIS_SC_OUT_OF_MEMORY;goto done;}

    /* 1. Sets of equal patterns. */
    for(i=0;i<n;i++){
        uint64_t h=UINT64_C(14695981039346656037);
        for(k=a->rowptr[i];k<a->rowptr[i+1];k++)
            h=(h^(uint64_t)a->colind[k])*UINT64_C(1099511628211);
        key[i].hash=h;key[i].row=i;first[i]=n;
    }
    qsort(key,n,sizeof(*key),compare_pattern);
    for(i=0;i<n;i++){
        size_t r=key[i].row,len=row_length(a,r);
        if(first[r]!=n)continue;
        for(j=i;j<n&&key[j].hash==key[i].hash;j++){
            size_t s=key[j].row;
            if(first[s]==n&&row_length(a,s)==len&&
               !memcmp(a->colind+a->rowptr[r],a->colind+a->rowptr[s],len*sizeof(size_t))){
                first[s]=r;size[r]++;
            }
        }
    }
    /* 2. The size fits, the set is part of its own pattern and has other neighbours. */
    for(i=0;i<n;i++)if(first[i]==i){
        size_t own=0;
        for(k=a->rowptr[i];k<a->rowptr[i+1];k++)own+=first[a->colind[k]]==i;
        if(size[i]<min_size||size[i]>max_size||own!=size[i]||own==row_length(a,i))size[i]=0;
    }
    /* 3. No fill: a row that refers to the set must contain its whole pattern. */
    for(i=0;i<n;i++){
        for(k=a->rowptr[i];k<a->rowptr[i+1];k++)mark[a->colind[k]]=i+1;
        for(k=a->rowptr[i];k<a->rowptr[i+1];k++){
            size_t f=first[a->colind[k]];
            if(f==first[i]||!size[f]||seen[f]==i+1)continue;
            seen[f]=i+1;
            for(j=a->rowptr[f];j<a->rowptr[f+1]&&mark[a->colind[j]]==i+1;j++);
            if(j<a->rowptr[f+1])size[f]=0;
        }
    }
    /* Remaining sets are not coupled if the pattern is symmetric. If it is not, a set
     * that another one refers to is left out. */
    for(i=0;i<n;i++)if(size[first[i]])for(k=a->rowptr[i];k<a->rowptr[i+1];k++){
        size_t f=first[a->colind[k]];
        if(f!=first[i])size[f]=0;
    }
    /* 4. Output. mark becomes the next free position of each set. */
    block_ptr[0]=0;
    for(i=0;i<n;i++)if(first[i]==i&&size[i]){
        mark[i]=nq;nq+=size[i];block_ptr[++nb]=nq;
    }
    for(i=0;i<n;i++)if(size[first[i]])block_dof[mark[first[i]]++]=i;
    *nblocks=nb;
done:
    free(key);free(first);free(size);free(mark);free(seen);
    return st;
}

static lis_sc_status copy_csr(lis_sc_csr *dst,const lis_sc_csr *src) {
    size_t i;
    size_t *rp=(size_t*)calloc_n(src->n+1,sizeof(size_t));
    size_t *ci=(size_t*)calloc_n(src->nnz,sizeof(size_t));
    double *va=(double*)calloc_n(src->nnz,sizeof(double));
    if(!rp||!ci||!va){free(rp);free(ci);free(va);return LIS_SC_OUT_OF_MEMORY;}
    for(i=0;i<=src->n;i++)rp[i]=src->rowptr[i];
    for(i=0;i<src->nnz;i++){ci[i]=src->colind[i];va[i]=src->values[i];}
    dst->n=src->n;dst->nnz=src->nnz;dst->rowptr=rp;dst->colind=ci;dst->values=va;
    return LIS_SC_OK;
}
static void free_csr(lis_sc_csr *x) {
    free((void*)x->rowptr);free((void*)x->colind);free((void*)x->values);
    memset(x,0,sizeof(*x));
}
void lis_sc_free(lis_sc_plan *p) {
    if(!p)return;
    release_map(p->scatter);
    free_csr(&p->a);free_csr(&p->s);
    free(p->u2full);free(p->full2u);free(p->block_of);free(p->local_of);
    free(p->block_ptr);free(p->block_dof);free(p->neighbors_ptr);free(p->neighbors);
    free(p->lu_ptr);free(p->piv_r);free(p->piv_c);free(p->lu);free(p);
}

/* First entry in lo..hi-1 with a column of at least col, hi if there is none. */
static size_t csr_lower(const lis_sc_csr *a,size_t lo,size_t hi,size_t col) {
    while(lo<hi){size_t mid=lo+(hi-lo)/2;if(a->colind[mid]<col)lo=mid+1;else hi=mid;}
    return lo;
}
static size_t csr_find(const lis_sc_csr *a,size_t row,size_t col) {
    size_t lo=csr_lower(a,a->rowptr[row],a->rowptr[row+1],col);
    return (lo<a->rowptr[row+1] && a->colind[lo]==col)?lo:SIZE_MAX;
}

static lis_sc_status validate_blocks(lis_sc_plan *p,const lis_sc_blocks *b) {
    size_t i,j,next=0;
    if(!b)return LIS_SC_BAD_ARGUMENT;
    p->nb=b->nblocks;
    if(p->nb && (!b->block_ptr || !b->block_dof)) return LIS_SC_BAD_MAP;
    if(p->nb && b->block_ptr[0]!=0) return LIS_SC_BAD_MAP;
    if(p->nb){
        p->nq=b->block_ptr[p->nb];
        if(p->nq>=p->a.n || !p->nq) return LIS_SC_BAD_MAP;
        if(p->nb>p->nq) return LIS_SC_BAD_MAP;
    }
    p->nphys=p->a.n-p->nq;
    p->full2u=(size_t*)calloc_n(p->a.n,sizeof(size_t));
    p->block_of=(size_t*)calloc_n(p->a.n,sizeof(size_t));
    p->local_of=(size_t*)calloc_n(p->a.n,sizeof(size_t));
    p->u2full=(size_t*)calloc_n(p->nphys,sizeof(size_t));
    p->block_ptr=(size_t*)calloc_n(p->nb+1,sizeof(size_t));
    p->block_dof=(size_t*)calloc_n(p->nq,sizeof(size_t));
    if(!p->full2u||!p->block_of||!p->local_of||!p->u2full||!p->block_ptr||!p->block_dof)
        return LIS_SC_OUT_OF_MEMORY;
    for(i=0;i<p->a.n;i++){p->block_of[i]=SIZE_MAX;p->full2u[i]=SIZE_MAX;p->local_of[i]=SIZE_MAX;}
    if(p->nb){
        for(i=0;i<p->nb;i++){
            size_t start=b->block_ptr[i],end=b->block_ptr[i+1];
            if(start!=next||end<=start||end>p->nq) return LIS_SC_BAD_MAP;
            p->block_ptr[i]=start;
            for(j=start;j<end;j++){
                size_t d=b->block_dof[j];
                if(d>=p->a.n||p->block_of[d]!=SIZE_MAX) return LIS_SC_BAD_MAP;
                p->block_of[d]=i;p->local_of[d]=j-start;p->block_dof[j]=d;
            }
            next=end;
        }
        if(next!=p->nq) return LIS_SC_BAD_MAP;
    }
    p->block_ptr[p->nb]=p->nq;
    next=0;
    for(i=0;i<p->a.n;i++) if(p->block_of[i]==SIZE_MAX){p->full2u[i]=next;p->u2full[next++]=i;}
    return next==p->nphys?LIS_SC_OK:LIS_SC_BAD_MAP;
}

static lis_sc_status check_locality(const lis_sc_plan *p) {
    size_t i,k;
    for(i=0;i<p->a.n;i++) if(p->block_of[i]!=SIZE_MAX){
        for(k=p->a.rowptr[i];k<p->a.rowptr[i+1];k++){
            size_t j=p->a.colind[k];
            if(p->block_of[j]!=SIZE_MAX && p->block_of[i]!=p->block_of[j]
                    && p->a.values[k]!=0.0) return LIS_SC_COUPLED_BLOCKS;
        }
    }
    return LIS_SC_OK;
}

/* Physical unknowns coupled to each block, ascending. Neighbors are structural, not
 * numerical: an explicitly stored zero can become nonzero during a Newton update
 * without a change of the sparsity pattern. Keep its potential Schur fill. */
static lis_sc_status build_neighbors(lis_sc_plan *p) {
    size_t b,i,k,total=0,unique=0;
    size_t *start=(size_t*)calloc_n(p->nb+1,sizeof(size_t));
    size_t *fill=(size_t*)calloc_n(p->nb,sizeof(size_t));
    size_t *seen=(size_t*)calloc_n(p->nb,sizeof(size_t));   /* 1 + last row */
    size_t *mark=(size_t*)calloc_n(p->nphys,sizeof(size_t)); /* 1 + last block */
    size_t *list=NULL;
    lis_sc_status st=LIS_SC_OUT_OF_MEMORY;
    if(!start||!fill||!seen||!mark)goto done;
    /* Room for the columns of the block rows and the rows that refer to the block. */
    for(i=0;i<p->a.n;i++){
        size_t bi=p->block_of[i];
        for(k=p->a.rowptr[i];k<p->a.rowptr[i+1];k++){
            size_t j=p->a.colind[k],bj=p->block_of[j];
            if(bi!=SIZE_MAX && bj==SIZE_MAX){
                if(mark[p->full2u[j]]!=bi+1){mark[p->full2u[j]]=bi+1;fill[bi]++;}
            }else if(bi==SIZE_MAX && bj!=SIZE_MAX && seen[bj]!=i+1){seen[bj]=i+1;fill[bj]++;}
        }
    }
    for(b=0;b<p->nb;b++){
        start[b]=total;total+=fill[b]; /* at most nnz */
        fill[b]=start[b];seen[b]=0;
    }
    start[p->nb]=total;
    list=(size_t*)calloc_n(total,sizeof(size_t));
    p->neighbors_ptr=(size_t*)calloc_n(p->nb+1,sizeof(size_t));
    if(!list||!p->neighbors_ptr)goto done;
    memset(mark,0,p->nphys*sizeof(size_t));
    for(i=0;i<p->a.n;i++){
        size_t bi=p->block_of[i];
        for(k=p->a.rowptr[i];k<p->a.rowptr[i+1];k++){
            size_t j=p->a.colind[k],bj=p->block_of[j];
            if(bi!=SIZE_MAX && bj==SIZE_MAX){
                if(mark[p->full2u[j]]!=bi+1){mark[p->full2u[j]]=bi+1;list[fill[bi]++]=p->full2u[j];}
            }else if(bi==SIZE_MAX && bj!=SIZE_MAX && seen[bj]!=i+1){
                seen[bj]=i+1;list[fill[bj]++]=p->full2u[i];
            }
        }
    }
    for(b=0;b<p->nb;b++){
        size_t first=unique;
        qsort(list+start[b],start[b+1]-start[b],sizeof(size_t),compare_size);
        p->neighbors_ptr[b]=first;
        for(k=start[b];k<start[b+1];k++)
            if(unique==first||list[k]!=list[unique-1])list[unique++]=list[k];
    }
    p->neighbors_ptr[p->nb]=unique;
    p->neighbors=(size_t*)calloc_n(unique,sizeof(size_t));
    if(!p->neighbors)goto done;
    memcpy(p->neighbors,list,unique*sizeof(size_t));
    st=LIS_SC_OK;
done:
    free(start);free(fill);free(seen);free(mark);free(list);
    return st;
}

/* Row i of the condensed pattern: the entries of A between physical unknowns, the
 * diagonal, and all neighbors of every block that is coupled to i. */
static lis_sc_status build_symbolic(lis_sc_plan *p){
    size_t i,j,k,b,at=0,links=p->neighbors_ptr[p->nb];
    int pass;
    size_t *mark=(size_t*)calloc_n(p->nphys,sizeof(size_t));
    size_t *ptr=(size_t*)calloc_n(p->nphys+1,sizeof(size_t)); /* blocks of each row */
    size_t *blk=(size_t*)calloc_n(links,sizeof(size_t));
    size_t *rowptr=(size_t*)calloc_n(p->nphys+1,sizeof(size_t)),*colind=NULL;
    double *values=NULL;
    if(!mark||!ptr||!blk||!rowptr)goto fail;
    for(k=0;k<links;k++)ptr[p->neighbors[k]+1]++;
    for(i=0;i<p->nphys;i++)ptr[i+1]+=ptr[i];
    for(b=0;b<p->nb;b++)for(k=p->neighbors_ptr[b];k<p->neighbors_ptr[b+1];k++){
        i=p->neighbors[k];blk[ptr[i]+mark[i]++]=b;
    }
    /* Pass 0 counts, pass 1 stores. mark holds the stamp of the last row. */
    for(pass=0;pass<2;pass++){
        memset(mark,0,p->nphys*sizeof(size_t));
        for(at=0,i=0;i<p->nphys;i++){
            size_t row=p->u2full[i],from=at;
            int sorted=1;
            /* Adds column c to row i unless it is there already. */
#define LIS_SC_ADD(c) do{ \
                const size_t col_=(c); \
                if(mark[col_]!=i+1){ \
                    mark[col_]=i+1; \
                    if(pass){ \
                        if(at>from&&colind[at-1]>col_)sorted=0; \
                        colind[at]=col_; \
                    } \
                    if(!size_add(at,1,&at))goto too_large; \
                } \
            }while(0)
            for(k=p->a.rowptr[row];k<p->a.rowptr[row+1];k++){
                j=p->full2u[p->a.colind[k]];
                if(j!=SIZE_MAX)LIS_SC_ADD(j);
            }
            LIS_SC_ADD(i);
            for(k=ptr[i];k<ptr[i+1];k++)
                for(j=p->neighbors_ptr[blk[k]];j<p->neighbors_ptr[blk[k]+1];j++)
                    LIS_SC_ADD(p->neighbors[j]);
#undef LIS_SC_ADD
            if(pass){
                if(!sorted)qsort(colind+from,at-from,sizeof(size_t),compare_size);
                rowptr[i+1]=at;
            }
        }
        if(!pass){
            colind=(size_t*)calloc_n(at,sizeof(size_t));
            values=(double*)calloc_n(at,sizeof(double));
            if(!colind||!values)goto fail;
        }
    }
    free(mark);free(ptr);free(blk);
    p->s=(lis_sc_csr){p->nphys,at,rowptr,colind,values};
    return LIS_SC_OK;
too_large:
    free(mark);free(ptr);free(blk);free(rowptr);free(colind);free(values);
    return LIS_SC_SIZE;
fail:
    free(mark);free(ptr);free(blk);free(rowptr);free(colind);free(values);
    return LIS_SC_OUT_OF_MEMORY;
}

/* Complete pivoting: PAQ=LU. pr and pc track original row/col indices. */
static lis_sc_status factor_gecp(size_t n,double *a,size_t *pr,size_t *pc,double tol){
    size_t i,j,k,pi,pj;
    double scale=0;
    for(i=0;i<n;i++)for(j=0;j<n;j++){
        double v=fabs(a[i*n+j]);if(!isfinite(v))return LIS_SC_NONFINITE;
        if(v>scale)scale=v;
    }
    if(scale==0.0)return LIS_SC_SINGULAR_BLOCK;
    for(i=0;i<n;i++){pr[i]=i;pc[i]=i;}
    for(k=0;k<n;k++){
        double best=0;pi=k;pj=k;
        for(i=k;i<n;i++)for(j=k;j<n;j++){
            double v=fabs(a[i*n+j]);
            if(v>best){best=v;pi=i;pj=j;}
        }
        if(!isfinite(best))return LIS_SC_NONFINITE;
        if(best==0.0||best/scale<=tol)return LIS_SC_SINGULAR_BLOCK;
        if(pi!=k){size_t t=pr[k];pr[k]=pr[pi];pr[pi]=t;
            for(j=0;j<n;j++){double x=a[k*n+j];a[k*n+j]=a[pi*n+j];a[pi*n+j]=x;}}
        if(pj!=k){size_t t=pc[k];pc[k]=pc[pj];pc[pj]=t;
            for(i=0;i<n;i++){double x=a[i*n+k];a[i*n+k]=a[i*n+pj];a[i*n+pj]=x;}}
        for(i=k+1;i<n;i++){
            double mult=a[i*n+k]/a[k*n+k];
            if(!isfinite(mult))return LIS_SC_NONFINITE;
            a[i*n+k]=mult;
            for(j=k+1;j<n;j++){
                a[i*n+j]-=mult*a[k*n+j];
                if(!isfinite(a[i*n+j]))return LIS_SC_NONFINITE;
            }
        }
    }
    return LIS_SC_OK;
}
static lis_sc_status solve_gecp(size_t n,const double *lu,const size_t *pr,
                                const size_t *pc,const double *rhs,double *out,double *work){
    size_t i,j;
    for(i=0;i<n;i++)work[i]=rhs[pr[i]];
    for(i=0;i<n;i++)for(j=0;j<i;j++)work[i]-=lu[i*n+j]*work[j];
    for(i=n;i>0;){--i;for(j=i+1;j<n;j++)work[i]-=lu[i*n+j]*work[j];
        work[i]/=lu[i*n+i];if(!isfinite(work[i]))return LIS_SC_NONFINITE;}
    for(i=0;i<n;i++)out[pc[i]]=work[i];
    return LIS_SC_OK;
}

/* Called after the mandatory allocations. A missing cache never prevents
 * a solve. C99 builds keep independent copies for staged candidates. */
static scatter_map *prepare_map(const lis_sc_plan *base){
    size_t b,count=0,bytes;
    const size_t limit=LIS_SC_SCATTER_MAX_BYTES;
    scatter_map *map;
    if(base->scatter){
#ifdef LIS_SC_SHARED_MAP
        atomic_fetch_add_explicit(&base->scatter->refs,1,memory_order_relaxed);
        return base->scatter;
#else
        bytes=base->scatter->bytes;
        map=calloc_n(1,bytes);
        if(map)memcpy(map,base->scatter,bytes);
        return map;
#endif
    }
    if(base->a.nnz>UINT32_MAX || base->s.nnz>UINT32_MAX)return NULL;
    for(b=0;b<base->nb;b++){
        size_t m=base->block_ptr[b+1]-base->block_ptr[b];
        size_t nu=base->neighbors_ptr[b+1]-base->neighbors_ptr[b],n;
        if(!size_add(m,nu,&n) || !size_mul(nu,n,&n) || !size_add(count,n,&count))
            return NULL;
    }
    if(!count || !size_mul(count,sizeof(uint32_t),&bytes) ||
       !size_add(bytes,sizeof(*map),&bytes))return NULL;
    /* Large meshes may use as much as the condensed matrix itself. */
    if(!limit || (bytes>limit &&
       bytes/(sizeof(double)+sizeof(size_t))>=base->s.nnz))return NULL;
    map=calloc_n(1,bytes);
    if(!map)return NULL;
#ifdef LIS_SC_SHARED_MAP
    atomic_init(&map->refs,1);
#else
    map->bytes=bytes;
#endif
    return map;
}

/* One block owns a disjoint LU and pivot slice. Parallel callers also
 * provide disjoint scratch, position slices and physical Schur rows. */
static lis_sc_status numeric_block(lis_sc_plan *p,size_t b,double *kuq,
                                   size_t entries,size_t mmax,
                                   const uint32_t *read_pos,uint32_t *write_pos){
    double *kqu=kuq+entries,*w=kqu+entries,*rhs=w+entries;
    double *sol=rhs+mmax,*work=sol+mmax,*row=work+mmax;
    size_t i,j,k;
    lis_sc_status st;
    size_t start=p->block_ptr[b],m=p->block_ptr[b+1]-start;
    size_t from=p->neighbors_ptr[b],nu=p->neighbors_ptr[b+1]-from;
    const size_t *nb=p->neighbors+from;
    double *lu=p->lu+p->lu_ptr[b];
    size_t *pr=p->piv_r+start,*pc=p->piv_c+start;
    memset(kuq,0,m*nu*sizeof(double));memset(kqu,0,m*nu*sizeof(double));
    /* Columns of a row and neighbors both ascend: walk them together. */
    for(i=0;i<m;i++){
        size_t full=p->block_dof[start+i],off=0;
        for(k=p->a.rowptr[full];k<p->a.rowptr[full+1];k++){
            size_t col=p->a.colind[k];
            if(p->block_of[col]==b)lu[i*m+p->local_of[col]]=p->a.values[k];
            else if(p->full2u[col]!=SIZE_MAX){
                size_t phys=p->full2u[col];
                while(off<nu&&nb[off]<phys)off++;
                if(off>=nu||nb[off]!=phys)return LIS_SC_BAD_CSR;
                kqu[i*nu+off]=p->a.values[k];
            }
        }
    }
    st=factor_gecp(m,lu,pr,pc,p->pivot_tol);
    if(st!=LIS_SC_OK)return st;
    /* Build Kuq independently, handling structurally nonsymmetric matrices. */
    if(read_pos){
        for(i=0;i<nu*m;i++){
            uint32_t src=*read_pos++;
            if(src!=UINT32_MAX)kuq[i]=p->a.values[src];
        }
    }else for(i=0;i<nu;i++){
        size_t full=p->u2full[nb[i]];
        for(j=0;j<m;j++){
            size_t pos=csr_find(&p->a,full,p->block_dof[start+j]);
            if(write_pos)*write_pos++=pos==SIZE_MAX?UINT32_MAX:(uint32_t)pos;
            if(pos!=SIZE_MAX)kuq[i*m+j]=p->a.values[pos];
        }
    }
    /* w = inverse(Kqq)*Kqu, by columns, then S -= Kuq*w by rows. */
    for(j=0;j<nu;j++){
        for(i=0;i<m;i++)rhs[i]=kqu[i*nu+j];
        st=solve_gecp(m,lu,pr,pc,rhs,sol,work);
        if(st!=LIS_SC_OK)return st;
        for(i=0;i<m;i++)w[i*nu+j]=sol[i];
    }
    for(i=0;i<nu;i++){
        size_t pos=p->s.rowptr[nb[i]],end=p->s.rowptr[nb[i]+1];
        for(j=0;j<nu;j++)row[j]=0;
        for(k=0;k<m;k++){
            const double f=kuq[i*m+k],*wk=w+k*nu;
            for(j=0;j<nu;j++)row[j]+=f*wk[j];
        }
        if(read_pos){
            for(j=0;j<nu;j++){
                double *dst=(double*)p->s.values+*read_pos++;
                if(!isfinite(row[j]))return LIS_SC_NONFINITE;
                *dst-=row[j];
                if(!isfinite(*dst))return LIS_SC_NONFINITE;
            }
            continue;
        }
        /* A row shared by many blocks is much longer than nu: search, do not scan. */
        const int search=(end-pos)/16>nu;
        for(j=0;j<nu;j++){
            if(search)pos=csr_lower(&p->s,pos,end,nb[j]);
            else while(pos<end&&p->s.colind[pos]<nb[j])pos++;
            if(pos>=end||p->s.colind[pos]!=nb[j])return LIS_SC_BAD_CSR;
            if(write_pos)*write_pos++=(uint32_t)pos;
            if(!isfinite(row[j]))return LIS_SC_NONFINITE;
            ((double*)p->s.values)[pos]-=row[j];
            if(!isfinite(p->s.values[pos]))return LIS_SC_NONFINITE;
        }
    }
    return LIS_SC_OK;
}

#ifdef _OPENMP
/* Approximate operations of numeric_block: factorization, solution, product,
 * and a constant for the searches of a small block. */
static double block_work(size_t m,size_t nu){
    const double a=(double)m,b=(double)nu;
    return a*a*a+a*a*b+a*b*b+64.0;
}

/* Ordered coloring of the block conflict graph without forming its edges.
 * last[u] is one past the last color reaching physical row u. Each later
 * writer gets a strictly higher color, preserving serial summation order. */
static int parallel_blocks(lis_sc_plan *p,double *first,size_t stride,size_t entries,size_t mmax,
                           const uint32_t *read_pos,uint32_t *write_pos,
                           lis_sc_status *result){
    size_t n=p->nb,b,k,colors=0,count,at=0,first_error=n;
    size_t *last,*color,*ptr,*order,*offset;
    double *scratch,work=0;
    int threads=omp_get_max_threads();
    if(threads<2 || n<128 || omp_in_parallel() || !stride)return 0;
    /* Bound per-team workspace even with one unusually large block. */
    count=(64u*1024u*1024u/sizeof(double))/stride;
    if(count<2)return 0;
    if((size_t)threads>count)threads=(int)count;
    if((size_t)threads>n/32)threads=(int)(n/32);
    if(!size_mul(n,4,&count) || !size_add(count,p->nphys,&count) ||
       !size_add(count,1,&count))return 0;
    last=calloc_n(count,sizeof(*last));
    if(!last)return 0;
    color=last+p->nphys;ptr=color+n;order=ptr+n+1;offset=order+n;
    for(b=0;b<n;b++){
        size_t from=p->neighbors_ptr[b],end=p->neighbors_ptr[b+1],level=0;
        for(k=from;k<end;k++){
            size_t next=last[p->neighbors[k]];
            if(next>level)level=next;
        }
        if(level>=n/4){free(last);return 0;} /* long dependency chain */
        for(k=from;k<end;k++)last[p->neighbors[k]]=level+1;
        if(level>=colors)colors=level+1;
        color[b]=level;
        ptr[level+1]++;
        work+=block_work(p->block_ptr[b+1]-p->block_ptr[b],end-from);
        offset[b]=at;
        /* prepare_map validated the total size when a map is present. */
        if(read_pos || write_pos)
            at+=(end-from)*((end-from)+(p->block_ptr[b+1]-p->block_ptr[b]));
    }
    if((size_t)threads>n/colors)threads=(int)(n/colors);
    /* A barrier follows each color. Few or cheap blocks do not pay for it. */
    work/=(double)colors*LIS_SC_PARALLEL_GRAIN;
    if(work<2.0){free(last);return 0;}
    if((double)threads>work)threads=(int)work;
    for(k=1;k<=colors;k++)ptr[k]+=ptr[k-1];
    for(b=n;b>0;b--)order[--ptr[color[b-1]+1]]=b-1;
    /* The insertion cursors now point to the starts of the buckets. */
    for(k=0;k<colors;k++)ptr[k]=ptr[k+1];
    ptr[colors]=n;
    scratch=calloc_n(stride*(size_t)(threads-1),sizeof(*scratch));
    if(!scratch){free(last);return 0;}
    *result=LIS_SC_OK;
#pragma omp parallel num_threads(threads)
    {
        size_t level;
        int tid=omp_get_thread_num();
        double *local=tid?scratch+stride*(size_t)(tid-1):first;
        for(level=0;level<colors;level++){
            size_t idx;
#pragma omp for schedule(static)
            for(idx=ptr[level];idx<ptr[level+1];idx++){
                size_t block=order[idx],off=offset[block];
                lis_sc_status status=numeric_block(p,block,local,entries,mmax,
                    read_pos?read_pos+off:NULL,write_pos?write_pos+off:NULL);
                if(status!=LIS_SC_OK){
                    /* Report the earliest failing block in serial order. */
#pragma omp critical(lis_sc_numeric_error)
                    {
                        if(block<first_error){first_error=block;*result=status;}
                    }
                }
            } /* implicit barrier before any dependent row is updated */
        }
    }
    free(scratch);
    free(last);
    return 1;
}
#endif

static lis_sc_status build_numeric(lis_sc_plan *p,const lis_sc_plan *base){
    const uint32_t *read_pos=NULL;
    uint32_t *write_pos=NULL;
    size_t b,i,k,nlu=0,mmax=0,numax=0,entries=0;
    double *kuq;
    lis_sc_status st;
    int bad_row=0;
    /* Copy Kuu into structural Schur. Both rows ascend. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) private(k) reduction(|:bad_row) \
    if(p->nphys>=4096 && p->a.nnz>=262144 && !omp_in_parallel())
#endif
    for(i=0;i<p->nphys;i++){
        size_t full=p->u2full[i],pos=p->s.rowptr[i],end=p->s.rowptr[i+1];
        for(k=p->a.rowptr[full];k<p->a.rowptr[full+1];k++){
            size_t fcol=p->full2u[p->a.colind[k]];
            if(fcol!=SIZE_MAX){
                while(pos<end&&p->s.colind[pos]<fcol)pos++;
                if(pos>=end||p->s.colind[pos]!=fcol){bad_row=1;break;}
                ((double*)p->s.values)[pos]+=p->a.values[k];}
        }
    }
    if(bad_row)return LIS_SC_BAD_CSR;
    p->lu_ptr=(size_t*)calloc_n(p->nb+1,sizeof(size_t));
    p->piv_r=(size_t*)calloc_n(p->nq,sizeof(size_t));
    p->piv_c=(size_t*)calloc_n(p->nq,sizeof(size_t));
    if(!p->lu_ptr||!p->piv_r||!p->piv_c)return LIS_SC_OUT_OF_MEMORY;
    for(b=0;b<p->nb;b++){
        size_t m=p->block_ptr[b+1]-p->block_ptr[b],msq;
        if(!size_mul(m,m,&msq)||!size_add(nlu,msq,&nlu))return LIS_SC_SIZE;
        p->lu_ptr[b+1]=nlu;
    }
    p->lu=(double*)calloc_n(nlu,sizeof(double));
    if(!p->lu)return LIS_SC_OUT_OF_MEMORY;
    /* One workspace for the largest block. */
    for(b=0;b<p->nb;b++){
        size_t m=p->block_ptr[b+1]-p->block_ptr[b],nu=p->neighbors_ptr[b+1]-p->neighbors_ptr[b];
        if(!size_mul(m,nu,&k))return LIS_SC_SIZE;
        if(k>entries)entries=k;
        if(m>mmax)mmax=m;
        if(nu>numax)numax=nu;
    }
    if(!size_mul(entries,3,&k)||!size_mul(mmax,3,&i)||
       !size_add(k,i,&k)||!size_add(k,numax,&k))return LIS_SC_SIZE;
    kuq=(double*)calloc_n(k,sizeof(double));
    if(!kuq)return LIS_SC_OUT_OF_MEMORY;
    if(base){
        p->scatter=prepare_map(base);
        if(base->scatter)read_pos=base->scatter->pos;
        else if(p->scatter)write_pos=p->scatter->pos;
    }
#ifdef _OPENMP
    if(parallel_blocks(p,kuq,k,entries,mmax,read_pos,write_pos,&st)){
        free(kuq);
        return st;
    }
#endif
    st=LIS_SC_OK;
    for(b=0;b<p->nb;b++){
        st=numeric_block(p,b,kuq,entries,mmax,read_pos,write_pos);
        if(st!=LIS_SC_OK)break;
        if(read_pos || write_pos){
            size_t nu=p->neighbors_ptr[b+1]-p->neighbors_ptr[b];
            size_t length=nu*(nu+(p->block_ptr[b+1]-p->block_ptr[b]));
            if(read_pos)read_pos+=length;
            if(write_pos)write_pos+=length;
        }
    }
    free(kuq);
    return st;
}

/* Clone only the symbolic state for a same-pattern numerical update.
 * New numeric values, factorizations and Schur coefficients are built in a
 * fresh plan.  The old plan remains fully usable if any step fails. */
static size_t *copy_index_array(const size_t *src,size_t count){
    size_t bytes;
    size_t *dst;
    if(!size_mul(count,sizeof(size_t),&bytes))return NULL;
    dst=(size_t*)calloc_n(count,sizeof(size_t));
    if(dst && count)memcpy(dst,src,bytes);
    return dst;
}
static lis_sc_status clone_symbolic(lis_sc_plan *p,const lis_sc_plan *src){
    size_t nlinks;
    p->nphys=src->nphys;
    p->nq=src->nq;
    p->nb=src->nb;
    nlinks=src->neighbors_ptr[src->nb];
    p->u2full=copy_index_array(src->u2full,p->nphys);
    p->full2u=copy_index_array(src->full2u,p->a.n);
    p->block_of=copy_index_array(src->block_of,p->a.n);
    p->local_of=copy_index_array(src->local_of,p->a.n);
    p->block_ptr=copy_index_array(src->block_ptr,p->nb+1);
    p->block_dof=copy_index_array(src->block_dof,p->nq);
    p->neighbors_ptr=copy_index_array(src->neighbors_ptr,p->nb+1);
    p->neighbors=copy_index_array(src->neighbors,nlinks);
    p->s.n=src->s.n;
    p->s.nnz=src->s.nnz;
    p->s.rowptr=copy_index_array(src->s.rowptr,p->nphys+1);
    p->s.colind=copy_index_array(src->s.colind,src->s.nnz);
    p->s.values=(double*)calloc_n(src->s.nnz,sizeof(double));
    if(!p->u2full||!p->full2u||!p->block_of||!p->local_of||
       !p->block_ptr||!p->block_dof||!p->neighbors_ptr||!p->neighbors||
       !p->s.rowptr||!p->s.colind||!p->s.values)return LIS_SC_OUT_OF_MEMORY;
    return LIS_SC_OK;
}

static int same_pattern(const lis_sc_csr *a,const lis_sc_csr *b){
    return a->n==b->n && a->nnz==b->nnz &&
           memcmp(a->rowptr,b->rowptr,(a->n+1)*sizeof(size_t))==0 &&
           (!a->nnz||memcmp(a->colind,b->colind,a->nnz*sizeof(size_t))==0);
}
static int same_blocks(const lis_sc_plan *p,const lis_sc_blocks *b){
    if(!b||p->nb!=b->nblocks)return 0;
    if(!p->nb)return 1;
    if(!b->block_ptr||!b->block_dof)return 0;
    return memcmp(p->block_ptr,b->block_ptr,(p->nb+1)*sizeof(size_t))==0 &&
        memcmp(p->block_dof,b->block_dof,p->nq*sizeof(size_t))==0;
}

lis_sc_status lis_sc_stage(lis_sc_plan **candidate, const lis_sc_plan *base,
                           const lis_sc_csr *a, const lis_sc_blocks *blocks,
                           lis_sc_reuse_mode mode, double pivot_tolerance){
    lis_sc_plan *p;
    lis_sc_status st;
    if(candidate)*candidate=NULL;
    if(!candidate||!blocks||!(mode==LIS_SC_FULL||mode==LIS_SC_NUMERIC||mode==LIS_SC_REUSE_ALL))return LIS_SC_BAD_ARGUMENT;
    if(!isfinite(pivot_tolerance)||pivot_tolerance<0||pivot_tolerance>=1)return LIS_SC_BAD_ARGUMENT;
    st=check_csr(a);if(st!=LIS_SC_OK)return st;
    if(mode!=LIS_SC_FULL){
        if(!base||!same_pattern(&base->a,a)||!same_blocks(base,blocks)||
           base->pivot_tol!=pivot_tolerance) return LIS_SC_PATTERN_MISMATCH;
        if(mode==LIS_SC_REUSE_ALL){
            if(!a->nnz || memcmp(base->a.values,a->values,a->nnz*sizeof(double))==0)
                return LIS_SC_OK;
            return LIS_SC_PATTERN_MISMATCH;
        }
    }
    p=(lis_sc_plan*)calloc_n(1,sizeof(*p));
    if(!p)return LIS_SC_OUT_OF_MEMORY;
    p->pivot_tol=pivot_tolerance;
    st=copy_csr(&p->a,a);if(st!=LIS_SC_OK)goto fail;
    if(mode==LIS_SC_NUMERIC){
        /* The earlier symbolic state is valid because both the entire CSR
         * sparsity pattern and block metadata were checked above. */
        st=clone_symbolic(p,base);if(st!=LIS_SC_OK)goto fail;
        st=check_locality(p);if(st!=LIS_SC_OK)goto fail;
    }else{
        st=validate_blocks(p,blocks);if(st!=LIS_SC_OK)goto fail;
        st=check_locality(p);if(st!=LIS_SC_OK)goto fail;
        st=build_neighbors(p);if(st!=LIS_SC_OK)goto fail;
        st=build_symbolic(p);if(st!=LIS_SC_OK)goto fail;
    }
    st=build_numeric(p,mode==LIS_SC_NUMERIC?base:NULL);if(st!=LIS_SC_OK)goto fail;
    *candidate=p;
    return LIS_SC_OK;
fail:
    lis_sc_free(p);
    return st;
}

/* Historical atomic replacement API, backed by the same transactional path. */
lis_sc_status lis_sc_build(lis_sc_plan **slot, const lis_sc_csr *a,
                           const lis_sc_blocks *blocks, lis_sc_reuse_mode mode,
                           double pivot_tolerance){
    lis_sc_plan *candidate=NULL;
    lis_sc_status st;
    if(!slot)return LIS_SC_BAD_ARGUMENT;
    st=lis_sc_stage(&candidate,*slot,a,blocks,mode,pivot_tolerance);
    if(st!=LIS_SC_OK)return st;
    if(candidate){
        lis_sc_plan *prior=*slot;
        *slot=candidate;
        lis_sc_free(prior);
    }
    return LIS_SC_OK;
}

const lis_sc_csr *lis_sc_matrix(const lis_sc_plan *p){return p?&p->s:NULL;}
size_t lis_sc_physical_dofs(const lis_sc_plan *p){return p?p->nphys:0;}
size_t lis_sc_internal_dofs(const lis_sc_plan *p){return p?p->nq:0;}
const size_t *lis_sc_physical_to_full(const lis_sc_plan *p){return p?p->u2full:NULL;}

lis_sc_status lis_sc_rhs(const lis_sc_plan *p,const double *b,double *g){
    size_t i,k,bl;
    double *zq=NULL,*tmp=NULL;
    if(!p||!b||!g)return LIS_SC_BAD_ARGUMENT;
    for(i=0;i<p->a.n;i++)if(!isfinite(b[i]))return LIS_SC_NONFINITE;
    zq=(double*)calloc_n(p->nq,sizeof(double));
    tmp=(double*)calloc_n(p->nphys,sizeof(double));
    if(!zq||!tmp){free(zq);free(tmp);return LIS_SC_OUT_OF_MEMORY;}
    for(bl=0;bl<p->nb;bl++){
        size_t start=p->block_ptr[bl],m=p->block_ptr[bl+1]-start;
        double *rhs=(double*)calloc_n(m,sizeof(double)),*wrk=(double*)calloc_n(m,sizeof(double));
        lis_sc_status st;
        if(!rhs||!wrk){free(rhs);free(wrk);free(zq);free(tmp);return LIS_SC_OUT_OF_MEMORY;}
        for(i=0;i<m;i++)rhs[i]=b[p->block_dof[start+i]];
        st=solve_gecp(m,p->lu+p->lu_ptr[bl],p->piv_r+start,p->piv_c+start,rhs,zq+start,wrk);
        free(rhs);free(wrk);
        if(st!=LIS_SC_OK){free(zq);free(tmp);return st;}
    }
    for(i=0;i<p->nphys;i++){
        size_t full=p->u2full[i];
        double val=b[full];
        for(k=p->a.rowptr[full];k<p->a.rowptr[full+1];k++){
            size_t col=p->a.colind[k],bl2=p->block_of[col];
            if(bl2!=SIZE_MAX)val-=p->a.values[k]*zq[p->block_ptr[bl2]+p->local_of[col]];
        }
        if(!isfinite(val)){free(zq);free(tmp);return LIS_SC_NONFINITE;}
        tmp[i]=val;
    }
    memcpy(g,tmp,p->nphys*sizeof(double));
    free(zq);free(tmp);
    return LIS_SC_OK;
}

lis_sc_status lis_sc_reconstruct(const lis_sc_plan *p,const double *u,
                                  const double *b,double *out){
    size_t bl,i,k;
    double *tmp;
    if(!p||!u||!b||!out)return LIS_SC_BAD_ARGUMENT;
    for(i=0;i<p->nphys;i++)if(!isfinite(u[i]))return LIS_SC_NONFINITE;
    for(i=0;i<p->a.n;i++)if(!isfinite(b[i]))return LIS_SC_NONFINITE;
    tmp=(double*)calloc_n(p->a.n,sizeof(double));
    if(!tmp)return LIS_SC_OUT_OF_MEMORY;
    for(i=0;i<p->nphys;i++)tmp[p->u2full[i]]=u[i];
    for(bl=0;bl<p->nb;bl++){
        size_t start=p->block_ptr[bl],m=p->block_ptr[bl+1]-start;
        double *rhs=(double*)calloc_n(m,sizeof(double)),*wrk=(double*)calloc_n(m,sizeof(double)),*sol=(double*)calloc_n(m,sizeof(double));
        lis_sc_status st;
        if(!rhs||!wrk||!sol){free(rhs);free(wrk);free(sol);free(tmp);return LIS_SC_OUT_OF_MEMORY;}
        for(i=0;i<m;i++){
            size_t full=p->block_dof[start+i];
            double val=b[full];
            for(k=p->a.rowptr[full];k<p->a.rowptr[full+1];k++){
                size_t ucol=p->full2u[p->a.colind[k]];
                if(ucol!=SIZE_MAX)val-=p->a.values[k]*u[ucol];
            }
            rhs[i]=val;
        }
        st=solve_gecp(m,p->lu+p->lu_ptr[bl],p->piv_r+start,p->piv_c+start,rhs,sol,wrk);
        if(st==LIS_SC_OK)for(i=0;i<m;i++)tmp[p->block_dof[start+i]]=sol[i];
        free(rhs);free(wrk);free(sol);
        if(st!=LIS_SC_OK){free(tmp);return st;}
    }
    memcpy(out,tmp,p->a.n*sizeof(double));
    free(tmp);
    return LIS_SC_OK;
}

/* w right-hand sides stored by row, for lis_gesolve_buckling_condensed(). z is indexed
 * as block_dof. forward: z=Kqq^-1*r_q, g=r_u-Kuq*z. backward: x_u=u, x_q=z-Kqq^-1*Kqu*u. */
static lis_sc_status block_solve(const lis_sc_plan *p,int w,const double *r,const double *u,double *z,double *x){
    int failed=0,threads=1;
    size_t most=0,b,stride;
    double *scratch;
    ptrdiff_t bl;
#ifdef _OPENMP
    threads=omp_get_max_threads();
#endif
    for(b=0;b<p->nb;b++)if(p->block_ptr[b+1]-p->block_ptr[b]>most)most=p->block_ptr[b+1]-p->block_ptr[b];
    if(!size_mul(most,(size_t)w+2,&stride))return LIS_SC_OUT_OF_MEMORY;
    scratch=(double*)calloc_n(stride,(size_t)threads*sizeof(double));
    if(!scratch)return LIS_SC_OUT_OF_MEMORY;
#ifdef _OPENMP
#pragma omp parallel reduction(|:failed)
#endif
    {
        size_t i,k;
        int c;
        double *t=scratch;
#ifdef _OPENMP
        t+=(size_t)omp_get_thread_num()*stride;
#pragma omp for schedule(static)
#endif
        for(bl=0;bl<(ptrdiff_t)p->nb;bl++){
            const size_t start=p->block_ptr[bl],m=p->block_ptr[bl+1]-start;
            double *rhs=t+m*(size_t)w,*wrk=rhs+m;
            for(i=0;i<m;i++){
                const size_t row=p->block_dof[start+i];
                double *ti=t+i*(size_t)w;
                if(r){for(c=0;c<w;c++)ti[c]=r[row*(size_t)w+(size_t)c];continue;}
                for(c=0;c<w;c++)ti[c]=0;
                for(k=p->a.rowptr[row];k<p->a.rowptr[row+1];k++){
                    const size_t col=p->full2u[p->a.colind[k]];
                    if(col!=SIZE_MAX)for(c=0;c<w;c++)ti[c]-=p->a.values[k]*u[col*(size_t)w+(size_t)c];
                }
            }
            /* solve column by column: m is small */
            for(c=0;c<w;c++){
                for(i=0;i<m;i++)rhs[i]=t[i*(size_t)w+(size_t)c];
                if(solve_gecp(m,p->lu+p->lu_ptr[bl],p->piv_r+start,p->piv_c+start,rhs,rhs,wrk)!=LIS_SC_OK)failed=1;
                for(i=0;i<m;i++){
                    if(r)z[(start+i)*(size_t)w+(size_t)c]=rhs[i];
                    else x[p->block_dof[start+i]*(size_t)w+(size_t)c]=z[(start+i)*(size_t)w+(size_t)c]+rhs[i];
                }
            }
        }
    }
    free(scratch);
    return failed?LIS_SC_NONFINITE:LIS_SC_OK;
}
lis_sc_status lis_sc_block_forward_internal(const lis_sc_plan *p,int w,const double *r,double *z,double *g){
    lis_sc_status st=block_solve(p,w,r,NULL,z,NULL);
    ptrdiff_t i;
    if(st!=LIS_SC_OK)return st;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(i=0;i<(ptrdiff_t)p->nphys;i++){
        const size_t row=p->u2full[i];
        double *gi=g+(size_t)i*(size_t)w;
        size_t k;
        int c;
        for(c=0;c<w;c++)gi[c]=r[row*(size_t)w+(size_t)c];
        for(k=p->a.rowptr[row];k<p->a.rowptr[row+1];k++){
            const size_t col=p->a.colind[k],b=p->block_of[col];
            if(b!=SIZE_MAX){
                const double *zk=z+(p->block_ptr[b]+p->local_of[col])*(size_t)w;
                for(c=0;c<w;c++)gi[c]-=p->a.values[k]*zk[c];
            }
        }
    }
    return st;
}
lis_sc_status lis_sc_block_backward_internal(const lis_sc_plan *p,int w,const double *u,double *z,double *x){
    ptrdiff_t i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(i=0;i<(ptrdiff_t)p->nphys;i++)
        memcpy(x+p->u2full[i]*(size_t)w,u+(size_t)i*(size_t)w,(size_t)w*sizeof(double));
    return block_solve(p,w,NULL,u,z,x);
}
void lis_sc_blocks_internal(const lis_sc_plan *p,lis_sc_blocks *blocks,double *pivot_tolerance){
    blocks->nblocks=p->nb;blocks->block_ptr=p->block_ptr;blocks->block_dof=p->block_dof;
    *pivot_tolerance=p->pivot_tol;
}

lis_sc_status lis_sc_true_residual(const lis_sc_plan *p,const double *b,
                                    const double *x,double *rr){
    size_t i,k;
    double bnorm=0,rnorm=0;
    if(!p||!b||!x||!rr)return LIS_SC_BAD_ARGUMENT;
    for(i=0;i<p->a.n;i++)if(!isfinite(x[i])||!isfinite(b[i]))return LIS_SC_NONFINITE;
    for(i=0;i<p->a.n;i++){
        long double dot=0;
        for(k=p->a.rowptr[i];k<p->a.rowptr[i+1];k++){
            size_t col=p->a.colind[k];
            if(!isfinite(x[col]))return LIS_SC_NONFINITE;
            dot+=(long double)p->a.values[k]*(long double)x[col];
        }
        if(!isfinite(b[i])||!isfinite((double)dot))return LIS_SC_NONFINITE;
        bnorm=hypot(bnorm,b[i]);
        rnorm=hypot(rnorm,(double)(dot-(long double)b[i]));
    }
    *rr=bnorm ? rnorm/bnorm : rnorm;
    return isfinite(*rr)?LIS_SC_OK:LIS_SC_NONFINITE;
}

lis_sc_status lis_sc_project_modes(const lis_sc_plan *p,size_t count,
                                    const double *full,double *phys){
    size_t i,k,total;
    if(!p || (count && (!full||!phys)))return LIS_SC_BAD_ARGUMENT;
    if(!size_mul(count,p->a.n,&total) || !size_mul(count,p->nphys,&total))
        return LIS_SC_SIZE;
    /* Reject invalid input before modifying any of the output modes. */
    for(k=0;k<count;k++)for(i=0;i<p->nphys;i++)
        if(!isfinite(full[k*p->a.n+p->u2full[i]]))return LIS_SC_NONFINITE;
    for(k=0;k<count;k++)for(i=0;i<p->nphys;i++)
        phys[k*p->nphys+i]=full[k*p->a.n+p->u2full[i]];
    return LIS_SC_OK;
}
lis_sc_status lis_sc_project_labels(const lis_sc_plan *p,const long *src,long *dst){
    size_t i;
    if(!p||!src||!dst)return LIS_SC_BAD_ARGUMENT;
    for(i=0;i<p->nphys;i++)dst[i]=src[p->u2full[i]];
    return LIS_SC_OK;
}
const char *lis_sc_status_string(lis_sc_status st){
    switch(st){
    case LIS_SC_OK:return "OK";case LIS_SC_BAD_ARGUMENT:return "BAD_ARGUMENT";
    case LIS_SC_BAD_CSR:return "BAD_CSR";case LIS_SC_BAD_MAP:return "BAD_MAP";
    case LIS_SC_COUPLED_BLOCKS:return "COUPLED_BLOCKS";
    case LIS_SC_SINGULAR_BLOCK:return "SINGULAR_BLOCK";
    case LIS_SC_NONFINITE:return "NONFINITE";case LIS_SC_SIZE:return "SIZE";
    case LIS_SC_OUT_OF_MEMORY:return "OUT_OF_MEMORY";
    case LIS_SC_PATTERN_MISMATCH:return "PATTERN_MISMATCH";
    case LIS_SC_UNSUPPORTED:return "UNSUPPORTED";
    case LIS_SC_SOLVER_ERROR:return "SOLVER_ERROR";
    case LIS_SC_RESIDUAL_REJECTED:return "RESIDUAL_REJECTED";
    case LIS_SC_REBIND_REQUIRED:return "REBIND_REQUIRED";
    default:return "UNKNOWN";
    }
}
