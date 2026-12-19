/*
 * Opt-in serial real-double ILUTP with dynamic COLUMN pivoting.
 *
 * The active permutation maps factor-space columns to source columns.
 * U stores source-column labels while factors are constructed.  This
 * avoids O(nnz(U)) rewrites for each pivot.  Upon completion U indices
 * are remapped once to final factor-space positions.
 *
 * L U approximates A Q, where Q maps factor-space coordinates to
 * original columns (precon->ilutp_colperm).
 *
 * Keep this implementation separate from the existing ILUT kernels;
 * no legacy behavior is changed when -ilutp 0.
 */

typedef struct
{
    LIS_INT col;
    LIS_SCALAR value;
    LIS_REAL magnitude;
} LIS_ILUTP_ENTRY;

static int
lis_ilutp_compare_desc(const void *va,const void *vb)
{
    const LIS_ILUTP_ENTRY *a=(const LIS_ILUTP_ENTRY *)va;
    const LIS_ILUTP_ENTRY *b=(const LIS_ILUTP_ENTRY *)vb;
    if(a->magnitude>b->magnitude) return -1;
    if(a->magnitude<b->magnitude) return 1;
    if(a->col<b->col) return -1;
    if(a->col>b->col) return 1;
    return 0;
}

/* Maintain the cap strongest entries using a worst-at-root heap.
 * Deterministic tie-break (column ascending) matches the old full qsort.
 * Sorting only retained entries reduces limited-fill selection to
 * O(m log(cap) + cap log(cap)), instead of O(m log(m)).
 */
static void
lis_ilutp_worst_heap_down(LIS_ILUTP_ENTRY *entry,LIS_INT pos,LIS_INT n)
{
    LIS_ILUTP_ENTRY held=entry[pos];
    while(pos<n/2)
    {
        LIS_INT child=2*pos+1;
        if(child>=n) break;
        if(child+1<n &&
           lis_ilutp_compare_desc(&entry[child+1],&entry[child])>0)
            child++;
        if(lis_ilutp_compare_desc(&entry[child],&held)<=0) break;
        entry[pos]=entry[child];
        pos=child;
    }
    entry[pos]=held;
}
static LIS_INT
lis_ilutp_keep_largest(LIS_ILUTP_ENTRY *entry,LIS_INT m,LIS_INT cap)
{
    LIS_INT i,kept;
    kept=m<cap?m:cap;
    if(kept<=0) return 0;
    if(m>kept)
    {
        for(i=kept/2;i>0;i--)
            lis_ilutp_worst_heap_down(entry,i-1,kept);
        for(i=kept;i<m;i++)
        {
            if(lis_ilutp_compare_desc(&entry[i],&entry[0])<0)
            {
                entry[0]=entry[i];
                lis_ilutp_worst_heap_down(entry,0,kept);
            }
        }
    }
    qsort(entry,(size_t)kept,sizeof(entry[0]),lis_ilutp_compare_desc);
    return kept;
}

/* A min-heap avoids O(lower_fill^2) selection scans. Lower column fill
 * may appear during elimination, so a fixed initial sort is insufficient. */
static void lis_ilutp_heap_push(LIS_INT *a,LIS_INT *count,LIS_INT col)
{
    size_t i=(size_t)(*count);
    (*count)++;
    while(i>0 && a[(i-1)/2]>col)
    {
        a[i]=a[(i-1)/2];
        i=(i-1)/2;
    }
    a[i]=col;
}
static LIS_INT lis_ilutp_heap_pop(LIS_INT *a,LIS_INT *count)
{
    LIS_INT first=a[0],last;
    size_t i=0,n,c;
    (*count)--;
    if(*count==0) return first;
    last=a[*count];
    n=(size_t)(*count);
    while(2*i+1<n)
    {
        c=2*i+1;
        if(c+1<n && a[c+1]<a[c]) c++;
        if(last<=a[c]) break;
        a[i]=a[c];
        i=c;
    }
    a[i]=last;
    return first;
}

/* 3-level bit set priority queue, opt-in. The top word covers <=262144
 * column indices. Each entry is unique due to the existing seen marker. */
static inline void lis181_bits_push(uint64_t *b0,uint64_t *b1,uint64_t *top,LIS_INT *cnt,LIS_INT c)
{
    unsigned w=(unsigned)c>>6,h=w>>6;
    b0[w]|=UINT64_C(1)<<((unsigned)c&63);
    b1[h]|=UINT64_C(1)<<(w&63);
    *top|=UINT64_C(1)<<h;
    ++*cnt;
}
/* The bitmap helper is also compiled on non-GNU toolchains. */
static inline unsigned lis181_ctz64(uint64_t x)
{
#if defined(__GNUC__) || defined(__clang__)
    return (unsigned)__builtin_ctzll(x);
#else
    unsigned n=0;
    while ((x & UINT64_C(1))==0) { x>>=1; ++n; }
    return n;
#endif
}
static inline LIS_INT lis181_bits_pop(uint64_t *b0,uint64_t *b1,uint64_t *top,LIS_INT *cnt)
{
    unsigned h=lis181_ctz64(*top);
    unsigned w=(h<<6)+lis181_ctz64(b1[h]);
    unsigned c=lis181_ctz64(b0[w]);
    b0[w]&=b0[w]-UINT64_C(1);
    if(!b0[w]) {
        b1[h]&=b1[h]-UINT64_C(1);
        if(!b1[h])*top&=*top-UINT64_C(1);
    }
    --*cnt;
    return (LIS_INT)((w<<6)+c);
}
static int lis181_col_order(const void *va,const void *vb)
{
    const LIS_ILUTP_ENTRY *a=va,*b=vb;
    return (a->col>b->col)-(a->col<b->col);
}

/* Experimental fixed-pattern full LU for symmetric CSR structure.
 * Numeric values need not be symmetric. No pivoting or dropping.
 * Separate symbolic reach allows a marker-free numeric scatter.
 */
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int lis_ilutp_cmp_index(const void *a,const void *b)
{
    LIS_INT x=*(const LIS_INT*)a,y=*(const LIS_INT*)b;
    return (x>y)-(x<y);
}
/* Each row writes its own factors, reads only completed dependency rows. */
static LIS_INT lis_ilutp_numeric_row(LIS_MATRIX A,LIS_MATRIX_ILU L,LIS_MATRIX_ILU U,LIS_VECTOR D,
  LIS_INT i,LIS_SCALAR *w,const LIS_INT *perm,const LIS_INT *inv)
{
    LIS_INT j,k,t,c; LIS_SCALAR f,pivot;
        if(perm) {
            LIS_INT old=perm[i];
            for(k=A->ptr[old];k<A->ptr[old+1];k++) {
                LIS_SCALAR v=A->value[k];
                if(!isfinite((double)v))return LIS_ERR_ILL_ARG;
                w[inv[A->index[k]]]=v;
            }
        } else {
            for(k=A->ptr[i];k<A->ptr[i+1];k++) w[A->index[k]]=A->value[k];
        }
        for(t=0;t<L->nnz[i];t++) {
            j=L->index[i][t]; f=w[j]*D->value[j];
            if(!isfinite((double)f)) {return LIS_BREAKDOWN;}
            L->value[i][t]=f; w[j]=0;
            if(f!=0) {
                LIS_INT len=U->nnz[j]; const LIS_INT *idx=U->index[j]; const LIS_SCALAR *val=U->value[j];
                for(c=0;c<len;c++) w[idx[c]]-=f*val[c];
            }
        }
        pivot=w[i]; w[i]=0;
        if(!isfinite((double)pivot)||pivot==0||!isfinite(1.0/(double)pivot)) {return LIS_BREAKDOWN;}
        D->value[i]=1.0/pivot;
        for(t=0;t<U->nnz[i];t++) {
            j=U->index[i][t]; f=w[j]; w[j]=0;
            if(!isfinite((double)f)) {return LIS_BREAKDOWN;}
            U->value[i][t]=f;
        }
    return LIS_SUCCESS;
}
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
/* Store factors directly in packed binary32 buffers. Work row and
 * reciprocal diagonal stay binary64. Each eliminated row reads only
 * previously published rounded U coefficients. Use the rounded L
 * multiplier for the update, matching the stored L coefficient. */
static LIS_INT lis_ilutp_symbolic_fp32_numeric(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,LIS_SCALAR *w,float *lv,float *uv,
    const size_t *up)
{
    LIS_INT i,j,k,t,c;
    size_t pos=0;
    for(i=0;i<A->n;i++) {
        LIS_SCALAR f,pivot;
        for(k=A->ptr[i];k<A->ptr[i+1];k++)w[A->index[k]]=A->value[k];
        for(t=0;t<L->nnz[i];t++) {
            j=L->index[i][t];f=w[j]*D->value[j];
            if(!isfinite((double)f)||fabs((double)f)>FLT_MAX)return LIS_BREAKDOWN;
            lv[pos]=(float)f;f=(LIS_SCALAR)lv[pos++];w[j]=0;
            if(f!=0)for(c=0;c<U->nnz[j];c++)
                w[U->index[j][c]]-=f*(LIS_SCALAR)uv[up[j]+(size_t)c];
        }
        pivot=w[i];w[i]=0;
        if(!isfinite((double)pivot)||pivot==0||!isfinite(1.0/(double)pivot)||
           1.0/(double)pivot==0)return LIS_BREAKDOWN;
        D->value[i]=1.0/pivot;
        for(t=0;t<U->nnz[i];t++) {
            j=U->index[i][t];f=w[j];w[j]=0;
            if(!isfinite((double)f)||fabs((double)f)>FLT_MAX)return LIS_BREAKDOWN;
            uv[up[i]+(size_t)t]=(float)f;
        }
    }
    return LIS_SUCCESS;
}
/* Allocate only packed numerical buffers. Commit both buffers together
 * after the entire numeric setup succeeds; the caller owns L/U/D/w. */
static LIS_INT lis_ilutp_full_packed_numeric(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,LIS_SCALAR *w,uint64_t used,LIS_PRECON precon)
{
    LIS_INT i,n=A->n,err=LIS_SUCCESS;
    float *lv=NULL,*uv=NULL;
    size_t *up=NULL,half;
    if(used/2>SIZE_MAX/sizeof(float)||(size_t)n>=SIZE_MAX/sizeof(*up))
        return LIS_OUT_OF_MEMORY;
    half=(size_t)(used/2);
    lv=lis_malloc((half?half:1)*sizeof(*lv),"symbolic FP32 L values");
    uv=lis_malloc((half?half:1)*sizeof(*uv),"symbolic FP32 U values");
    up=lis_malloc(((size_t)n+1)*sizeof(*up),"symbolic FP32 U offsets");
    if(!lv||!uv||!up){err=LIS_OUT_OF_MEMORY;goto done;}
    up[0]=0;
    for(i=0;i<n;i++)up[i+1]=up[i]+(size_t)U->nnz[i];
    if(up[n]!=half){err=LIS_ERR_ILL_ARG;goto done;}
    err=lis_ilutp_symbolic_fp32_numeric(A,L,U,D,w,lv,uv,up);
    if(err)goto done;
    precon->ilutp_fp32_l=lv;lv=NULL;precon->ilutp_fp32_u=uv;uv=NULL;
done:
    lis_free(lv);lis_free(uv);lis_free(up);
    return err;
}
#endif
static LIS_INT lis_ilutp_full_symbolic(LIS_MATRIX A,LIS_PRECON precon,uint64_t limit,int packed32)
{
    LIS_INT n=A->n,i,j,k,t,m,lo,hi,mid,err=LIS_SUCCESS;
    LIS_INT *parent=NULL,*mark=NULL,*reach=NULL,*count=NULL,*perm=NULL;
    LIS_MATRIX_ILU L=NULL,U=NULL;
    LIS_VECTOR D=NULL;
    LIS_SCALAR *w=NULL;
    uint64_t used=0;
    /* Only sorted, duplicate-free, structurally symmetric CSR is supported.
     * Validate all rows before binary-searching transposed entries. */
    for(i=0;i<n;i++) {
        if(A->ptr[i]<0 || A->ptr[i+1]<A->ptr[i] || A->ptr[i+1]>A->nnz)
            return LIS_ERR_ILL_ARG;
        for(k=A->ptr[i];k<A->ptr[i+1];k++) {
            j=A->index[k];
            if(j<0 || j>=n || !isfinite((double)A->value[k])) return LIS_ERR_ILL_ARG;
            if(k>A->ptr[i] && A->index[k-1]>=j) return LIS_ERR_NOT_IMPLEMENTED;
        }
    }
    for(i=0;i<n;i++) for(k=A->ptr[i];k<A->ptr[i+1];k++) {
        j=A->index[k]; if(j==i) continue;
        lo=A->ptr[j]; hi=A->ptr[j+1];
        while(lo<hi) {mid=lo+(hi-lo)/2; if(A->index[mid]<i) lo=mid+1; else hi=mid;}
        if(lo==A->ptr[j+1] || A->index[lo]!=i) return LIS_ERR_NOT_IMPLEMENTED;
    }
    parent=lis_malloc((size_t)n*sizeof(*parent),"symbolic LU parent");
    mark=lis_malloc((size_t)n*sizeof(*mark),"symbolic LU mark");
    reach=lis_malloc((size_t)n*sizeof(*reach),"symbolic LU reach");
    count=lis_malloc((size_t)n*sizeof(*count),"symbolic LU count");
    perm=lis_malloc((size_t)n*sizeof(*perm),"symbolic LU identity");
    w=lis_malloc((size_t)n*sizeof(*w),"symbolic LU workspace");
    if(!parent||!mark||!reach||!count||!perm||!w) {err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++) {parent[i]=-1; mark[i]=-1; count[i]=0; perm[i]=i; w[i]=0;}
    if((err=lis_matrix_ilu_create(n,1,&L)) || (err=lis_matrix_ilu_create(n,1,&U)) ||
       (err=lis_matrix_ilu_setCR(L)) || (err=lis_matrix_ilu_setCR(U)) ||
       (err=lis_vector_duplicate(A,&D))) goto done;
    /* ILU row arrays are owned by lis_matrix_ilu_destroy(), which uses
     * free() for rows and lis_free() for tracked outer arrays. */
    /* Compute elimination tree and each lower row pattern. Every visited
     * node is a structural lower entry. Parent always exceeds child. */
    for(i=0;i<n;i++) {
        m=0; mark[i]=i;
        for(k=A->ptr[i];k<A->ptr[i+1] && A->index[k]<i;k++) {
            j=A->index[k];
            while(mark[j]!=i) {
                mark[j]=i; reach[m++]=j;
                if(parent[j]<0) parent[j]=i;
                j=parent[j];
            }
        }
        if((uint64_t)m>(limit-used)/2) {err=LIS_OUT_OF_MEMORY;goto done;}
        used+=2*(uint64_t)m;
        if(m) {
            qsort(reach,(size_t)m,sizeof(*reach),lis_ilutp_cmp_index);
            L->index[i]=malloc((size_t)m*sizeof(LIS_INT));
            if(!packed32)L->value[i]=malloc((size_t)m*sizeof(LIS_SCALAR));
            if(!L->index[i]||(!packed32&&!L->value[i])) {L->nnz[i]=m;err=LIS_OUT_OF_MEMORY;goto done;}
            L->nnz[i]=m;
            memcpy(L->index[i],reach,(size_t)m*sizeof(*reach));
            for(t=0;t<m;t++) count[reach[t]]++;
        }
    }
    for(i=0;i<n;i++) if(count[i]) {
        U->index[i]=malloc((size_t)count[i]*sizeof(LIS_INT));
        if(!packed32)U->value[i]=malloc((size_t)count[i]*sizeof(LIS_SCALAR));
        U->nnz[i]=count[i];
        if(!U->index[i]||(!packed32&&!U->value[i])) {err=LIS_OUT_OF_MEMORY;goto done;}
    }
    memset(count,0,(size_t)n*sizeof(*count));
    for(i=0;i<n;i++) for(t=0;t<L->nnz[i];t++) {
        j=L->index[i][t]; U->index[j][count[j]++]=i;
    }
    if(packed32) {
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
        err=lis_ilutp_full_packed_numeric(A,L,U,D,w,used,precon);
#else
        err=LIS_ERR_NOT_IMPLEMENTED;
#endif
        if(err)goto done;
    } else {
        /* Recovered scalar numerical row kernel, shared with refactorization. */
        for(i=0;i<n;i++) {
            err=lis_ilutp_numeric_row(A,L,U,D,i,w,NULL,NULL);
            if(err) goto done;
        }
    }
    precon->L=L;L=NULL;precon->U=U;U=NULL;precon->D=D;D=NULL;
    precon->ilutp_colperm=perm;perm=NULL;precon->ilutp_swap_count=0;
    precon->ilutp_symbolic_factor=1;
    precon->ilutp_symbolic_valid=1;
 done:
    lis_matrix_ilu_destroy(L);lis_matrix_ilu_destroy(U);lis_vector_destroy(D);
    lis_free(parent);lis_free(mark);lis_free(reach);lis_free(count);lis_free(perm);lis_free(w);
    return err;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilutp_csr"
/* The domain map is sorted by original row number. */
static LIS_INT lis_ilutp_view_find(const LIS_INT *map,LIS_INT n,LIS_INT col,int contiguous)
{
    LIS_INT lo=0,hi=n;
    if(contiguous) return col>=map[0] && col<=map[n-1] ? col-map[0] : -1;
    while(lo<hi) {
        LIS_INT mid=lo+(hi-lo)/2;
        if(map[mid]<col) lo=mid+1;
        else hi=mid;
    }
    return lo<n && map[lo]==col ? lo : -1;
}

/* The explicit ILUTP option group is authoritative, even at budget=0.
 * The legacy environment is read only when that group was never set. */
static int lis_ilutp_exp_requested(LIS_SOLVER solver)
{
    if(solver->ilutp_memory.configured)return solver->ilutp_memory.budget!=0;
    return getenv("ILUTP_EXPERIMENTAL_BUDGET") || getenv("LIS185_DROP_L") ||
           getenv("LIS185_DROP_U") || getenv("LIS185_STORE_L");
}
static int lis_ilutp_exp_direct(LIS_SOLVER solver)
{
    if(solver->ilutp_memory.configured)
        return solver->ilutp_memory.budget && solver->ilutp_memory.direct_csr;
    const char *v=getenv("LIS184_DIRECT_CSR");
    return v && !strcmp(v,"1") && getenv("ILUTP_EXPERIMENTAL_BUDGET");
}
static int lis_ilutp_exp_split(LIS_SOLVER solver)
{
    if(solver->ilutp_memory.configured)
        return solver->ilutp_memory.budget &&
               (solver->ilutp_memory.drop_l>=0 || solver->ilutp_memory.drop_u>=0 ||
                solver->ilutp_memory.store_l>=0);
    return getenv("LIS185_DROP_L") || getenv("LIS185_DROP_U") || getenv("LIS185_STORE_L");
}

/* Experimental controls are parsed before launching workers. */
static int lis_ilutp_exp_uint(const char *name,unsigned long fallback,
    unsigned long min,unsigned long max,unsigned long *out)
{
    const char *v=getenv(name);
    char *end=NULL;
    unsigned long x;
    if(!v){*out=fallback;return 1;}
    if(*v<'0'||*v>'9')return 0;
    errno=0;
    x=strtoul(v,&end,10);
    if(errno==ERANGE||end==v||*end||x<min||x>max)return 0;
    *out=x;return 1;
}
static int lis_ilutp_exp_trace(LIS_SOLVER solver)
{
    const char *v=solver->ilutp_memory.configured ? NULL : getenv("LIS_EXPERIMENTAL_TRACE");
    return (solver->options[LIS_OPTIONS_OUTPUT]&LIS_PRINT_OUT) ||
        (v && !strcmp(v,"1"));
}
#include "lis_ilutp_bounded_parallel.inc"

static LIS_INT
lis_precon_create_ilutp_csr_core(LIS_SOLVER solver,LIS_PRECON precon,
    const LIS_INT *map,LIS_INT view_n,LIS_INT view_nnz)
{
#if defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)solver; (void)precon; (void)map; (void)view_n; (void)view_nnz;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX A=solver->A;
    LIS_MATRIX_ILU L=NULL,U=NULL;
    LIS_VECTOR D=NULL;
    LIS_INT n=map?view_n:A->n,i,j,k,orig,stamp,nlo,nup,processed;
    LIS_INT source_row,matrix_nnz=map?view_nnz:A->nnz;
    const int contiguous=map && n>0 && map[n-1]-map[0]==n-1;
    LIS_INT best,t,col,cap,nnz,m,err=LIS_SUCCESS,kept;
    LIS_INT *perm=NULL,*inv=NULL,*seen=NULL,*lower=NULL,*finished=NULL,*upper=NULL;
    LIS_SCALAR *w=NULL,fact,delta,pivot,swapval;
    LIS_ILUTP_ENTRY *entries=NULL;
    LIS_REAL drop,rate,tau,pivot_tol,rowmax,rowsum,tolnorm,maxval,v;
    LIS_INT swapcol,swaps=0;
    LIS_INT full=solver->ilutp_full;
    /* FP32 compression releases individual numerical rows; keep that
     * path on legacy storage. Fixed-pattern symbolic factors are separate. */
    const int arena_enabled=solver->ilutp_enabled==LIS_ILUTP_FP64 &&
        solver->precon_half_mode==LIS_PRECON_HALF_OFF && !solver->ilutp_reuse;
    LIS_ILU_ARENA_CURSOR lower_arena={0},upper_arena={0};
    uint64_t fill_used=0,fill_limit=0;
    const char *exp_env=solver->ilutp_memory.configured ? NULL : getenv("ILUTP_EXPERIMENTAL_BUDGET");
    uint64_t exp_budget=0,exp_used=0,exp_drops=0;
    if(exp_env){
        char *end=NULL;
        if(*exp_env<'0'||*exp_env>'9')return LIS_ERR_ILL_ARG;
        errno=0;
        exp_budget=strtoull(exp_env,&end,10);
        if(errno==ERANGE||end==exp_env||*end||!exp_budget)return LIS_ERR_ILL_ARG;
    }
    unsigned long consistent=0,fast_value=0,nth=1,arena_target=4096,direct=0;
    if(solver->ilutp_memory.configured){
        exp_budget=solver->ilutp_memory.budget;
        consistent=solver->ilutp_memory.consistent_drop;
        fast_value=solver->ilutp_memory.fast;
        nth=solver->ilutp_memory.threads;
        arena_target=solver->ilutp_memory.arena_target;
        direct=solver->ilutp_memory.direct_csr;
    } else if(exp_budget &&
       (!lis_ilutp_exp_uint("ILUTP_EXPERIMENTAL_CONSISTENT_DROP",0,0,1,&consistent) ||
        !lis_ilutp_exp_uint("ILUTP_EXPERIMENTAL_FAST",0,0,7,&fast_value) ||
        !lis_ilutp_exp_uint("ILUTP_EXPERIMENTAL_THREADS",1,1,8,&nth) ||
        !lis_ilutp_exp_uint("LIS184_ARENA_TARGET",4096,4096,262144,&arena_target) ||
        !lis_ilutp_exp_uint("LIS184_DIRECT_CSR",0,0,1,&direct)))
        return LIS_ERR_ILL_ARG;
    if(solver->ilutp_memory.configured && !exp_budget){
        consistent=fast_value=direct=0;nth=1;arena_target=4096;
    }
    int consistent_drop=(int)consistent;
    unsigned fast=(unsigned)fast_value;
    int fast_bits=(fast&1)&&n>0&&n<=262144;
    uint64_t *bits0=NULL,*bits1=NULL,top=0;

    if(exp_budget && (full || map || !solver->ilutp_threshold))
        return LIS_ERR_ILL_ARG;
    if(exp_budget && exp_budget<(uint64_t)n)return LIS_ERR_ILUTP_BUDGET;

#ifdef _OPENMP
    /* Existing ILU triangular kernels partition factors by OpenMP rank. */
    if(omp_get_max_threads()!=1 && !(full && solver->ilutp_symbolic))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP requires one solver OpenMP thread");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
#endif
    if(A->matrix_type!=LIS_MATRIX_CSR || A->nprocs!=1 ||
       A->n!=A->gn || A->is!=0 || n<1 ||
       A->ptr==NULL || A->index==NULL || A->value==NULL ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP supports serial real-double CSR with FP16 disabled");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if((size_t)n>SIZE_MAX/sizeof(LIS_ILUTP_ENTRY) ||
       (size_t)n>SIZE_MAX/sizeof(LIS_SCALAR) ||
       (size_t)n>SIZE_MAX/sizeof(LIS_INT))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP temporary allocation size overflow");
        return LIS_ERR_ILL_ARG;
    }
    if(A->ptr[0]!=0 || A->ptr[A->n]!=A->nnz)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP CSR row pointers are inconsistent");
        return LIS_ERR_ILL_ARG;
    }

    drop=(LIS_REAL)solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
    rate=(LIS_REAL)solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
    pivot_tol=(LIS_REAL)solver->params[
        LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];
    tau=solver->ilutp_threshold;
    if(!isfinite((double)drop) || drop<0.0 ||
       !isfinite((double)rate) || rate<0.0 ||
       !isfinite((double)pivot_tol) || pivot_tol<0.0 ||
       !isfinite((double)tau) || tau<0.0 || tau>1.0)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "ILUTP requires finite nonnegative drop/rate/pivot tolerance and threshold in [0,1]");
        return LIS_ERR_ILL_ARG;
    }
    {
        double budget=((double)matrix_nnz/(2.0*(double)n))*rate;
        cap=(budget>=(double)(n-1)) ? n-1 : (LIS_INT)budget;
    }
    if(full)
    {
        /* No dropping or diagonal perturbation. Pivot against the
         * surviving Schur-complement column when the requested
         * -ilutp_threshold deems the current pivot insufficient.
         * A*Q=L*U in exact arithmetic; Q is carried by LIS ILUTP.
         * Factor nnz is bounded independently of sparse pivot fill. */
        uint64_t imax=sizeof(LIS_INT)==4 ? INT32_MAX : INT64_MAX;
        uint64_t auto_limit=(uint64_t)matrix_nnz;
        if(auto_limit>imax/20) auto_limit=imax;
        else auto_limit*=20;
        if(auto_limit<(uint64_t)n*4) auto_limit=(uint64_t)n*4;
        fill_limit=solver->ilutp_full_limit ?
            (uint64_t)solver->ilutp_full_limit : auto_limit;
        drop=0.0;
        pivot_tol=0.0;
        /* Respect -ilutp_threshold also in complete-fill mode.
         * A strongest-column pivot at every row can introduce
         * unnecessary permutations and sparse factor fill. */
        cap=n-1;
    }

    /* Never overwrite live factor/permutation pointers on a reused object. */
    if(precon->L || precon->U || precon->D ||
       precon->ilutp_colperm || precon->ilut_perm)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP requires a fresh preconditioner");
        return LIS_ERR_ILL_ARG;
    }
    if(full && tau==0.0 && solver->ilutp_symbolic)
    {
        if(map) return LIS_ERR_NOT_IMPLEMENTED;
        err=lis_ilutp_full_symbolic(A,precon,fill_limit,solver->ilutp_enabled==LIS_ILUTP_FP32);
        /* Explicit symbolic selection never silently falls back to dynamic LU. */
        return err;
    }
#ifdef _OPENMP
    /* Only the fixed-pattern no-pivot path is extended to multi-thread
     * outer solvers. Never enter a legacy block factorization here. */
    if(omp_get_max_threads()!=1) return LIS_ERR_NOT_IMPLEMENTED;
#endif
    /* The no-pivot case is precisely legacy ILUT, including drop/fill
     * selection and floating-point evaluation order. */
    if(tau==0.0 && !full)
    {
        if(map) return LIS_ERR_NOT_IMPLEMENTED;
        err=lis_precon_create_ilut_csr(solver,precon);
        if(err) return err;
        perm=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                    "ILUTP identity permutation");
        if(!perm)
        {
            /* Legacy ILUT succeeded but the identity-permutation
             * allocation failed. Do not expose incomplete setup state. */
            lis_matrix_ilu_destroy(precon->L);
            lis_matrix_ilu_destroy(precon->U);
            lis_vector_destroy(precon->D);
            precon->L=NULL;
            precon->U=NULL;
            precon->D=NULL;
            LIS_SETERR_MEM((size_t)n*sizeof(LIS_INT));
            return LIS_OUT_OF_MEMORY;
        }
        for(i=0;i<n;i++) perm[i]=i;
        precon->ilutp_colperm=perm;
        return LIS_SUCCESS;
    }
#if defined(LIS_ILUTP_BOUNDED_PARALLEL_ENABLED)
    if(exp_budget && consistent_drop && (fast&7)==7 && nth>1 && !full && !map && arena_enabled) {
        LIS_INT pstatus=lis181_parallel(solver,precon,cap,tau,drop,pivot_tol,exp_budget,(int)nth,(size_t)arena_target);
        if(pstatus==LIS_SUCCESS)return LIS_SUCCESS;
        if(pstatus!=LIS_ERR_NOT_IMPLEMENTED)return pstatus;
        if(lis_ilutp_exp_split(solver))
            return LIS_ERR_NOT_IMPLEMENTED; /* never substitute a uniform drop silently */
        if(lis_ilutp_exp_trace(solver))fprintf(stderr,"LIS181_PARALLEL_FALLBACK serial dynamic pivoting\n");
    }
#endif
    if(lis_ilutp_exp_split(solver)) {
        if(lis_ilutp_exp_trace(solver))fprintf(stderr,"LIS185_UNSUPPORTED split drop requires opt-in parallel budget path\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    perm=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                               "ILUTP column permutation");
    inv=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                              "ILUTP inverse permutation");
    seen=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                               "ILUTP sparse row markers");
    lower=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                "ILUTP lower min-heap");
    finished=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                   "ILUTP processed lower entries");
    upper=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                "ILUTP upper queue");
    w=(LIS_SCALAR *)lis_malloc((size_t)n*sizeof(LIS_SCALAR),
                               "ILUTP row coefficients");
    entries=(LIS_ILUTP_ENTRY *)lis_malloc(
        (size_t)n*sizeof(LIS_ILUTP_ENTRY),"ILUTP fill ranking");
    if(!perm || !inv || !seen || !lower || !finished || !upper ||
       !w || !entries)
    {
        err=LIS_OUT_OF_MEMORY;
        goto cleanup;
    }
    if(fast_bits){
        bits0=calloc(((size_t)n+63)/64,sizeof(*bits0));
        bits1=calloc(((size_t)n+4095)/4096,sizeof(*bits1));
        if(!bits0 || !bits1){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    }
    memset(seen,0,(size_t)n*sizeof(LIS_INT));
    for(i=0;i<n;i++) perm[i]=inv[i]=i;

    err=lis_matrix_ilu_create(n,1,&L);
    if(err) goto cleanup;
    err=lis_matrix_ilu_create(n,1,&U);
    if(err) goto cleanup;
    err=lis_matrix_ilu_setCR(L);
    if(err) goto cleanup;
    err=lis_matrix_ilu_setCR(U);
    if(err) goto cleanup;
    if(map) {
        err=lis_vector_create(A->comm,&D);
        if(!err) err=lis_vector_set_size(D,n,n);
    } else err=lis_vector_duplicate(A,&D);
    if(err) goto cleanup;

    lower_arena.target=upper_arena.target=(size_t)(n<4096?n:4096);
    lower_arena.deferred=upper_arena.deferred=1;
    for(i=0;i<n;i++)
    {
        stamp=i+1;
        nlo=nup=processed=0;
        rowmax=rowsum=0.0;
        source_row=map?map[i]:i;
        nnz=0;
        seen[i]=stamp;
        w[i]=(LIS_SCALAR)0.0;

        for(k=A->ptr[source_row];k<A->ptr[source_row+1];k++)
        {
            orig=A->index[k];
            if(orig<0 || orig>=A->n ||
               !isfinite((double)A->value[k]))
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "ILUTP CSR contains invalid column indices or nonfinite values");
                err=LIS_ERR_ILL_ARG;
                goto cleanup;
            }
            if(map) {
                orig=lis_ilutp_view_find(map,n,orig,contiguous);
                if(orig<0) continue;
            }
            nnz++;
            col=inv[orig];
            if(seen[col]!=stamp)
            {
                seen[col]=stamp;
                w[col]=(LIS_SCALAR)0.0;
                if(col<i) {if(fast_bits) lis181_bits_push(bits0,bits1,&top,&nlo,col);else lis_ilutp_heap_push(lower,&nlo,col);}
                else if(col>i) upper[nup++]=col;
            }
            w[col]+=A->value[k];
            v=fabs(A->value[k]);
            rowsum+=v;
            if(v>rowmax) rowmax=v;
        }
        tolnorm=nnz>0 ? drop*rowsum/(LIS_REAL)nnz : 0.0;

        /* Lower fill enters the min-heap as it is discovered; pop the
         * smallest remaining column each time. */
        while(nlo>0)
        {
            j=fast_bits?lis181_bits_pop(bits0,bits1,&top,&nlo):lis_ilutp_heap_pop(lower,&nlo);
            /* Explicit CSR zeros and exact cancellation must not
             * propagate zero multipliers or introduce fake fill. */
            if(w[j]==0.0) continue;
            finished[processed++]=j;
            fact=w[j]*D->value[j];
            if(!isfinite((double)fact))
            {
                LIS_SETERR1(LIS_BREAKDOWN,
                    "ILUTP lower multiplier became nonfinite at local factor row %D (0-based)\n",i);
                err=LIS_BREAKDOWN;
                goto cleanup;
            }
            if(exp_budget && consistent_drop && fabs(fact)<drop) {
                w[j]=0;exp_drops++;continue;
            }
            w[j]=fact;

            for(k=0;k<U->nnz[j];k++)
            {
                /* Earlier U entries retain source-column labels until
                   all column pivot swaps are finished. */
                col=((fast&4)&&swaps==0)?U->index[j][k]:inv[U->index[j][k]];
                delta=-fact*U->value[j][k];
                if(!isfinite((double)delta))
                {
                    LIS_SETERR1(LIS_BREAKDOWN,
                        "ILUTP elimination became nonfinite at local factor row %D (0-based)\n",i);
                    err=LIS_BREAKDOWN;
                    goto cleanup;
                }
                if(delta==0.0) continue;
                if(seen[col]!=stamp)
                {
                    if(fabs(delta)<tolnorm) continue;
                    seen[col]=stamp;
                    w[col]=(LIS_SCALAR)0.0;
                    if(col<i) {if(fast_bits) lis181_bits_push(bits0,bits1,&top,&nlo,col);else lis_ilutp_heap_push(lower,&nlo,col);}
                    else if(col>i) upper[nup++]=col;
                }
                w[col]+=delta;
            }
        }

        /* Select the largest surviving upper entry as column pivot when
           the current diagonal fails the relative threshold. */
        best=i;
        maxval=fabs(w[i]);
        for(t=0;t<nup;t++)
        {
            col=upper[t];
            v=fabs(w[col]);
            if(v>maxval)
            {
                maxval=v;
                best=col;
            }
        }
        if(best!=i && fabs(w[i])<tau*maxval)
        {
            swapcol=perm[i];
            perm[i]=perm[best];
            perm[best]=swapcol;
            inv[perm[i]]=i;
            inv[perm[best]]=best;
            swapval=w[i];
            w[i]=w[best];
            w[best]=swapval;
            ++swaps;
        }

        pivot=w[i];
        if(pivot_tol>0.0)
            pivot=lis_precon_regularize_ilu_pivot(
                pivot,rowmax,pivot_tol);
        if(!isfinite((double)pivot) || pivot==0.0 ||
           !isfinite(1.0/(double)pivot))
        {
            /* A nonzero input diagonal does not guarantee a usable
             * pivot after sparse dropping and column swaps.
             * This is the local, zero-based factorization-order row,
             * not the original/global (or Fortran 1-based) matrix row. */
            LIS_SETERR1(LIS_BREAKDOWN,
                "ILUTP found no usable pivot at local factor row %D (0-based); "
                "consider fill/drop and explicit pivot regularization\n",i);
            err=LIS_BREAKDOWN;
            goto cleanup;
        }
        D->value[i]=(LIS_SCALAR)(1.0/pivot);

        /* Guard actual L+U storage before allocating the current row.
         * The full mode fails cleanly rather than silently dropping fill
         * or exceeding its explicit/automatic memory budget. */
        if(full)
        {
            uint64_t next=fill_used;
            if(!isfinite((double)w[i]))
            {
                err=LIS_BREAKDOWN;
                goto cleanup;
            }
            for(t=0;t<processed;t++)
            {
                if(!isfinite((double)w[finished[t]]))
                { err=LIS_BREAKDOWN; goto cleanup; }
                if(w[finished[t]]!=0.0) next++;
            }
            for(t=0;t<nup;t++)
            {
                if(!isfinite((double)w[upper[t]]))
                { err=LIS_BREAKDOWN; goto cleanup; }
                if(w[upper[t]]!=0.0) next++;
            }
            if(next>fill_limit)
            {
                LIS_SETERR(LIS_OUT_OF_MEMORY,
                    "ILUTP full factor exceeds L+U nonzero safety limit");
                err=LIS_OUT_OF_MEMORY;
                goto cleanup;
            }
            fill_used=next;
        }
        /* Keep the largest lower multipliers (existing ILUT fill budget). */
        m=0;
        for(t=0;t<processed;t++)
        {
            col=finished[t];
            if(w[col]==0.0) continue;
            entries[m].col=col;
            entries[m].value=w[col];
            entries[m].magnitude=fabs(w[col]);
            m++;
        }
        kept=full ? m : ((fast&2)&&m<=cap ? m : lis_ilutp_keep_largest(entries,m,cap));
        if(exp_budget) {
            exp_drops+=(uint64_t)(m-kept);
            if(exp_used+(uint64_t)kept+(uint64_t)n>exp_budget) {
                if(lis_ilutp_exp_trace(solver))fprintf(stderr,"EXPERIMENTAL_BUDGET_REJECT row=%d used=%llu kept=%d budget=%llu\n",
                  (int)i,(unsigned long long)exp_used,(int)kept,(unsigned long long)exp_budget);
                err=LIS_ERR_ILUTP_BUDGET;goto cleanup;
            }
            exp_used+=(uint64_t)kept;
        }
        if(kept)
        {
            if(arena_enabled)
            {
                err=lis_matrix_ilu_arena_row(L,&lower_arena,i,kept);
                if(err) goto cleanup;
            }
            else
            {
                L->nnz[i]=kept;
                L->index[i]=(LIS_INT *)malloc((size_t)kept*sizeof(LIS_INT));
                L->value[i]=(LIS_SCALAR *)malloc((size_t)kept*sizeof(LIS_SCALAR));
                if(!L->index[i] || !L->value[i])
                {
                    err=LIS_OUT_OF_MEMORY;
                    goto cleanup;
                }
            }
            for(t=0;t<kept;t++)
            {
                L->index[i][t]=entries[t].col;
                L->value[i][t]=entries[t].value;
            }
        }

        /* Store original upper column labels for future pivot changes. */
        m=0;
        for(t=0;t<nup;t++)
        {
            col=upper[t];
            if(w[col]==0.0) continue;
            if(exp_budget && consistent_drop && fabs(w[col])<tolnorm) {exp_drops++;continue;}
            entries[m].col=perm[col];
            entries[m].value=w[col];
            entries[m].magnitude=fabs(w[col]);
            m++;
        }
        kept=full ? m : ((fast&2)&&m<=cap ? m : lis_ilutp_keep_largest(entries,m,cap));
        if((fast&2)&&kept>1)qsort(entries,(size_t)kept,sizeof(entries[0]),lis181_col_order);
        if(exp_budget) {
            exp_drops+=(uint64_t)(m-kept);
            if(exp_used+(uint64_t)kept+(uint64_t)n>exp_budget) {
                if(lis_ilutp_exp_trace(solver))fprintf(stderr,"EXPERIMENTAL_BUDGET_REJECT row=%d used=%llu kept=%d budget=%llu\n",
                  (int)i,(unsigned long long)exp_used,(int)kept,(unsigned long long)exp_budget);
                err=LIS_ERR_ILUTP_BUDGET;goto cleanup;
            }
            exp_used+=(uint64_t)kept;
        }
        if(kept)
        {
            if(arena_enabled)
            {
                err=lis_matrix_ilu_arena_row(U,&upper_arena,i,kept);
                if(err) goto cleanup;
            }
            else
            {
                U->nnz[i]=kept;
                U->index[i]=(LIS_INT *)malloc((size_t)kept*sizeof(LIS_INT));
                U->value[i]=(LIS_SCALAR *)malloc((size_t)kept*sizeof(LIS_SCALAR));
                if(!U->index[i] || !U->value[i])
                {
                    err=LIS_OUT_OF_MEMORY;
                    goto cleanup;
                }
            }
            for(t=0;t<kept;t++)
            {
                U->index[i][t]=entries[t].col;
                U->value[i][t]=entries[t].value;
            }
        }
    }
    /* Convert stored original column IDs into final upper positions. */
    for(i=0;i<n;i++)
        for(j=0;j<U->nnz[i];j++)
        {
            col=inv[U->index[i][j]];
            if(col<=i)
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "ILUTP upper index mapping violates triangular structure");
                err=LIS_ERR_ILL_ARG;
                goto cleanup;
            }
            U->index[i][j]=col;
        }

    lis_matrix_ilu_arena_finish(&lower_arena);
    lis_matrix_ilu_arena_finish(&upper_arena);
    precon->L=L; L=NULL;
    precon->U=U; U=NULL;
    precon->D=D; D=NULL;
    precon->ilutp_colperm=perm; perm=NULL;
    precon->ilutp_swap_count=swaps;
    if(fast && lis_ilutp_exp_trace(solver))fprintf(stderr,"LIS181_FAST flags=%u bitmap=%d swaps=%d\n",fast,fast_bits,(int)swaps);
    if(exp_budget && lis_ilutp_exp_trace(solver)) fprintf(stderr,"EXPERIMENTAL_BUDGET_OK slots=%llu dropped=%llu budget=%llu\n",
        (unsigned long long)(exp_used+n),(unsigned long long)exp_drops,(unsigned long long)exp_budget);

cleanup:
    lis_matrix_ilu_arena_finish(&lower_arena);
    lis_matrix_ilu_arena_finish(&upper_arena);
    lis_matrix_ilu_destroy(L);
    lis_matrix_ilu_destroy(U);
    lis_vector_destroy(D);
    lis_free(perm);
    lis_free(inv);
    lis_free(seen);
    lis_free(lower);
    lis_free(finished);
    lis_free(upper);
    lis_free(w);
    lis_free(entries);
    free(bits0);free(bits1);
    return err;
#endif
}

/* Normal CSR setup retains the original entry order and policies. */
static LIS_INT
lis_precon_create_ilutp_csr(LIS_SOLVER solver,LIS_PRECON precon)
{
    return lis_precon_create_ilutp_csr_core(solver,precon,NULL,0,0);
}

/* Private direct-domain entry point: only canonical real CSR and dynamic
 * FP64 pivoted factors, without row/column scaling or reordering. */
LIS_INT lis_precon_create_ilutp_view(LIS_SOLVER solver,LIS_PRECON precon,
    const LIS_INT *map,LIS_INT n)
{
#if defined(_COMPLEX) || defined(USE_COMPLEX) || defined(USE_MPI)
    (void)solver; (void)precon; (void)map; (void)n;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX A;
    LIS_INT i,k,row,col,prev,count=0;
    int contiguous;
    if(!solver || !precon || !map || n<=0 || !(A=solver->A) ||
       solver->ilutp_enabled!=LIS_ILUTP_FP64 ||
       solver->ilut_rcm || solver->ilut_row_scale || solver->ilut_equil ||
       solver->ilutp_symbolic || solver->ilutp_md || solver->ilutp_reuse ||
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
       (!solver->ilutp_full && solver->ilutp_threshold==0.0) ||
       A->nprocs!=1 || A->matrix_type!=LIS_MATRIX_CSR ||
       !A->ptr || !A->index || !A->value || n>A->n || A->nnz<0 ||
       A->ptr[0]!=0 || A->ptr[A->n]!=A->nnz)
        return LIS_ERR_NOT_IMPLEMENTED;
    for(i=0;i<n;i++)
        if(map[i]<0 || map[i]>=A->n || (i && map[i-1]>=map[i]))
            return LIS_ERR_ILL_ARG;
    contiguous=map[n-1]-map[0]==n-1;
    for(i=0;i<n;i++) {
        row=map[i];
        if(row<0 || row>=A->n || (i && map[i-1]>=row) ||
           A->ptr[row]<0 || A->ptr[row+1]<A->ptr[row] ||
           A->ptr[row+1]>A->nnz) return LIS_ERR_ILL_ARG;
        prev=-1;
        for(k=A->ptr[row];k<A->ptr[row+1];k++) {
            col=A->index[k];
            if(col<=prev || col>=A->n || !isfinite((double)A->value[k]))
                return LIS_ERR_ILL_ARG;
            prev=col;
            if(lis_ilutp_view_find(map,n,col,contiguous)>=0) {
                if(count>=A->nnz) return LIS_ERR_ILL_ARG;
                count++;
            }
        }
    }
    return lis_precon_create_ilutp_csr_core(solver,precon,map,n,count);
#endif
}
