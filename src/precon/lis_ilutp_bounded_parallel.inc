/* Static, no-column-swap parallel variant of the stage180 incomplete
 * elimination. No full fill pattern is constructed. Elimination-tree
 * levels are a conservative superset of actual numeric dependencies.
 * Any pivot swap or dependency outside the earlier levels rejects the
 * entire candidate; caller may fall back to serial dynamic ILUTP. */
#if defined(_OPENMP) && (defined(__linux__) || (defined(_WIN64) && defined(__MINGW32__))) && (defined(__GNUC__) || defined(__clang__)) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(USE_MPI)
#define LIS_ILUTP_BOUNDED_PARALLEL_ENABLED 1

/* The same queue/predicate and acquire/release publication policy are
 * used on both platforms. Win64 MinGW uses a native SRW lock and
 * condition variable, not a spin loop or another pthread dependency.
 * Vista+ APIs are declared by the API level set before system headers
 * in lis_precon_ilut.c. */
#if defined(_WIN64) && defined(__MINGW32__)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
typedef struct { SRWLOCK lock; CONDITION_VARIABLE ready; } LIS181_QUEUE;
static int lis181_queue_init(LIS181_QUEUE *q)
{
    InitializeSRWLock(&q->lock);
    InitializeConditionVariable(&q->ready);
    return 0;
}
static void lis181_queue_destroy(LIS181_QUEUE *q) {(void)q;}
static void lis181_queue_lock(LIS181_QUEUE *q) {AcquireSRWLockExclusive(&q->lock);}
static void lis181_queue_unlock(LIS181_QUEUE *q) {ReleaseSRWLockExclusive(&q->lock);}
static int lis181_queue_wait(LIS181_QUEUE *q)
{
    return SleepConditionVariableSRW(&q->ready,&q->lock,INFINITE,0)?0:1;
}
static void lis181_queue_signal(LIS181_QUEUE *q) {WakeConditionVariable(&q->ready);}
static void lis181_queue_broadcast(LIS181_QUEUE *q) {WakeAllConditionVariable(&q->ready);}
#else
#include <pthread.h>
typedef struct { pthread_mutex_t lock; pthread_cond_t ready; } LIS181_QUEUE;
static int lis181_queue_init(LIS181_QUEUE *q)
{
    if(pthread_mutex_init(&q->lock,NULL)!=0)return 1;
    if(pthread_cond_init(&q->ready,NULL)!=0){
        pthread_mutex_destroy(&q->lock);return 1;
    }
    return 0;
}
static void lis181_queue_destroy(LIS181_QUEUE *q)
{
    pthread_cond_destroy(&q->ready);
    pthread_mutex_destroy(&q->lock);
}
static void lis181_queue_lock(LIS181_QUEUE *q) {pthread_mutex_lock(&q->lock);}
static void lis181_queue_unlock(LIS181_QUEUE *q) {pthread_mutex_unlock(&q->lock);}
static int lis181_queue_wait(LIS181_QUEUE *q) {return pthread_cond_wait(&q->ready,&q->lock);}
static void lis181_queue_signal(LIS181_QUEUE *q) {pthread_cond_signal(&q->ready);}
static void lis181_queue_broadcast(LIS181_QUEUE *q) {pthread_cond_broadcast(&q->ready);}
#endif
typedef struct {
    LIS_INT *seen,*finished,*upper;
    LIS_SCALAR *w;
    LIS_ILUTP_ENTRY *entries;
    uint64_t *bits0,*bits1,top,drops,*up0,*up1,uptop;
    LIS_ILU_ARENA_CURSOR lc,uc;
    uint64_t alloc_slots,alloc_chunks;
} LIS181_WS;

static int lis181_reserve(uint64_t *used,uint64_t limit,uint64_t add)
{
    uint64_t old=__atomic_load_n(used,__ATOMIC_RELAXED);
    do {
        if(old>limit || add>limit-old)return 0;
    } while(!__atomic_compare_exchange_n(used,&old,old+add,0,__ATOMIC_RELAXED,__ATOMIC_RELAXED));
    return 1;
}

static LIS_INT lis181_row(LIS_MATRIX A,LIS_MATRIX_ILU L,LIS_MATRIX_ILU U,LIS_VECTOR D,
    const LIS_INT *lev,LIS_INT i,LIS_INT cap,double tau,double drop_l,double drop_u,double store_l,double reg,
    uint64_t *used,uint64_t limit,LIS181_WS *q)
{
    LIS_INT nlo=0,nup=0,processed=0,stamp=i+1,nnz=0,j,k,col,t,m,kept,best;
    double rowmax=0,rowsum=0,tolnorm,maxval,v,pivot,fact,delta;
    LIS_INT *seen=q->seen,*finished=q->finished,*upper=q->upper;
    LIS_SCALAR *w=q->w;LIS_ILUTP_ENTRY *entries=q->entries;
    q->top=0;q->uptop=0;seen[i]=stamp;w[i]=0;
    for(k=A->ptr[i];k<A->ptr[i+1];k++) {
        col=A->index[k];v=A->value[k];nnz++;
        if(seen[col]!=stamp) {
            seen[col]=stamp;w[col]=0;
            if(col<i)lis181_bits_push(q->bits0,q->bits1,&q->top,&nlo,col);
            else if(col>i)lis181_bits_push(q->up0,q->up1,&q->uptop,&nup,col);
        }
        w[col]+=v;v=fabs(v);rowsum+=v;if(v>rowmax)rowmax=v;
    }
    tolnorm=nnz>0?drop_u*rowsum/(double)nnz:0;
    while(nlo>0) {
        j=lis181_bits_pop(q->bits0,q->bits1,&q->top,&nlo);
        if(w[j]==0)continue;
        if(!__atomic_load_n(&lev[j],__ATOMIC_ACQUIRE))return LIS_ERR_NOT_IMPLEMENTED; /* never read an unpublished row */
        finished[processed++]=j;
        fact=w[j]*D->value[j];if(!isfinite(fact))return LIS_BREAKDOWN;
        if(fabs(fact)<drop_l){w[j]=0;q->drops++;continue;}
        w[j]=fact;
        const LIS_INT *idx=U->index[j];const LIS_SCALAR *val=U->value[j];LIS_INT len=U->nnz[j];
        for(k=0;k<len;k++) {
            col=idx[k];delta=-fact*val[k];
            if(!isfinite(delta))return LIS_BREAKDOWN;
            if(delta==0)continue;
            if(seen[col]!=stamp){
                if(fabs(delta)<tolnorm)continue;
                seen[col]=stamp;w[col]=0;
                if(col<i)lis181_bits_push(q->bits0,q->bits1,&q->top,&nlo,col);
                else if(col>i)lis181_bits_push(q->up0,q->up1,&q->uptop,&nup,col);
            }
            w[col]+=delta;
        }
    }
    best=i;maxval=fabs(w[i]);
    m=0;
    while(nup>0){col=lis181_bits_pop(q->up0,q->up1,&q->uptop,&nup);v=fabs(w[col]);
        if(v>maxval){maxval=v;best=col;}
        if(v==0)continue;
        if(v<tolnorm){q->drops++;continue;}
        upper[m++]=col;
    }
    nup=m;
    if(best!=i && fabs(w[i])<tau*maxval)return LIS_ERR_NOT_IMPLEMENTED;
    pivot=w[i];if(reg>0)pivot=lis_precon_regularize_ilu_pivot(pivot,rowmax,reg);
    if(!isfinite(pivot)||pivot==0||!isfinite(1.0/pivot))return LIS_BREAKDOWN;
    D->value[i]=1.0/pivot;
    m=0;
    for(t=0;t<processed;t++){
        col=finished[t];if(w[col]==0)continue;
        if(fabs(w[col])<store_l){q->drops++;continue;}
        entries[m].col=col;entries[m].value=w[col];entries[m].magnitude=fabs(w[col]);m++;
    }
    kept=m<=cap?m:lis_ilutp_keep_largest(entries,m,cap);
    q->drops+=(uint64_t)(m-kept);
    if(!lis181_reserve(used,limit,kept))return LIS_ERR_ILUTP_BUDGET;
    if(kept){
        int newchunk=!q->lc.values || (size_t)kept>q->lc.capacity-q->lc.used;
        LIS_INT err=lis_matrix_ilu_arena_row(L,&q->lc,i,kept);if(err)return err;
        if(newchunk){q->alloc_slots+=q->lc.capacity;q->alloc_chunks++;}
        for(t=0;t<kept;t++){L->index[i][t]=entries[t].col;L->value[i][t]=entries[t].value;}
    }
    m=0;
    for(t=0;t<nup;t++){
        col=upper[t];entries[m].col=col;entries[m].value=w[col];entries[m].magnitude=fabs(w[col]);m++;
    }
    kept=m<=cap?m:lis_ilutp_keep_largest(entries,m,cap);
    if(m>cap&&kept>1)qsort(entries,(size_t)kept,sizeof(entries[0]),lis181_col_order);
    q->drops+=(uint64_t)(m-kept);
    if(!lis181_reserve(used,limit,kept))return LIS_ERR_ILUTP_BUDGET;
    if(kept){
        int newchunk=!q->uc.values || (size_t)kept>q->uc.capacity-q->uc.used;
        LIS_INT err=lis_matrix_ilu_arena_row(U,&q->uc,i,kept);if(err)return err;
        if(newchunk){q->alloc_slots+=q->uc.capacity;q->alloc_chunks++;}
        for(t=0;t<kept;t++){U->index[i][t]=entries[t].col;U->value[i][t]=entries[t].value;}
    }
    return LIS_SUCCESS;
}

static int lis181_ws_init(LIS181_WS *q,LIS_INT n,size_t target){
    memset(q,0,sizeof(*q));
    q->seen=calloc((size_t)n,sizeof(*q->seen));
    q->finished=malloc((size_t)n*sizeof(*q->finished));
    q->upper=malloc((size_t)n*sizeof(*q->upper));
    q->w=malloc((size_t)n*sizeof(*q->w));
    q->entries=malloc((size_t)n*sizeof(*q->entries));
    q->bits0=calloc(((size_t)n+63)/64,sizeof(*q->bits0));
    q->bits1=calloc(((size_t)n+4095)/4096,sizeof(*q->bits1));
    q->up0=calloc(((size_t)n+63)/64,sizeof(*q->up0));
    q->up1=calloc(((size_t)n+4095)/4096,sizeof(*q->up1));
    q->lc.target=q->uc.target=target<(size_t)n?target:(size_t)n;
    q->lc.deferred=q->uc.deferred=1;
    return q->seen&&q->finished&&q->upper&&q->w&&q->entries&&q->bits0&&q->bits1&&q->up0&&q->up1;
}
static void lis181_ws_free(LIS181_WS *q){
    /* Arena cursors are transferred to the caller before scratch is freed. */
    free(q->seen);free(q->finished);free(q->upper);free(q->w);free(q->entries);free(q->bits0);free(q->bits1);free(q->up0);free(q->up1);
}
static int lis185_read_drop(const char *name,double fallback,double *out){
    const char *v=getenv(name);char *end=NULL;
    if(!v){*out=fallback;return 1;}
    errno=0;
    double x=strtod(v,&end);if(errno==ERANGE||end==v||*end||!isfinite(x)||x<0||x>1)return 0;
    *out=x;return 1;
}
/* All failure publishers hold the same mutex used by the condition
   predicate, including workspace allocation failures. Do not mask an OOM
   with a retriable slot-limit rejection. */
static void lis181_queue_fail_locked(int *fail,int rc,LIS181_QUEUE *queue)
{
    int prior=__atomic_load_n(fail,__ATOMIC_RELAXED);
    /* Use the same total order in either arrival order. Only already
       dispatched work can contribute another error after cancellation. */
    __atomic_store_n(fail,lis_ilutp_bounded_preferred_error_internal(prior,rc),
        __ATOMIC_RELAXED);
    lis181_queue_broadcast(queue);
}
static void lis181_queue_fail(int *fail,int rc,LIS181_QUEUE *queue)
{
    lis181_queue_lock(queue);
    lis181_queue_fail_locked(fail,rc,queue);
    lis181_queue_unlock(queue);
}
static LIS_INT lis181_parallel(LIS_SOLVER solver,LIS_PRECON pc,LIS_INT cap,
    double tau,double drop,double reg,uint64_t budget,int nth,size_t arena_target)
{
    LIS_MATRIX A=solver->A;
    LIS_MATRIX_ILU L=NULL,U=NULL;LIS_VECTOR D=NULL;
    LIS_INT n=A->n,i,j,k,lo,hi,mid,next,levelmax=0,err=LIS_SUCCESS;
    LIS_INT *parent=NULL,*anc=NULL,*lev=NULL,*rows=NULL,*perm=NULL;
    uint64_t used=(uint64_t)n,drops=0,allocated=0,chunks=0;
    int fail=0,actual=0;
    const int trace=lis_ilutp_exp_trace(solver);
    LIS_ILU_ARENA_CURSOR lower_cursors[8]={{0}},upper_cursors[8]={{0}};
    LIS_INT remaining=n,head=0,tail=0;LIS181_QUEUE queue;
    double drop_l,drop_u,store_l;
    if(solver->ilutp_memory.configured){
        drop_l=solver->ilutp_memory.drop_l>=0 ? solver->ilutp_memory.drop_l : drop;
        drop_u=solver->ilutp_memory.drop_u>=0 ? solver->ilutp_memory.drop_u : drop;
        store_l=solver->ilutp_memory.store_l>=0 ? solver->ilutp_memory.store_l : 0;
    } else if(!lis185_read_drop("LIS185_DROP_L",drop,&drop_l)||
       !lis185_read_drop("LIS185_DROP_U",drop,&drop_u)||
       !lis185_read_drop("LIS185_STORE_L",0,&store_l))return LIS_ERR_ILL_ARG;
    if(n<=0||n>262144||budget<(uint64_t)n||nth<2||nth>8||
       sizeof(LIS_SCALAR)!=8||sizeof(LIS_INT)!=4)return LIS_ERR_NOT_IMPLEMENTED;
    if(A->ptr[0]!=0||A->ptr[n]!=A->nnz)return LIS_ERR_ILL_ARG;
    for(i=0;i<n;i++)
        if(A->ptr[i]<0||A->ptr[i+1]<A->ptr[i]||A->ptr[i+1]>A->nnz)
            return LIS_ERR_ILL_ARG;
    if(trace)fprintf(stderr,"LIS185_DROP lower=%.17g upper=%.17g store_l=%.17g\n",drop_l,drop_u,store_l);
    /* Require sorted, finite, structurally symmetric CSR. */
    for(i=0;i<n;i++)for(k=A->ptr[i];k<A->ptr[i+1];k++){
        j=A->index[k];
        if(j<0||j>=n||!isfinite((double)A->value[k])||(k>A->ptr[i]&&A->index[k-1]>=j))return LIS_ERR_NOT_IMPLEMENTED;
        if(j==i)continue;
        lo=A->ptr[j];hi=A->ptr[j+1];
        while(lo<hi){mid=lo+(hi-lo)/2;if(A->index[mid]<i)lo=mid+1;else hi=mid;}
        if(lo==A->ptr[j+1]||A->index[lo]!=i)return LIS_ERR_NOT_IMPLEMENTED;
    }
    parent=malloc((size_t)n*sizeof(*parent));anc=malloc((size_t)n*sizeof(*anc));lev=calloc((size_t)n,sizeof(*lev));
    rows=malloc((size_t)n*sizeof(*rows));perm=lis_malloc((size_t)n*sizeof(*perm),"parallel incomplete permutation");
    if(!parent||!anc||!lev||!rows||!perm){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++){parent[i]=anc[i]=-1;perm[i]=i;}
    /* Elimination tree from original symmetric pattern only, via path
       compression; never build/store full symbolic factor rows. */
    for(i=0;i<n;i++)for(k=A->ptr[i];k<A->ptr[i+1]&&A->index[k]<i;k++){
        j=A->index[k];
        while(j>=0&&j<i){next=anc[j];anc[j]=i;if(next<0)parent[j]=i;j=next;}
    }
    for(i=0;i<n;i++){
        j=parent[i];if(j>=0){
            if(j<=i){err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
            if(trace && lev[j]<lev[i]+1)lev[j]=lev[i]+1;
        }
        if(trace && lev[i]>levelmax)levelmax=lev[i];
    }
    if((err=lis_matrix_ilu_create(n,1,&L))||(err=lis_matrix_ilu_create(n,1,&U))||
       (err=lis_matrix_ilu_setCR(L))||(err=lis_matrix_ilu_setCR(U))||(err=lis_vector_duplicate(A,&D)))goto done;
    /* Reuse allocated arrays: anc = pending children, lev = publication,
       rows = ready FIFO. No task can consume an unfinished factor row. */
    memset(anc,0,(size_t)n*sizeof(*anc));memset(lev,0,(size_t)n*sizeof(*lev));
    for(i=0;i<n;i++)if(parent[i]>=0)anc[parent[i]]++;
    for(i=0;i<n;i++)if(!anc[i])rows[tail++]=i;
    if(lis181_queue_init(&queue)!=0){err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
    #pragma omp parallel num_threads(nth) reduction(+:drops,allocated,chunks)
    {
        LIS181_WS q;
        int ok=lis181_ws_init(&q,n,arena_target);
        if(!ok)lis181_queue_fail(&fail,LIS_OUT_OF_MEMORY,&queue);
        #pragma omp single
        actual=omp_get_num_threads();
        while(ok&&!__atomic_load_n(&fail,__ATOMIC_RELAXED)){
            LIS_INT job=-1,left;
            lis181_queue_lock(&queue);
            while(head==tail&&remaining&&!__atomic_load_n(&fail,__ATOMIC_RELAXED)){
                /* Condition waits release/reacquire the same exclusive
                   lock. Recheck the predicate on every wake; an unexpected
                   wait failure is terminal and wakes every peer. */
                if(lis181_queue_wait(&queue)!=0){
                    lis181_queue_fail_locked(&fail,LIS_BREAKDOWN,&queue);
                    break;
                }
            }
            left=remaining;
            if(!__atomic_load_n(&fail,__ATOMIC_RELAXED)&&head<tail)job=rows[head++];
            lis181_queue_unlock(&queue);
            if(!left||job<0)break;
            LIS_INT rc=lis181_row(A,L,U,D,lev,job,cap,tau,drop_l,drop_u,store_l,reg,&used,budget,&q);
            if(rc){lis181_queue_fail(&fail,rc,&queue);break;}
            __atomic_store_n(&lev[job],1,__ATOMIC_RELEASE);
            lis181_queue_lock(&queue);
            remaining--;
            LIS_INT p=parent[job];
            if(p>=0&&--anc[p]==0){rows[tail++]=p;lis181_queue_signal(&queue);}
            if(!remaining)lis181_queue_broadcast(&queue);
            lis181_queue_unlock(&queue);
        }
        drops+=q.drops;allocated+=q.alloc_slots;chunks+=q.alloc_chunks;
        /* Transfer private chains into disjoint slots. The parent attaches
           them only after the implicit join, even on failure. */
        lower_cursors[omp_get_thread_num()]=q.lc;
        upper_cursors[omp_get_thread_num()]=q.uc;
        lis181_ws_free(&q);
    }
    for(i=0;i<nth;i++){
        lis_matrix_ilu_arena_finish(&lower_cursors[i]);
        lis_matrix_ilu_arena_finish(&upper_cursors[i]);
    }
    lis181_queue_destroy(&queue);
    if(fail){err=fail;goto done;}
    if(remaining||tail!=n||head!=n||used>budget){
        LIS_SETERR(LIS_BREAKDOWN,"bounded ILUTP queue/budget invariant failed");
        err=LIS_BREAKDOWN;goto done;
    }
    /* Certify retained slots from published rows, not arena telemetry. */
    {
        uint64_t retained=(uint64_t)n;
        for(i=0;i<n;i++)retained+=(uint64_t)L->nnz[i]+(uint64_t)U->nnz[i];
        if(retained!=used){
            LIS_SETERR(LIS_BREAKDOWN,"bounded ILUTP retained-slot invariant failed");
            err=LIS_BREAKDOWN;goto done;
        }
    }
    pc->L=L;L=NULL;pc->U=U;U=NULL;pc->D=D;D=NULL;pc->ilutp_colperm=perm;perm=NULL;pc->ilutp_swap_count=0;
    if(trace){
        uint64_t retained=used-(uint64_t)n;
        fprintf(stderr,"LIS182_COND_TREE threads=%d levels=%d height=%d\n",actual,(int)levelmax+1,(int)levelmax);
        if(allocated<retained)
            fprintf(stderr,"LIS184_ARENA telemetry mismatch: allocated below retained\n");
        fprintf(stderr,"LIS184_ARENA allocated=%llu retained=%llu chunks=%llu slack_slots=%llu\n",(unsigned long long)allocated,(unsigned long long)retained,(unsigned long long)chunks,(unsigned long long)(allocated>=retained?allocated-retained:0));
        fprintf(stderr,"EXPERIMENTAL_BUDGET_OK slots=%llu dropped=%llu budget=%llu\n",(unsigned long long)used,(unsigned long long)drops,(unsigned long long)budget);
    }
done:
    if(err && trace)fprintf(stderr,"LIS181_PARALLEL_REJECT status=%d reserved=%llu budget=%llu\n",err,(unsigned long long)used,(unsigned long long)budget);
    if(L)lis_matrix_ilu_destroy(L);
    if(U)lis_matrix_ilu_destroy(U);
    if(D)lis_vector_destroy(D);
    if(perm)lis_free(perm);
    free(parent);free(anc);free(lev);free(rows);
    return err;
}
#endif
