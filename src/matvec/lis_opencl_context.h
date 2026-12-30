/* Context ownership, idle cache, program loading and buffer snapshots.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* One idle entry for the process. A solver exclusively owns the context
 * while using it; no queue or kernels are cached. Optional certified SELL
 * and inverse snapshots have exact keys. A try-lock never waits behind
 * a driver call. */
#ifdef LIS_CL_CONTEXT_CACHE
typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_program program, optional_program;
    int api_version,c_version;
    lis_opencl_tune_snapshot tune;
    lis_opencl_sell_cache sell;
    lis_opencl_sa_cache sa;
    lis_opencl_precon_snapshot precon_choice;
    lis_opencl_recycle_cache recycle;
    lis_opencl_isai_cache isai,fsai;
} lis_opencl_idle_context;
static lis_opencl_idle_context lis_opencl_idle;
static atomic_flag lis_opencl_idle_lock=ATOMIC_FLAG_INIT;

static inline int lis_opencl_cache_lock(void)
{ return !atomic_flag_test_and_set_explicit(&lis_opencl_idle_lock,memory_order_acquire); }
static inline void lis_opencl_cache_unlock(void)
{ atomic_flag_clear_explicit(&lis_opencl_idle_lock,memory_order_release); }

static inline void lis_opencl_idle_release(lis_opencl_idle_context *c)
{
    lis_opencl_sell_cache_release(&c->cl,&c->sell);
    lis_opencl_sa_cache_release(&c->cl,&c->sa);
    lis_opencl_recycle_cache_release(&c->cl,&c->recycle);
    lis_opencl_isai_cache_release(&c->cl,&c->isai);
    lis_opencl_isai_cache_release(&c->cl,&c->fsai);
    if(c->optional_program) c->cl.clReleaseProgram(c->optional_program);
    if(c->program) c->cl.clReleaseProgram(c->program);
    if(c->context) c->cl.clReleaseContext(c->context);
    lis_opencl_tune_snapshot_free(&c->tune);
    lis_opencl_precon_snapshot_free(&c->precon_choice);
    lis_cl_unload(&c->cl);
    memset(c,0,sizeof(*c));
}

static inline void lis_opencl_cache_clear(void)
{
    lis_opencl_idle_context old;
    if(!lis_opencl_cache_lock()) return;
    old=lis_opencl_idle;memset(&lis_opencl_idle,0,sizeof(lis_opencl_idle));
    lis_opencl_cache_unlock();
    lis_opencl_idle_release(&old);
}

/* Whether the idle context holds the MFAMG hierarchy id, or any with id 0. */
static inline int lis_opencl_idle_holds_sa(unsigned long long id)
{
    int yes;
    if(!lis_opencl_cache_lock()) return 0;
    yes=lis_opencl_idle.context && lis_opencl_idle.sa.id && (!id || lis_opencl_idle.sa.id==id);
    lis_opencl_cache_unlock();
    return yes;
}
/* The host hierarchy id is gone, so its copy only occupies device memory. */
static inline void lis_opencl_idle_forget_sa(unsigned long long id)
{
    if(!lis_opencl_cache_lock()) return;
    if(lis_opencl_idle.context && lis_opencl_idle.sa.id==id)
        lis_opencl_sa_cache_release(&lis_opencl_idle.cl,&lis_opencl_idle.sa);
    lis_opencl_cache_unlock();
}

static inline int lis_opencl_cache_enabled(const lis_opencl_state *s)
{
    const char *il=getenv("LIS_OPENCL_SPIRV");
    const char *sa=getenv("LIS_OPENCL_MFAMG_CACHE");  /* needs the context, too */
    int on=lis_opencl_policy_on("LIS_OPENCL_CONTEXT_CACHE",1) || (!getenv("LIS_OPENCL_CONTEXT_CACHE") &&
        (sa?!strcmp(sa,"1"):(s->amg.sa_keep || s->sa_cache.id || lis_opencl_idle_holds_sa(0))));
    return s->cache_allowed && on && (!il || !*il);
}

static inline int lis_opencl_cache_take_impl(lis_opencl_state *s,int enabled)
{
    lis_opencl_idle_context c;
    if(!enabled || !lis_opencl_cache_lock()) return 0;
    if(!lis_opencl_idle.context || lis_opencl_idle.device!=s->device ||
       lis_opencl_idle.cl.handle!=s->cl.handle ||
       lis_opencl_idle.api_version!=s->api_version || lis_opencl_idle.c_version!=s->c_version) {
        lis_opencl_cache_unlock();return 0;
    }
    c=lis_opencl_idle;memset(&lis_opencl_idle,0,sizeof(lis_opencl_idle));
    lis_opencl_cache_unlock();
    lis_cl_unload(&s->cl);s->cl=c.cl;
    s->context=c.context;s->program=c.program;s->optional_program=c.optional_program;
    s->optional_checked=c.optional_program!=NULL;s->prior_tune=c.tune;
    s->sell_cache=c.sell;s->sa_cache=c.sa;
    s->precon_choice=c.precon_choice;
    s->recycle=c.recycle;s->isai_cache=c.isai;s->fsai_cache=c.fsai;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: context cache hit\n");
    return 1;
}

static inline int lis_opencl_cache_take(lis_opencl_state *s)
{ return lis_opencl_cache_take_impl(s,lis_opencl_cache_enabled(s)); }

static inline void lis_opencl_cache_put_policy(lis_opencl_state *s,int enabled,int save_tune,const char *policy)
{
    lis_opencl_idle_context old,c={0};
    size_t bytes=0;
    int i,slots=save_tune==2?2:3,save=save_tune==3?
        (s->spmv_policy==5 && s->sell_tune_done && s->sell_tune_valid &&
         s->sell_tune_uploads==s->matrix_uploads && !s->disabled):
        (save_tune && s->tune_cached && s->tune_cached_uploads==s->matrix_uploads);
    if(!enabled || !s->profile.accepted || !s->context ||
       !s->program) return;
    c.cl=s->cl;c.device=s->device;c.context=s->context;c.program=s->program;
    c.optional_program=s->optional_program;c.api_version=s->api_version;c.c_version=s->c_version;
    /* Exact cache key; cap retained host memory at 128 MiB. No hash collision. */
    for(i=0;i<slots && save;++i) {
        if(!s->valid[i] || !s->shadow[i] || s->sizes[i]>128u*1024u*1024u-bytes) save=0;
        else bytes+=s->sizes[i];
    }
    /* One idle payload budget for inverse, recycle, tuning, adaptive keys and SELL snapshots.
     * Retain inverse snapshots first, then recycle, tuning, adaptive keys, then SELL; release
     * complete snapshots before locking, with overflow-safe debits. */
    {
        size_t remaining=128u*1024u*1024u;
        lis_opencl_isai_cache *inverse[2]={&s->isai_cache,&s->fsai_cache};
        for(i=0;i<2;++i){
            lis_opencl_isai_cache *p=inverse[i];
            if(p->bytes>remaining || p->payload[0]>remaining-p->bytes ||
               p->payload[1]>remaining-p->bytes-p->payload[0])
                lis_opencl_isai_cache_release(&s->cl,p);
            else remaining-=p->bytes+p->payload[0]+p->payload[1];
        }
        /* Account key and every retained vector before multiplying dimensions. */
        {
            lis_opencl_recycle_cache *r=&s->recycle;
            size_t left=remaining,stride=(r->companion?3u:2u)*sizeof(double);
            int fits=r->bytes<=left && r->count>=0 &&
                r->count<=LIS_OPENCL_RECYCLE_LIMIT && r->n>=0;
            if(fits){
                left-=r->bytes;
                if(r->count){
                    if(!r->n || (size_t)r->count>left/stride)fits=0;
                    else {
                        stride*=(size_t)r->count;
                        if((size_t)r->n>left/stride)fits=0;
                        else left-=(size_t)r->n*stride;
                    }
                }
            }
            if(fits)remaining=left;
            else lis_opencl_recycle_cache_release(&s->cl,r);
        }
        if(save){
            if(bytes>remaining)save=0;
            else remaining-=bytes;
        }
        /* Certified adaptive decision keys share the same retained budget. */
        if(s->precon_choice.key){
            if(!policy || (strcmp(policy,"tns-cache") &&
                strcmp(policy,"tns-revalidate") && strcmp(policy,"isai-cache") &&
                strcmp(policy,"parilut-cache") && strcmp(policy,"fsai-cache") &&
                strcmp(policy,"multi-cache")) || !s->precon_choice.ready || !s->precon_choice.certified ||
                s->precon_choice.age<0 || s->precon_choice.age>=8 ||
                s->precon_choice.iterations<=0 || s->disabled ||
                s->precon_choice.bytes>LIS_OPENCL_PRECON_KEY_MAX ||
                s->precon_choice.bytes>remaining)
                lis_opencl_precon_snapshot_free(&s->precon_choice);
            else remaining-=s->precon_choice.bytes;
        }
        if(s->sell_cache.bytes>remaining)
            lis_opencl_sell_cache_release(&s->cl,&s->sell_cache);
    }
    if(!lis_opencl_cache_lock())return;
    c.precon_choice=s->precon_choice;memset(&s->precon_choice,0,sizeof(s->precon_choice));
    if(save) {
        c.tune.valid=1;c.tune.key_mode=save_tune;c.tune.fused=s->tune_cached_fused;
        c.tune.subgroup=s->subgroup_policy;c.tune.mode=s->tune_cached_mode;
        if(save_tune==3){
            c.tune.fused=0;c.tune.mode=s->sell_tune_mode;
            c.tune.sell_explicit=s->sell_tune_explicit;
            c.tune.sell_request_c=s->sell_tune_requested_c;c.tune.sell_request_sigma=s->sell_tune_requested_sigma;
            c.tune.sell_c=s->sell_tune_c;c.tune.sell_sigma=s->sell_tune_sigma;
        }
        for(i=0;i<3;++i) c.tune.sizes[i]=s->sizes[i];
        for(i=0;i<slots;++i) {
            c.tune.shadow[i]=s->shadow[i];s->shadow[i]=NULL;
        }
    }
    c.sell=s->sell_cache;memset(&s->sell_cache,0,sizeof(s->sell_cache));
    c.sa=s->sa_cache;memset(&s->sa_cache,0,sizeof(s->sa_cache));
    c.recycle=s->recycle;memset(&s->recycle,0,sizeof(s->recycle));
    c.isai=s->isai_cache;memset(&s->isai_cache,0,sizeof(s->isai_cache));
    c.fsai=s->fsai_cache;memset(&s->fsai_cache,0,sizeof(s->fsai_cache));
    old=lis_opencl_idle;lis_opencl_idle=c;
    memset(&s->cl,0,sizeof(s->cl));s->context=NULL;s->program=s->optional_program=NULL;
    lis_opencl_cache_unlock();
    lis_opencl_idle_release(&old);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: context cache stored\n");
}
static inline void lis_opencl_cache_put_impl(lis_opencl_state *s,int enabled,int save_tune)
{
    lis_opencl_cache_put_policy(s,enabled,save_tune,getenv("LIS_OPENCL_PRECON_AUTO"));
}
static inline void lis_opencl_cache_put(lis_opencl_state *s)
{
    const char *tune=getenv("LIS_OPENCL_TUNE_CACHE");
    if(!tune && lis_opencl_performance_auto())tune="structure";
    const char *sell=getenv("LIS_OPENCL_SELL_TUNE_CACHE");
    int key=s->spmv_policy==5 && sell && !strcmp(sell,"1")?3:lis_opencl_tune_key_mode(tune);
    lis_opencl_cache_put_impl(s,lis_opencl_cache_enabled(s),key);
}
#else
static inline int lis_opencl_cache_enabled(const lis_opencl_state *s) { (void)s;return 0; }
static inline void lis_opencl_cache_clear(void) {}
static inline int lis_opencl_cache_take(lis_opencl_state *s) { (void)s;return 0; }
static inline void lis_opencl_cache_put(lis_opencl_state *s) { (void)s; }
#endif

static inline int lis_opencl_tune_snapshot_match(const lis_opencl_state *s,int fused,int key_mode)
{
    const lis_opencl_tune_snapshot *t=&s->prior_tune;
    int i,slots=key_mode==2?2:3;
    if(!key_mode || !t->valid || t->key_mode!=key_mode || t->fused!=fused ||
       t->subgroup!=s->subgroup_policy) return 0;
    for(i=0;i<3;++i)
        if(!s->valid[i] || !s->shadow[i] || t->sizes[i]!=s->sizes[i]) return 0;
    for(i=0;i<slots;++i)
        if(!t->shadow[i] || memcmp(t->shadow[i],s->shadow[i],s->sizes[i])) return 0;
    return 1;
}

static void lis_opencl_ilu_cmd_release_owned(lis_opencl_state *s,lis_opencl_ilu *p)
{
    if(p->cmd_event) s->cl.clReleaseEvent(p->cmd_event);
    if(p->cmd) p->cmd_api.release(p->cmd);
    if(p->cmd_in) s->cl.clReleaseMemObject(p->cmd_in);
    if(p->cmd_out) s->cl.clReleaseMemObject(p->cmd_out);
    p->cmd_event=NULL;p->cmd=NULL;p->cmd_in=p->cmd_out=NULL;
    p->cmd_recording=p->cmd_has_sync=0;
}

static void lis_opencl_ilu_cmd_release(lis_opencl_state *s)
{
    lis_opencl_ilu_cmd_release_owned(s,&s->ilu);
}

/* The caller owns p exclusively and has completed its queued operations.
 * p may be the active factor or an independently owned pilot candidate. */
static void lis_opencl_ilu_destroy_owned(lis_opencl_state *s,lis_opencl_ilu *p)
{
    int k;
    lis_opencl_ilu_cmd_release_owned(s,p);
    for(k=0;k<2;++k) {
        lis_opencl_tri *t=&p->tri[k];
        if(t->ptr) s->cl.clReleaseMemObject(t->ptr);
        if(t->idx) s->cl.clReleaseMemObject(t->idx);
        if(t->val) s->cl.clReleaseMemObject(t->val);
        if(t->order) s->cl.clReleaseMemObject(t->order);
        if(t->scale) s->cl.clReleaseMemObject(t->scale);
        if(t->batch_offset) s->cl.clReleaseMemObject(t->batch_offset);
        free(t->offset);
    }
    if(p->diag) s->cl.clReleaseMemObject(p->diag);
    if(p->in_map) s->cl.clReleaseMemObject(p->in_map);
    if(p->out_map) s->cl.clReleaseMemObject(p->out_map);
    if(p->in_scale) s->cl.clReleaseMemObject(p->in_scale);
    if(p->out_scale) s->cl.clReleaseMemObject(p->out_scale);
    if(p->work) s->cl.clReleaseMemObject(p->work);
    if(p->level) s->cl.clReleaseKernel(p->level);
    if(p->map) s->cl.clReleaseKernel(p->map);
    if(p->batch) s->cl.clReleaseKernel(p->batch);
    if(p->cooperative) s->cl.clReleaseKernel(p->cooperative);
    if(p->tns_kernel)s->cl.clReleaseKernel(p->tns_kernel);
    for(k=0;k<3;++k)if(p->tns_tmp[k])s->cl.clReleaseMemObject(p->tns_tmp[k]);
    if(p->tns_enabled && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native TNS degree=%d applications=%zu launches=%zu\n",
            p->tns_degree,p->tns_applies,p->tns_launches);
    if(p->isai_kernel) s->cl.clReleaseKernel(p->isai_kernel);
    for(k=0;k<2;++k){
        for(int j=0;j<3;++j)if(p->isai_csr[k][j])s->cl.clReleaseMemObject(p->isai_csr[k][j]);
        if(p->isai_tmp[k])s->cl.clReleaseMemObject(p->isai_tmp[k]);
        if(p->isai_scale[k])s->cl.clReleaseMemObject(p->isai_scale[k]);
    }
    if(p->isai_enabled && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native ISAI applications=%zu spmv_launches=%zu\n",p->isai_applies,p->isai_launches);
    memset(p,0,sizeof(*p));
}

static void lis_opencl_ilu_destroy(lis_opencl_state *s)
{
    lis_opencl_ilu_destroy_owned(s,&s->ilu);
}

static inline void lis_opencl_block_ilu0_device_free(lis_opencl_state *s,
    lis_opencl_block_ilu0_device *d)
{
    int k;
    for(k=0;k<2;++k){
        free(d->offset[k]);
        if(d->order[k])s->cl.clReleaseMemObject(d->order[k]);
    }
    if(d->p)s->cl.clReleaseMemObject(d->p);
    if(d->j)s->cl.clReleaseMemObject(d->j);
    if(d->diag)s->cl.clReleaseMemObject(d->diag);
    if(d->v)s->cl.clReleaseMemObject(d->v);
    if(d->inv)s->cl.clReleaseMemObject(d->inv);
    if(d->kernel)s->cl.clReleaseKernel(d->kernel);
    memset(d,0,sizeof(*d));
}

static void lis_opencl_fsai_destroy(lis_opencl_state *s)
{
    int i,j;
    for(i=0;i<2;++i)for(j=0;j<3;++j)if(s->fsai.csr[i][j])
        s->cl.clReleaseMemObject(s->fsai.csr[i][j]);
    if(s->fsai.tmp)s->cl.clReleaseMemObject(s->fsai.tmp);
    if(s->fsai.kernel)s->cl.clReleaseKernel(s->fsai.kernel);
    if(s->fsai.ready && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native FSAI applications=%zu spmv_launches=%zu\n",
            s->fsai.applies,s->fsai.launches);
    memset(&s->fsai,0,sizeof(s->fsai));
}

/* The command buffer holds references to its recorded kernels and memory.
 * Release it before releasing any hierarchy buffer. */
static void lis_opencl_amg_cmd_release(lis_opencl_state *s)
{
    lis_opencl_amg *p=&s->amg;
    if(p->cmd_event) s->cl.clReleaseEvent(p->cmd_event);
    if(p->cmd) p->cmd_api.release(p->cmd);
    if(p->cmd_in) s->cl.clReleaseMemObject(p->cmd_in);
    if(p->cmd_out) s->cl.clReleaseMemObject(p->cmd_out);
    p->cmd_event=NULL;p->cmd=NULL;p->cmd_in=p->cmd_out=NULL;
    p->cmd_recording=p->cmd_has_sync=0;
}

static void lis_opencl_amg_destroy(lis_opencl_state *s)
{
    lis_opencl_amg *p=&s->amg;
    int i,j;
    lis_opencl_amg_cmd_release(s);
    for(i=0;i<p->nlevels;++i) {
        lis_opencl_amg_level *l=&p->level[i];
        cl_mem mem[]={l->ptr,l->idx,l->val,l->diag,l->prolong_ptr,l->prolong_cols,
            l->prolong,l->restrict_ptr,l->restrict_rows,l->restrict_val,l->rhs,l->x,l->ax,
            l->block_lu,l->block_pivots,l->block_valid,
            l->sell[0],l->sell[1],l->sell[2],l->sell[3]};
        for(j=0;j<(int)(sizeof(mem)/sizeof(mem[0]));++j)
            if(mem[j]) s->cl.clReleaseMemObject(mem[j]);
    }
    lis_opencl_sa_release(&s->cl,p->sa_level,p->sa_inv,p->sa_pos);
    {
        cl_kernel kernels[]={p->sa_spmv,p->sa_spmv_fp32,p->sa_smooth,p->sa_smooth_fp32,p->sa_dense,p->sa_scatter,p->sa_gather,
            p->sa_to_single,p->sa_from_single};
        for(j=0;j<(int)(sizeof(kernels)/sizeof(kernels[0]));++j)
            if(kernels[j]) s->cl.clReleaseKernel(kernels[j]);
    }
    if(p->smooth) s->cl.clReleaseKernel(p->smooth);
    if(p->smooth_fused) s->cl.clReleaseKernel(p->smooth_fused);
    if(p->sell_fp32) s->cl.clReleaseKernel(p->sell_fp32);
    if(p->block) s->cl.clReleaseKernel(p->block);
    if(p->restrict_kernel) s->cl.clReleaseKernel(p->restrict_kernel);
    if(p->restrict_fused) s->cl.clReleaseKernel(p->restrict_fused);
    if(p->prolong) s->cl.clReleaseKernel(p->prolong);
    if(p->coarse_kernel) s->cl.clReleaseKernel(p->coarse_kernel);
    if(p->coarse_lu) s->cl.clReleaseMemObject(p->coarse_lu);
    if(p->coarse_pivots) s->cl.clReleaseMemObject(p->coarse_pivots);
    if(p->coarse_failed) s->cl.clReleaseMemObject(p->coarse_failed);
    {
        cl_kernel kernels[]={p->star_leaf,p->star_core_rhs,p->star_leaf_rhs,p->star_scatter,p->star_check};
        cl_mem buffers[]={p->star_core_rows,p->star_leaf_rows,p->star_partner,p->star_di,p->star_dc,
            p->star_f,p->star_g,p->star_work,p->star_rhs,p->star_sol};
        for(j=0;j<(int)(sizeof(kernels)/sizeof(kernels[0]));++j)
            if(kernels[j]) s->cl.clReleaseKernel(kernels[j]);
        for(j=0;j<(int)(sizeof(buffers)/sizeof(buffers[0]));++j)
            if(buffers[j]) s->cl.clReleaseMemObject(buffers[j]);
    }
    free(p->coarse_rhs);free(p->coarse_x);
    memset(p,0,sizeof(*p));
}

static void lis_opencl_sell_invalidate(lis_opencl_state *s)
{
    int i;
    for(i=0;i<4;++i) {
        if(s->sell_buffers[i]) s->cl.clReleaseMemObject(s->sell_buffers[i]);
        s->sell_buffers[i]=NULL;
    }
    free(s->sell_csr_to_slot); s->sell_csr_to_slot=NULL;
    free(s->sell_host_values); s->sell_host_values=NULL;
    s->sell_attempted=0;
    s->sell_values_dirty=0;
    s->sell_slots=0;
}

static inline int lis_opencl_isai_cache_requested(const lis_opencl_state *s)
{
#ifdef LIS_CL_CONTEXT_CACHE
    const char *opt=getenv("LIS_OPENCL_ISAI_CACHE");
    return opt && !strcmp(opt,"1") && lis_opencl_cache_enabled(s);
#else
    (void)s;return 0;
#endif
}

/* Publish only accepted, synchronized and used inverse buffers. */
static inline void lis_opencl_isai_cache_publish(lis_opencl_state *s,int finished)
{
    lis_opencl_isai_cache *c=&s->isai_cache;
    lis_opencl_ilu *p=&s->ilu;
    int k,j;
    if(!finished || s->disabled || !s->profile.accepted || !p->ready ||
       !p->isai_enabled || !p->isai_applies || !c->key ||
       !lis_opencl_isai_cache_requested(s) ||
       c->bytes>LIS_OPENCL_ISAI_CACHE_BYTES ||
       p->isai_payload[0]>LIS_OPENCL_ISAI_CACHE_BYTES-c->bytes ||
       p->isai_payload[1]>LIS_OPENCL_ISAI_CACHE_BYTES-c->bytes-p->isai_payload[0]) {
        lis_opencl_isai_cache_release(&s->cl,c);return;
    }
    for(k=0;k<2;++k) {
        for(j=0;j<3;++j) {
            c->csr[k][j]=p->isai_csr[k][j];p->isai_csr[k][j]=NULL;
        }
        c->scale[k]=p->isai_scale[k];p->isai_scale[k]=NULL;
        c->nnz[k]=p->isai_nnz[k];c->payload[k]=p->isai_payload[k];
    }
    lis_opencl_isai_cache_release(&s->cl,&s->fsai_cache);
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI cache candidate key=%zu payload=%zu\n",
        c->bytes,c->payload[0]+c->payload[1]);
}

/* Use the existing immutable inverse snapshot ownership and release
 * convention. FSAI is mutually exclusive with retained ISAI. */
static inline int lis_opencl_fsai_cache_requested(const lis_opencl_state *s)
{
#ifdef LIS_CL_CONTEXT_CACHE
    const char *opt=getenv("LIS_OPENCL_FSAI_CACHE");
    return opt && !strcmp(opt,"1") && lis_opencl_cache_enabled(s);
#else
    (void)s;return 0;
#endif
}
static inline void lis_opencl_fsai_cache_publish(lis_opencl_state *s,int finished)
{
    lis_opencl_isai_cache *c=&s->fsai_cache;
    int k,j;
    if(!finished || s->disabled || !s->profile.accepted || !s->fsai.ready ||
       s->fsai.single_stage || !s->fsai.applies || !c->key || !lis_opencl_fsai_cache_requested(s) ||
       c->bytes>LIS_OPENCL_ISAI_CACHE_BYTES ||
       c->payload[0]>LIS_OPENCL_ISAI_CACHE_BYTES-c->bytes ||
       c->payload[1]>LIS_OPENCL_ISAI_CACHE_BYTES-c->bytes-c->payload[0]) {
        lis_opencl_isai_cache_release(&s->cl,c);return;
    }
    for(k=0;k<2;++k)for(j=0;j<3;++j) {
        c->csr[k][j]=s->fsai.csr[k][j];s->fsai.csr[k][j]=NULL;
    }
    lis_opencl_isai_cache_release(&s->cl,&s->isai_cache);

    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FSAI cache candidate key=%zu payload=%zu\n",
        c->bytes,c->payload[0]+c->payload[1]);
}

static inline int lis_opencl_sell_cache_requested(const lis_opencl_state *s)
{
#ifdef LIS_CL_CONTEXT_CACHE
    const char *opt=getenv("LIS_OPENCL_SELL_CACHE");
    return opt && !strcmp(opt,"1") && s->spmv_policy==4 && lis_opencl_cache_enabled(s);
#else
    (void)s;return 0;
#endif
}

/* Move only a used, certified and synchronized mirror. Copy the exact
 * structure key because existing tuning snapshots may own the shadows. */
static inline void lis_opencl_sell_cache_publish(lis_opencl_state *s,int finished)
{
    lis_opencl_sell_cache *c=&s->sell_cache;
    uint64_t bytes,rows,nnz,nslices;int i;
    lis_opencl_sell_cache_release(&s->cl,c);
    if(!finished || s->disabled || !s->profile.accepted ||
       !lis_opencl_sell_cache_requested(s) || !s->sell_calls || s->sell_values_dirty ||
       !s->sell_csr_to_slot || !s->sell_host_values || s->sell_slots<=0 ||
       s->sell_c<=0 || s->sizes[0]<2*sizeof(int) || s->sizes[0]%sizeof(int) ||
       s->sizes[1]%sizeof(int))return;
    for(i=0;i<3;++i)if(!s->valid[i] || !s->shadow[i])return;
    for(i=0;i<4;++i)if(!s->sell_buffers[i])return;
    rows=s->sizes[0]/sizeof(int)-1;nnz=s->sizes[1]/sizeof(int);
    if(rows>INT_MAX || nnz>INT_MAX || s->sizes[2]!=nnz*sizeof(double))return;
    nslices=(rows+s->sell_c-1)/s->sell_c;
    bytes=(uint64_t)s->sizes[0]+s->sizes[1]+nnz*sizeof(int)+
        (nslices+1+2*rows+(uint64_t)s->sell_slots)*sizeof(int)+
        2*(uint64_t)s->sell_slots*sizeof(double);
    if(bytes>UINT64_C(64)*1024*1024)return;
    for(i=0;i<2;++i){
        c->key[i]=malloc(s->sizes[i]);
        if(!c->key[i]){lis_opencl_sell_cache_release(&s->cl,c);return;}
        memcpy(c->key[i],s->shadow[i],s->sizes[i]);c->sizes[i]=s->sizes[i];
    }
    c->n=(int)rows;c->c=s->sell_c;c->sigma=s->sell_sigma;c->slots=s->sell_slots;c->bytes=(size_t)bytes;
    for(i=0;i<4;++i){c->buffers[i]=s->sell_buffers[i];s->sell_buffers[i]=NULL;}
    c->map=s->sell_csr_to_slot;s->sell_csr_to_slot=NULL;
    c->values=s->sell_host_values;s->sell_host_values=NULL;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: SELL cache candidate bytes=%zu\n",c->bytes);
}


/* On for hierarchies of lis_solve_sequence(). Others are never used again, and
 * keeping them would only occupy device memory. */
static inline int lis_opencl_sa_cache_requested(const lis_opencl_state *s)
{
#ifdef LIS_CL_CONTEXT_CACHE
    const char *opt=getenv("LIS_OPENCL_MFAMG_CACHE");
    return (opt?!strcmp(opt,"1"):s->amg.sa_keep) && lis_opencl_cache_enabled(s);
#else
    (void)s;return 0;
#endif
}
/* Keep the hierarchy of an accepted and finished solve. */
static inline void lis_opencl_sa_cache_publish(lis_opencl_state *s,int finished)
{
    lis_opencl_sa_cache *c=&s->sa_cache;
    lis_opencl_amg *p=&s->amg;
    if(!lis_opencl_sa_cache_requested(s)) { lis_opencl_sa_cache_release(&s->cl,c);return; }
    if(!finished || s->disabled || !s->profile.accepted || !p->ready || !p->sa_id) return;
    lis_opencl_sa_cache_release(&s->cl,c);
    c->id=p->sa_id;c->refreshes=p->sa_refreshes;c->levels=p->sa_levels;c->fp32=p->sa_fp32;
    memcpy(c->level,p->sa_level,sizeof(c->level));memset(p->sa_level,0,sizeof(p->sa_level));
    c->inv=p->sa_inv;c->pos=p->sa_pos;p->sa_inv=p->sa_pos=NULL;
}

/* Only retry a rejected unmap enqueue, never one already accepted by the
 * runtime (even if its event was missing or subsequently failed). Avoid
 * requesting an event for recovery; the caller drains the queue.
 * Keep the mapping recorded if recovery is rejected, for teardown to retry. */
static int lis_opencl_csr_unmap_cleanup(lis_opencl_state *s)
{
    if(!s->csr_mapped_ptr) return 1;
    if(s->cl.clEnqueueUnmapMemObject(s->queue,s->csr_mapped_buffer,
                s->csr_mapped_ptr,0,NULL,NULL)!=CL_SUCCESS) {
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: CSR upload recovery unmap rejected\n");
        return 0;
    }
    s->csr_mapped_ptr=NULL;
    s->csr_mapped_buffer=NULL;
    return 1;
}

static void lis_opencl_csr_staging_release(lis_opencl_state *s)
{
    if(s->csr_staging) s->cl.clReleaseMemObject(s->csr_staging);
    s->csr_staging=NULL;
    s->csr_staging_capacity=0;
}

static void lis_opencl_state_destroy(lis_opencl_state *s)
{
    int i,finished=1;
    double started=lis_opencl_profile_now(&s->profile);
    if (s->queue) {
        int unmapped=lis_opencl_csr_unmap_cleanup(s);
        /* Drain even if unmap recovery failed; never publish caches from
         * a state whose pending mapping could not be retired. */
        finished=s->cl.clFinish(s->queue)==CL_SUCCESS && unmapped;
    }
    lis_opencl_csr_staging_release(s);
    lis_opencl_isai_cache_publish(s,finished);
    lis_opencl_fsai_cache_publish(s,finished);
    lis_opencl_sa_cache_publish(s,finished);
    lis_opencl_ilu_destroy(s);
    lis_opencl_fsai_destroy(s);
    lis_opencl_block_ilu0_device_free(s,&s->block_ilu0);
    lis_opencl_amg_destroy(s);
    lis_opencl_sell_cache_publish(s,finished);
    lis_opencl_sell_invalidate(s);
    if(s->sell_kernel)s->cl.clReleaseKernel(s->sell_kernel);
    for (i = 0; i < 5; ++i)
        if (s->buffers[i]) s->cl.clReleaseMemObject(s->buffers[i]);
    for (i = 0; i < 2; ++i)
        if (s->reduction[i]) s->cl.clReleaseMemObject(s->reduction[i]);
    if (s->jacobi) s->cl.clReleaseKernel(s->jacobi);
    if (s->vec_xpay) s->cl.clReleaseKernel(s->vec_xpay);
    if (s->vec_pair) s->cl.clReleaseKernel(s->vec_pair);
    if (s->cg_pair_jacobi) s->cl.clReleaseKernel(s->cg_pair_jacobi);
    if (s->cg_spmv_dot) s->cl.clReleaseKernel(s->cg_spmv_dot);
    if (s->bicg_spmv_dots) s->cl.clReleaseKernel(s->bicg_spmv_dots);
    if (s->bicg_direction) s->cl.clReleaseKernel(s->bicg_direction);
    if (s->bicg_direction_jacobi) s->cl.clReleaseKernel(s->bicg_direction_jacobi);
    if (s->vec_update) s->cl.clReleaseKernel(s->vec_update);
    if (s->subgroup_dot) s->cl.clReleaseKernel(s->subgroup_dot);
    if (s->subgroup_pair) s->cl.clReleaseKernel(s->subgroup_pair);
    if (s->subgroup_program) s->cl.clReleaseProgram(s->subgroup_program);
    if (s->dot_pair) s->cl.clReleaseKernel(s->dot_pair);
    if (s->dot_norm) s->cl.clReleaseKernel(s->dot_norm);
    if (s->dot_norm_scaled) s->cl.clReleaseKernel(s->dot_norm_scaled);
    if (s->axpy_norm) s->cl.clReleaseKernel(s->axpy_norm);
    if (s->cgs4_dot) s->cl.clReleaseKernel(s->cgs4_dot);
    if (s->cgs4_finish) s->cl.clReleaseKernel(s->cgs4_finish);
    if (s->cgs4_update) s->cl.clReleaseKernel(s->cgs4_update);
    if (s->cgs4_finish_at) s->cl.clReleaseKernel(s->cgs4_finish_at);
    if (s->cgs4_update_device) s->cl.clReleaseKernel(s->cgs4_update_device);
    if (s->vec_reduce) s->cl.clReleaseKernel(s->vec_reduce);
    if (s->vec_reduce_wide) s->cl.clReleaseKernel(s->vec_reduce_wide);
    if (s->spmv_vector) s->cl.clReleaseKernel(s->spmv_vector);
    if (s->spmv_group) s->cl.clReleaseKernel(s->spmv_group);
    if (s->kernel) s->cl.clReleaseKernel(s->kernel);
    if (s->queue && s->cl.clReleaseCommandQueue(s->queue)!=CL_SUCCESS) finished=0;
    if(finished && !s->disabled) lis_opencl_cache_put(s);
    lis_opencl_recycle_cache_release(&s->cl,&s->recycle);
    lis_opencl_sell_cache_release(&s->cl,&s->sell_cache);
    lis_opencl_sa_cache_release(&s->cl,&s->sa_cache);
    lis_opencl_isai_cache_release(&s->cl,&s->isai_cache);
    lis_opencl_isai_cache_release(&s->cl,&s->fsai_cache);
    if (s->optional_program) s->cl.clReleaseProgram(s->optional_program);
    if (s->program) s->cl.clReleaseProgram(s->program);
    if (s->context) s->cl.clReleaseContext(s->context);
    for (i = 0; i < 3; ++i) free(s->shadow[i]);
    free(s->result);
    lis_opencl_tune_snapshot_free(&s->prior_tune);
    lis_opencl_precon_snapshot_free(&s->precon_choice);
    lis_cl_unload(&s->cl);
    if(s->profile.enabled) {
        double end=lis_opencl_profile_now(&s->profile);
        lis_opencl_profile_add(&s->profile,LIS_CL_PROF_DESTROY,started,end);
        lis_opencl_profile_report(&s->profile,end);
    }
    memset(s, 0, sizeof(*s));
}

/* Optional offline module is explicitly supplied by the user. Header
 * carries a source-revision fingerprint (not a signature or trust proof).
 * Never load an untrusted module. Default remains embedded OpenCL C. */
static inline uint32_t lis_opencl_source_fingerprint(void)
{
    const unsigned char *p=(const unsigned char *)lis_opencl_csr_source;
    uint32_t hash=UINT32_C(2166136261);
    while(*p) { hash^=*p++;hash*=UINT32_C(16777619); }
    return hash;
}

static cl_program lis_opencl_try_il(lis_opencl_state *s,const char *path)
{
    static const struct { const char *name;cl_uint args; } required[]={
        {"csr_spmv",6},
        {"csr_spmv_group",7},
        {"lis_vec_update",5},
        {"lis_halo_spmv",8},
        {"lis_halo_gather",4},
        {"lis_halo_scatter",4},
        {"lis_vec_xpay",4},
        {"lis_vec_pair",6},
        {"lis_bicg_direction",6},
        {"lis_vec_reduce",6},
        {"lis_vec_reduce_wide",6},
        {"lis_dot_pair",8},
        {"lis_jacobi",4},
        {"lis_ilu_level",10},
        {"lis_ilu_map",6},
        {"lis_amg_smooth",8},
        {"lis_amg_block",13},
        {"lis_amg_coarse_lu",6},
        {"lis_star_leaf",9},
        {"lis_star_core_rhs",7},
        {"lis_star_leaf_rhs",7},
        {"lis_star_scatter",4},
        {"lis_star_check",7},
        {"lis_amg_restrict",8},
        {"lis_amg_prolong",7}
    };
    FILE *f=NULL;
    unsigned char *data=NULL;
    char versions[4096]={0};
    long length;
    uint32_t hash;
    cl_uint bits=0,args;
    cl_program program=NULL;
    cl_kernel k=NULL;
    cl_int err;
    size_t i;
    if(!path || !*path || s->api_version<210 ||
       !s->cl.clCreateProgramWithIL || !s->cl.clGetKernelInfo ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_ADDRESS_BITS,sizeof(bits),&bits,NULL)!=CL_SUCCESS ||
       bits!=64 ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_IL_VERSION,sizeof(versions)-1,versions,NULL)!=CL_SUCCESS ||
       !strstr(versions,"SPIR-V_1.")) return NULL;
    f=fopen(path,"rb");
    if(!f) goto fail;
    if(fseek(f,0,SEEK_END) || (length=ftell(f))<32 || length>16*1024*1024 ||
       (length-12)%4 || fseek(f,0,SEEK_SET)) goto fail;
    data=malloc((size_t)length);
    if(!data || fread(data,1,(size_t)length,f)!=(size_t)length) goto fail;
    if(memcmp(data,"LISSPV1",8)) goto fail;
    hash=(uint32_t)data[8]|((uint32_t)data[9]<<8)|((uint32_t)data[10]<<16)|((uint32_t)data[11]<<24);
    if(hash!=lis_opencl_source_fingerprint() ||
       memcmp(data+12,"\x03\x02\x23\x07",4)) goto fail;
    program=s->cl.clCreateProgramWithIL(s->context,data+12,(size_t)length-12,&err);
    if(err!=CL_SUCCESS || !program ||
       s->cl.clBuildProgram(program,1,&s->device,NULL,NULL,NULL)!=CL_SUCCESS) goto fail;
    for(i=0;i<sizeof(required)/sizeof(required[0]);++i) {
        k=s->cl.clCreateKernel(program,required[i].name,&err);
        if(err!=CL_SUCCESS || !k ||
           s->cl.clGetKernelInfo(k,CL_KERNEL_NUM_ARGS,sizeof(args),&args,NULL)!=CL_SUCCESS ||
           args!=required[i].args) goto fail;
        s->cl.clReleaseKernel(k);k=NULL;
    }
    fclose(f);free(data);
    return program;
fail:
    if(k) s->cl.clReleaseKernel(k);
    if(program) s->cl.clReleaseProgram(program);
    if(f) fclose(f);
    free(data);
    return NULL;
}

/* Bounded diagnostic strings: no driver string is a format string, and
 * control characters cannot create false certification records. */
static void lis_opencl_device_text(lis_opencl_state *s,cl_device_info param,char *out,size_t cap)
{
    size_t i;
    if(!cap) return;
    memset(out,0,cap);
    if(s->cl.clGetDeviceInfo(s->device,param,cap-1,out,NULL)!=CL_SUCCESS || !out[0]) {
        snprintf(out,cap,"unknown");
        return;
    }
    out[cap-1]='\0';
    for(i=0;out[i];++i)
        if((unsigned char)out[i]<32 || (unsigned char)out[i]==127) out[i]=' ';
}

static void lis_opencl_report_device(lis_opencl_state *s)
{
    char vendor[256],name[256],driver[256];
    cl_device_type type=0;
    if(s->cl.clGetDeviceInfo(s->device,CL_DEVICE_TYPE,sizeof(type),&type,NULL)!=CL_SUCCESS)
        type=0;
    lis_opencl_device_text(s,CL_DEVICE_VENDOR,vendor,sizeof(vendor));
    lis_opencl_device_text(s,CL_DEVICE_NAME,name,sizeof(name));
    lis_opencl_device_text(s,CL_DRIVER_VERSION,driver,sizeof(driver));
    fprintf(stderr,"LIS OpenCL: device type=%s vendor=%s name=%s driver=%s\n",
            (type&CL_DEVICE_TYPE_GPU)?"GPU":(type&CL_DEVICE_TYPE_CPU)?"CPU":"other",
            vendor,name,driver);
}

static int lis_opencl_csr_upload_policy(const char *mode)
{
    if(mode && !strcmp(mode,"map")) return LIS_CL_CSR_UPLOAD_MAP;
    if(mode && !strcmp(mode,"stage")) return LIS_CL_CSR_UPLOAD_STAGE;
    return LIS_CL_CSR_UPLOAD_WRITE;
}

/* SELL is the default SpMV of a single device. MPI and multi-device runs, and
 * an explicit request for a fused CSR SpMV, keep scalar CSR. A matrix that
 * exceeds the SELL size or padding limit falls back to scalar CSR later. */
static const char *lis_opencl_spmv_default(void)
{
#if defined(USE_MPI)
    return "scalar";
#else
    const char *cg=getenv("LIS_OPENCL_CG_FUSED_SPMV");
    const char *bicg=getenv("LIS_OPENCL_BICGSTAB_FUSED_SPMV");
    if(getenv("LIS_OPENCL_DEVICES") || (cg && !strcmp(cg,"1")) || (bicg && !strcmp(bicg,"1")))
        return "scalar";
    return "sell";
#endif
}

/* Keep failed discovery local to this state. A new solve or device slot
 * can still retry, so no process-wide negative cache is needed. The two
 * discovery callbacks also allow tests without an installed runtime. */
static int lis_opencl_state_init_ordinal_impl(lis_opencl_state *s,long requested,
    int (*load)(lis_cl_api *),
    lis_opencl_device (*select_device)(const lis_cl_api *,long))
{
    lis_opencl_device selected;
    cl_device_id device;
    cl_int err;
    const char *source = lis_opencl_csr_source;
    const char *option;
    if (s->disabled) return 0;
    if (s->context) return s->queue && s->program && s->kernel;
    s->csr_upload_mode=lis_opencl_csr_upload_policy(getenv("LIS_OPENCL_CSR_UPLOAD"));
    {
        const char *policy=getenv("LIS_OPENCL_SPMV");
        const char *reduce=getenv("LIS_OPENCL_REDUCE");
        s->subgroup_policy=0;
        if(reduce && (!strcmp(reduce,"subgroup") || !strcmp(reduce,"auto"))) s->subgroup_policy=1;
        else if(reduce && strcmp(reduce,"portable")) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid reduction policy; using portable\n");
        }
        if(!policy || !*policy) policy=lis_opencl_spmv_default();
        s->spmv_policy=0;
        if(policy && !strcmp(policy,"group")) s->spmv_policy=1;
        else if(policy && !strcmp(policy,"auto")) s->spmv_policy=2;
        else if(policy && !strcmp(policy,"vector")) s->spmv_policy=3;
        else if(policy && (!strcmp(policy,"sell") || !strcmp(policy,"sell-tune"))) {
            const char *c=getenv("LIS_OPENCL_SELL_C"),*sigma=getenv("LIS_OPENCL_SELL_SIGMA");
            char *end;long v;
            s->spmv_policy=!strcmp(policy,"sell-tune")?5:4;
            if(s->spmv_policy==5){
#if defined(USE_MPI)
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP64 SELL tune unavailable in MPI build; using CPU fallback\n");
                return 0;
#endif
                if(getenv("LIS_OPENCL_DEVICES")){
                    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP64 SELL tune requires single-device execution; using CPU fallback\n");
                    return 0;
                }
            }
            s->sell_c=32;s->sell_sigma=256;
            if(c){errno=0;v=strtol(c,&end,10);
                if(errno || end==c || *end || (v!=16 && v!=32 && v!=64)) {
                    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid SELL_C (expected 16, 32 or 64)\n");
                    return 0;
                }
                s->sell_c=(int)v;}
            if(sigma){errno=0;v=strtol(sigma,&end,10);
                if(errno || end==sigma || *end || v<s->sell_c || v>4096 || v%s->sell_c) {
                    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid SELL_SIGMA (expected a multiple of C in [C,4096])\n");
                    return 0;
                }
                s->sell_sigma=(int)v;}
            s->sell_tune_explicit=c || sigma;
            s->sell_tune_requested_c=s->sell_c;s->sell_tune_requested_sigma=s->sell_sigma;
        }
        else if(policy && strcmp(policy,"scalar")) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid SpMV policy\n");
            return 0;
        }
    }
    lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
        &s->profile.init_started,LIS_CL_PROF_DISCOVERY);
    if (!load(&s->cl)) {
        if (lis_opencl_verbose()) fprintf(stderr, "LIS OpenCL: runtime unavailable\n");
        goto unavailable;
    }
    selected = select_device(&s->cl,requested);
    device = selected.device;
    if (!device) goto unavailable;
    s->device = device;
    s->api_version = selected.api_version;
    s->c_version = selected.c_version;
    option = lis_opencl_build_option(s->c_version);
    if (!option) return 0;
    if (lis_opencl_verbose()) {
        fprintf(stderr, "LIS OpenCL: API %d.%d, compiler %s, FP64\n",
                s->api_version / 100, (s->api_version % 100) / 10, option);
        lis_opencl_report_device(s);
    }
    lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
        &s->profile.init_started,LIS_CL_PROF_CONTEXT);
    if(!lis_opencl_cache_take(s)) {
        s->context = s->cl.clCreateContext(NULL, 1, &device, NULL, NULL, &err);
        if (err != CL_SUCCESS || !s->context) return 0;
    }
    if (s->api_version >= 200) {
        if (!s->cl.clCreateCommandQueueWithProperties) return 0;
        s->queue = s->cl.clCreateCommandQueueWithProperties(s->context, device,
                                                       NULL, &err);
    }
    else
        s->queue = s->cl.clCreateCommandQueue(s->context, device, 0, &err);
    if (err != CL_SUCCESS || !s->queue) return 0;
    lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
        &s->profile.init_started,LIS_CL_PROF_BASE_PROGRAM);
    if(s->program) {
        s->kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
        return err==CL_SUCCESS && s->kernel!=NULL;
    }
    {
        const char *il=getenv("LIS_OPENCL_SPIRV");
        if(il && *il) {
            s->program=lis_opencl_try_il(s,il);
            if(s->program) {
                s->kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
                if(err==CL_SUCCESS && s->kernel) {
                    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: trusted offline SPIR-V module selected\n");
                    return 1;
                }
                if(s->kernel) s->cl.clReleaseKernel(s->kernel);
                s->cl.clReleaseProgram(s->program);
                s->kernel=NULL;s->program=NULL;
            }
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: SPIR-V unavailable or rejected; building source\n");
        }
    }
    s->program = s->cl.clCreateProgramWithSource(s->context, 1, &source, NULL, &err);
    if (err != CL_SUCCESS || !s->program) return 0;
    err = s->cl.clBuildProgram(s->program, 1, &device, option, NULL, NULL);
    if (err != CL_SUCCESS) {
        if (lis_opencl_verbose()) {
            size_t bytes = 0;
            fprintf(stderr, "LIS OpenCL: build failed (%d), %s\n", err, option);
            if (s->cl.clGetProgramBuildInfo(s->program, device, CL_PROGRAM_BUILD_LOG,
                                      0, NULL, &bytes) == CL_SUCCESS &&
                bytes && bytes <= 65536) {
                char *log = malloc(bytes);
                if (log) {
                    if (s->cl.clGetProgramBuildInfo(s->program, device, CL_PROGRAM_BUILD_LOG,
                                              bytes, log, NULL) == CL_SUCCESS) {
                        log[bytes-1] = '\0';
                        fprintf(stderr, "%s\n", log);
                    }
                    free(log);
                }
            }
        }
        return 0;
    }
    s->kernel = s->cl.clCreateKernel(s->program, "csr_spmv", &err);
    return err == CL_SUCCESS && s->kernel != NULL;

unavailable:
    /* No context or queue has been created. Drop the loader reference
     * now; the normal state destructor remains safe and resets disabled. */
    lis_cl_unload(&s->cl);
    s->disabled=1;
    return 0;
}

static int lis_opencl_state_init_ordinal(lis_opencl_state *s,long requested)
{
    int ok=lis_opencl_state_init_ordinal_impl(s,requested,lis_cl_load,
                                              lis_opencl_select_gpu_ordinal);
    if(s->profile.enabled && s->profile.init_phase>=0)
        lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
            &s->profile.init_started,-1);
    return ok;
}

static int lis_opencl_state_init(lis_opencl_state *s)
{
    return lis_opencl_state_init_ordinal(s,-2);
}

/* Compile experimental kernels only on demand. A compiler failure is cached
 * for this solve-scoped context and must not invalidate the baseline program.
 * The offline module is baseline-only; optional kernels use embedded source. */
static inline int lis_opencl_optional_init(lis_opencl_state *s)
{
    const char *source=lis_opencl_csr_source;
    const char *standard;
    char options[96];
    cl_program p;
    cl_int err;
    double started;
    if(s->optional_checked) return s->optional_program!=NULL;
    s->optional_checked=1;
    standard=lis_opencl_build_option(s->c_version);
    if(!s->context || !standard || !s->cl.clCreateProgramWithSource ||
       !s->cl.clBuildProgram || !s->cl.clReleaseProgram) return 0;
    if(snprintf(options,sizeof(options),"%s -DLIS_OPENCL_OPTIONAL_KERNELS=1",standard)>=(int)sizeof(options)) return 0;
    started=lis_opencl_profile_now(&s->profile);
    p=s->cl.clCreateProgramWithSource(s->context,1,&source,NULL,&err);
    if(err==CL_SUCCESS && p &&
       s->cl.clBuildProgram(p,1,&s->device,options,NULL,NULL)==CL_SUCCESS) {
        lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_OPTIONAL_PROGRAM,started);
        s->optional_program=p;
        return 1;
    }
    if(p) s->cl.clReleaseProgram(p);
    lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_OPTIONAL_PROGRAM,started);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: optional program unavailable; using baseline kernels\n");
    return 0;
}

static inline cl_kernel lis_opencl_optional_kernel(lis_opencl_state *s,const char *name,cl_int *err)
{
    cl_kernel k;
    if(!lis_opencl_optional_init(s)) { *err=CL_INVALID_PROGRAM; return NULL; }
    k=s->cl.clCreateKernel(s->optional_program,name,err);
    if(*err!=CL_SUCCESS) { if(k) s->cl.clReleaseKernel(k); return NULL; }
    return k;
}

/* Mark an attempted enqueue conservatively, even if the driver returns
 * an error. Never retry a mutating operation after this boundary. */
static inline cl_int lis_opencl_optional_enqueue(lis_opencl_state *s,cl_kernel k,
    const size_t *global,const size_t *local)
{
    s->optional_enqueued=1;
    return s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,global,local,0,NULL,NULL);
}

static inline int lis_opencl_optional_fallback(lis_opencl_state *s,const char *name)
{
    if(s->optional_enqueued) return 0;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: %s preparation failed; using baseline\n",name);
    return 1;
}

static int lis_opencl_reserve(lis_opencl_state *s, int slot, size_t bytes)
{
    cl_int err;
    cl_mem buffer;
    void *host = NULL;
    if (s->buffers[slot] && s->sizes[slot] == bytes) return 1;
    if (slot < 3 || slot == 4) {
        host = malloc(bytes);
        if (!host) return 0;
    }
    buffer = s->cl.clCreateBuffer(s->context,
        slot == 4 ? CL_MEM_WRITE_ONLY : CL_MEM_READ_ONLY,
        bytes, NULL, &err);
    if (err != CL_SUCCESS || !buffer) {
        if (buffer) s->cl.clReleaseMemObject(buffer);
        free(host);
        return 0;
    }
    if (s->buffers[slot]) s->cl.clReleaseMemObject(s->buffers[slot]);
    s->buffers[slot] = buffer;
    s->sizes[slot] = bytes;
    if(slot==0 || slot==1 || slot==3) s->staged_structure_valid=0;
    if (slot < 3) {
        lis_opencl_sell_invalidate(s);
        free(s->shadow[slot]);
        s->shadow[slot] = host;
        s->valid[slot] = 0;
    } else if (slot == 4) {
        free(s->result);
        s->result = host;
    }
    return 1;
}

/* 0 permits a blocking write; -1 rejects the device trial after a
 * successful map. Snapshot bytes may change before completion, but the
 * caller marks the snapshot valid only after device completion.
 * A single staging buffer is sufficient: transfers are serialized and
 * the staging buffer is not reused until both commands complete. */
static int lis_opencl_mapped_upload(lis_opencl_state *s, int slot,
                                    const void *host, int stage)
{
    const lis_cl_api *api=&s->cl;
    size_t bytes=s->sizes[slot];
    cl_mem dst=s->buffers[slot], buf=dst;
    cl_event ready=NULL, copy=NULL;
    cl_int err;
    void *ptr;
    int result=0;
    if(!api->clEnqueueMapBuffer || !api->clEnqueueUnmapMemObject ||
       !api->clWaitForEvents || (stage && !api->clEnqueueCopyBuffer)) return 0;
    if(stage) {
        /* A rejected allocation/map may be transient or size-dependent.
         * Avoid retrying that size or larger for this state, but permit
         * smaller staging requests and preserve the write fallback. */
        if(s->csr_staging_rejected_bytes && bytes>=s->csr_staging_rejected_bytes)
            return 0;
        if(s->csr_staging_capacity<bytes) {
            /* The previous buffer has no pending transfer. Release it first
             * to bound peak staging memory to a single allocation. If growth
             * fails, remember the requested size rather than reallocating on
             * every subsequent changed-slot upload. */
            lis_opencl_csr_staging_release(s);
            buf=api->clCreateBuffer(s->context,CL_MEM_ALLOC_HOST_PTR|CL_MEM_READ_ONLY,
                                    bytes,NULL,&err);
            if(!buf || err!=CL_SUCCESS) {
                if(buf) api->clReleaseMemObject(buf);
                s->csr_staging_rejected_bytes=bytes;
                return 0;
            }
            s->csr_staging=buf;
            s->csr_staging_capacity=bytes;
        }
        buf=s->csr_staging;
    }
    ptr=api->clEnqueueMapBuffer(s->queue,buf,CL_TRUE,CL_MAP_WRITE_INVALIDATE_REGION,
                                0,bytes,0,NULL,NULL,&err);
    if(!ptr || err!=CL_SUCCESS) {
        if(stage) {
            lis_opencl_csr_staging_release(s);
            s->csr_staging_rejected_bytes=bytes;
        }
        return 0;
    }
    result=-1;
    s->csr_mapped_buffer=buf;
    s->csr_mapped_ptr=ptr;
    memcpy(ptr,host,bytes);
    if(api->clEnqueueUnmapMemObject(s->queue,buf,ptr,0,NULL,&ready)!=CL_SUCCESS)
        goto done;
    s->csr_mapped_buffer=NULL;
    s->csr_mapped_ptr=NULL;
    if(!ready) goto done;
    if(stage && (api->clEnqueueCopyBuffer(s->queue,buf,dst,0,0,bytes,1,&ready,&copy)
                 !=CL_SUCCESS || !copy)) goto done;

    /* Only OpenCL-owned storage is in flight during the host snapshot. */
    if(api->clFlush && api->clFlush(s->queue)!=CL_SUCCESS) goto done;
    memcpy(s->shadow[slot],host,bytes);
    if(lis_cl_command_event(api,&ready,1)!=1 ||
       (stage && lis_cl_command_event(api,&copy,1)!=1)) goto done;
    result=1;
done:
    if(result<0) {
        s->disabled=1;
        /* Never fall back to a write after successful mapping. A rejected
         * recovery unmap remains recorded for one final attempt at teardown. */
        lis_opencl_csr_unmap_cleanup(s);
        if(api->clFinish(s->queue)!=CL_SUCCESS && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: CSR upload recovery finish failed\n");
    }
    if(copy) api->clReleaseEvent(copy);
    if(ready) api->clReleaseEvent(ready);
    return result;
}

static int lis_opencl_upload_matrix(lis_opencl_state *s, int slot,
                                    const void *host)
{
    size_t bytes = s->sizes[slot];
    int mapped=0,mode=s->csr_upload_mode;
    const char *name=mode==LIS_CL_CSR_UPLOAD_MAP?"map":
                     mode==LIS_CL_CSR_UPLOAD_STAGE?"stage":"write";
    double started;
    /* A disabled state is not allowed to publish another device snapshot,
     * even if its old shadow matches or the requested policy is write. */
    if(s->disabled) return 0;
    if (s->valid[slot] && memcmp(s->shadow[slot], host, bytes) == 0)
        return 1;
    if(slot==0 || slot==1) {
        s->staged_structure_valid=0;
        lis_opencl_sell_invalidate(s);
    }else if(slot==2 && s->sell_buffers[3])s->sell_values_dirty=1;
    s->valid[slot]=0;
    started=lis_opencl_profile_now(&s->profile);
    if(mode==LIS_CL_CSR_UPLOAD_MAP || mode==LIS_CL_CSR_UPLOAD_STAGE) {
        mapped=lis_opencl_mapped_upload(s,slot,host,mode==LIS_CL_CSR_UPLOAD_STAGE);
        if(mapped<=0 && (lis_opencl_verbose() || s->profile.enabled))
            fprintf(stderr,"LIS OpenCL: CSR upload slot=%d bytes=%zu mode=%s %s\n",
                    slot,bytes,name,mapped<0?"failed":"fallback to write");
        if(mapped<0) return 0;
    }
    if(!mapped) {
        if(s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[slot],CL_TRUE,
                                      0,bytes,host,0,NULL,NULL)!=CL_SUCCESS) return 0;
        memcpy(s->shadow[slot],host,bytes);
        name="write";
    }
    if(slot==0) s->spmv_vector_rows=0;
    s->valid[slot] = 1;
    ++s->matrix_uploads;
    if(lis_opencl_verbose() || s->profile.enabled) {
        double ended=lis_opencl_profile_now(&s->profile);
        if(started>=0.0 && ended>=started)
            fprintf(stderr,"LIS OpenCL: CSR upload slot=%d bytes=%zu mode=%s complete wall_s=%.9g\n",
                    slot,bytes,name,ended-started);
        else
            fprintf(stderr,"LIS OpenCL: CSR upload slot=%d bytes=%zu mode=%s complete\n",
                    slot,bytes,name);
    }
    return 1;
}

