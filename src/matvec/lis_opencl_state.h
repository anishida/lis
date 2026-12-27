/* Private solver, factor, profiling and tuning state.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
typedef struct {
    cl_mem ptr,idx,val,order,scale;
    int *offset;
    int levels,mode;
    size_t coeff_bytes;
    cl_mem batch_offset;
    size_t batch_local;
    int batch_hybrid;
} lis_opencl_tri;
typedef struct {
    int n,bs,blocks,levels[2],width[2];
    int *offset[2];
    cl_mem order[2],p,j,diag,v,inv;
    cl_kernel kernel;
    size_t applies,launches;
} lis_opencl_block_ilu0_device;

typedef struct {
    lis_opencl_tri tri[2];
    cl_mem diag, in_map, out_map, in_scale, out_scale, work;
    cl_kernel level, map, batch, cooperative;
    cl_kernel tns_kernel;
    cl_mem tns_tmp[3];
    int tns_enabled,tns_degree;
    int parilut_enabled,parilut_fill,parilut_nnz;
    size_t tns_applies,tns_launches;
    cl_kernel isai_kernel;
    cl_mem isai_csr[2][3],isai_tmp[2],isai_scale[2];
    int isai_enabled,isai_nnz[2],isai_storage,isai_lanes;
    size_t isai_local,isai_payload[2];
    size_t isai_applies,isai_launches;
    int n, ready, batch_hybrid, batch_auto, batch_decided, cooperative_enabled;
    size_t full_local[2],hybrid_local[2],cooperative_local,cooperative_launches;
    size_t direct_applies,direct_level_launches;
    size_t direct_batch_launches,direct_batched_levels;
    lis_cl_command_api cmd_api;
    lis_cl_command_buffer cmd;
    lis_cl_sync_point cmd_last;
    cl_event cmd_event;
    cl_mem cmd_in,cmd_out;
    int cmd_policy,cmd_checked,cmd_recording,cmd_has_sync;
    size_t cmd_records,cmd_replays,cmd_fallbacks,cmd_busy,cmd_kernels;
} lis_opencl_ilu;

typedef struct {
    int n,nc;
    int diag_packed,prolong_packed,block_packed,block_size,block_count;
    int restrict_rank_one;
    size_t coeff_bytes;
    double omega;
    cl_mem ptr,idx,val,diag,prolong_ptr,prolong_cols,prolong;
    cl_mem restrict_ptr,restrict_rows,restrict_val;
    cl_mem rhs,x,ax,block_lu,block_pivots,block_valid;
    cl_mem sell[4]; /* offset, (row,length), column, value */
    int sell_c,sell_fp32;
} lis_opencl_amg_level;
typedef struct {
    int rows,br,bc,c,fp32;
    cl_mem mem[4]; /* slice offset, (block row,length), block column, value */
    int *order,*offset; /* host copy of the layout, to write new values later */
} lis_opencl_sa_op;
typedef struct {
    int n,dinv_fp32;
    double rho;
    lis_opencl_sa_op A,P,R;
    lis_opencl_sa_op M; /* smoother with groups of nodes; no rows without them */
    cl_mem dinv,b,x,r,z;
    cl_mem wide; /* level 0: FP64 values of A next to binary32 ones, for the outer SpMV */
} lis_opencl_sa_level;
/* A smoothed-aggregation hierarchy kept on the device between solves. id names
 * the host hierarchy it was copied from, refreshes the values it holds. */
typedef struct {
    unsigned long long id;
    int refreshes,levels,fp32; /* fp32: 0 FP64, 1 binary32 coefficients, 2 the whole cycle */
    lis_opencl_sa_level level[LIS_MFAMG_SA_MAX_LEVELS];
    cl_mem inv,pos;
} lis_opencl_sa_cache;
static inline void lis_opencl_sa_op_release(lis_cl_api *cl,lis_opencl_sa_op *op)
{
    int i;
    for(i=0;i<4;++i) if(op->mem[i]) cl->clReleaseMemObject(op->mem[i]);
    free(op->order);free(op->offset);
    memset(op,0,sizeof(*op));
}
static inline void lis_opencl_sa_release(lis_cl_api *cl,lis_opencl_sa_level *level,cl_mem inv,cl_mem pos)
{
    int i,j;
    for(i=0;i<LIS_MFAMG_SA_MAX_LEVELS;++i) {
        lis_opencl_sa_level *l=&level[i];
        cl_mem mem[]={l->dinv,l->b,l->x,l->r,l->z,l->wide};
        lis_opencl_sa_op_release(cl,&l->A);lis_opencl_sa_op_release(cl,&l->P);
        lis_opencl_sa_op_release(cl,&l->R);lis_opencl_sa_op_release(cl,&l->M);
        for(j=0;j<6;++j) if(mem[j]) cl->clReleaseMemObject(mem[j]);
        memset(l,0,sizeof(*l));
    }
    if(inv) cl->clReleaseMemObject(inv);
    if(pos) cl->clReleaseMemObject(pos);
}
static inline void lis_opencl_sa_cache_release(lis_cl_api *cl,lis_opencl_sa_cache *c)
{
    lis_opencl_sa_release(cl,c->level,c->inv,c->pos);
    memset(c,0,sizeof(*c));
}
typedef struct {
    int ready,nlevels,smooth_steps;
    lis_opencl_amg_level level[LIS_OPENCL_MFAMG_MAX_LEVELS];
    cl_kernel smooth,restrict_kernel,prolong,block,coarse_kernel;
    cl_kernel restrict_fused,smooth_fused,sell_fp32;
    size_t sell_fp32_local,sell_calls;
    int sa_levels,sa_degree,sa_outer; /* sa_outer: level 0 serves the resident SpMV */
    lis_opencl_sa_level sa_level[LIS_MFAMG_SA_MAX_LEVELS];
    cl_kernel sa_spmv,sa_spmv_fp32,sa_smooth,sa_smooth_fp32,sa_dense;
    cl_mem sa_inv,sa_pos; /* sa_pos: system unknown -> slot, or NULL */
    cl_kernel sa_scatter,sa_gather;
    cl_kernel sa_to_single,sa_from_single;
    double sa_scale; /* brings the right-hand sides of the cycle to order one; 0: 1 */
    int sa_keep; /* the host hierarchy belongs to a sequence of solves */
    int sa_n,sa_refreshes,sa_fp32,sa_kept; /* sa_kept 1: taken over, 2: with new values */
    unsigned long long sa_id;
    size_t sa_calls,sa_outer_calls;
    size_t smooth_fused_calls;
    size_t restrict_direct_calls,restrict_fused_calls;
    cl_mem coarse_lu,coarse_pivots,coarse_failed;
    size_t coarse_gpu_calls,coarse_cpu_calls;
    int sparse_passes,star_core,star_leaves;
    size_t sparse_calls,star_calls;
    lis_cl_command_api cmd_api;
    lis_cl_command_buffer cmd;
    lis_cl_sync_point cmd_last;
    cl_event cmd_event;
    cl_mem cmd_in,cmd_out;
    int cmd_policy,cmd_checked,cmd_recording,cmd_has_sync;
    size_t cmd_records,cmd_replays,cmd_fallbacks,cmd_busy,cmd_kernels;
    cl_kernel star_leaf,star_core_rhs,star_leaf_rhs,star_scatter,star_check;
    cl_mem star_core_rows,star_leaf_rows,star_partner,star_di,star_dc,star_f,star_g;
    cl_mem star_work,star_rhs,star_sol;
    double *coarse_rhs,*coarse_x;
    void *context;
    lis_opencl_mfamg_coarse_fn coarse;
} lis_opencl_amg;

/* Host elapsed times, not device event times. Inclusive nested phases are
 * intentionally reported separately; no extra queue synchronization. */
static inline double lis_opencl_spmv_tune_now(void);
enum {
    LIS_CL_PROF_DISCOVERY, LIS_CL_PROF_CONTEXT, LIS_CL_PROF_BASE_PROGRAM,
    LIS_CL_PROF_OPTIONAL_PROGRAM, LIS_CL_PROF_PRECON, LIS_CL_PROF_TRIAL,
    LIS_CL_PROF_BUFFERS, LIS_CL_PROF_PREPARE, LIS_CL_PROF_ITERATIONS,
    LIS_CL_PROF_TUNE, LIS_CL_PROF_READBACK, LIS_CL_PROF_CERTIFY,
    LIS_CL_PROF_TRIAL_CLEANUP, LIS_CL_PROF_DESTROY, LIS_CL_PROF_COUNT
};
typedef struct {
    int enabled, accepted, init_phase;
    double started, init_started, seconds[LIS_CL_PROF_COUNT];
    unsigned char invalid[LIS_CL_PROF_COUNT];
} lis_opencl_profile;

static inline double lis_opencl_profile_now(const lis_opencl_profile *p)
{
    return p->enabled ? lis_opencl_spmv_tune_now() : -1.0;
}

static inline void lis_opencl_profile_add(lis_opencl_profile *p,int phase,
                                         double start,double end)
{
    if(!p->enabled) return;
    if(!isfinite(start) || !isfinite(end) || start<0 || end<start ||
       !isfinite(p->seconds[phase]+(end-start))) p->invalid[phase]=1;
    else p->seconds[phase]+=end-start;
}

static inline void lis_opencl_profile_stop(lis_opencl_profile *p,int phase,double start)
{
    if(p->enabled) lis_opencl_profile_add(p,phase,start,lis_opencl_profile_now(p));
}

static inline void lis_opencl_profile_begin(lis_opencl_profile *p)
{
    const char *enabled;
    if(p->enabled) return;
    enabled=getenv("LIS_OPENCL_PROFILE");
    if(!enabled || strcmp(enabled,"1")) return;
    p->enabled=1;p->init_phase=-1;
    p->started=lis_opencl_profile_now(p);
}

static inline void lis_opencl_profile_switch(lis_opencl_profile *p,int *phase,
                                              double *start,int next)
{
    double now;
    if(!p->enabled) return;
    now=lis_opencl_profile_now(p);
    if(*phase>=0) lis_opencl_profile_add(p,*phase,*start,now);
    *phase=next;*start=now;
}

static inline void lis_opencl_profile_report(const lis_opencl_profile *p,double end)
{
    static const char *names[LIS_CL_PROF_COUNT]={
        "discovery_s","context_queue_s","base_program_s","optional_program_s",
        "gpu_precon_setup_s","trial_s","buffers_s","optional_prepare_s",
        "iterations_s","tune_s","readback_s","cpu_certify_s",
        "trial_cleanup_s","destroy_s"
    };
    int i;
    double total;
    if(!p->enabled) return;
    total=isfinite(p->started) && isfinite(end) && p->started>=0 && end>=p->started?
          end-p->started:-1.0;
    fprintf(stderr,"LIS OpenCL: profile status=%s total_s=%.9g",
            p->accepted?"accepted":"rejected",total);
    for(i=0;i<LIS_CL_PROF_COUNT;++i)
        fprintf(stderr," %s=%.9g",names[i],p->invalid[i]?-1.0:p->seconds[i]);
    fputc('\n',stderr);
}

/* Zero-initialize before first use; destroy once at end of the scope.
 * Each state belongs to one calling thread. No borrowed host pointers are
 * retained: byte-for-byte snapshots allow safe reuse even with mutable CSR.
 */
/* A cached tuning result owns exact CSR snapshots, never borrowed pointers.
 * Structure-only mode caches a performance choice, not numerical data. */
static inline int lis_opencl_tune_key_mode(const char *policy)
{
    if(!policy) return 0;
    if(!strcmp(policy,"1")) return 1;
    return !strcmp(policy,"structure")?2:0;
}
typedef struct {
    unsigned char *shadow[3];
    size_t sizes[3];
    int valid, fused, subgroup, mode, key_mode;
    int sell_explicit,sell_request_c,sell_request_sigma,sell_c,sell_sigma;
} lis_opencl_tune_snapshot;

/* Exact input decision only; no borrowed pointers or retained kernels. */
#define LIS_OPENCL_PRECON_KEY_MAX (8u*1024u*1024u)
typedef struct {
    unsigned char *key;
    size_t bytes;
    int selected,ready,certified,age,iterations;
} lis_opencl_precon_snapshot;

/* Bound the measuring pass by the policy cap and the writing pass by
 * its actual allocation. Never rely on equal lengths from two passes. */
static inline int lis_opencl_precon_key_append(unsigned char *dst,size_t *used,
    size_t capacity,const void *src,size_t bytes)
{
    if(capacity>LIS_OPENCL_PRECON_KEY_MAX || *used>capacity ||
       bytes>capacity-*used || (bytes && !src))return 0;
    if(dst && bytes)memcpy(dst+*used,src,bytes);
    *used+=bytes;return 1;
}

static inline void lis_opencl_precon_snapshot_free(lis_opencl_precon_snapshot *p)
{
    free(p->key);memset(p,0,sizeof(*p));
}

static inline void lis_opencl_tune_snapshot_free(lis_opencl_tune_snapshot *t)
{
    int i;
    for(i=0;i<3;++i) free(t->shadow[i]);
    memset(t,0,sizeof(*t));
}

/* Exact structure snapshot and SELL buffers, exclusively owned by the
 * active state or its idle context. No borrowed matrix/solver pointers. */
typedef struct {
    unsigned char *key[2];
    size_t sizes[2],bytes;
    cl_mem buffers[4];
    int *map;
    double *values;
    int n,c,sigma,slots;
} lis_opencl_sell_cache;
static inline void lis_opencl_sell_cache_release(lis_cl_api *cl,lis_opencl_sell_cache *c)
{
    int i;
    for(i=0;i<4;++i)if(c->buffers[i])cl->clReleaseMemObject(c->buffers[i]);
    free(c->key[0]);free(c->key[1]);free(c->map);free(c->values);
    memset(c,0,sizeof(*c));
}

/* Optional exact recycle cache: device vectors belong to the same
 * exclusively owned context as the compiled program. A bytewise host
 * key never retains borrowed matrix/solver addresses. */
enum { LIS_OPENCL_RECYCLE_LIMIT=128 };
typedef struct {
    cl_mem c[LIS_OPENCL_RECYCLE_LIMIT],z[LIS_OPENCL_RECYCLE_LIMIT],w[LIS_OPENCL_RECYCLE_LIMIT];
    unsigned char *key;
    size_t bytes;
    int n,nnz,count,companion;
} lis_opencl_recycle_cache;
static inline void lis_opencl_recycle_cache_release(lis_cl_api *cl,lis_opencl_recycle_cache *r)
{
    int i;
    for(i=0;i<r->count && i<LIS_OPENCL_RECYCLE_LIMIT;++i) {
        if(r->c[i]) cl->clReleaseMemObject(r->c[i]);
        if(r->z[i]) cl->clReleaseMemObject(r->z[i]);
        if(r->w[i]) cl->clReleaseMemObject(r->w[i]);
    }
    free(r->key);memset(r,0,sizeof(*r));
}

/* One optional immutable inverse snapshot. The active ILU owns its buffers
 * during a trial; an idle context owns them only after certification.
 * Limit host key plus retained device payload independently of solve scratch. */
#define LIS_OPENCL_ISAI_CACHE_BYTES (64u*1024u*1024u)
typedef struct {
    unsigned char *key;
    size_t bytes,payload[2];
    cl_mem csr[2][3],scale[2];
    int nnz[2],refreshed,refresh_pct,refresh_age;
} lis_opencl_isai_cache;
static inline void lis_opencl_isai_cache_release(lis_cl_api *cl,lis_opencl_isai_cache *c)
{
    int k,j;
    for(k=0;k<2;++k) {
        for(j=0;j<3;++j)if(c->csr[k][j])cl->clReleaseMemObject(c->csr[k][j]);
        if(c->scale[k])cl->clReleaseMemObject(c->scale[k]);
    }
    free(c->key);memset(c,0,sizeof(*c));
}

enum { LIS_CL_CSR_UPLOAD_WRITE=0, LIS_CL_CSR_UPLOAD_MAP, LIS_CL_CSR_UPLOAD_STAGE };

typedef struct {
    lis_cl_api cl;
    lis_opencl_profile profile;
    int cache_allowed;
    lis_opencl_tune_snapshot prior_tune;
    lis_opencl_precon_snapshot precon_choice;
    lis_opencl_recycle_cache recycle;
    size_t recycle_cache_hits;
    lis_opencl_isai_cache isai_cache,fsai_cache;
    lis_opencl_ilu ilu;
    struct {
        cl_mem csr[2][3],tmp;
        cl_kernel kernel;
        int n,ready,cap,nnz,single_stage;
        size_t applies,launches;
    } fsai;
    lis_opencl_block_ilu0_device block_ilu0;
    lis_opencl_amg amg;
    int slow_limit,slow_iter; /* projected-iteration limit; iteration where it stopped CG */
    int composite_isai;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;
    cl_program program, optional_program;
    int optional_checked,optional_enqueued;
    cl_kernel kernel, spmv_group, spmv_vector, sell_kernel;
    cl_mem sell_buffers[4]; /* offsets, row map, columns, values */
    int sell_attempted,sell_c,sell_sigma,sell_slots,sell_values_dirty;
    int *sell_csr_to_slot;
    double *sell_host_values;
    size_t sell_calls,sell_builds,sell_refreshes,sell_fallbacks,sell_local,sell_cache_hits;
    lis_opencl_sell_cache sell_cache;
    lis_opencl_sa_cache sa_cache;
    int sell_tune_done,sell_tune_n,sell_tune_mode,sell_tune_c,sell_tune_sigma;
    int sell_tune_explicit,sell_tune_requested_c,sell_tune_requested_sigma;
    size_t sell_tune_uploads,sell_tune_runs,sell_tune_candidates,sell_tune_hits;
    int sell_tune_valid;
    unsigned int sell_tune_attempts; /* bounded per uploaded matrix */
    size_t spmv_local,spmv_vector_local,spmv_vector_lanes,spmv_vector_calls;
    int spmv_vector_checked,spmv_vector_rows;
    int tune_cached,tune_cached_fused,tune_cached_mode,tune_cached_n;
    size_t tune_cached_uploads;
    int spmv_policy, spmv_group_checked;
    size_t spmv_scalar_calls, spmv_group_calls;
    cl_kernel vec_update, vec_reduce, jacobi, vec_xpay, vec_pair, bicg_direction;
    cl_kernel vec_reduce_wide;
    size_t reduction_wide_local;
    cl_kernel cg_pair_jacobi, bicg_direction_jacobi;
    size_t bicg_jacobi_calls;
    cl_kernel cg_spmv_dot;
    size_t cg_spmv_dot_local;
    cl_kernel bicg_spmv_dots;
    size_t bicg_spmv_dots_local,bicg_spmv_dots_calls;
    cl_mem reduction[2];
    size_t reduction_bytes, reduction_local;
    cl_kernel axpy_norm;
    cl_kernel cgs4_dot,cgs4_finish,cgs4_update,cgs4_finish_at,cgs4_update_device;
    size_t cgs4_finish_at_local;
    size_t cgs4_dot_local,cgs4_finish_local,cgs2_reads,gmres_update_launches,gmres_reused_norm_reads;
    size_t axpy_norm_local,axpy_norm_calls;
    cl_kernel dot_pair;
    size_t dot_pair_local, dot_pair_calls;
    cl_kernel dot_norm;
    size_t dot_norm_local;
    cl_kernel dot_norm_scaled;
    size_t dot_norm_scaled_local, dot_norm_scaled_calls;
    int subgroup_policy, subgroup_checked;
    cl_program subgroup_program;
    cl_kernel subgroup_dot, subgroup_pair;
    size_t subgroup_dot_local, subgroup_pair_local;
    size_t subgroup_dot_calls, subgroup_pair_calls, subgroup_fallbacks;
    cl_mem buffers[5];
    size_t sizes[5];
    unsigned char *shadow[3];
    int csr_upload_mode;
    cl_mem csr_staging;
    size_t csr_staging_capacity;
    /* Smallest rejected staging request in this state; zero means none. */
    size_t csr_staging_rejected_bytes;
    /* A successful map that still needs an accepted unmap. */
    cl_mem csr_mapped_buffer;
    void *csr_mapped_ptr;
    int valid[3];
    int staged_structure_valid; /* exact shadows validated by host-staged SpMV */
    double *result;
    int disabled;
    int api_version, c_version;
    size_t matrix_uploads,block_spmm_calls,block_sell_calls,block_sell_fallbacks;
    int block_sell_allowed;
} lis_opencl_state;

