/* Private implementation, included after OpenCL state and BLAS helpers.
 * Supported native hierarchy: scalar/multivector aggregates, FP64 weighted/block Jacobi,
 * assembled CSR levels and native small dense coarse LU on device.
 */
#ifndef LIS_OPENCL_MFAMG_H
#define LIS_OPENCL_MFAMG_H

/* Exact host-side binary16 decoding, no FP16 device extension required. */
static inline double lis_opencl_half_value(uint16_t h)
{
    unsigned exp=(h>>10)&31u,m=h&1023u;
    double v;
    if(exp==31u) return m?NAN:((h&0x8000u)?-INFINITY:INFINITY);
    v=exp?ldexp((double)(1024u+m),(int)exp-25):ldexp((double)m,-24);
    return (h&0x8000u)?-v:v;
}

/* Build P and its transpose by counting and stable scatter; each coarse
 * row retains native fine-row order, with no atomics on GPU. */
static inline int lis_opencl_amg_transfer_setup(lis_opencl_state *s,
    lis_opencl_amg_level *l,const lis_opencl_mfamg_level_view *a)
{
    int i,j,k,ag,rank,base,nnz,ok=0,rank_one=1;
    int *pp=NULL,*pc=NULL,*rp=NULL,*ri=NULL,*next=NULL;
    double *rv=NULL;
    uint16_t *rh=NULL;
    size_t ds=a->diagonal_half?sizeof(uint16_t):sizeof(double);
    size_t ps=a->prolong_half?sizeof(uint16_t):sizeof(double);
    if(a->prolong_row_ptr) {
        if(a->aggregate_count<=0 || !a->aggregate_rank || !a->aggregate_offset ||
           a->aggregate_offset[a->aggregate_count]!=a->nc ||
           a->prolong_row_ptr[0]!=0) return 0;
        nnz=a->prolong_row_ptr[a->n];
    } else nnz=a->n;
    if(nnz<=0 || (size_t)nnz>(size_t)-1/sizeof(double) ||
       (size_t)nnz>(size_t)-1/sizeof(int)) return 0;
    pp=malloc(((size_t)a->n+1)*sizeof(int));pc=malloc((size_t)nnz*sizeof(int));
    rp=calloc((size_t)a->nc+1,sizeof(int));ri=malloc((size_t)nnz*sizeof(int));
    next=malloc((size_t)a->nc*sizeof(int));
    if(a->prolong_half) rh=malloc((size_t)nnz*sizeof(uint16_t));
    else rv=malloc((size_t)nnz*sizeof(double));
    if(!pp || !pc || !rp || !ri || !next || (!rh && !rv)) goto done;
    for(i=0;i<a->n;++i) {
        ag=a->aggregate[i];
        if(a->prolong_row_ptr) {
            if(ag<0 || ag>=a->aggregate_count) goto done;
            rank=a->aggregate_rank[ag];base=a->aggregate_offset[ag];
            pp[i]=a->prolong_row_ptr[i];
            if(rank<0 || base<0 || base>a->nc || rank>a->nc-base ||
               pp[i]<0 || pp[i]>nnz || rank>nnz-pp[i] ||
               a->prolong_row_ptr[i+1]!=pp[i]+rank) goto done;
        } else {
            if(ag<0 || ag>=a->nc) goto done;
            rank=1;base=ag;pp[i]=i;
        }
        if(rank!=1) rank_one=0;
        double diag=a->diagonal_half?lis_opencl_half_value(a->diagonal_half[i]):a->diagonal[i];
        if(!isfinite(diag) || diag==0) goto done;
        for(j=0;j<rank;++j) {
            k=pp[i]+j;pc[k]=base+j;
            double pv=a->prolong_half?lis_opencl_half_value(a->prolong_half[k]):a->prolong[k];
            if(!isfinite(pv)) goto done;
            ++rp[pc[k]+1];
        }
    }
    pp[a->n]=nnz;
    for(i=0;i<a->nc;++i) { rp[i+1]+=rp[i];next[i]=rp[i]; }
    for(i=0;i<a->n;++i) for(j=pp[i];j<pp[i+1];++j) {
        k=next[pc[j]]++;ri[k]=i;
        if(rh) rh[k]=a->prolong_half[j]; else rv[k]=a->prolong[j];
    }
    l->restrict_rank_one=rank_one;
    l->diag_packed=!!a->diagonal_half;l->prolong_packed=!!a->prolong_half;
    if((size_t)nnz>((size_t)-1-(size_t)a->n*ds)/(2*ps)) goto done;
    l->coeff_bytes=(size_t)a->n*ds+2*(size_t)nnz*ps;
    l->diag=lis_opencl_const_buffer(s,(size_t)a->n*ds,a->diagonal_half?(const void *)a->diagonal_half:(const void *)a->diagonal);
    l->prolong_ptr=lis_opencl_const_buffer(s,((size_t)a->n+1)*sizeof(int),pp);
    l->prolong_cols=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(int),pc);
    l->prolong=lis_opencl_const_buffer(s,(size_t)nnz*ps,a->prolong_half?(const void *)a->prolong_half:(const void *)a->prolong);
    l->restrict_ptr=lis_opencl_const_buffer(s,((size_t)a->nc+1)*sizeof(int),rp);
    l->restrict_rows=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(int),ri);
    l->restrict_val=lis_opencl_const_buffer(s,(size_t)nnz*ps,rh?(const void *)rh:(const void *)rv);
    ok=l->diag && l->prolong_ptr && l->prolong_cols && l->prolong &&
        l->restrict_ptr && l->restrict_rows && l->restrict_val;
done:
    free(pp);free(pc);free(rp);free(ri);free(next);free(rv);free(rh);
    return ok;
}

/* Validate native block factors before upload, including pivot bounds and
 * nonzero finite U diagonals. Invalid numerical blocks are intentionally
 * solved with the native scalar fallback; unused factor slots need not be finite. */
static inline int lis_opencl_amg_block_setup(lis_opencl_state *s,
    lis_opencl_amg_level *l,const lis_opencl_mfamg_level_view *a)
{
    size_t bs=(size_t)a->block_size,nb,entries,sz,base;
    int block,width,i,j;
    if(!bs) return a->block_count==0;
    if(bs<2 || bs>16 || a->block_count!=1+(a->n-1)/a->block_size ||
       !a->block_pivots || !a->block_valid || (!a->block_lu && !a->block_lu_half)) return 0;
    nb=(size_t)a->block_count;
    sz=a->block_lu_half?sizeof(uint16_t):sizeof(double);
    if(nb>(size_t)-1/bs/bs/sizeof(double) || nb>(size_t)-1/bs/sizeof(int)) return 0;
    entries=nb*bs*bs;
    if(entries>((size_t)-1-l->coeff_bytes)/sz) return 0;
    for(block=0;block<a->block_count;++block) {
        width=a->n-block*a->block_size;
        if(width>a->block_size) width=a->block_size;
        if(!a->block_valid[block]) continue;
        base=(size_t)block*bs*bs;
        for(i=0;i<width;++i) {
            int p=a->block_pivots[(size_t)block*bs+i];
            if(p<0 || p>=width) return 0;
            for(j=0;j<width;++j) {
                size_t k=base+(size_t)i*bs+j;
                double v=a->block_lu_half?lis_opencl_half_value(a->block_lu_half[k]):a->block_lu[k];
                if(!isfinite(v) || (i==j && v==0)) return 0;
            }
        }
    }
    l->block_size=a->block_size;l->block_count=a->block_count;
    l->block_packed=!!a->block_lu_half;
    l->coeff_bytes+=entries*sz;
    l->block_lu=lis_opencl_const_buffer(s,entries*sz,a->block_lu_half?(const void *)a->block_lu_half:(const void *)a->block_lu);
    l->block_pivots=lis_opencl_const_buffer(s,nb*bs*sizeof(int),a->block_pivots);
    l->block_valid=lis_opencl_const_buffer(s,nb*sizeof(int),a->block_valid);
    return l->block_lu && l->block_pivots && l->block_valid;
}

/* Prefer device LU when native factors are valid and nonsingular.
 * A zero U diagonal is the native trigger for rank-revealing CPU solve;
 * never reinterpret it as an ordinary triangular solve. */
static inline int lis_opencl_amg_coarse_setup(lis_opencl_state *s,
    const lis_opencl_mfamg_view *v,int n)
{
    lis_opencl_amg *p=&s->amg;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    int i,j,nonsingular=1;
    cl_int err,zero=0;
    if(n<=0 || n>64) return 0;
    if(policy && strcmp(policy,"auto") && strcmp(policy,"cpu") && strcmp(policy,"gpu"))
        return 0;
    if(!v->coarse_lu || !v->coarse_pivots) nonsingular=0;
    else for(i=0;i<n;++i) {
        if(v->coarse_pivots[i]<0 || v->coarse_pivots[i]>=n) return 0;
        for(j=0;j<n;++j) {
            double a=v->coarse_lu[i*n+j];
            if(!isfinite(a)) return 0;
            if(i==j && a==0) nonsingular=0;
        }
    }
    if(nonsingular && (!policy || strcmp(policy,"cpu"))) {
        p->coarse_lu=lis_opencl_const_buffer(s,(size_t)n*n*sizeof(double),v->coarse_lu);
        p->coarse_pivots=lis_opencl_const_buffer(s,(size_t)n*sizeof(int),v->coarse_pivots);
        p->coarse_failed=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                                             sizeof(zero),&zero,&err);
        if(err!=CL_SUCCESS || !p->coarse_failed || !p->coarse_lu || !p->coarse_pivots) return 0;
        p->coarse_kernel=s->cl.clCreateKernel(s->program,"lis_amg_coarse_lu",&err);
        return err==CL_SUCCESS && p->coarse_kernel;
    }
    if(policy && !strcmp(policy,"gpu")) return 0;
    if(!p->coarse || !p->context) return 0;
    p->coarse_rhs=malloc((size_t)n*sizeof(double));
    p->coarse_x=malloc((size_t)n*sizeof(double));
    return p->coarse_rhs && p->coarse_x;
}

/* Called only at final Krylov certification, not per V-cycle. */
/* Every recorded kernel depends on the previous sync point. For direct
 * submissions the existing in-order queue provides the same ordering. */
static inline cl_int lis_opencl_amg_enqueue(lis_opencl_state *s,cl_kernel k,
                                           const size_t *global,const size_t *local)
{
    lis_opencl_amg *p=&s->amg;
    lis_cl_sync_point next;
    cl_int err;
    if(!p->cmd_recording)
        return s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,global,local,0,NULL,NULL);
    err=p->cmd_api.ndrange(p->cmd,NULL,NULL,k,1,NULL,global,local,
                           p->cmd_has_sync?1:0,p->cmd_has_sync?&p->cmd_last:NULL,&next,NULL);
    if(err==CL_SUCCESS) {
        p->cmd_last=next;p->cmd_has_sync=1;++p->cmd_kernels;
    }
    return err;
}

/* Return 1 when no replay is pending, 2 when pending, 0 on event error.
 * Never submit the same non-simultaneous command buffer while pending. */
static inline int lis_opencl_amg_event(lis_opencl_state *s,int wait)
{
    return lis_cl_command_event(&s->cl,&s->amg.cmd_event,wait);
}

static inline int lis_opencl_amg_coarse_ok(lis_opencl_state *s)
{
    cl_int failed=0;
    if(lis_opencl_amg_event(s,1)!=1) return 0;
    if(!s->amg.coarse_kernel) return 1;
    return s->cl.clEnqueueReadBuffer(s->queue,s->amg.coarse_failed,CL_TRUE,0,
                                    sizeof(failed),&failed,0,NULL,NULL)==CL_SUCCESS && !failed;
}

static inline int lis_opencl_amg_coarse_apply(lis_opencl_state *s,lis_opencl_amg_level *l)
{
    lis_opencl_amg *p=&s->amg;
    cl_int n=l->n;
    size_t one=1,bytes=(size_t)n*sizeof(double);
    int j;
    if(p->coarse_kernel) {
        cl_kernel k=p->coarse_kernel;
        if(s->cl.clSetKernelArg(k,0,sizeof(n),&n)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(p->coarse_lu),&p->coarse_lu)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(p->coarse_pivots),&p->coarse_pivots)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(l->rhs),&l->rhs)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(l->x),&l->x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(p->coarse_failed),&p->coarse_failed)!=CL_SUCCESS ||
           lis_opencl_amg_enqueue(s,k,&one,&one)!=CL_SUCCESS)
            return 0;
        ++p->coarse_gpu_calls;
        return 1;
    }
    if(!p->coarse || !p->coarse_rhs || !p->coarse_x ||
       s->cl.clEnqueueReadBuffer(s->queue,l->rhs,CL_TRUE,0,bytes,p->coarse_rhs,
                                 0,NULL,NULL)!=CL_SUCCESS ||
       !p->coarse(p->context,p->coarse_rhs,p->coarse_x)) return 0;
    for(j=0;j<n;++j) if(!isfinite(p->coarse_x[j])) return 0;
    if(s->cl.clEnqueueWriteBuffer(s->queue,l->x,CL_TRUE,0,bytes,p->coarse_x,
                                  0,NULL,NULL)!=CL_SUCCESS) return 0;
    ++p->coarse_cpu_calls;
    return 1;
}

/* Upload native Star/Schur factors, preserving the original row ordering.
 * The terminal is accepted only with a nonsingular small Schur core. */
static inline int lis_opencl_star_setup(lis_opencl_state *s,
    const lis_opencl_mfamg_view *v,int n)
{
    lis_opencl_amg *p=&s->amg;
    int c=v->star_core,l=v->star_leaves,i,j,ok=0;
    int *seen=NULL;
    size_t cl;
    cl_int err;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    if(policy && strcmp(policy,"auto") && strcmp(policy,"gpu")) return 0;
    if(c<=0 || c>64 || l<=0 || n>8192 || c>=n || l!=n-c ||
       !v->star_core_rows || !v->star_leaf_rows || !v->star_partner ||
       !v->star_d_inv || !v->star_d_cross || !v->star_f || !v->star_g ||
       !v->coarse_lu || !v->coarse_pivots) return 0;
    cl=(size_t)c*l;
    for(i=0;i<c;++i) if(v->coarse_lu[i*c+i]==0) return 0;
    seen=calloc((size_t)n,sizeof(int));
    if(!seen) return 0;
    for(i=0;i<c;++i) {
        j=v->star_core_rows[i];
        if(j<0 || j>=n || seen[j]++) goto done;
    }
    for(i=0;i<l;++i) {
        j=v->star_leaf_rows[i];
        if(j<0 || j>=n || seen[j]++) goto done;
        j=v->star_partner[i];
        if(j< -1 || j>=l || j==i || (j>=0 && v->star_partner[j]!=i) ||
           !isfinite(v->star_d_inv[i]) || !isfinite(v->star_d_cross[i])) goto done;
    }
    for(size_t k=0;k<cl;++k)
        if(!isfinite(v->star_f[k]) || !isfinite(v->star_g[k])) goto done;
    if(!lis_opencl_amg_coarse_setup(s,v,c) || !p->coarse_kernel) goto done;
#define STAR_UPLOAD(field,src,count,type) do { \
    p->field=lis_opencl_const_buffer(s,(size_t)(count)*sizeof(type),v->src); \
    if(!p->field) goto done; \
} while(0)
    STAR_UPLOAD(star_core_rows,star_core_rows,c,int);
    STAR_UPLOAD(star_leaf_rows,star_leaf_rows,l,int);
    STAR_UPLOAD(star_partner,star_partner,l,int);
    STAR_UPLOAD(star_di,star_d_inv,l,double);
    STAR_UPLOAD(star_dc,star_d_cross,l,double);
    STAR_UPLOAD(star_f,star_f,cl,double);
    STAR_UPLOAD(star_g,star_g,cl,double);
#undef STAR_UPLOAD
#define STAR_ALLOC(field,count) do { \
    p->field=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)(count)*sizeof(double),NULL,&err); \
    if(err!=CL_SUCCESS || !p->field) goto done; \
} while(0)
    STAR_ALLOC(star_work,l);STAR_ALLOC(star_rhs,c);STAR_ALLOC(star_sol,c);
#undef STAR_ALLOC
#define STAR_KERNEL(field,name) do { \
    p->field=s->cl.clCreateKernel(s->program,name,&err); \
    if(err!=CL_SUCCESS || !p->field) goto done; \
} while(0)
    STAR_KERNEL(star_leaf,"lis_star_leaf");
    STAR_KERNEL(star_core_rhs,"lis_star_core_rhs");
    STAR_KERNEL(star_leaf_rhs,"lis_star_leaf_rhs");
    STAR_KERNEL(star_scatter,"lis_star_scatter");
    STAR_KERNEL(star_check,"lis_star_check");
#undef STAR_KERNEL
    p->star_core=c;p->star_leaves=l;ok=1;
done:
    free(seen);return ok;
}

static inline int lis_opencl_star_apply(lis_opencl_state *s,lis_opencl_amg_level *a)
{
    lis_opencl_amg *p=&s->amg;
    cl_int c=p->star_core,l=p->star_leaves,n=a->n,inv=0;
    size_t global;
    cl_kernel k;
    /* Distinct valid dummy input in the first leaf pass. */
    cl_mem dummy=p->star_rhs,out=p->star_work;
    lis_opencl_amg_level core={0};
#define ARG(i,v) (s->cl.clSetKernelArg(k,i,sizeof(v),&(v))==CL_SUCCESS)
#define RUN(count) (global=(size_t)(count),lis_opencl_amg_enqueue(s,k,&global,NULL)==CL_SUCCESS)
    k=p->star_leaf;
    if(!ARG(0,l)||!ARG(1,inv)||!ARG(2,p->star_leaf_rows)||!ARG(3,p->star_partner)||
       !ARG(4,p->star_di)||!ARG(5,p->star_dc)||!ARG(6,a->rhs)||!ARG(7,dummy)||
       !ARG(8,out)||!RUN(l)) return 0;
    k=p->star_core_rhs;
    if(!ARG(0,c)||!ARG(1,l)||!ARG(2,p->star_core_rows)||!ARG(3,p->star_f)||
       !ARG(4,a->rhs)||!ARG(5,p->star_work)||!ARG(6,p->star_rhs)||!RUN(c)) return 0;
    core.n=c;core.rhs=p->star_rhs;core.x=p->star_sol;
    if(!lis_opencl_amg_coarse_apply(s,&core)) return 0;
    k=p->star_leaf_rhs;
    if(!ARG(0,l)||!ARG(1,c)||!ARG(2,p->star_leaf_rows)||!ARG(3,p->star_g)||
       !ARG(4,a->rhs)||!ARG(5,p->star_sol)||!ARG(6,p->star_work)||!RUN(l)) return 0;
    inv=1;k=p->star_leaf;
    if(!ARG(1,inv)||!ARG(7,p->star_work)||!ARG(8,a->x)||!RUN(l)) return 0;
    k=p->star_scatter;
    if(!ARG(0,c)||!ARG(1,p->star_core_rows)||!ARG(2,p->star_sol)||!ARG(3,a->x)||!RUN(c)) return 0;
    k=p->star_check;
    if(!ARG(0,n)||!ARG(1,a->ptr)||!ARG(2,a->idx)||!ARG(3,a->val)||
       !ARG(4,a->rhs)||!ARG(5,a->x)||!ARG(6,p->coarse_failed)||!RUN(n)) return 0;
#undef ARG
#undef RUN
    ++p->star_calls;return 1;
}

/* 0: scalar CSR, 1: SELL. Unset follows the resident SpMV, except that the
 * opt-in fused level kernels read CSR and keep it. */
static inline int lis_opencl_amg_sell_policy(const lis_opencl_state *s)
{
    const char *mode=getenv("LIS_OPENCL_MFAMG_SPMV");
    if(mode && *mode) {
        if(!strcmp(mode,"sell")) return 1;
        if(strcmp(mode,"scalar") && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: invalid MFAMG_SPMV; using scalar\n");
        return 0;
    }
    return s->spmv_policy==4 && !s->amg.smooth_fused && !s->amg.restrict_fused;
}

/* binary32 copy of level coefficients; 0 when the range does not fit. Entries
 * that vanish in binary32 are at least 1e-8 below the largest one. */
static inline int lis_opencl_amg_narrow(const double *v,float *f,int n)
{
    double top=0.;
    int i;
    for(i=0;i<n;++i) if(fabs(v[i])>top) top=fabs(v[i]);
    if(!(top>1e-30 && top<1e30)) return 0;
    for(i=0;i<n;++i) f[i]=(float)v[i];
    return 1;
}

/* SELL mirror of one level. 0 keeps scalar CSR: the layout did not fit, or
 * the device refused it. */
static inline int lis_opencl_amg_sell_setup(lis_opencl_state *s,
    lis_opencl_amg_level *l,const lis_opencl_mfamg_level_view *a,int fp32)
{
    lis_sell m={0};
    int *rows=NULL,i,ok=0,c=s->sell_c?s->sell_c:32,sigma=s->sell_sigma?s->sell_sigma:256;
    float *narrow=NULL;
    cl_int err;
    if(!lis_opencl_sell_kernel_prepare(s) ||
       !lis_sell_pack_bounded(&m,a->n,a->nnz,a->ptr,a->idx,a->val,c,sigma,lis_opencl_sell_limit(s)))
        return 0;
    rows=malloc((size_t)a->n*2*sizeof(int));
    if(!rows) goto done;
    for(i=0;i<a->n;++i) {
        rows[2*i]=m.row[i];
        rows[2*i+1]=a->ptr[m.row[i]+1]-a->ptr[m.row[i]];
    }
    if(fp32) {
        if(!s->amg.sell_fp32) {
            s->amg.sell_fp32=lis_opencl_optional_kernel(s,"lis_sell_spmv_fp32",&err);
            if(err!=CL_SUCCESS || !s->amg.sell_fp32) goto done;
            s->amg.sell_fp32_local=lis_opencl_local_width(s,s->amg.sell_fp32,128,1);
        }
        narrow=malloc((size_t)m.slots*sizeof(float));
        if(!narrow) goto done;
        if(lis_opencl_amg_narrow(m.value,narrow,m.slots)) l->sell_fp32=1;
    }
    l->sell[0]=lis_opencl_const_buffer(s,((size_t)m.nslices+1)*sizeof(int),m.offset);
    l->sell[1]=lis_opencl_const_buffer(s,(size_t)a->n*2*sizeof(int),rows);
    l->sell[2]=lis_opencl_const_buffer(s,(size_t)m.slots*sizeof(int),m.col);
    l->sell[3]=l->sell_fp32?lis_opencl_const_buffer(s,(size_t)m.slots*sizeof(float),narrow):
                            lis_opencl_const_buffer(s,(size_t)m.slots*sizeof(double),m.value);
    ok=l->sell[0] && l->sell[1] && l->sell[2] && l->sell[3];
    if(ok) l->sell_c=c;
done:
    if(!ok) {
        for(i=0;i<4;++i) {
            if(l->sell[i]) s->cl.clReleaseMemObject(l->sell[i]);
            l->sell[i]=NULL;
        }
        l->sell_fp32=0;
    }
    free(rows);free(narrow);lis_sell_free(&m);
    return ok;
}

#include "lis_opencl_mfamg_sa.h"

static inline int lis_opencl_amg_setup(lis_opencl_state *s,
                                      const lis_opencl_mfamg_view *v)
{
    lis_opencl_amg *p=&s->amg;
    cl_int err;
    int i,k,ok=0,terminal,sell,fp32,nsell=0,nfp32=0;
    size_t bytes;
    const char *storage=getenv("LIS_OPENCL_MFAMG_STORAGE");
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    if(v && v->sa) {
        if(p->ready || !lis_opencl_state_init(s)) return 0;
        if(!lis_opencl_sa_setup(s,v->sa,v->sa_is_operator)) { lis_opencl_amg_destroy(s);return 0; }
        p->sa_outer=v->sa_is_operator && p->sa_levels>1 &&
            (!p->sa_level[0].A.fp32 || p->sa_level[0].wide);
        p->ready=1;
        return 1;
    }
    if(!v || v->nlevels<1 || v->nlevels>LIS_OPENCL_MFAMG_MAX_LEVELS ||
       v->smooth_steps<1 || v->smooth_steps>3 || p->ready ||
       v->sparse_passes<0 || v->sparse_passes>32 ||
       (v->sparse_passes && v->star_core) ||
       (policy && strcmp(policy,"auto") && strcmp(policy,"gpu") && strcmp(policy,"cpu")) ||
       ((v->sparse_passes || v->star_core) && policy && !strcmp(policy,"cpu")) ||
       !lis_opencl_state_init(s)) return 0;
    p->nlevels=v->nlevels; p->smooth_steps=v->smooth_steps;p->sparse_passes=v->sparse_passes;
    {
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        p->cmd_policy=cmd && (!strcmp(cmd,"1") || !strcmp(cmd,"auto"));
    }
    p->coarse=v->coarse; p->context=v->context;
    p->smooth=s->cl.clCreateKernel(s->program,"lis_amg_smooth",&err);
    if(err!=CL_SUCCESS || !p->smooth) goto done;
    {
        const char *fusion=getenv("LIS_OPENCL_MFAMG_FUSED_SMOOTH");
        if(fusion && !strcmp(fusion,"1") && !p->cmd_policy) {
            p->smooth_fused=lis_opencl_optional_kernel(s,"lis_amg_smooth_spmv",&err);
            if(err!=CL_SUCCESS || !p->smooth_fused) {
                if(p->smooth_fused) s->cl.clReleaseKernel(p->smooth_fused);
                p->smooth_fused=NULL;
            }
        }
    }
    p->restrict_kernel=s->cl.clCreateKernel(s->program,"lis_amg_restrict",&err);
    if(err!=CL_SUCCESS || !p->restrict_kernel) goto done;
    {
        const char *fusion=getenv("LIS_OPENCL_MFAMG_FUSED_RESTRICT");
        if(fusion && !strcmp(fusion,"1")) {
            p->restrict_fused=lis_opencl_optional_kernel(s,"lis_amg_restrict_spmv",&err);
            if(err!=CL_SUCCESS || !p->restrict_fused) {
                if(p->restrict_fused) s->cl.clReleaseKernel(p->restrict_fused);
                p->restrict_fused=NULL; /* keep the original two kernels */
            }
        }
    }
    p->prolong=s->cl.clCreateKernel(s->program,"lis_amg_prolong",&err);
    if(err!=CL_SUCCESS || !p->prolong) goto done;
    sell=lis_opencl_amg_sell_policy(s);
    fp32=storage && !strcmp(storage,"fp32");
    for(k=0;k<v->nlevels;++k) {
        const lis_opencl_mfamg_level_view *a=&v->level[k];
        lis_opencl_amg_level *l=&p->level[k];
        if(a->n<=0 || a->n==INT_MAX ||
           (size_t)a->n> (size_t)-1/sizeof(double) ||
           (size_t)a->n>= (size_t)-1/sizeof(int)) goto done;
        l->n=a->n; bytes=(size_t)a->n*sizeof(double);
        if(k>0) {
            l->rhs=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !l->rhs) goto done;
            l->x=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !l->x) goto done;
        }
        terminal=k==v->nlevels-1;
        if(terminal && !v->sparse_passes && !v->star_core) {
            if(!lis_opencl_amg_coarse_setup(s,v,a->n)) goto done;
            break;
        }
        if((!terminal && (a->nc<=0 || a->nc>=a->n || a->nc!=v->level[k+1].n)) ||
           a->nnz<=0 || (size_t)a->nnz>(size_t)-1/sizeof(double) ||
           (size_t)a->nnz>(size_t)-1/sizeof(int) ||
           !a->ptr || !a->idx || !a->val ||
           ((!terminal || !v->star_core) && ((!a->diagonal && !a->diagonal_half) || !isfinite(a->omega))) ||
           (!terminal && (!a->aggregate || (!a->prolong && !a->prolong_half))) || a->ptr[0]!=0 ||
           a->ptr[a->n]!=a->nnz) goto done;
        l->nc=a->nc;l->omega=a->omega;
        for(i=0;i<a->n;++i)
            if(a->ptr[i]<0 || a->ptr[i]>a->ptr[i+1] || a->ptr[i+1]>a->nnz) goto done;
        for(i=0;i<a->nnz;++i)
            if(a->idx[i]<0 || a->idx[i]>=a->n || !isfinite(a->val[i])) goto done;
        if(sell && !(terminal && v->star_core) && lis_opencl_amg_sell_setup(s,l,a,fp32)) {
            ++nsell;nfp32+=l->sell_fp32;
        }
        if(!l->sell_c || p->smooth_fused || p->restrict_fused) {
            l->ptr=lis_opencl_const_buffer(s,((size_t)a->n+1)*sizeof(int),a->ptr);
            l->idx=lis_opencl_const_buffer(s,(size_t)a->nnz*sizeof(int),a->idx);
            l->val=lis_opencl_const_buffer(s,(size_t)a->nnz*sizeof(double),a->val);
            if(!l->ptr || !l->idx || !l->val) goto done;
        }
        if(terminal && v->star_core) {
            if(!lis_opencl_star_setup(s,v,a->n)) goto done;
            break;
        }
        if(terminal) {
            size_t ds=a->diagonal_half?sizeof(uint16_t):sizeof(double);
            for(i=0;i<a->n;++i) {
                double d=a->diagonal_half?lis_opencl_half_value(a->diagonal_half[i]):a->diagonal[i];
                if(!isfinite(d) || d==0) goto done;
            }
            l->diag_packed=!!a->diagonal_half;l->coeff_bytes=(size_t)a->n*ds;
            l->diag=lis_opencl_const_buffer(s,l->coeff_bytes,a->diagonal_half?(const void *)a->diagonal_half:(const void *)a->diagonal);
            if(!l->diag) goto done;
        } else if(!lis_opencl_amg_transfer_setup(s,l,a)) goto done;
        if(!lis_opencl_amg_block_setup(s,l,a)) goto done;
        if(l->block_size && !p->block) {
            p->block=s->cl.clCreateKernel(s->program,"lis_amg_block",&err);
            if(err!=CL_SUCCESS || !p->block) goto done;
        }
        l->ax=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !l->ax) goto done;
    }
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: MFAMG levels=%d SELL=%d (binary32 coefficients: %d)\n",p->nlevels,nsell,nfp32);
    p->ready=1;ok=1;
done:
    if(!ok) lis_opencl_amg_destroy(s);
    return ok;
}

static inline int lis_opencl_amg_spmv(lis_opencl_state *s,
                                     lis_opencl_amg_level *l,cl_mem x)
{
    cl_kernel k=s->kernel;
    cl_int n=l->n;
    size_t global=(size_t)n;
    if(l->sell_c) {
        size_t local=l->sell_fp32?s->amg.sell_fp32_local:s->sell_local;
        cl_int c=l->sell_c;
        int i;
        k=l->sell_fp32?s->amg.sell_fp32:s->sell_kernel;
        if(local) global=((global+local-1)/local)*local;
        if(s->cl.clSetKernelArg(k,0,sizeof(n),&n)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(c),&c)!=CL_SUCCESS) return 0;
        for(i=0;i<4;++i)
            if(s->cl.clSetKernelArg(k,(cl_uint)i+2,sizeof(cl_mem),&l->sell[i])!=CL_SUCCESS) return 0;
        if(s->cl.clSetKernelArg(k,6,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,7,sizeof(l->ax),&l->ax)!=CL_SUCCESS ||
           lis_opencl_amg_enqueue(s,k,&global,local?&local:NULL)!=CL_SUCCESS) return 0;
        ++s->amg.sell_calls;
        return 1;
    }
    return s->cl.clSetKernelArg(k,0,sizeof(n),&n)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(l->ptr),&l->ptr)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(l->idx),&l->idx)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(l->val),&l->val)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,4,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,5,sizeof(l->ax),&l->ax)==CL_SUCCESS &&
        lis_opencl_amg_enqueue(s,k,&global,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_amg_smooth(lis_opencl_state *s,
    lis_opencl_amg_level *l,cl_mem b,cl_mem x,int initial)
{
    cl_kernel k=s->amg.smooth;
    cl_int n=l->n,zero=initial,dp=l->diag_packed,lp=l->block_packed,bs=l->block_size;
    cl_double omega=l->omega;
    size_t global=(size_t)n;
    if(!initial && !lis_opencl_amg_spmv(s,l,x)) return 0;
    if(bs) {
        k=s->amg.block;global=(size_t)l->block_count;
        return s->cl.clSetKernelArg(k,0,sizeof(n),&n)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,1,sizeof(bs),&bs)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,2,sizeof(zero),&zero)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,3,sizeof(omega),&omega)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,4,sizeof(l->diag),&l->diag)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,5,sizeof(b),&b)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,6,sizeof(l->ax),&l->ax)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,7,sizeof(x),&x)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,8,sizeof(l->block_lu),&l->block_lu)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,9,sizeof(l->block_pivots),&l->block_pivots)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,10,sizeof(l->block_valid),&l->block_valid)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,11,sizeof(dp),&dp)==CL_SUCCESS &&
            s->cl.clSetKernelArg(k,12,sizeof(lp),&lp)==CL_SUCCESS &&
            lis_opencl_amg_enqueue(s,k,&global,NULL)==CL_SUCCESS;
    }
    return s->cl.clSetKernelArg(k,0,sizeof(n),&n)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(zero),&zero)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(omega),&omega)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(l->diag),&l->diag)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,4,sizeof(b),&b)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,5,sizeof(l->ax),&l->ax)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,6,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,7,sizeof(dp),&dp)==CL_SUCCESS &&
        lis_opencl_amg_enqueue(s,k,&global,NULL)==CL_SUCCESS;
}

/* Reuse the existing Ax scratch as the alternate iterate. For an owned
 * level, publish the new buffer identities only after all dispatches succeed.
 * For the caller-owned root, use pairs so its output identity never changes.
 * A command-buffer plan requires stable buffer identities; exclude it entirely. */
static inline int lis_opencl_amg_smooth_many(lis_opencl_state *s,
    lis_opencl_amg_level *l,cl_mem b,cl_mem x,int steps,int initial,int movable)
{
    lis_opencl_amg *p=&s->amg;
    cl_kernel k=p->smooth_fused;
    cl_mem cur=x,tmp=l->ax,swap;
    cl_int n=l->n,packed=l->diag_packed;
    cl_double omega=l->omega;
    size_t global=(size_t)n;
    int j;
    if(!k || l->block_size || p->cmd_policy || p->cmd_recording ||
       !tmp || tmp==x || tmp==b || b==x || (movable && l->x!=x)) {
        for(j=0;j<steps;++j)
            if(!lis_opencl_amg_smooth(s,l,b,x,initial && j==0)) return 0;
        return 1;
    }
    if(steps>0 && initial) {
        if(!lis_opencl_amg_smooth(s,l,b,x,1)) return 0;
        --steps;
    }
    if(!movable && (steps&1)) {
        if(!lis_opencl_amg_smooth(s,l,b,x,0)) return 0;
        --steps;
    }
    for(j=0;j<steps;++j) {
        if(s->cl.clSetKernelArg(k,0,sizeof(n),&n)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(omega),&omega)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(l->ptr),&l->ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(l->idx),&l->idx)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(l->val),&l->val)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(l->diag),&l->diag)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,6,sizeof(b),&b)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,7,sizeof(cur),&cur)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,8,sizeof(tmp),&tmp)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,9,sizeof(packed),&packed)!=CL_SUCCESS ||
           lis_opencl_amg_enqueue(s,k,&global,NULL)!=CL_SUCCESS) return 0;
        ++p->smooth_fused_calls;
        swap=cur;cur=tmp;tmp=swap;
    }
    if(movable) { l->x=cur;l->ax=tmp; }
    return 1;
}

/* Keep the command-buffer recording path unchanged. Direct dispatch can
 * fuse rank-one restriction without an intermediate Ax or duplicated rows. */
static inline int lis_opencl_amg_restrict_apply(lis_opencl_state *s,
    lis_opencl_amg_level *l,cl_mem b,cl_mem x,cl_mem bc)
{
    lis_opencl_amg *p=&s->amg;
    cl_kernel k=p->restrict_kernel;
    cl_int rows=l->nc,packed=l->prolong_packed;
    size_t global=(size_t)rows;
    if(p->restrict_fused && l->restrict_rank_one && !p->cmd_recording) {
        k=p->restrict_fused;
        if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(l->restrict_ptr),&l->restrict_ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(l->restrict_rows),&l->restrict_rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(l->restrict_val),&l->restrict_val)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(l->ptr),&l->ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(l->idx),&l->idx)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,6,sizeof(l->val),&l->val)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,7,sizeof(b),&b)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,8,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,9,sizeof(bc),&bc)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,10,sizeof(packed),&packed)!=CL_SUCCESS ||
           lis_opencl_amg_enqueue(s,k,&global,NULL)!=CL_SUCCESS) return 0;
        ++p->restrict_fused_calls;
        return 1;
    }
    if(!lis_opencl_amg_spmv(s,l,x) ||
       s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(l->restrict_ptr),&l->restrict_ptr)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,2,sizeof(l->restrict_rows),&l->restrict_rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,3,sizeof(l->restrict_val),&l->restrict_val)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,4,sizeof(b),&b)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,5,sizeof(l->ax),&l->ax)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,sizeof(bc),&bc)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,7,sizeof(packed),&packed)!=CL_SUCCESS ||
       lis_opencl_amg_enqueue(s,k,&global,NULL)!=CL_SUCCESS) return 0;
    if(!p->cmd_recording) ++p->restrict_direct_calls;
    return 1;
}

static inline int lis_opencl_amg_apply_direct(lis_opencl_state *s,int n,cl_mem input,cl_mem output)
{
    lis_opencl_amg *p=&s->amg;
    lis_opencl_amg_level *l,*next,terminal;
    cl_mem b,x;
    cl_kernel k;
    cl_int rows,packed;
    size_t global;
    int i;
    if(!p->ready || p->level[0].n!=n || !input || !output || input==output) return 0;
    for(i=0;i<p->nlevels-1;++i) {
        l=&p->level[i];next=&p->level[i+1];
        b=i?l->rhs:input;x=i?l->x:output;
        if(!lis_opencl_amg_smooth_many(s,l,b,x,p->smooth_steps,1,i>0)) return 0;
        if(!lis_opencl_amg_restrict_apply(s,l,b,i?l->x:x,next->rhs)) return 0;
    }
    l=&p->level[p->nlevels-1];
    if(p->nlevels==1) {
        terminal=*l;terminal.rhs=input;terminal.x=output;l=&terminal;
    }
    if(p->star_core) {
        if(!lis_opencl_star_apply(s,l)) return 0;
    } else if(p->sparse_passes) {
        if(!lis_opencl_amg_smooth_many(s,l,l->rhs,l->x,p->sparse_passes,1,p->nlevels>1)) return 0;
        ++p->sparse_calls;
    } else if(!lis_opencl_amg_coarse_apply(s,l)) return 0;
    for(i=p->nlevels-2;i>=0;--i) {
        l=&p->level[i];next=&p->level[i+1];
        b=i?l->rhs:input;x=i?l->x:output;
        k=p->prolong;rows=l->n;global=(size_t)rows;packed=l->prolong_packed;
        if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(l->prolong_ptr),&l->prolong_ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(l->prolong_cols),&l->prolong_cols)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(l->prolong),&l->prolong)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(next->x),&next->x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,6,sizeof(packed),&packed)!=CL_SUCCESS ||
           lis_opencl_amg_enqueue(s,k,&global,NULL)!=CL_SUCCESS)
            return 0;
        if(!lis_opencl_amg_smooth_many(s,l,b,x,p->smooth_steps,0,i>0)) return 0;
    }
    return 1;
}
/* Record one complete device-only cycle with fixed root staging buffers.
 * A recording failure has not executed any kernel, so direct retry is safe.
 * No CPU terminal, mutable dispatch, or simultaneous-use extension needed. */
static inline int lis_opencl_amg_cmd_prepare(lis_opencl_state *s,int n)
{
    lis_opencl_amg *p=&s->amg;
    cl_int err;
    size_t bytes=(size_t)n*sizeof(double);
    size_t cg=p->coarse_gpu_calls,cc=p->coarse_cpu_calls,
           sp=p->sparse_calls,st=p->star_calls;
    int ok;
    if(p->cmd_checked) return p->cmd!=NULL;
    p->cmd_checked=1;
    if(!p->cmd_policy) return 0;
    if(!p->coarse_kernel && !p->sparse_passes) goto fail;
    if(s->api_version<300 || !lis_cl_command_load(&s->cl,s->device,&p->cmd_api)) goto fail;
    p->cmd_in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd_in) goto fail;
    p->cmd_out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd_out) goto fail;
    p->cmd=p->cmd_api.create(1,&s->queue,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd) goto fail;
    p->cmd_recording=1;p->cmd_has_sync=0;p->cmd_kernels=0;
    ok=lis_opencl_amg_apply_direct(s,n,p->cmd_in,p->cmd_out);
    p->cmd_recording=0;
    /* Recording is not execution. */
    p->coarse_gpu_calls=cg;p->coarse_cpu_calls=cc;
    p->sparse_calls=sp;p->star_calls=st;
    if(!ok || !p->cmd_kernels || p->cmd_api.finalize(p->cmd)!=CL_SUCCESS) goto fail;
    ++p->cmd_records;
    return 1;
fail:
    lis_opencl_amg_cmd_release(s);
    ++p->cmd_fallbacks;
    return 0;
}

static inline int lis_opencl_amg_apply(lis_opencl_state *s,int n,cl_mem input,cl_mem output)
{
    lis_opencl_amg *p=&s->amg;
    int event;
    if(p->ready && p->sa_levels && input && output && input!=output)
        return lis_opencl_sa_apply(s,n,input,output);
    if(!p->ready || p->level[0].n!=n || !input || !output || input==output) return 0;
    if(!lis_opencl_amg_cmd_prepare(s,n))
        return lis_opencl_amg_apply_direct(s,n,input,output);
    event=lis_opencl_amg_event(s,0);
    if(!event) return 0;
    if(event==2) {
        ++p->cmd_busy;
        return lis_opencl_amg_apply_direct(s,n,input,output);
    }
    if(!lis_opencl_vec_copy(s,n,input,p->cmd_in)) return 0;
    if(p->cmd_api.enqueue(0,NULL,p->cmd,0,NULL,&p->cmd_event)!=CL_SUCCESS) {
        /* No recorded command was submitted. The in-order input copy is
         * harmless; release the plan and use the original vectors. */
        lis_opencl_amg_cmd_release(s);
        ++p->cmd_fallbacks;
        return lis_opencl_amg_apply_direct(s,n,input,output);
    }
    if(!p->cmd_event) return 0;
    ++p->cmd_replays;
    if(p->star_core) { ++p->star_calls;++p->coarse_gpu_calls; }
    else if(p->sparse_passes) ++p->sparse_calls;
    else ++p->coarse_gpu_calls;
    return lis_opencl_vec_copy(s,n,p->cmd_out,output);
}
#endif
