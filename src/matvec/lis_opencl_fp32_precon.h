/* Conservative FP32 preconditioner baselines; no vendor libraries. */
#ifndef LIS_OPENCL_FP32_PRECON_H
#define LIS_OPENCL_FP32_PRECON_H
#include "lis_opencl_mfamg_view.h"

static inline cl_mem lis_fp32_buffer(lis_opencl_state *s,size_t bytes,const void *data)
{
    cl_int err;
    cl_mem m=s->cl.clCreateBuffer(s->context,data?(CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR):CL_MEM_READ_WRITE,bytes,(void *)data,&err);
    if(err!=CL_SUCCESS) { if(m) s->cl.clReleaseMemObject(m); return NULL; }
    return m;
}
static inline cl_mem lis_fp32_upload_double(lis_opencl_state *s,int n,const double *data)
{
    size_t bytes; float *a; cl_mem m=NULL;
    if(n<=0 || !lis_opencl_size_mul(n,sizeof(float),&bytes) || !(a=malloc(bytes))) return NULL;
    if(lis_opencl_fp32_convert(data,a,n)) m=lis_fp32_buffer(s,bytes,a);
    free(a);return m;
}
typedef struct {
    cl_mem ptr,idx,val,order,device_offset;
    int *offset,levels,nnz;
} lis_fp32_tri;
typedef struct {
    int n;
    const int *count[2]; int *const *index[2]; double *const *value[2];
    const float *packed[2]; const double *diagonal,*row_scale,*col_scale;
    const int *perm,*colperm;
    lis_fp32_tri tri[2]; cl_mem diag,in_map,out_map,in_scale,out_scale,work;
    cl_kernel level,map,batch;
    size_t batch_local;
} lis_opencl_fp32_ilu;
static inline void lis_fp32_ilu_drop(void *ctx,lis_opencl_fp32_state *owner)
{
    lis_opencl_fp32_ilu *p=ctx; lis_opencl_state *s=&owner->inner; int i;
    if(!p) return;
    if(s->queue) s->cl.clFinish(s->queue);
    for(i=0;i<2;++i) {
        lis_fp32_tri *t=&p->tri[i];
        if(t->ptr) s->cl.clReleaseMemObject(t->ptr);
        if(t->idx) s->cl.clReleaseMemObject(t->idx);
        if(t->val) s->cl.clReleaseMemObject(t->val);
        if(t->order) s->cl.clReleaseMemObject(t->order);
        if(t->device_offset)s->cl.clReleaseMemObject(t->device_offset);
        free(t->offset);memset(t,0,sizeof(*t));
    }
    if(p->diag) s->cl.clReleaseMemObject(p->diag);
    if(p->in_map) s->cl.clReleaseMemObject(p->in_map);
    if(p->out_map) s->cl.clReleaseMemObject(p->out_map);
    if(p->in_scale) s->cl.clReleaseMemObject(p->in_scale);
    if(p->out_scale) s->cl.clReleaseMemObject(p->out_scale);
    if(p->work) s->cl.clReleaseMemObject(p->work);
    if(p->level) s->cl.clReleaseKernel(p->level);
    if(p->map) s->cl.clReleaseKernel(p->map);
    if(p->batch)s->cl.clReleaseKernel(p->batch);
    if(lis_opencl_verbose() && s->ilu_cooperative_launches)fprintf(stderr,"LIS OpenCL: FP32 ILU cooperative launches=%zu levels=%zu\n",s->ilu_cooperative_launches,s->ilu_batched_levels);
    p->diag=p->in_map=p->out_map=p->in_scale=p->out_scale=p->work=NULL;
    p->level=p->map=p->batch=NULL;p->batch_local=0;
}
static inline int lis_fp32_tri_setup(lis_opencl_state *s,lis_fp32_tri *t,int n,
    const int *count,int *const *index,double *const *value,const float *packed,int upper)
{
    int *ptr=NULL,*idx=NULL,*level=NULL,*order=NULL,*next=NULL;
    float *val=NULL; int i,j,k,col,nnz=0,maxlevel=0,ok=0; size_t ni,pi,ai,av;
    if(n<=0 || n==INT_MAX || !count || !index || (!packed && !value) ||
       !lis_opencl_size_mul(n,sizeof(int),&ni) || !lis_opencl_size_mul((uintmax_t)n+1,sizeof(int),&pi)) return 0;
    ptr=malloc(pi);level=malloc(ni);order=malloc(ni);next=calloc(n,sizeof(int));
    if(!ptr || !level || !order || !next) goto done;
    ptr[0]=0;
    for(i=0;i<n;++i) {
        if(count[i]<0 || count[i]>INT_MAX-nnz || (count[i] && (!index[i] || (!packed && !value[i])))) goto done;
        nnz+=count[i];ptr[i+1]=nnz;
    }
    if(!lis_opencl_size_mul(nnz?nnz:1,sizeof(int),&ai) || !lis_opencl_size_mul(nnz?nnz:1,sizeof(float),&av)) goto done;
    idx=malloc(ai);val=malloc(av);if(!idx || !val) goto done;
    if(!nnz) {idx[0]=0;val[0]=0;}
    for(k=0;k<n;++k) {
        i=upper?n-1-k:k;level[i]=0;
        for(j=0;j<count[i];++j) {
            double v=packed?(double)packed[ptr[i]+j]:value[i][j];
            col=index[i][j];if(col<0 || col>=n || (upper?col<=i:col>=i)) goto done;
            if(level[i]<=level[col]) level[i]=level[col]+1;
            idx[ptr[i]+j]=col;
            if(!lis_opencl_fp32_convert(&v,val+ptr[i]+j,1)) goto done;
        }
        if(maxlevel<level[i]) maxlevel=level[i];
        ++next[level[i]];
    }
    t->levels=maxlevel+1;t->nnz=nnz;
    t->offset=malloc(((size_t)t->levels+1)*sizeof(int));if(!t->offset) goto done;
    t->offset[0]=0;
    for(i=0;i<t->levels;++i){t->offset[i+1]=t->offset[i]+next[i];next[i]=t->offset[i];}
    for(i=0;i<n;++i) order[next[level[i]]++]=i;
    t->ptr=lis_fp32_buffer(s,pi,ptr);t->idx=lis_fp32_buffer(s,ai,idx);
    t->val=lis_fp32_buffer(s,av,val);t->order=lis_fp32_buffer(s,ni,order);
    ok=t->ptr && t->idx && t->val && t->order;
done:
    free(ptr);free(idx);free(level);free(order);free(next);free(val);return ok;
}
/* Capability-gated exact dependency batching. No cross-workgroup barrier. */
static inline void lis_fp32_ilu_batch_prepare(lis_opencl_state *s,lis_opencl_fp32_ilu *p)
{
    const char *policy=getenv("LIS_OPENCL_FP32_ILU");
    size_t max=0,bytes,*dimsizes=NULL;cl_uint dims=0;cl_ulong local=0,used=0;cl_int err;int i;
    if(policy && strcmp(policy,"auto") && strcmp(policy,"coop"))return;
    if((!policy || !strcmp(policy,"auto")) &&
       p->tri[0].nnz/(size_t)p->n+p->tri[1].nnz/(size_t)p->n<4)return;
    p->batch=s->cl.clCreateKernel(s->program,"lis_ilu_batch32",&err);
    if(err!=CL_SUCCESS || !p->batch)return;
    if(s->cl.clGetKernelWorkGroupInfo(p->batch,s->device,CL_KERNEL_WORK_GROUP_SIZE,sizeof(max),&max,NULL)!=CL_SUCCESS ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_DIMENSIONS,sizeof(dims),&dims,NULL)!=CL_SUCCESS ||
       !dims || !lis_opencl_size_mul(dims,sizeof(size_t),&bytes) || !(dimsizes=malloc(bytes)))return;
    err=s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_SIZES,bytes,dimsizes,NULL);
    if(err==CL_SUCCESS && dimsizes[0]<max)max=dimsizes[0];
    free(dimsizes);
    if(err!=CL_SUCCESS ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,sizeof(local),&local,NULL)!=CL_SUCCESS ||
       s->cl.clGetKernelWorkGroupInfo(p->batch,s->device,CL_KERNEL_LOCAL_MEM_SIZE,sizeof(used),&used,NULL)!=CL_SUCCESS || used>=local)return;
    if((local-used)/sizeof(float)<max)max=(size_t)((local-used)/sizeof(float));
    if(max<2)return;
    for(i=0;i<2;++i){
        lis_fp32_tri *t=&p->tri[i];
        if(!lis_opencl_size_mul((uintmax_t)t->levels+1,sizeof(int),&bytes))return;
        t->device_offset=lis_fp32_buffer(s,bytes,t->offset);
        if(!t->device_offset)return;
    }
    p->batch_local=2;while(p->batch_local<128 && p->batch_local<=max/2)p->batch_local*=2;
}
static inline int lis_fp32_ilu_setup(void *ctx,lis_opencl_fp32_state *owner)
{
    lis_opencl_fp32_ilu *p=ctx; lis_opencl_state *s=&owner->inner;
    int i,j,ok=0,*map=NULL,*seen=NULL;double *scale=NULL;cl_int err;size_t ni,nf,nd;
    if(!p || p->n<=0 || !p->diagonal || (!!p->packed[0]!=!!p->packed[1]) ||
       (!p->perm && (p->colperm || p->row_scale || p->col_scale)) || (p->perm && !p->row_scale) ||
       !lis_opencl_size_mul(p->n,sizeof(int),&ni) || !lis_opencl_size_mul(p->n,sizeof(float),&nf) ||
       !lis_opencl_size_mul(p->n,sizeof(double),&nd) || !lis_opencl_fp32_init(owner)) return 0;
    for(i=0;i<p->n;++i) if(!isfinite(p->diagonal[i]) || p->diagonal[i]==0) return 0;
    for(i=0;i<2;++i) if(!lis_fp32_tri_setup(s,&p->tri[i],p->n,p->count[i],p->index[i],p->value[i],p->packed[i],i)) goto done;
    p->diag=lis_fp32_upload_double(s,p->n,p->diagonal);
    p->level=s->cl.clCreateKernel(s->program,"lis_ilu_level32",&err);
    if(!p->diag || err!=CL_SUCCESS || !p->level) goto done;
    lis_fp32_ilu_batch_prepare(s,p);
    if(p->perm) {
        map=malloc(ni);seen=calloc(p->n,sizeof(int));scale=malloc(nd);
        if(!map || !seen || !scale) goto done;
        for(i=0;i<p->n;++i) {
            j=p->perm[i];if(j<0 || j>=p->n || seen[j]++ || !isfinite(p->row_scale[i]) || p->row_scale[i]==0) goto done;
            map[i]=j;scale[i]=p->row_scale[i];
        }
        p->in_map=lis_fp32_buffer(s,ni,map);p->in_scale=lis_fp32_upload_double(s,p->n,scale);
        memset(seen,0,ni);
        for(i=0;i<p->n;++i) {
            j=p->colperm?p->colperm[i]:i;
            if(j<0 || j>=p->n || seen[j]++) goto done;
            map[i]=p->perm[j];scale[i]=p->col_scale?p->col_scale[j]:1.0;
            if(!isfinite(scale[i]) || scale[i]==0) goto done;
        }
        p->out_map=lis_fp32_buffer(s,ni,map);p->out_scale=lis_fp32_upload_double(s,p->n,scale);
        p->work=lis_fp32_buffer(s,nf,NULL);p->map=s->cl.clCreateKernel(s->program,"lis_ilu_map32",&err);
        if(!p->in_map || !p->out_map || !p->in_scale || !p->out_scale || !p->work || err!=CL_SUCCESS || !p->map) goto done;
    }
    ok=1;
done:
    free(map);free(seen);free(scale);return ok;
}
#define LIS_FP32_ARG(s,k,i,a) ((s)->cl.clSetKernelArg((k),(i),sizeof(a),&(a))==CL_SUCCESS)
static inline int lis_fp32_ilu_map(lis_opencl_state *s,cl_kernel k,int n,int scatter,cl_mem map,cl_mem scale,cl_mem x,cl_mem y)
{
    cl_int rows=n,mode=scatter;size_t global=n;
    return LIS_FP32_ARG(s,k,0,rows) && LIS_FP32_ARG(s,k,1,mode) && LIS_FP32_ARG(s,k,2,map) &&
           LIS_FP32_ARG(s,k,3,scale) && LIS_FP32_ARG(s,k,4,x) && LIS_FP32_ARG(s,k,5,y) &&
           s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}
static inline int lis_fp32_ilu_apply(void *ctx,lis_opencl_fp32_state *owner,int n,cl_mem r,cl_mem z)
{
    lis_opencl_fp32_ilu *p=ctx;lis_opencl_state *s=&owner->inner;cl_kernel k=p->level;
    cl_mem x=p->work?p->work:z;cl_int upper,first;int l;size_t global;
    if(n!=p->n || !r || !z || !k) return 0;
    if(p->work) {if(!lis_fp32_ilu_map(s,p->map,n,0,p->in_map,p->in_scale,r,x)) return 0;}
    else if(r!=x && !lis_opencl_fp32_copy(owner,n,r,x)) return 0;
    for(upper=0;upper<2;++upper) {
        lis_fp32_tri *t=&p->tri[upper];
        if(!LIS_FP32_ARG(s,k,1,upper) || !LIS_FP32_ARG(s,k,2,t->order) || !LIS_FP32_ARG(s,k,3,t->ptr) ||
           !LIS_FP32_ARG(s,k,4,t->idx) || !LIS_FP32_ARG(s,k,5,t->val) || !LIS_FP32_ARG(s,k,6,p->diag) ||
           !LIS_FP32_ARG(s,k,7,x)) return 0;
        for(l=0;l<t->levels;) {
            size_t local=p->batch_local;
            if(local && p->batch && t->device_offset){
                int end=l;
                while(end<t->levels && end-l<64 && (size_t)(t->offset[end+1]-t->offset[end])<=local)++end;
                if(end>l){
                    cl_int begin=l,last=end;cl_kernel q=p->batch;
                    if(!LIS_FP32_ARG(s,q,0,begin) || !LIS_FP32_ARG(s,q,1,last) || !LIS_FP32_ARG(s,q,2,upper) ||
                       !LIS_FP32_ARG(s,q,3,t->order) || !LIS_FP32_ARG(s,q,4,t->ptr) || !LIS_FP32_ARG(s,q,5,t->idx) ||
                       !LIS_FP32_ARG(s,q,6,t->val) || !LIS_FP32_ARG(s,q,7,p->diag) || !LIS_FP32_ARG(s,q,8,x) ||
                       !LIS_FP32_ARG(s,q,9,t->device_offset) || s->cl.clSetKernelArg(q,10,local*sizeof(float),NULL)!=CL_SUCCESS ||
                       s->cl.clEnqueueNDRangeKernel(s->queue,q,1,NULL,&local,&local,0,NULL,NULL)!=CL_SUCCESS)return 0;
                    ++s->ilu_cooperative_launches;s->ilu_batched_levels+=(size_t)(end-l);l=end;continue;
                }
            }
            first=t->offset[l];global=(size_t)(t->offset[l+1]-first);++l;
            if(global && (!LIS_FP32_ARG(s,k,0,first) ||
               s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)) return 0;
        }
    }
    return !p->work || lis_fp32_ilu_map(s,p->map,n,1,p->out_map,p->out_scale,x,z);
}

/* Fixed scalar/block smoothing and multivector transfers. Grouped
 * layouts remain excluded by the native exporter. */
typedef struct {
    int n,nc,block_size,block_count;float omega;
    cl_mem ptr,idx,val,diag,pp,pi,pv,rp,ri,rv,b,x,ax,lu,piv,valid;
} lis_fp32_amg_level;
typedef struct {
    const lis_opencl_mfamg_view *view;
    lis_fp32_amg_level level[LIS_OPENCL_MFAMG_MAX_LEVELS];
    cl_kernel smooth,block;
} lis_opencl_fp32_amg;
static inline void lis_fp32_amg_drop(void *ctx,lis_opencl_fp32_state *owner)
{
    lis_opencl_fp32_amg *p=ctx;lis_opencl_state *s=&owner->inner;int i,j;
    if(!p)return;if(s->queue)s->cl.clFinish(s->queue);
    for(i=0;i<LIS_OPENCL_MFAMG_MAX_LEVELS;++i) {
        lis_fp32_amg_level *l=&p->level[i];
        cl_mem m[]={l->ptr,l->idx,l->val,l->diag,l->pp,l->pi,l->pv,l->rp,l->ri,l->rv,l->b,l->x,l->ax,l->lu,l->piv,l->valid};
        for(j=0;j<(int)(sizeof(m)/sizeof(*m));++j) if(m[j])s->cl.clReleaseMemObject(m[j]);
        memset(l,0,sizeof(*l));
    }
    if(p->smooth)s->cl.clReleaseKernel(p->smooth);p->smooth=NULL;
    if(p->block)s->cl.clReleaseKernel(p->block);p->block=NULL;
}
static inline double lis_fp32_half_value(uint16_t h)
{
    unsigned exp=(h>>10)&31u,m=h&1023u;double v;
    if(exp==31u)return m?NAN:((h&0x8000u)?-INFINITY:INFINITY);
    v=exp?ldexp((double)(1024u+m),(int)exp-25):ldexp((double)m,-24);
    return h&0x8000u?-v:v;
}
static inline int lis_fp32_coeff(const double *d,const uint16_t *half,size_t i,float *out)
{
    double v=half?lis_fp32_half_value(half[i]):d[i];
    return lis_opencl_fp32_convert(&v,out,1);
}
static inline int lis_fp32_amg_transfer(lis_opencl_state *s,lis_fp32_amg_level *l,const lis_opencl_mfamg_level_view *a)
{
    int i,j,k,ag,rank,base,nnz,ok=0,*pp=NULL,*rp=NULL,*ri=NULL,*next=NULL,*pc=NULL;
    float *rv=NULL,*pv=NULL;
    size_t pi,ci,ai,af;
    if(!a->aggregate || (!a->prolong && !a->prolong_half) || a->nc<=0 || a->nc>=a->n ||
       !lis_opencl_size_mul((uintmax_t)a->n+1,sizeof(int),&pi) ||
       !lis_opencl_size_mul((uintmax_t)a->nc+1,sizeof(int),&ci))return 0;
    if(a->prolong_row_ptr){
        if(!a->aggregate_rank || !a->aggregate_offset || a->aggregate_count<=0 ||
           a->aggregate_offset[a->aggregate_count]!=a->nc || a->prolong_row_ptr[0]!=0)return 0;
        nnz=a->prolong_row_ptr[a->n];
    }else nnz=a->n;
    if(nnz<=0 || !lis_opencl_size_mul(nnz,sizeof(int),&ai) || !lis_opencl_size_mul(nnz,sizeof(float),&af))return 0;
    pp=malloc(pi);rp=calloc(1,ci);ri=malloc(ai);next=malloc(ci);pc=malloc(ai);rv=malloc(af);pv=malloc(af);
    if(!pp || !rp || !ri || !next || !pc || !rv || !pv)goto done;
    for(i=0;i<a->n;++i){
        ag=a->aggregate[i];
        if(a->prolong_row_ptr){
            if(ag<0 || ag>=a->aggregate_count)goto done;
            rank=a->aggregate_rank[ag];base=a->aggregate_offset[ag];pp[i]=a->prolong_row_ptr[i];
            if(rank<0 || base<0 || base>a->nc || rank>a->nc-base ||
               pp[i]<0 || pp[i]>nnz || rank>nnz-pp[i] || a->prolong_row_ptr[i+1]!=pp[i]+rank)goto done;
        }else{
            if(ag<0 || ag>=a->nc)goto done;
            rank=1;base=ag;pp[i]=i;
        }
        for(j=0;j<rank;++j){
            k=pp[i]+j;pc[k]=base+j;++rp[pc[k]+1];
            if(!lis_fp32_coeff(a->prolong,a->prolong_half,k,&pv[k]))goto done;
        }
    }
    pp[a->n]=nnz;
    for(i=0;i<a->nc;++i){rp[i+1]+=rp[i];next[i]=rp[i];}
    for(i=0;i<a->n;++i)for(j=pp[i];j<pp[i+1];++j){k=next[pc[j]]++;ri[k]=i;rv[k]=pv[j];}
    l->pp=lis_fp32_buffer(s,pi,pp);l->pi=lis_fp32_buffer(s,ai,pc);l->pv=lis_fp32_buffer(s,af,pv);
    l->rp=lis_fp32_buffer(s,ci,rp);l->ri=lis_fp32_buffer(s,ai,ri);l->rv=lis_fp32_buffer(s,af,rv);
    ok=l->pp && l->pi && l->pv && l->rp && l->ri && l->rv;
done:
    free(pp);free(rp);free(ri);free(next);free(pc);free(rv);free(pv);return ok;
}
static inline int lis_fp32_amg_block_setup(lis_opencl_state *s,lis_fp32_amg_level *l,const lis_opencl_mfamg_level_view *a)
{
    int bs=a->block_size,block,width,i,j,ok=0;size_t entries,bytes,pbytes,vbytes,base;
    float *lu=NULL;
    if(!bs)return a->block_count==0;
    if(bs<2 || bs>16 || a->block_count!=1+(a->n-1)/bs || !a->block_pivots ||
       !a->block_valid || (!a->block_lu && !a->block_lu_half) ||
       !lis_opencl_size_mul(a->block_count,(size_t)bs*bs,&entries) ||
       !lis_opencl_size_mul(entries,sizeof(float),&bytes) ||
       !lis_opencl_size_mul(a->block_count,(size_t)bs*sizeof(int),&pbytes) ||
       !lis_opencl_size_mul(a->block_count,sizeof(int),&vbytes))return 0;
    lu=calloc(entries,sizeof(float));if(!lu)return 0;
    for(block=0;block<a->block_count;++block){
        if(!a->block_valid[block])continue;
        width=a->n-block*bs;if(width>bs)width=bs;
        base=(size_t)block*bs*bs;
        for(i=0;i<width;++i){
            int pivot=a->block_pivots[(size_t)block*bs+i];
            if(pivot<0 || pivot>=width)goto done;
            for(j=0;j<width;++j){
                size_t k=base+(size_t)i*bs+j;
                if(!lis_fp32_coeff(a->block_lu,a->block_lu_half,k,lu+k) || (i==j && lu[k]==0))goto done;
            }
        }
    }
    l->block_size=bs;l->block_count=a->block_count;
    l->lu=lis_fp32_buffer(s,bytes,lu);l->piv=lis_fp32_buffer(s,pbytes,a->block_pivots);
    l->valid=lis_fp32_buffer(s,vbytes,a->block_valid);ok=l->lu && l->piv && l->valid;
done:
    free(lu);return ok;
}
static inline cl_mem lis_fp32_amg_diagonal(lis_opencl_state *s,const lis_opencl_mfamg_level_view *a)
{
    float *diag;size_t bytes;int i;cl_mem out=NULL;
    if((!a->diagonal && !a->diagonal_half) || !lis_opencl_size_mul(a->n,sizeof(float),&bytes) ||
       !(diag=malloc(bytes)))return NULL;
    for(i=0;i<a->n;++i)if(!lis_fp32_coeff(a->diagonal,a->diagonal_half,i,diag+i) || diag[i]==0)goto done;
    out=lis_fp32_buffer(s,bytes,diag);
done:
    free(diag);return out;
}
static inline int lis_fp32_amg_setup(void *ctx,lis_opencl_fp32_state *owner)
{
    lis_opencl_fp32_amg *p=ctx;const lis_opencl_mfamg_view *v=p?p->view:NULL;
    lis_opencl_state *s=&owner->inner;int i,j;size_t nf,pi,ai;cl_int err;
    if(!v || !v->coarse || v->nlevels<1 || v->nlevels>LIS_OPENCL_MFAMG_MAX_LEVELS ||
       v->smooth_steps<1 || v->smooth_steps>3 || v->star_core || v->sparse_passes || !lis_opencl_fp32_init(owner)) return 0;
    p->smooth=s->cl.clCreateKernel(s->program,"lis_amg_smooth32",&err);
    if(err!=CL_SUCCESS || !p->smooth)return 0;
    for(i=0;i<v->nlevels;++i){
        const lis_opencl_mfamg_level_view *a=&v->level[i];lis_fp32_amg_level *l=&p->level[i];
        if(a->n<=0 || !lis_opencl_size_mul(a->n,sizeof(float),&nf))return 0;
        l->n=a->n;l->nc=a->nc;
        if(i){l->b=lis_fp32_buffer(s,nf,NULL);l->x=lis_fp32_buffer(s,nf,NULL);if(!l->b || !l->x)return 0;}
        if(i==v->nlevels-1)return a->n<=64;
        if(a->nc!=v->level[i+1].n || a->nnz<=0 || !a->ptr || !a->idx || !a->val || (!a->diagonal && !a->diagonal_half) ||
           a->ptr[0]!=0 || a->ptr[a->n]!=a->nnz || !lis_opencl_fp32_convert(&a->omega,&l->omega,1) ||
           !lis_opencl_size_mul((uintmax_t)a->n+1,sizeof(int),&pi) || !lis_opencl_size_mul(a->nnz,sizeof(int),&ai))return 0;
        for(j=0;j<a->n;++j)if(a->ptr[j]<0 || a->ptr[j]>a->ptr[j+1] || a->ptr[j+1]>a->nnz )return 0;
        for(j=0;j<a->nnz;++j)if(a->idx[j]<0 || a->idx[j]>=a->n)return 0;
        l->ptr=lis_fp32_buffer(s,pi,a->ptr);l->idx=lis_fp32_buffer(s,ai,a->idx);
        l->val=lis_fp32_upload_double(s,a->nnz,a->val);l->diag=lis_fp32_amg_diagonal(s,a);
        l->ax=lis_fp32_buffer(s,nf,NULL);
        if(!l->ptr || !l->idx || !l->val || !l->diag || !l->ax || !lis_fp32_amg_transfer(s,l,a) || !lis_fp32_amg_block_setup(s,l,a))return 0;
        if(l->block_size && !p->block){p->block=s->cl.clCreateKernel(s->program,"lis_amg_block32",&err);if(err!=CL_SUCCESS || !p->block)return 0;}
    }
    return 0;
}
static inline int lis_fp32_csr_buffers(lis_opencl_state *s,int n,cl_mem ptr,cl_mem idx,cl_mem val,cl_mem x,cl_mem y)
{
    cl_kernel k=s->kernel;cl_int rows=n;size_t global=n;
    return LIS_FP32_ARG(s,k,0,rows) && LIS_FP32_ARG(s,k,1,ptr) && LIS_FP32_ARG(s,k,2,idx) &&
        LIS_FP32_ARG(s,k,3,val) && LIS_FP32_ARG(s,k,4,x) && LIS_FP32_ARG(s,k,5,y) &&
        s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}
static inline int lis_fp32_amg_smooth(lis_opencl_state *s,lis_opencl_fp32_amg *p,lis_fp32_amg_level *l,cl_mem b,cl_mem x,int initial)
{
    cl_int n=l->n,zero=initial;size_t global=n;cl_kernel k=p->smooth;
    if(!initial && !lis_fp32_csr_buffers(s,n,l->ptr,l->idx,l->val,x,l->ax))return 0;
    if(l->block_size){
        cl_int bs=l->block_size;k=p->block;global=l->block_count;
        return LIS_FP32_ARG(s,k,0,n) && LIS_FP32_ARG(s,k,1,bs) && LIS_FP32_ARG(s,k,2,zero) &&
            LIS_FP32_ARG(s,k,3,l->omega) && LIS_FP32_ARG(s,k,4,l->diag) && LIS_FP32_ARG(s,k,5,b) &&
            LIS_FP32_ARG(s,k,6,l->ax) && LIS_FP32_ARG(s,k,7,x) && LIS_FP32_ARG(s,k,8,l->lu) &&
            LIS_FP32_ARG(s,k,9,l->piv) && LIS_FP32_ARG(s,k,10,l->valid) &&
            s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
    }
    return LIS_FP32_ARG(s,k,0,n) && LIS_FP32_ARG(s,k,1,zero) && LIS_FP32_ARG(s,k,2,l->omega) &&
        LIS_FP32_ARG(s,k,3,l->diag) && LIS_FP32_ARG(s,k,4,b) && LIS_FP32_ARG(s,k,5,l->ax) &&
        LIS_FP32_ARG(s,k,6,x) && s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}
static inline int lis_fp32_amg_apply(void *ctx,lis_opencl_fp32_state *owner,int n,cl_mem input,cl_mem output)
{
    lis_opencl_fp32_amg *p=ctx;lis_opencl_state *s=&owner->inner;const lis_opencl_mfamg_view *v=p->view;
    int i,j;cl_mem b,x;lis_fp32_amg_level *l,*next;float f[64];double db[64],dx[64];size_t bytes;
    if(n!=p->level[0].n || !input || !output || input==output)return 0;
    for(i=0;i<v->nlevels-1;++i){
        l=&p->level[i];next=&p->level[i+1];b=i?l->b:input;x=i?l->x:output;
        for(j=0;j<v->smooth_steps;++j)if(!lis_fp32_amg_smooth(s,p,l,b,x,j==0))return 0;
        if(!lis_fp32_csr_buffers(s,l->n,l->ptr,l->idx,l->val,x,l->ax) ||
           !lis_opencl_fp32_scale(owner,l->n,-1,l->ax) || !lis_opencl_fp32_axpy(owner,l->n,1,b,l->ax) ||
           !lis_fp32_csr_buffers(s,l->nc,l->rp,l->ri,l->rv,l->ax,next->b))return 0;
    }
    i=v->nlevels-1;l=&p->level[i];b=i?l->b:input;x=i?l->x:output;bytes=(size_t)l->n*sizeof(float);
    if(l->n<=0 || l->n>64 || s->cl.clEnqueueReadBuffer(s->queue,b,CL_TRUE,0,bytes,f,0,NULL,NULL)!=CL_SUCCESS)return 0;
    for(j=0;j<l->n;++j){if(!isfinite(f[j]))return 0;db[j]=f[j];}
    if(!v->coarse(v->context,db,dx) || !lis_opencl_fp32_convert(dx,f,l->n) ||
       s->cl.clEnqueueWriteBuffer(s->queue,x,CL_TRUE,0,bytes,f,0,NULL,NULL)!=CL_SUCCESS)return 0;
    for(i=v->nlevels-2;i>=0;--i){
        l=&p->level[i];next=&p->level[i+1];b=i?l->b:input;x=i?l->x:output;
        if(!lis_fp32_csr_buffers(s,l->n,l->pp,l->pi,l->pv,next->x,l->ax) ||
           !lis_opencl_fp32_axpy(owner,l->n,1,l->ax,x))return 0;
        for(j=0;j<v->smooth_steps;++j)if(!lis_fp32_amg_smooth(s,p,l,b,x,0))return 0;
    }
    return 1;
}
#undef LIS_FP32_ARG
#endif
