/* Triangular factor setup, dependency scheduling and application.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Flatten a native triangular factor and construct an exact level schedule.
 * A row reads only already completed levels. No atomics or spin-wait.
 */
static inline double lis_opencl_half_value(uint16_t h);

static inline int lis_opencl_tri_setup(lis_opencl_state *s,lis_opencl_tri *t,
    int n,const int *count,int *const *index,double *const *value,int upper,
    const float *fp32,uint16_t *const *half,const int16_t *scale)
{
    int *ptr=NULL,*idx=NULL,*order=NULL,*level=NULL,*next=NULL;
    void *val=NULL;
    int i,j,k,col,nnz=0,maxlevel=0,ok=0;
    int mode=half?2:fp32?1:0;
    int16_t zero=0;
    size_t ni=(size_t)n*sizeof(int),sz=mode==2?sizeof(uint16_t):mode==1?sizeof(float):sizeof(double);
    if(!count || !index || (half && (fp32 || !scale)) ||
       (!half && scale) || (!mode && !value) ||
       (mode==1 && (sizeof(float)!=4 || FLT_RADIX!=2 || FLT_MANT_DIG!=24 || FLT_MAX_EXP!=128))) return 0;
    ptr=malloc(ni+sizeof(int));
    level=malloc(ni);
    order=malloc(ni);
    next=calloc((size_t)n,sizeof(int));
    if(!ptr || !level || !order || !next) goto done;
    ptr[0]=0;
    for(i=0;i<n;++i) {
        if(count[i]<0 || count[i]>INT_MAX-nnz ||
           (count[i] && (!index[i] || (!mode && !value[i]) || (mode==2 && !half[i])))) goto done;
        nnz+=count[i]; ptr[i+1]=nnz;
    }
    if((size_t)nnz>(size_t)-1/sizeof(double) ||
       (size_t)nnz>(size_t)-1/sizeof(int)) goto done;
    idx=malloc((size_t)(nnz?nnz:1)*sizeof(int));
    val=malloc((size_t)(nnz?nnz:1)*sz);
    if(!idx || !val) goto done;
    if(!nnz) { idx[0]=0; memset(val,0,sz); }
    for(k=0;k<n;++k) {
        i=upper?n-1-k:k;
        level[i]=0;
        for(j=0;j<count[i];++j) {
            col=index[i][j];
            int pos=ptr[i]+j;
            double v=mode==2?ldexp(lis_opencl_half_value(half[i][j]),scale[i]):
                     mode==1?(double)fp32[pos]:value[i][j];
            if(col<0 || col>=n || (upper?col<=i:col>=i) || !isfinite(v)) goto done;
            if(level[i]<=level[col]) level[i]=level[col]+1;
            idx[pos]=col;
            if(mode==2) ((uint16_t *)val)[pos]=half[i][j];
            else if(mode==1) memcpy((float *)val+pos,fp32+pos,sizeof(float));
            else ((double *)val)[pos]=v;
        }
        if(maxlevel<level[i]) maxlevel=level[i];
        ++next[level[i]];
    }
    t->levels=maxlevel+1;
    t->offset=malloc(((size_t)t->levels+1)*sizeof(int));
    if(!t->offset) goto done;
    t->offset[0]=0;
    for(i=0;i<t->levels;++i) {
        t->offset[i+1]=t->offset[i]+next[i];
        next[i]=t->offset[i];
    }
    for(i=0;i<n;++i) order[next[level[i]]++]=i;
    t->ptr=lis_opencl_const_buffer(s,ni+sizeof(int),ptr);
    t->idx=lis_opencl_const_buffer(s,(size_t)(nnz?nnz:1)*sizeof(int),idx);
    t->mode=mode;t->coeff_bytes=(size_t)(nnz?nnz:1)*sz;
    t->val=lis_opencl_const_buffer(s,t->coeff_bytes,val);
    t->scale=lis_opencl_const_buffer(s,mode==2?(size_t)n*sizeof(int16_t):sizeof(zero),mode==2?scale:&zero);
    t->order=lis_opencl_const_buffer(s,ni,order);
    ok=t->ptr && t->idx && t->val && t->order && t->scale;
done:
    free(ptr);free(idx);free(val);free(order);free(level);free(next);
    return ok;
}

/* A batch uses exactly one work-group; a wider level must use the original
 * multi-group launch. Bound each dispatch to 64 dependency levels (not a
 * vendor-specific size) and retain the original arithmetic/order per row.
 * Allocation or capability failure during setup leaves the direct path intact.
 */
#define LIS_OPENCL_ILU_BATCH_CHUNK 64
static inline size_t lis_opencl_ilu_batch_width(lis_opencl_state *s,cl_kernel k,
                                               const lis_opencl_tri *t)
{
    size_t width=0,cap=1,local;
    int l;
    if(!k || !t->offset || t->levels<2) return 0;
    for(l=0;l<t->levels;++l) {
        size_t w=(size_t)(t->offset[l+1]-t->offset[l]);
        if(w>width) width=w;
    }
    if(!width) return 0;
    while(cap<width) cap*=2;
    /* Existing device-limit query; one byte/lane is conservative here,
     * although the kernel actually needs no dynamic local allocation. */
    local=lis_opencl_local_width(s,k,cap,1);
    return local>=width?local:0;
}

/* Find a run of narrow dependency levels. Wide or isolated levels use
 * the ordinary global dispatch. Only a single work-group owns a batch. */
static inline int lis_opencl_ilu_batch_end(const lis_opencl_tri *t,int start,size_t *local)
{
    int end=start;
    size_t width=0;
    *local=1;
    if(!t->batch_local || start<0 || start>=t->levels) return start;
    while(end<t->levels && end-start<LIS_OPENCL_ILU_BATCH_CHUNK) {
        size_t w=(size_t)(t->offset[end+1]-t->offset[end]);
        if(w>t->batch_local) break;
        if(w>width) width=w;
        ++end;
    }
    if(end-start<2) return start;
    while(*local<width) *local*=2;
    return end;
}

static inline int lis_opencl_ilu_cooperative_prepare(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    size_t preferred=0;
    cl_int err;
    if(p->isai_enabled)return 0;
    if(!p->cooperative) {
        p->cooperative=lis_opencl_optional_kernel(s,"lis_ilu_batch_vector",&err);
        if(p->cooperative && s->cl.clGetKernelWorkGroupInfo(p->cooperative,s->device,
           CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,sizeof(preferred),&preferred,NULL)==CL_SUCCESS &&
           preferred && preferred<=SIZE_MAX/4)
            p->cooperative_local=lis_opencl_local_width(s,p->cooperative,4*preferred,sizeof(cl_double));
    }
    p->cooperative_enabled=p->cooperative_local>=2;
    return p->cooperative_enabled;
}

static inline void lis_opencl_ilu_batch_prepare(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int err;
    int k;
    if(!p->batch) {
        p->batch=lis_opencl_optional_kernel(s,"lis_ilu_batch",&err);
        if(err!=CL_SUCCESS || !p->batch) {
            if(p->batch) s->cl.clReleaseKernel(p->batch);
            p->batch=NULL;
            return;
        }
    }
    for(k=0;k<2;++k) {
        lis_opencl_tri *t=&p->tri[k];
        size_t local=0,full=0;
        if(t->batch_offset) continue;
        if(p->batch_hybrid) {
            size_t preferred=0;
            /* Start with at most four preferred multiples, bounded by the
             * device and kernel limits. This is an opt-in heuristic, not a
             * claimed universal performance threshold. */
            if(s->cl.clGetKernelWorkGroupInfo(p->batch,s->device,
                    CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,
                    sizeof(preferred),&preferred,NULL)!=CL_SUCCESS ||
               !preferred || preferred>SIZE_MAX/4) preferred=0;
            if(preferred) local=lis_opencl_local_width(s,p->batch,4*preferred,1);
        } else local=lis_opencl_ilu_batch_width(s,p->batch,t);
        if(p->batch_auto) full=lis_opencl_ilu_batch_width(s,p->batch,t);
        if(!local && !full) continue;
        t->batch_offset=lis_opencl_const_buffer(s,((size_t)t->levels+1)*sizeof(int),t->offset);
        if(t->batch_offset) {
            t->batch_local=local;t->batch_hybrid=p->batch_hybrid;
            p->full_local[k]=full;p->hybrid_local[k]=local;
        }
    }
    {
        const char *opt=getenv("LIS_OPENCL_ILU_COOPERATIVE");
        if((opt && !strcmp(opt,"1")) ||
           (p->batch_auto && (!opt || !strcmp(opt,"auto"))))
            lis_opencl_ilu_cooperative_prepare(s);
    }
}

/* Optional ordered FP64 ILUT(P): gather R P b, solve LU, scatter P^T C Q.
 * The caller must pass the native factor arrays, not reconstruct factors.
 */
/* Experimental residual-driven ISAI, opt-in and solve-scoped.
 * Each inverse row solves x*T=e_i on a growing restricted pattern.
 * Native U stores reciprocal diagonal; L has implicit unit diagonal.
 * Recompute the restricted solution after each added dependency. A row
 * may reach its cap before the target; final physical certification is
 * mandatory. Native factors remain authoritative; optional exact cache
 * retains immutable inverse buffers only after physical certification. */
#define LIS_NATIVE_ISAI_CAP 64
#define LIS_NATIVE_ISAI_WORK UINT64_C(200000000)
#define LIS_NATIVE_ISAI_BYTES (UINT64_C(256)*1024*1024)
static inline int lis_native_isai_option(const char *v,int def,int lo,int hi)
{
    int x=0;
    if(!v)return def;
    if(!*v)return -1;
    for(;*v;++v){int d=*v-'0';if(d<0 || d>9 || d>hi || x>(hi-d)/10)return -1;x=x*10+d;}
    return x>=lo && x<=hi?x:-1;
}

static inline int lis_native_isai_charge(uint64_t *work,uint64_t count)
{
    if(count>LIS_NATIVE_ISAI_WORK-*work)return 0;
    *work+=count;return 1;
}

/* Keep the original aggregate budget even with several row workers.
 * A failed charge performs no associated coefficient visits. The shared
 * counter can overshoot only by rejected charges, and is clamped in reports. */
static inline int lis_native_isai_charge_shared(uint64_t *work,int parallel,uint64_t count)
{
#ifdef _OPENMP
    if(parallel) {
        uint64_t before;
#pragma omp atomic capture
        { before=*work; *work+=count; }
        return before<=LIS_NATIVE_ISAI_WORK && count<=LIS_NATIVE_ISAI_WORK-before;
    }
#else
    (void)parallel;
#endif
    return lis_native_isai_charge(work,count);
}

/* Independent rows have identical arithmetic order in serial and OpenMP.
 * Scratch stamps are worker-local; output storage is provided by the caller. */
static inline int lis_native_isai_row_quality(int i,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *seen,int *touched,double *res,int *stamp,uint64_t *work,int parallel,
    int *mj,double *mv,const int *pattern,int nsel,double *final_defect)
{
    int sel[LIS_NATIVE_ISAI_CAP],count=1,k,j,q,c,t,used=0;
    double x[LIS_NATIVE_ISAI_CAP],defect=0.;
    sel[0]=i;
    if(pattern) {
        count=nsel;
        for(q=0;q<count;++q)sel[q]=pattern[upper?q:count-1-q];
    }
    for(;;){
        int nt=1,best=-1;
        double norm=0.,largest=0.;
        ++*stamp;seen[i]=*stamp;res[i]=1.;touched[0]=i;
        /* sel sorted in triangular substitution order. Off-pattern
         * residuals are accumulated without assuming sorted native rows. */
        for(q=0;q<count;++q){
            j=sel[q];
            if(seen[j]!=*stamp){seen[j]=*stamp;res[j]=0.;touched[nt++]=j;}
            x[q]=res[j]*(upper?di[j]:1.);
            if(!isfinite(x[q]))return 0;
            res[j]=0.;
            if(!lis_native_isai_charge_shared(work,parallel,(uint64_t)counts[j]+1))return 0;
            for(k=0;k<counts[j];++k){
                c=indices[j][k];
                if(seen[c]!=*stamp){seen[c]=*stamp;res[c]=0.;touched[nt++]=c;}
                res[c]-=x[q]*values[j][k];
                if(!isfinite(res[c]))return 0;
            }
        }
        if(!lis_native_isai_charge_shared(work,parallel,(uint64_t)nt))return 0;
        for(t=0;t<nt;++t){
            c=touched[t];double a=fabs(res[c]);
            norm=hypot(norm,a);
            if(a>largest || (a>0. && a==largest && c<best)){largest=a;best=c;}
        }
        if(!isfinite(norm))return 0;
        defect=norm;
        if(pattern) {if(norm>target)return 0;break;}
        if(norm<=target || count==cap || best<0)break;
        /* Strict triangularity means selected residuals are zero. */
        for(q=0;q<count;++q)if(sel[q]==best)return 0;
        q=count++;
        while(q>0 && (upper?sel[q-1]>best:sel[q-1]<best)){sel[q]=sel[q-1];--q;}
        sel[q]=best;
    }
    if(final_defect)*final_defect=defect;
    /* CSR columns ascending for both factors; x follows sel order. */
    for(q=0;q<count;++q){
        k=upper?q:count-1-q;
        if(!pattern)mj[used]=sel[k];
        mv[used++]=x[k];
    }
    return used;
}

static inline int lis_native_isai_row(int i,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *seen,int *touched,double *res,int *stamp,uint64_t *work,int parallel,
    int *mj,double *mv,const int *pattern,int nsel)
{
    return lis_native_isai_row_quality(i,upper,cap,target,counts,indices,values,di,
        seen,touched,res,stamp,work,parallel,mj,mv,pattern,nsel,NULL);
}


/* Optional fixed-pattern least squares, deliberately small and bounded.
 * Columns of the tall QR problem are rows of the native triangular factor.
 * Scale columns, use twice-orthogonalized MGS, reject poorly conditioned
 * candidates, and verify both defects directly in native coordinates.
 * Existing greedy coefficients are kept on any rejection; the old pattern
 * and its independent work budget are untouched. */
#define LIS_NATIVE_ISAI_LS_CAP 8
#define LIS_NATIVE_ISAI_LS_WIDTH 256
#define LIS_NATIVE_ISAI_LS_WORK UINT64_C(200000000)
static inline int lis_native_isai_ls_charge(uint64_t *work,uint64_t cost,uint64_t limit)
{
    if(*work>limit || cost>limit-*work)return 0;
    *work+=cost;return 1;
}
static inline int lis_native_isai_ls_row_limit(int i,int upper,int count,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *seen,double *slots,int *stamp,const int *mj,double *mv,double *defect,
    uint64_t *work,uint64_t limit)
{
    double q[LIS_NATIVE_ISAI_LS_CAP][LIS_NATIVE_ISAI_LS_WIDTH];
    double r[LIS_NATIVE_ISAI_LS_CAP][LIS_NATIVE_ISAI_LS_CAP]={{0}};
    double scale[LIS_NATIVE_ISAI_LS_CAP],y[LIS_NATIVE_ISAI_LS_CAP],x[LIS_NATIVE_ISAI_LS_CAP];
    double before[LIS_NATIVE_ISAI_LS_WIDTH],after[LIS_NATIVE_ISAI_LS_WIDTH];
    double oldnorm=0.,newnorm=0.;
    int j,k,h,t,pass,width=1,slot;
    uint64_t raw=0;
    if(count<1 || count>LIS_NATIVE_ISAI_LS_CAP || !isfinite(*defect) || *defect<=1e-14)return 0;
    for(j=0;j<count;++j) {
        k=mj[j];
        if(counts[k]>=LIS_NATIVE_ISAI_LS_WIDTH)return 0;
        raw+=(uint64_t)counts[k]+1;
    }
    if(!lis_native_isai_ls_charge(work,4*raw,limit))return -1;
    ++*stamp;seen[i]=*stamp;slots[i]=0.;
    for(j=0;j<count;++j) {
        k=mj[j];
        if(seen[k]!=*stamp) {
            if(width==LIS_NATIVE_ISAI_LS_WIDTH)return 0;
            seen[k]=*stamp;slots[k]=(double)width++;
        }
        for(t=0;t<counts[k];++t) {
            h=indices[k][t];
            if(seen[h]!=*stamp) {
                if(width==LIS_NATIVE_ISAI_LS_WIDTH)return 0;
                seen[h]=*stamp;slots[h]=(double)width++;
            }
        }
    }
    /* Charge a conservative dense-operation estimate before QR. The
     * independent limit includes assembly and direct verification visits. */
    if(!lis_native_isai_ls_charge(work,(uint64_t)width*(8*count*count+16*count+8)
                                   +4*(uint64_t)count*count+4*raw,limit))return -1;
    for(j=0;j<count;++j) {
        k=mj[j];
        memset(q[j],0,(size_t)width*sizeof(double));
        q[j][(int)slots[k]]=upper?1./di[k]:1.;
        for(t=0;t<counts[k];++t)
            q[j][(int)slots[indices[k][t]]]+=values[k][t];
        scale[j]=0.;
        for(t=0;t<width;++t)scale[j]=hypot(scale[j],q[j][t]);
        if(!isfinite(scale[j]) || scale[j]<=0.)return 0;
        for(t=0;t<width;++t)q[j][t]/=scale[j];
        for(pass=0;pass<2;++pass)for(h=0;h<j;++h) {
            double dot=0.;
            for(t=0;t<width;++t)dot+=q[h][t]*q[j][t];
            r[h][j]+=dot;
            for(t=0;t<width;++t)q[j][t]-=dot*q[h][t];
        }
        r[j][j]=0.;
        for(t=0;t<width;++t)r[j][j]=hypot(r[j][j],q[j][t]);
        if(!isfinite(r[j][j]) || r[j][j]<1e-10)return 0;
        for(t=0;t<width;++t)q[j][t]/=r[j][j];
        y[j]=q[j][0]; /* slot zero is the target row */
    }
    for(j=count-1;j>=0;--j) {
        for(h=j+1;h<count;++h)y[j]-=r[j][h]*y[h];
        y[j]/=r[j][j];
        x[j]=y[j]/scale[j];
        if(!isfinite(y[j]) || !isfinite(x[j]))return 0;
    }
    memset(before,0,(size_t)width*sizeof(double));
    memset(after,0,(size_t)width*sizeof(double));
    before[0]=after[0]=1.;
    for(j=0;j<count;++j) {
        double diag;
        k=mj[j];diag=upper?1./di[k]:1.;
        slot=(int)slots[k];
        before[slot]-=mv[j]*diag;after[slot]-=x[j]*diag;
        for(t=0;t<counts[k];++t) {
            slot=(int)slots[indices[k][t]];
            before[slot]-=mv[j]*values[k][t];
            after[slot]-=x[j]*values[k][t];
        }
    }
    for(t=0;t<width;++t) {
        oldnorm=hypot(oldnorm,before[t]);newnorm=hypot(newnorm,after[t]);
    }
    if(!isfinite(oldnorm) || !isfinite(newnorm) ||
       !(newnorm<oldnorm*(1.-1e-12)))return 0;
    memcpy(mv,x,(size_t)count*sizeof(double));
    *defect=newnorm;
    return 1;
}

static inline int lis_native_isai_ls_row(int i,int upper,int count,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *seen,double *slots,int *stamp,const int *mj,double *mv,double *defect,
    uint64_t *work)
{
    return lis_native_isai_ls_row_limit(i,upper,count,counts,indices,values,di,
        seen,slots,stamp,mj,mv,defect,work,LIS_NATIVE_ISAI_LS_WORK);
}
/* Fixed deterministic ranking, ties resolved by native row index.
 * A local defect is a heuristic, not a physical Krylov convergence bound. */
typedef struct { double defect; int row; } lis_native_isai_ls_candidate;
static inline int lis_native_isai_ls_compare(const void *av,const void *bv)
{
    const lis_native_isai_ls_candidate *a=av,*b=bv;
    if(a->defect>b->defect)return -1;
    if(a->defect<b->defect)return 1;
    return (a->row>b->row)-(a->row<b->row);
}

/* Return success only after all rows are complete. Caller owns output.
 * Parallel rows occupy disjoint n*cap slots; compact in ascending row order
 * only after every worker succeeds. No additional n*cap staging allocation. */
#define LIS_NATIVE_ISAI_THREADS 16
#ifdef _OPENMP
#include <omp.h>
#endif
static inline int lis_native_isai_rows_impl(int n,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *mp,int *mj,double *mv,uint64_t *visits,int threads,int *actual,
    int frozen_nnz,uint64_t initial_work)
{
    int i,k,c,used=0,ok=0;
    uint64_t work=initial_work;
    const char *quality_option=getenv("LIS_OPENCL_ISAI_DIAG");
    int quality=quality_option && !strcmp(quality_option,"1") && !frozen_nnz;
    int ls=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_LS"),0,0,2);
    int ls_pct=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_LS_BUDGET_PCT"),100,1,100);
    uint64_t ls_work=0,ls_limit;
    int ls_attempts=0,ls_improved=0,ls_budget_skips=0;
    if(ls_pct<0)return 0;
    ls_limit=LIS_NATIVE_ISAI_LS_WORK*(uint64_t)ls_pct/100;
    *visits=initial_work;*actual=0;
    if(ls<0 || (ls && (threads!=1 || frozen_nnz || cap>LIS_NATIVE_ISAI_LS_CAP)))return 0;
    if(initial_work>LIS_NATIVE_ISAI_WORK || frozen_nnz<0)return 0;
    if(threads<1 || threads>LIS_NATIVE_ISAI_THREADS)return 0;
#ifndef _OPENMP
    threads=1;
#endif
    if(cap<1 || cap>LIS_NATIVE_ISAI_CAP || n<=0 || n>=INT_MAX/cap ||
       (uint64_t)n*(threads*(2*sizeof(int)+sizeof(double))+
           (ls==2?sizeof(lis_native_isai_ls_candidate):0))>LIS_NATIVE_ISAI_BYTES ||
       !counts || !indices || !values || !di || !mp || !mj || !mv ||
       !isfinite(target) || target<0. || target>1.)return 0;
    for(i=0;i<n;++i){
        if(counts[i]<0 || (counts[i] && (!indices[i] || !values[i])) ||
           !isfinite(di[i]) || di[i]==0. ||
           !lis_native_isai_charge(&work,(uint64_t)counts[i]+1))goto done;
        for(k=0;k<counts[i];++k){
            c=indices[i][k];
            if(c<0 || c>=n || (upper?c<=i:c>=i) || !isfinite(values[i][k]))goto done;
        }
    }
    if(frozen_nnz) {
        if(frozen_nnz<n || frozen_nnz>n*cap || mp[0]!=0 || mp[n]!=frozen_nnz)goto done;
        for(i=0;i<n;++i) {
            int start=mp[i],end=mp[i+1],diag=0;
            if(start<0 || end<=start || end>frozen_nnz || end-start>cap ||
               !lis_native_isai_charge(&work,(uint64_t)(end-start)))goto done;
            for(k=start;k<end;++k) {
                c=mj[k];
                if(c<0 || c>=n || (upper?c<i:c>i) || (k>start && c<=mj[k-1]))goto done;
                if(c==i)diag=1;
            }
            if(!diag)goto done;
        }
    }else mp[0]=0;
    if(threads==1) {
        int *seen=calloc((size_t)n,sizeof(int)),*touched=malloc((size_t)n*sizeof(int)),stamp=0;
        double *res=malloc((size_t)n*sizeof(double));
        lis_native_isai_ls_candidate *ranked=ls==2?malloc((size_t)n*sizeof(*ranked)):NULL;
        int above=0,at_cap=0,cap_above=0,worst=0;
        double defect_norm=0.,max_defect=0.;
        *actual=1;
        if(seen && touched && res && (ls!=2 || ranked)) {
            for(i=0;i<n;++i) {
                int start=frozen_nnz?mp[i]:used;
                double defect=0.;
                int count=lis_native_isai_row_quality(i,upper,cap,target,counts,indices,values,di,
                    seen,touched,res,&stamp,&work,0,mj+start,mv+start,
                    frozen_nnz?mj+start:NULL,frozen_nnz?mp[i+1]-start:0,(quality||ls)?&defect:NULL);
                if(!count)break;
                if(ls==1 && defect>1e-14) {
                    int refined=lis_native_isai_ls_row_limit(i,upper,count,counts,indices,values,di,
                        seen,res,&stamp,mj+start,mv+start,&defect,&ls_work,ls_limit);
                    ++ls_attempts;
                    ls_improved+=refined>0;ls_budget_skips+=refined<0;
                }
                if(ls==2) { ranked[i].row=i;ranked[i].defect=defect; }
                if(quality && ls!=2) {
                    above+=defect>target;at_cap+=count==cap;
                    cap_above+=(count==cap && defect>target);
                    defect_norm=hypot(defect_norm,defect);
                    if(defect>max_defect){max_defect=defect;worst=i;}
                }
                if(!frozen_nnz){used+=count;mp[i+1]=used;}
            }
            ok=i==n;
            if(ok && ls==2) {
                qsort(ranked,(size_t)n,sizeof(*ranked),lis_native_isai_ls_compare);
                for(k=0;k<n;++k) {
                    int row=ranked[k].row,start=mp[row],count=mp[row+1]-start;
                    double defect=ranked[k].defect;
                    if(defect>1e-14) {
                        int refined=lis_native_isai_ls_row_limit(row,upper,count,counts,indices,values,di,
                            seen,res,&stamp,mj+start,mv+start,&defect,&ls_work,ls_limit);
                        ++ls_attempts;
                        ls_improved+=refined>0;ls_budget_skips+=refined<0;
                    }
                    if(quality) {
                        above+=defect>target;at_cap+=count==cap;
                        cap_above+=(count==cap && defect>target);
                        defect_norm=hypot(defect_norm,defect);
                        if(defect>max_defect || (defect==max_defect && row<worst)){
                            max_defect=defect;worst=row;
                        }
                    }
                }
            }
            if(ls && ok && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI LS policy upper=%d mode=%d budget_pct=%d limit=%llu\n",
                upper,ls,ls_pct,(unsigned long long)ls_limit);
            if(ls && ok && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI fixed-pattern LS upper=%d rows=%d attempts=%d improved=%d budget_skips=%d work=%llu\n",
                upper,n,ls_attempts,ls_improved,ls_budget_skips,(unsigned long long)ls_work);
            if(quality && ok && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI row quality upper=%d rows=%d cap=%d target=%.17g met=%d above=%d at_cap=%d cap_above=%d rms=%.17g max=%.17g worst_row=%d\n",
                upper,n,cap,target,n-above,above,at_cap,cap_above,defect_norm/sqrt((double)n),max_defect,worst);
        }
        free(seen);free(touched);free(res);free(ranked);
    }
#ifdef _OPENMP
    else {
        if(quality && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI row quality unavailable for parallel builder; use one build thread\n");
        ok=1;
#pragma omp parallel num_threads(threads) reduction(&:ok)
        {
            int *seen=calloc((size_t)n,sizeof(int)),*touched=malloc((size_t)n*sizeof(int)),stamp=0;
            double *res=malloc((size_t)n*sizeof(double));
            int local_ok=seen && touched && res;
#pragma omp single
            *actual=omp_get_num_threads();
#pragma omp for schedule(static)
            for(i=0;i<n;++i) {
                if(local_ok) {
                    size_t start=frozen_nnz?(size_t)mp[i]:(size_t)i*cap;
                    int count=lis_native_isai_row(i,upper,cap,target,counts,indices,values,di,
                        seen,touched,res,&stamp,&work,1,mj+start,mv+start,
                        frozen_nnz?mj+start:NULL,frozen_nnz?mp[i+1]-(int)start:0);
                    if(!count)local_ok=0;
                    else if(!frozen_nnz)mp[i+1]=count;
                }
            }
            ok&=local_ok;
            free(seen);free(touched);free(res);
        }
        if(!ok || work>LIS_NATIVE_ISAI_WORK){ok=0;goto done;}
        for(i=0;!frozen_nnz && i<n;++i) {
            size_t start=(size_t)i*cap;
            int count=mp[i+1];
            if((size_t)used!=start) {
                memmove(mj+used,mj+start,(size_t)count*sizeof(int));
                memmove(mv+used,mv+start,(size_t)count*sizeof(double));
            }
            used+=count;mp[i+1]=used;
        }
    }
#endif
done:
    *visits=work>LIS_NATIVE_ISAI_WORK?LIS_NATIVE_ISAI_WORK:work;
    return ok;
}
static inline int lis_native_isai_rows_threads(int n,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *mp,int *mj,double *mv,uint64_t *visits,int threads,int *actual)
{
    return lis_native_isai_rows_impl(n,upper,cap,target,counts,indices,values,di,
        mp,mj,mv,visits,threads,actual,0,0);
}
static inline int lis_native_isai_rows(int n,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *mp,int *mj,double *mv,uint64_t *visits)
{
    int actual;
    return lis_native_isai_rows_threads(n,upper,cap,target,counts,indices,values,di,
        mp,mj,mv,visits,1,&actual);
}
/* Encode a finite normalized magnitude <= 1 to binary16, RNE, independent
 * of the host rounding mode for the integer rounding step. */
static inline uint16_t lis_native_isai_half(double a)
{
    double b=fabs(a),v,base,frac;
    int e,code;
    if(b<0x1p-14){v=ldexp(b,24);code=0;}
    else {frexp(b,&e);code=(e+14)*1024;v=ldexp(b,11-e)-1024.;}
    base=floor(v);frac=v-base;
    code+=(int)base+(frac>.5 || (frac==.5 && ((int)base&1)));
    return (uint16_t)(code | (signbit(a)?0x8000:0));
}
/* Direct round-to-nearest-even from binary64 to normalized BF16.
 * Input is finite and |a|<=1. No intermediate float (double rounding).
 * Only coefficients are compact; all solver arithmetic remains FP64. */
static inline uint16_t lis_native_isai_bf16(double a)
{
    double b=fabs(a),v,base,frac;
    int e,code;
    if(b<0x1p-126){v=ldexp(b,133);code=0;}
    else {frexp(b,&e);code=(e+126)*128;v=ldexp(b,8-e)-128.;}
    base=floor(v);frac=v-base;
    code+=(int)base+(frac>.5 || (frac==.5 && ((int)base&1)));
    return (uint16_t)(code | (signbit(a)?0x8000:0));
}
static inline double lis_native_isai_bf16_value(uint16_t h)
{
    unsigned e=(h>>7)&255u,m=h&127u;
    double v=e==255u?(m?NAN:INFINITY):e?ldexp((double)(128u+m),(int)e-134):ldexp((double)m,-133);
    return (h&0x8000u)?-v:v;
}
static inline int lis_native_isai_pack(int n,int mode,const int *mp,const int *mj,
    const double *mv,void *packed,int16_t *scale)
{
    if(mode<1 || mode>3)return 0;
    for(int i=0;i<n;++i){
        double max=0.;int e=0,diag=0;
        for(int j=mp[i];j<mp[i+1];++j)if(fabs(mv[j])>max)max=fabs(mv[j]);
        if(!isfinite(max)||max==0.)return 0;
        frexp(max,&e);scale[i]=(int16_t)e;
        for(int j=mp[i];j<mp[i+1];++j){
            double a=ldexp(mv[j],-e),d;
            if(!isfinite(a)||fabs(a)>1.)return 0;
            if(mode==1){
                float v=(float)a;
                ((float *)packed)[j]=v;d=ldexp((double)v,e);
            }else{
                uint16_t v=mode==3?lis_native_isai_bf16(a):lis_native_isai_half(a);
                ((uint16_t *)packed)[j]=v;
                d=ldexp(mode==3?lis_native_isai_bf16_value(v):lis_opencl_half_value(v),e);
            }
            if(!isfinite(d))return 0;
            if(mj[j]==i){if(d==0.)return 0;diag=1;}
        }
        if(!diag)return 0;
    }
    return 1;
}
static inline int lis_native_isai_upload_values(lis_opencl_state *s,int n,const int *mp,
    const int *mj,const double *mv,cl_mem *values_out,cl_mem *scale_out)
{
    lis_opencl_ilu *p=&s->ilu;
    void *packed=NULL;
    int16_t *scale=NULL,zero=0;
    cl_mem values=NULL,scales=NULL;
    size_t item=p->isai_storage>=2?sizeof(uint16_t):p->isai_storage==1?sizeof(float):sizeof(double);
    int ok=0;
    if(p->isai_storage){
        packed=malloc((size_t)mp[n]*item);scale=malloc((size_t)n*sizeof(*scale));
        if(!packed || !scale || !lis_native_isai_pack(n,p->isai_storage,mp,mj,mv,packed,scale))goto done;
        scales=lis_opencl_const_buffer(s,(size_t)n*sizeof(*scale),scale);
    }else if(p->isai_lanes>1){
        scales=lis_opencl_const_buffer(s,sizeof(zero),&zero);
    }
    values=lis_opencl_const_buffer(s,(size_t)mp[n]*item,packed?packed:mv);
    if(!values || ((p->isai_storage || p->isai_lanes>1) && !scales))goto done;
    *values_out=values;*scale_out=scales;values=scales=NULL;ok=1;
done:
    if(values)s->cl.clReleaseMemObject(values);
    if(scales)s->cl.clReleaseMemObject(scales);
    free(packed);free(scale);return ok;
}
static inline int lis_native_isai_factor(lis_opencl_state *s,int n,int upper,int cap,double target,int threads,
    const int *counts,int *const *indices,double *const *values,const double *di,uint64_t initial_work)
{
    lis_opencl_ilu *p=&s->ilu;
    int *mp=NULL,*mj=NULL,ok=0;
    double *mv=NULL;
    size_t item=p->isai_storage>=2?sizeof(uint16_t):p->isai_storage==1?sizeof(float):sizeof(double);
    size_t capacity=(size_t)n*cap;
    uint64_t visits=initial_work;int actual=0;
    mp=malloc(((size_t)n+1)*sizeof(int));mj=malloc(capacity*sizeof(int));mv=malloc(capacity*sizeof(double));
    if(!mp || !mj || !mv)goto done;
    if(!lis_native_isai_rows_impl(n,upper,cap,target,counts,indices,values,di,mp,mj,mv,&visits,threads,&actual,0,initial_work))goto done;
    p->isai_csr[upper][0]=lis_opencl_const_buffer(s,((size_t)n+1)*sizeof(int),mp);
    p->isai_csr[upper][1]=lis_opencl_const_buffer(s,(size_t)mp[n]*sizeof(int),mj);
    if(!p->isai_csr[upper][0] || !p->isai_csr[upper][1] ||
       !lis_native_isai_upload_values(s,n,mp,mj,mv,&p->isai_csr[upper][2],&p->isai_scale[upper]))goto done;
    p->isai_payload[upper]=((size_t)n+1)*sizeof(int)+(size_t)mp[n]*(sizeof(int)+item)+
        (p->isai_storage?(size_t)n*sizeof(int16_t):p->isai_lanes>1?sizeof(int16_t):0);
    p->isai_nnz[upper]=mp[n];ok=1;
done:
    if(lis_opencl_verbose() && threads>1)fprintf(stderr,"LIS OpenCL: ISAI builder requested=%d actual=%d upper=%d\n",threads,actual,upper);
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native ISAI factor upper=%d cap=%d nnz=%d visits=%llu status=%s\n",
        upper,cap,p->isai_nnz[upper],(unsigned long long)visits,ok?"ok":"rejected");
    free(mp);free(mj);free(mv);return ok;
}
/* Exact byte stream: policy, reciprocal diagonal, then each factor row's
 * count, column indices and coefficients in native order. Maps and scales
 * outside the factors are freshly validated/uploaded by setup_packed.
 * The bounded walker supports sizing, matching and writing without a
 * temporary key allocation on hits; no address or hash is an identity. */
static inline int lis_native_isai_key_part(unsigned char *key,size_t *offset,
    size_t limit,const void *src,size_t bytes,int write)
{
    if(*offset>limit || bytes>limit-*offset || (bytes && !src))return 0;
    if(key && bytes) {
        if(write==1)memcpy(key+*offset,src,bytes);
        else if(write==0 && memcmp(key+*offset,src,bytes))return 0;
    }
    *offset+=bytes;return 1;
}
static inline size_t lis_native_isai_key(unsigned char *key,size_t limit,int write,
    const int policy[6],const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    int n=policy[0],k,i;
    size_t off=0;
    if(n<=0 || (size_t)n>limit/sizeof(double) || !lc || !li || !lv ||
       !uc || !ui || !uv || !di)return 0;
    /* mode 2 compares structure/policy while skipping numerical bytes. */
    if(!lis_native_isai_key_part(key,&off,limit,policy,6*sizeof(int),write==2?0:write) ||
       !lis_native_isai_key_part(key,&off,limit,di,(size_t)n*sizeof(double),write))return 0;
    for(k=0;k<2;++k) {
        const int *counts=k?uc:lc;
        int *const *idx=k?ui:li;
        double *const *val=k?uv:lv;
        for(i=0;i<n;++i) {
            int m=counts[i];
            if(m<0 || m>(k?n-1-i:i) || (size_t)m>limit/sizeof(double) ||
               !lis_native_isai_key_part(key,&off,limit,&m,sizeof(m),write==2?0:write) ||
               !lis_native_isai_key_part(key,&off,limit,idx[i],(size_t)m*sizeof(int),write==2?0:write) ||
               !lis_native_isai_key_part(key,&off,limit,val[i],(size_t)m*sizeof(double),write))return 0;
        }
    }
    return off;
}
/* Compare numeric bytes only after exact structural matching. Symmetric
 * relative change is bounded in [0,2], with no overflow on finite inputs.
 * Zero crossings are conservatively large changes. This is a policy
 * screen, not an estimate of condition number or convergence. */
static inline int lis_native_isai_drift_part(const unsigned char *key,size_t *off,
    size_t limit,const double *values,size_t n,double *worst)
{
    size_t j;
    if(*off>limit || n>(limit-*off)/sizeof(double) || (n && !values))return 0;
    for(j=0;j<n;++j) {
        double old,now=values[j],scale,d;
        memcpy(&old,key+*off+j*sizeof(double),sizeof(double));
        if(!isfinite(old) || !isfinite(now))return 0;
        scale=fmax(fabs(old),fabs(now));
        d=scale?fabs(old/scale-now/scale):0.;
        if(d>*worst)*worst=d;
    }
    *off+=n*sizeof(double);return 1;
}
static inline int lis_native_isai_drift(const lis_opencl_isai_cache *c,const int policy[6],
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di,double *worst)
{
    size_t off=6*sizeof(int);
    int n=policy[0],k,i;
    *worst=0.;
    if(!c->key || c->bytes>LIS_OPENCL_ISAI_CACHE_BYTES ||
       lis_native_isai_key(c->key,c->bytes,2,policy,lc,li,lv,uc,ui,uv,di)!=c->bytes ||
       !lis_native_isai_drift_part(c->key,&off,c->bytes,di,(size_t)n,worst))return 0;
    for(k=0;k<2;++k) {
        const int *counts=k?uc:lc;double *const *val=k?uv:lv;
        for(i=0;i<n;++i) {
            size_t skip=((size_t)counts[i]+1)*sizeof(int);
            if(off>c->bytes || skip>c->bytes-off)return 0;
            off+=skip;
            if(!lis_native_isai_drift_part(c->key,&off,c->bytes,val[i],(size_t)counts[i],worst))return 0;
        }
    }
    return off==c->bytes;
}
static inline int lis_native_isai_cache_take(lis_opencl_state *s,const int policy[6],
    int refresh_enabled,int refresh_pct,const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    lis_opencl_isai_cache *c=&s->isai_cache;
    lis_opencl_ilu *p=&s->ilu;
    int k,j;
    if(!lis_opencl_isai_cache_requested(s) || !c->key ||
       c->bytes>LIS_OPENCL_ISAI_CACHE_BYTES ||
       lis_native_isai_key(c->key,c->bytes,0,policy,lc,li,lv,uc,ui,uv,di)!=c->bytes)goto miss;
    /* A frozen pattern need not equal a fresh adaptive pattern. Do not
     * reuse it after disabling refresh or tightening its defect policy. */
    if(c->refreshed && (!refresh_enabled || refresh_pct<c->refresh_pct)) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI cached refresh policy incompatible\n");
        goto miss;
    }
    for(k=0;k<2;++k) {
        for(j=0;j<3;++j)if(!c->csr[k][j])goto miss;
        if((p->isai_storage || p->isai_lanes>1) && !c->scale[k])goto miss;
    }
    for(k=0;k<2;++k) {
        for(j=0;j<3;++j){p->isai_csr[k][j]=c->csr[k][j];c->csr[k][j]=NULL;}
        p->isai_scale[k]=c->scale[k];c->scale[k]=NULL;
        p->isai_nnz[k]=c->nnz[k];p->isai_payload[k]=c->payload[k];
    }
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: exact ISAI cache hit\n");
    return 1;
miss:
    /* The caller can attempt a bounded frozen-pattern numeric refresh. */
    if(lis_opencl_isai_cache_requested(s) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: exact ISAI cache miss\n");
    return 0;
}
/* Device numeric refresh: the native factors are validated and uploaded
 * transiently; immutable inverse ptr/idx remain on device. No inverse
 * coefficients or patterns are downloaded. A failed trial owns only
 * private output. Charge an upper bound on row visits, including
 * validation, before launching, and retain it on rejection. */
static inline int lis_native_isai_device_factor(lis_opencl_state *s,int n,int upper,int cap,int nnz,
    double target,const int *counts,int *const *indices,double *const *values,const double *di,
    cl_mem mp,cl_mem mj,uint64_t extra_limit,uint64_t *spent,cl_mem *out)
{
    int i,j,total=0,maxrow=0,off=0,ok=0,enqueued=0;
    int *tp=NULL,*tj=NULL,*status=NULL;
    double *tv=NULL;
    int dummy_i=0;double dummy_v=0.;
    cl_mem buf[6]={NULL,NULL,NULL,NULL,NULL,NULL},args[8];
    cl_kernel kernel=NULL;
    cl_int err;
    uint64_t bound,extra;
    size_t global;
    *spent=0;
    if(!out || *out || n<=0 || cap<1 || cap>LIS_NATIVE_ISAI_CAP || n>=INT_MAX/cap ||
       nnz<n || nnz>n*cap || !counts || !indices || !values || !di || !mp || !mj ||
       !isfinite(target) || target<0. || target>1.)return 0;
    for(i=0;i<n;++i) {
        int m=counts[i];
        if(m<0 || m>INT_MAX-total || (m && (!indices[i] || !values[i])))return 0;
        total+=m;if(m>maxrow)maxrow=m;
    }
    /* n*cap is already int-bounded; the following product fits uint64. */
    bound=(uint64_t)n+total+(uint64_t)nnz*((uint64_t)maxrow+2);
    extra=2*((uint64_t)(n+1)*sizeof(int)+(uint64_t)(total?total:1)*(sizeof(int)+sizeof(double))+
        (uint64_t)n*(sizeof(double)+sizeof(int)))+(uint64_t)nnz*sizeof(double);
    if(bound>LIS_NATIVE_ISAI_WORK || extra>extra_limit || extra>SIZE_MAX)return 0;
    *spent=bound;
    for(i=0;i<n;++i) {
        if(!isfinite(di[i]) || di[i]==0.)goto done;
        for(j=0;j<counts[i];++j) {
            int col=indices[i][j];
            if(col<0 || col>=n || (upper?col<=i:col>=i) || !isfinite(values[i][j]))goto done;
        }
    }
    kernel=lis_opencl_optional_kernel(s,"lis_isai_refresh_fp64",&err);
    if(!kernel || err!=CL_SUCCESS)goto done;
    tp=malloc(((size_t)n+1)*sizeof(int));status=malloc((size_t)n*sizeof(int));
    if(total){tj=malloc((size_t)total*sizeof(int));tv=malloc((size_t)total*sizeof(double));}
    if(!tp || !status || (total && (!tj || !tv)))goto done;
    tp[0]=0;
    for(i=0;i<n;++i) {
        int m=counts[i];
        if(m) {
            memcpy(tj+off,indices[i],(size_t)m*sizeof(int));
            memcpy(tv+off,values[i],(size_t)m*sizeof(double));
        }
        off+=m;tp[i+1]=off;status[i]=-1;
    }
    buf[0]=lis_opencl_const_buffer(s,((size_t)n+1)*sizeof(int),tp);
    buf[1]=lis_opencl_const_buffer(s,(size_t)(total?total:1)*sizeof(int),total?tj:&dummy_i);
    buf[2]=lis_opencl_const_buffer(s,(size_t)(total?total:1)*sizeof(double),total?tv:&dummy_v);
    buf[3]=lis_opencl_const_buffer(s,(size_t)n*sizeof(double),di);
    buf[4]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)nnz*sizeof(double),NULL,&err);
    if(err!=CL_SUCCESS || !buf[4])goto done;
    buf[5]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,(size_t)n*sizeof(int),status,&err);
    if(err!=CL_SUCCESS || !buf[5])goto done;
    for(i=0;i<6;++i)if(!buf[i])goto done;
    if(s->cl.clSetKernelArg(kernel,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,1,sizeof(cl_int),&upper)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,2,sizeof(cl_int),&cap)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,3,sizeof(cl_int),&nnz)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,4,sizeof(cl_double),&target)!=CL_SUCCESS)goto done;
    args[0]=buf[0];args[1]=buf[1];args[2]=buf[2];args[3]=buf[3];
    args[4]=mp;args[5]=mj;args[6]=buf[4];args[7]=buf[5];
    for(i=0;i<8;++i)if(s->cl.clSetKernelArg(kernel,(cl_uint)(i+5),sizeof(cl_mem),&args[i])!=CL_SUCCESS)goto done;
    global=(size_t)n;enqueued=1;
    /* This optional operation writes only private candidate buffers.
     * Drain before any fallback, never retry against a broken queue. */
    if(s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS ||
       s->cl.clEnqueueReadBuffer(s->queue,buf[5],CL_TRUE,0,(size_t)n*sizeof(int),status,0,NULL,NULL)!=CL_SUCCESS)goto done;
    for(i=0;i<n;++i)if(status[i]!=0)goto done;
    *out=buf[4];buf[4]=NULL;ok=1;
done:
    if(enqueued && !ok && s->cl.clFinish(s->queue)!=CL_SUCCESS)s->disabled=1;
    for(i=0;i<6;++i)if(buf[i])s->cl.clReleaseMemObject(buf[i]);
    if(kernel)s->cl.clReleaseKernel(kernel);
    free(tp);free(tj);free(tv);free(status);
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI device refresh factor upper=%d visits_bound=%llu status=%s\n",
        upper,(unsigned long long)*spent,ok?"ok":"rejected");
    return ok;
}

/* Numeric refresh uses the actual cached inverse pattern, read back only
 * after exact factor structure/policy comparison. New values/scales are
 * private until both factors succeed. Keep existing immutable CSR ptr/idx
 * buffers; never publish an old numerical key with refreshed coefficients.
 * Charge failed refresh work against the subsequent full builder. */
static inline int lis_native_isai_cache_refresh(lis_opencl_state *s,const int policy[6],
    int threads,int max_pct,int device_refresh,uint64_t setup_bytes,uint64_t spent[2],
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    lis_opencl_isai_cache *c=&s->isai_cache;
    lis_opencl_ilu *p=&s->ilu;
    cl_mem values[2]={NULL,NULL},scales[2]={NULL,NULL};
    int n=policy[0],k,ok=0;
    if(!lis_opencl_isai_cache_requested(s) || !c->key || c->bytes>LIS_OPENCL_ISAI_CACHE_BYTES ||
       setup_bytes+(uint64_t)c->bytes+c->payload[0]+c->payload[1]>LIS_NATIVE_ISAI_BYTES ||
       lis_native_isai_key(c->key,c->bytes,2,policy,lc,li,lv,uc,ui,uv,di)!=c->bytes)return 0;
    if(device_refresh && p->isai_storage && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: ISAI device refresh unsupported for packed storage; using host refresh\n");
    for(k=0;k<2;++k) {
        int cap=policy[k+1],nnz=c->nnz[k],actual=0,accepted=0;
        int *mp=NULL,*mj=NULL;double *mv=NULL;
        if(nnz<n || nnz>n*cap || !c->csr[k][0] || !c->csr[k][1] || !c->csr[k][2])goto done;
        if(device_refresh && !p->isai_storage) {
            uint64_t extra=LIS_NATIVE_ISAI_BYTES-setup_bytes-c->bytes-c->payload[0]-c->payload[1];
            int16_t zero=0;
            accepted=lis_native_isai_device_factor(s,n,k,cap,nnz,max_pct*.01,
                k?uc:lc,k?ui:li,k?uv:lv,di,c->csr[k][0],c->csr[k][1],extra,&spent[k],&values[k]);
            if(accepted && p->isai_lanes>1) {
                scales[k]=lis_opencl_const_buffer(s,sizeof(zero),&zero);
                accepted=scales[k]!=NULL;
            }
            if(!accepted)goto done;
            continue;
        }
        mp=malloc(((size_t)n+1)*sizeof(int));mj=malloc((size_t)nnz*sizeof(int));
        mv=malloc((size_t)nnz*sizeof(double));
        if(mp && mj && mv &&
           s->cl.clEnqueueReadBuffer(s->queue,c->csr[k][0],CL_TRUE,0,((size_t)n+1)*sizeof(int),mp,0,NULL,NULL)==CL_SUCCESS &&
           s->cl.clEnqueueReadBuffer(s->queue,c->csr[k][1],CL_TRUE,0,(size_t)nnz*sizeof(int),mj,0,NULL,NULL)==CL_SUCCESS &&
           lis_native_isai_rows_impl(n,k,cap,max_pct*.01,k?uc:lc,k?ui:li,k?uv:lv,di,
               mp,mj,mv,&spent[k],threads,&actual,nnz,0) &&
           lis_native_isai_upload_values(s,n,mp,mj,mv,&values[k],&scales[k]))accepted=1;
        free(mp);free(mj);free(mv);
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI refresh factor upper=%d visits=%llu actual=%d status=%s\n",
            k,(unsigned long long)spent[k],actual,accepted?"ok":"rejected");
        if(!accepted)goto done;
    }
    for(k=0;k<2;++k) {
        p->isai_csr[k][0]=c->csr[k][0];c->csr[k][0]=NULL;
        p->isai_csr[k][1]=c->csr[k][1];c->csr[k][1]=NULL;
        p->isai_csr[k][2]=values[k];values[k]=NULL;
        p->isai_scale[k]=scales[k];scales[k]=NULL;
        p->isai_nnz[k]=c->nnz[k];p->isai_payload[k]=c->payload[k];
    }
    lis_opencl_isai_cache_release(&s->cl,c);ok=1;
    if(device_refresh && !p->isai_storage && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: ISAI device refresh accepted; inverse values resident, transient native factor uploads\n");
done:
    for(k=0;k<2;++k) {
        if(values[k])s->cl.clReleaseMemObject(values[k]);
        if(scales[k])s->cl.clReleaseMemObject(scales[k]);
    }
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI numeric refresh %s\n",ok?"accepted":"rejected; rebuilding");
    return ok;
}
static inline void lis_native_isai_cache_key(lis_opencl_state *s,const int policy[6],
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    lis_opencl_isai_cache *c=&s->isai_cache;
    lis_opencl_ilu *p=&s->ilu;
    size_t limit=LIS_OPENCL_ISAI_CACHE_BYTES,bytes;
    if(!lis_opencl_isai_cache_requested(s) || p->isai_payload[0]>=limit)return;
    limit-=p->isai_payload[0];
    if(p->isai_payload[1]>=limit)return;
    limit-=p->isai_payload[1];
    bytes=lis_native_isai_key(NULL,limit,0,policy,lc,li,lv,uc,ui,uv,di);
    if(!bytes)return;
    c->key=malloc(bytes);
    if(!c->key)return; /* optional; the ordinary ISAI trial remains valid */
    if(lis_native_isai_key(c->key,bytes,1,policy,lc,li,lv,uc,ui,uv,di)!=bytes) {
        free(c->key);c->key=NULL;return;
    }
    c->bytes=bytes;
}

/* v26 fixed-pattern numeric primitive, not a production ILU dispatcher.
 * A and the combined LU share sorted canonical CSR with one diagonal per
 * row. Caller supplies a row-normalized A. On success out receives the
 * combined factor only after independent host projected defect validation.
 * This intentionally does not implement a competing ParILUT fill policy. */
static inline int lis_opencl_parilu_numeric_seed(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int sweeps,double pivot,double tol,
    double *out,uint64_t *charged,double *defect,const double *seed,uint64_t limit)
{
    enum { ROW_CAP=128 };
    int i,q,k,z,sw,maxrow=0,ok=0,*diag=NULL,*status=NULL;
    double *candidate=NULL;
    uint64_t bound;
    size_t global;
    cl_mem b[7]={NULL,NULL,NULL,NULL,NULL,NULL,NULL},old=NULL,next=NULL,tmp;
    cl_kernel kernel=NULL;cl_int err;
    if(!charged || !defect)return 0;
    *charged=0;*defect=HUGE_VAL;
    if(!s || s->disabled || n<=0 || n>8192 || nnz<n || nnz>1000000 ||
       !p || !j || !a || !out || out==a || sweeps<1 || sweeps>32 ||
       !isfinite(pivot) || pivot<=0. || pivot>=1. ||
       !isfinite(tol) || tol<0. || tol>1. || p[0]!=0 || p[n]!=nnz)return 0;
    for(i=0;i<n;++i) {
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz || p[i+1]-p[i]>ROW_CAP)return 0;
        if(p[i+1]-p[i]>maxrow)maxrow=p[i+1]-p[i];
    }
    /* Up to 8 binary-search comparisons for <=128 columns, plus
     * arithmetic and status checks. Include final host verification. */
    bound=(uint64_t)(sweeps+1)*nnz*((uint64_t)maxrow*12+4)+2*(uint64_t)nnz;
    if(bound>LIS_NATIVE_ISAI_WORK || bound>limit)return 0;
    *charged=bound;
    diag=malloc((size_t)n*sizeof(int));status=malloc((size_t)n*sizeof(int));
    candidate=malloc((size_t)nnz*sizeof(double));
    if(!diag || !status || !candidate)goto done;
    for(i=0;i<n;++i) {
        diag[i]=-1;status[i]=-1;
        for(q=p[i];q<p[i+1];++q) {
            k=j[q];
            if(k<0 || k>=n || (q>p[i] && k<=j[q-1]) || !isfinite(a[q]) || fabs(a[q])>1.)goto done;
            if(k==i)diag[i]=q;
        }
        if(diag[i]<0 || fabs(a[diag[i]])<pivot)goto done;
    }
    for(i=0;i<n;++i)for(q=p[i];q<p[i+1];++q) {
        candidate[q]=seed?seed[q]:(j[q]<i?a[q]/a[diag[j[q]]]:a[q]);
        if(!isfinite(candidate[q]) || (j[q]==i && fabs(candidate[q])<pivot))goto done;
    }
    if(!lis_opencl_state_init(s))goto done;
    kernel=lis_opencl_optional_kernel(s,"lis_parilu0_sweep",&err);
    if(!kernel || err!=CL_SUCCESS)goto done;
    b[0]=lis_opencl_const_buffer(s,((size_t)n+1)*sizeof(int),p);
    b[1]=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(int),j);
    b[2]=lis_opencl_const_buffer(s,(size_t)n*sizeof(int),diag);
    b[3]=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(double),a);
    b[4]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,(size_t)nnz*sizeof(double),candidate,&err);
    if(!b[4] || err!=CL_SUCCESS)goto done;
    b[5]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)nnz*sizeof(double),NULL,&err);
    if(!b[5] || err!=CL_SUCCESS)goto done;
    b[6]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)n*sizeof(int),NULL,&err);
    if(!b[6] || err!=CL_SUCCESS)goto done;
    for(i=0;i<7;++i)if(!b[i])goto done;
    if(s->cl.clSetKernelArg(kernel,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(kernel,1,sizeof(cl_double),&pivot)!=CL_SUCCESS)goto done;
    for(i=0;i<4;++i)if(s->cl.clSetKernelArg(kernel,(cl_uint)i+2,sizeof(cl_mem),&b[i])!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(kernel,8,sizeof(cl_mem),&b[6])!=CL_SUCCESS)goto done;
    old=b[4];next=b[5];global=(size_t)n;
    for(sw=0;sw<sweeps;++sw) {
        for(i=0;i<n;++i)status[i]=-1;
        if(s->cl.clEnqueueWriteBuffer(s->queue,b[6],CL_TRUE,0,(size_t)n*sizeof(int),status,0,NULL,NULL)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,6,sizeof(cl_mem),&old)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,7,sizeof(cl_mem),&next)!=CL_SUCCESS ||
           s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS ||
           s->cl.clEnqueueReadBuffer(s->queue,b[6],CL_TRUE,0,(size_t)n*sizeof(int),status,0,NULL,NULL)!=CL_SUCCESS)goto done;
        for(i=0;i<n;++i)if(status[i]!=0)goto done;
        tmp=old;old=next;next=tmp;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,old,CL_TRUE,0,(size_t)nnz*sizeof(double),candidate,0,NULL,NULL)!=CL_SUCCESS)goto done;
    {
        double worst=0.;
        /* Independent host product on the original frozen pattern,
         * no use of the kernel's residual or status as convergence proof. */
        for(q=0;q<nnz;++q)if(!isfinite(candidate[q]))goto done;
        for(i=0;i<n;++i) {
            if(fabs(candidate[diag[i]])<pivot)goto done;
            for(q=p[i];q<p[i+1];++q) {
                int col=j[q],stop=col<i?col:i;
                double sum=col<i?candidate[q]*candidate[diag[col]]:candidate[q];
                for(z=p[i];z<p[i+1] && j[z]<stop;++z) {
                    k=j[z];
                    /* Independent restricted product with a bounded binary search. */
                    {
                        int lo=diag[k],hi=p[k+1];
                        while(lo<hi){int m=lo+(hi-lo)/2;if(j[m]<col)lo=m+1;else hi=m;}
                        if(lo<p[k+1] && j[lo]==col)sum+=candidate[z]*candidate[lo];
                    }
                }
                if(!isfinite(sum))goto done;
                if(fabs(a[q]-sum)>worst)worst=fabs(a[q]-sum);
            }
        }
        *defect=worst;
        if(worst>tol)goto done;
    }
    if(s->cl.clFinish(s->queue)!=CL_SUCCESS){s->disabled=1;goto done;}
    memcpy(out,candidate,(size_t)nnz*sizeof(double));ok=1;
done:
    if(!ok && s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)s->disabled=1;
    for(i=0;i<7;++i)if(b[i])s->cl.clReleaseMemObject(b[i]);
    if(kernel)s->cl.clReleaseKernel(kernel);
    free(diag);free(status);free(candidate);
    return ok;
}

static inline int lis_opencl_parilu0_numeric(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int sweeps,double pivot,double tol,
    double *out,uint64_t *charged,double *defect)
{
    return lis_opencl_parilu_numeric_seed(s,n,nnz,p,j,a,sweeps,pivot,tol,out,charged,defect,NULL,LIS_NATIVE_ISAI_WORK);
}

/* Sparse adaptive fill stage of the existing ParILUT reference. O(n)
 * stamped row scratch and O(n*cap) global candidates, no n*n arrays.
 * Deterministic local/global magnitude truncation; bounded merge sort.
 * This is a private factor-construction primitive, not solver dispatch. */
#define LIS_PARILUT_SPARSE_N 8192
#define LIS_PARILUT_SPARSE_CAP 32
typedef struct {int row,col;double value;} lis_parilut_candidate;
static inline int lis_parilut_before(lis_parilut_candidate a,lis_parilut_candidate b)
{
    double x=fabs(a.value),y=fabs(b.value);
    return x>y || (x==y && (a.row<b.row || (a.row==b.row && a.col<b.col)));
}
static inline int lis_parilut_row_before(lis_parilut_candidate a,lis_parilut_candidate b)
{ return a.row<b.row || (a.row==b.row && a.col<b.col); }
static inline void lis_parilut_insert(lis_parilut_candidate *a,int *n,int cap,lis_parilut_candidate v)
{
    int p=0,k;
    while(p<*n && !lis_parilut_before(v,a[p]))++p;
    if(p>=cap)return;
    if(*n<cap)++*n;
    for(k=*n-1;k>p;--k)a[k]=a[k-1];
    a[p]=v;
}
static inline int lis_parilut_sort(lis_parilut_candidate *a,lis_parilut_candidate *tmp,
    int n,int byrow,uint64_t *work)
{
    int width,i,j,k,l,m,e;
    for(width=1;width<n;width*=2){
        if(!lis_native_isai_charge(work,4*(uint64_t)n))return 0;
        for(l=0;l<n;l+=2*width){
            m=l+width;if(m>n)m=n;
            e=m+width;if(e>n)e=n;
            i=l;j=m;
            for(k=l;k<e;++k){
                if(j>=e || (i<m && (byrow?lis_parilut_row_before(a[i],a[j]):lis_parilut_before(a[i],a[j]))))
                    tmp[k]=a[i++];
                else tmp[k]=a[j++];
            }
        }
        memcpy(a,tmp,(size_t)n*sizeof(*a));
    }
    return 1;
}
static inline void lis_parilut_touch(int col,int tag,int *mark,int *list,int *nt,
    double *r,double *old)
{
    if(mark[col]!=tag){
        mark[col]=tag;list[(*nt)++]=col;r[col]=old[col]=0.;
    }
}
static inline int lis_opencl_parilut_sparse(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int cap,int fill,int sweeps,int cycles,
    double drop,double pivot,double tol,int capacity,int *op,int *oj,double *ov,
    int *out_nnz,uint64_t *charged,double *defect)
{
    int *fp=NULL,*fj=NULL,*diag=NULL,*mark=NULL,*list=NULL;
    double *fa=NULL,*lu=NULL,*seed=NULL,*r=NULL,*prior=NULL,*d=NULL;
    lis_parilut_candidate *lower=NULL,*upper=NULL,*tmp=NULL;
    lis_parilut_candidate local_l[LIS_PARILUT_SPARSE_CAP],local_u[LIS_PARILUT_SPARSE_CAP];
    uint64_t work=0,phase=0,extra;
    int i,k,q,z,c,cy,lo=0,up=0,ml,mu,nl,nu,ll,uu,count,limit,ok=0,nt,tag,il,iu,maxc;
    double final_defect=HUGE_VAL;
    if(!charged || !defect || !out_nnz)return 0;
    *charged=0;*defect=HUGE_VAL;*out_nnz=0;
    if(!s || s->disabled || n<1 || n>LIS_PARILUT_SPARSE_N || nnz<n ||
       !p || !j || !a || !op || !oj || !ov || op==p || oj==j || ov==a ||
       cap<1 || cap>LIS_PARILUT_SPARSE_CAP || fill<1 || fill>4 ||
       sweeps<1 || sweeps>32 || cycles<0 || cycles>4 ||
       !isfinite(drop) || drop<0. || drop>=1. ||
       !isfinite(pivot) || pivot<=0. || pivot>=1. ||
       !isfinite(tol) || tol<0. || tol>1. || p[0]!=0 || p[n]!=nnz)return 0;
    maxc=n*cap;limit=n*(2*cap+1);
    if(nnz>limit || capacity<nnz)return 0;
    for(i=0;i<n;++i){
        int l=0,u=0,found=0;
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz)return 0;
        for(q=p[i];q<p[i+1];++q){
            c=j[q];
            if(c<0 || c>=n || (q>p[i] && c<=j[q-1]) || !isfinite(a[q]) || fabs(a[q])>1.)return 0;
            if(c<i)++l;else if(c>i)++u;else if(fabs(a[q])>=pivot)found=1;
        }
        if(!found || l>cap || u>cap)return 0;
        lo+=l;up+=u;
    }
    ml=fill*lo;mu=fill*up;
    if(ml>maxc)ml=maxc;if(mu>maxc)mu=maxc;
    /* Include three candidate arrays, host factors, row workspace and
     * temporary device numeric phase payload, excluding driver overhead. */
    extra=3*(uint64_t)maxc*sizeof(*lower)+(uint64_t)limit*(3*sizeof(int)+8*sizeof(double))+
        (uint64_t)(n+1)*(8*sizeof(int)+4*sizeof(double));
    if(extra>UINT64_C(128)*1024*1024)return 0;
    fp=malloc(((size_t)n+1)*sizeof(int));fj=malloc((size_t)limit*sizeof(int));
    diag=malloc((size_t)n*sizeof(int));fa=malloc((size_t)limit*sizeof(double));
    lu=malloc((size_t)limit*sizeof(double));seed=malloc((size_t)limit*sizeof(double));
    mark=malloc((size_t)n*sizeof(int));list=malloc((size_t)n*sizeof(int));
    r=malloc((size_t)n*sizeof(double));prior=malloc((size_t)n*sizeof(double));d=malloc((size_t)n*sizeof(double));
    lower=malloc((size_t)maxc*sizeof(*lower));upper=malloc((size_t)maxc*sizeof(*upper));
    tmp=malloc((size_t)maxc*sizeof(*tmp));
    if(!fp || !fj || !diag || !fa || !lu || !seed || !mark || !list || !r || !prior || !d ||
       !lower || !upper || !tmp)goto done;
    memcpy(fp,p,((size_t)n+1)*sizeof(int));memcpy(fj,j,(size_t)nnz*sizeof(int));
    memcpy(fa,a,(size_t)nnz*sizeof(double));count=nnz;
    for(cy=0;cy<=cycles;++cy){
        if(!lis_opencl_parilu_numeric_seed(s,n,count,fp,fj,fa,sweeps,pivot,
            cy==cycles?tol:1.,lu,&phase,&final_defect,cy?seed:NULL,LIS_NATIVE_ISAI_WORK-work)){
            lis_native_isai_charge(&work,phase);goto done;
        }
        if(!lis_native_isai_charge(&work,phase))goto done;
        if(cy==cycles)break;
        if(!lis_native_isai_charge(&work,4*(uint64_t)n+4*(uint64_t)count))goto done;
        for(i=0;i<n;++i){
            diag[i]=-1;
            for(q=fp[i];q<fp[i+1];++q)if(fj[q]==i)diag[i]=q;
            if(diag[i]<0 || fabs(lu[diag[i]])<pivot)goto done;
        }
        memset(mark,0,(size_t)n*sizeof(int));nl=nu=0;
        for(i=0;i<n;++i){
            tag=i+1;nt=0;
            if(!lis_native_isai_charge(&work,8*(uint64_t)(p[i+1]-p[i]+fp[i+1]-fp[i]+1)))goto done;
            for(q=p[i];q<p[i+1];++q){
                c=j[q];lis_parilut_touch(c,tag,mark,list,&nt,r,prior);r[c]=a[q];
            }
            for(q=fp[i];q<fp[i+1];++q){
                c=fj[q];lis_parilut_touch(c,tag,mark,list,&nt,r,prior);prior[c]=lu[q];
            }
            for(q=diag[i];q<fp[i+1];++q)r[fj[q]]-=lu[q];
            for(q=fp[i];q<diag[i];++q){
                k=fj[q];
                if(!lis_native_isai_charge(&work,8*(uint64_t)(fp[k+1]-diag[k])))goto done;
                for(z=diag[k];z<fp[k+1];++z){
                    c=fj[z];lis_parilut_touch(c,tag,mark,list,&nt,r,prior);r[c]-=lu[q]*lu[z];
                }
            }
            d[i]=prior[i]+r[i];
            if(!isfinite(d[i]) || fabs(d[i])<pivot)goto done;
            ll=uu=0;
            if(!lis_native_isai_charge(&work,(uint64_t)nt*(4*cap+12)))goto done;
            for(z=0;z<nt;++z){
                lis_parilut_candidate v;
                c=list[z];if(c==i)continue;
                v.row=i;v.col=c;v.value=prior[c]+(c<i?r[c]/lu[diag[c]]:r[c]);
                if(!isfinite(v.value))goto done;
                if(fabs(v.value)<=drop)continue;
                if(c<i)lis_parilut_insert(local_l,&ll,cap,v);
                else lis_parilut_insert(local_u,&uu,cap,v);
            }
            memcpy(lower+nl,local_l,(size_t)ll*sizeof(*lower));nl+=ll;
            memcpy(upper+nu,local_u,(size_t)uu*sizeof(*upper));nu+=uu;
        }
        if(!lis_parilut_sort(lower,tmp,nl,0,&work) || !lis_parilut_sort(upper,tmp,nu,0,&work))goto done;
        if(nl>ml)nl=ml;if(nu>mu)nu=mu;
        if(!lis_parilut_sort(lower,tmp,nl,1,&work) || !lis_parilut_sort(upper,tmp,nu,1,&work) ||
           !lis_native_isai_charge(&work,8*((uint64_t)nnz+n+nl+nu)))goto done;
        count=il=iu=0;fp[0]=0;
        for(i=0;i<n;++i){
            q=p[i];
            while(il<nl && lower[il].row==i){
                c=lower[il].col;
                while(q<p[i+1] && j[q]<c)++q;
                fj[count]=c;fa[count]=q<p[i+1] && j[q]==c?a[q]:0.;
                seed[count++]=lower[il++].value;
            }
            while(q<p[i+1] && j[q]<i)++q;
            if(q>=p[i+1] || j[q]!=i)goto done;
            fj[count]=i;fa[count]=a[q];seed[count++]=d[i];
            while(iu<nu && upper[iu].row==i){
                c=upper[iu].col;
                while(q<p[i+1] && j[q]<c)++q;
                fj[count]=c;fa[count]=q<p[i+1] && j[q]==c?a[q]:0.;
                seed[count++]=upper[iu++].value;
            }
            fp[i+1]=count;
        }
        if(count>limit || il!=nl || iu!=nu)goto done;
    }
    if(count>capacity)goto done;
    memcpy(op,fp,((size_t)n+1)*sizeof(int));memcpy(oj,fj,(size_t)count*sizeof(int));
    memcpy(ov,lu,(size_t)count*sizeof(double));*out_nnz=count;*defect=final_defect;ok=1;
done:
    *charged=work;
    free(fp);free(fj);free(diag);free(fa);free(lu);free(seed);free(mark);free(list);
    free(r);free(prior);free(d);free(lower);free(upper);free(tmp);
    return ok;
}

static inline int lis_opencl_adaptive_isai_drop(lis_opencl_state *s);

/* Standalone setup must never overwrite a ready factor. Only the bounded
 * adaptive pilot and private multi-candidate trial may add a disjoint ISAI
 * candidate to a complete, ordinary FP64 exact triangular schedule. */
static inline int lis_native_isai_prepare_impl(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di,int adaptive)
{
    lis_opencl_ilu *p=&s->ilu;
    int l=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP"),12,1,64);
    int u=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP"),24,1,64);
    int pct=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT"),20,0,100);
    const char *storage=getenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE");
    int lanes=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_LANES"),1,1,64);
    int threads=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_BUILD_THREADS"),1,1,LIS_NATIVE_ISAI_THREADS);
    const char *refresh=getenv("LIS_OPENCL_ISAI_REFRESH");
    const char *device_refresh=getenv("LIS_OPENCL_ISAI_REFRESH_DEVICE");
    int refresh_pct=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT"),50,0,100);
    const char *auto_refresh=getenv("LIS_OPENCL_ISAI_REFRESH_AUTO");
    int drift_pct=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT"),10,0,200);
    int age_limit=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_REFRESH_MAX_AGE"),4,0,1000);
    uint64_t bytes,spent[2]={0,0};cl_int err;
    int storage_mode,policy[6],refresh_enabled,refreshed=0,automatic=0,age=0;
    int ls=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_LS"),0,0,2);
    const char *cache=getenv("LIS_OPENCL_ISAI_CACHE");
    int ls_pct=lis_native_isai_option(getenv("LIS_OPENCL_ISAI_LS_BUDGET_PCT"),100,1,100);
    if(s->disabled || ls<0 || ls_pct<0 || (!ls && ls_pct!=100))return 0;
    if(auto_refresh && strcmp(auto_refresh,"0") && strcmp(auto_refresh,"1"))return 0;
    automatic=auto_refresh && !strcmp(auto_refresh,"1");
    if(automatic && (drift_pct<0 || age_limit<0))return 0;
    if(threads<1 || (device_refresh && strcmp(device_refresh,"0") && strcmp(device_refresh,"1")) ||
       (refresh && strcmp(refresh,"0") && strcmp(refresh,"1")) ||
       (refresh && !strcmp(refresh,"1") && refresh_pct<0))return 0;
    refresh_enabled=refresh && !strcmp(refresh,"1");
    if(p->isai_enabled || p->isai_kernel || lanes<1 || (lanes&(lanes-1)))return 0;
    for(int k=0;k<2;++k){
        if(p->isai_tmp[k] || p->isai_scale[k])return 0;
        for(int j=0;j<3;++j)if(p->isai_csr[k][j])return 0;
    }
    if(!adaptive && p->ready)return 0;
    if(adaptive && (!p->ready || p->n!=n || !p->diag || !p->level ||
       !p->tri[0].ptr || !p->tri[1].ptr || p->tri[0].mode || p->tri[1].mode ||
       p->work || p->map || p->batch || p->cmd_policy || p->cooperative_enabled ||
       p->tns_enabled || p->tns_kernel || p->parilut_enabled ||
       storage || lanes!=1 || threads!=1 || ls || refresh_enabled || automatic ||
       (cache && strcmp(cache,"0")) || (device_refresh && strcmp(device_refresh,"0"))))return 0;
    if(!storage || !strcmp(storage,"fp64"))storage_mode=0;
    else if(!strcmp(storage,"fp32"))storage_mode=1;
    else if(!strcmp(storage,"fp16"))storage_mode=2;
    else if(!strcmp(storage,"bf16"))storage_mode=3;
    else return 0;
    if(storage_mode==1 && (sizeof(float)!=4 || FLT_RADIX!=2 || FLT_MANT_DIG!=24 || FLT_MAX_EXP!=128))return 0;
    if(l<1 || u<1 || pct<0 || n<=0 || n>=INT_MAX/(l>u?l:u))return 0;
    /* LS is still constructed and checked in FP64. Permit only the
     * existing row-scaled FP32 representation as its optional storage. */
    if(ls && (storage_mode>1 || threads!=1 || l>LIS_NATIVE_ISAI_LS_CAP ||
       u>LIS_NATIVE_ISAI_LS_CAP || (cache && strcmp(cache,"0")) ||
       refresh_enabled || automatic || (device_refresh && strcmp(device_refresh,"0")))) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: fixed-pattern ISAI LS unsupported configuration\n");
        return 0;
    }
    /* Conservative payload bound: host+device copies of both CSR factors,
     * scratch and work vectors, including possible permutation workspace.
     * Excludes native matrix/factors and driver overhead. */
    bytes=2*((uint64_t)(n+1)*2*sizeof(int)+(uint64_t)n*(l+u)*(sizeof(int)+sizeof(double)))+
          (uint64_t)n*(6*sizeof(int)+8*sizeof(double)+8*sizeof(int16_t))+
          (uint64_t)n*(threads-1)*(2*sizeof(int)+sizeof(double))+
          (ls==2?(uint64_t)n*sizeof(lis_native_isai_ls_candidate):0)+
          (ls && storage_mode==1?
           (uint64_t)n*((l>u?l:u)*sizeof(float)+sizeof(int16_t)):0);
    if(bytes>LIS_NATIVE_ISAI_BYTES || bytes>SIZE_MAX)return 0;
    p->isai_storage=storage_mode;p->isai_lanes=lanes;
    if(p->isai_storage || lanes>1){
        p->isai_kernel=lis_opencl_optional_kernel(s,"lis_isai_vector",&err);
        if(err!=CL_SUCCESS || !p->isai_kernel)goto fail;
        p->isai_local=lis_opencl_local_width(s,p->isai_kernel,128,sizeof(cl_double));
        if(p->isai_local<(size_t)lanes)goto fail;
    }else{
        p->isai_kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
        if(err!=CL_SUCCESS || !p->isai_kernel)goto fail;
    }
    policy[0]=n;policy[1]=l;policy[2]=u;policy[3]=pct;
    policy[4]=p->isai_storage;policy[5]=lanes;
    if(adaptive) {
        /* The candidate must not consume or mutate idle cache entries. */
        if(!lis_native_isai_factor(s,n,0,l,pct*.01,threads,lc,li,lv,di,0) ||
           !lis_native_isai_factor(s,n,1,u,pct*.01,threads,uc,ui,uv,di,0))goto fail;
    }else if(ls) {
        /* LS coefficients are not equivalent to the cached greedy values.
         * Do not read, populate or retain an old-format cache entry. */
        lis_opencl_isai_cache_release(&s->cl,&s->isai_cache);
        if(!lis_native_isai_factor(s,n,0,l,pct*.01,threads,lc,li,lv,di,0) ||
           !lis_native_isai_factor(s,n,1,u,pct*.01,threads,uc,ui,uv,di,0))goto fail;
    }else if(!lis_native_isai_cache_take(s,policy,refresh_enabled,refresh_pct,lc,li,lv,uc,ui,uv,di)) {
        int try_refresh=refresh_enabled;
        if(try_refresh && automatic) {
            lis_opencl_isai_cache *cached=&s->isai_cache;
            double drift=0.;
            if(!lis_opencl_isai_cache_requested(s) ||
               !lis_native_isai_drift(cached,policy,lc,li,lv,uc,ui,uv,di,&drift)) {
                try_refresh=0;
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI auto rebuild reason=structure-or-no-cache\n");
            }else if(cached->refresh_age>=age_limit || drift>drift_pct*.01) {
                try_refresh=0;
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI auto rebuild reason=%s drift=%.17g age=%d\n",
                    cached->refresh_age>=age_limit?"age":"drift",drift,cached->refresh_age);
            }else if(lis_opencl_verbose())
                fprintf(stderr,"LIS OpenCL: ISAI auto refresh candidate drift=%.17g age=%d\n",drift,cached->refresh_age);
        }
        if(try_refresh) {
            int old_age=s->isai_cache.refresh_age;
            refreshed=lis_native_isai_cache_refresh(s,policy,threads,refresh_pct,
                device_refresh && !strcmp(device_refresh,"1"),bytes,spent,lc,li,lv,uc,ui,uv,di);
            if(refreshed)age=old_age<1000?old_age+1:1000;
        }
        if(s->disabled)return 0;
        if(!refreshed) {
            lis_opencl_isai_cache_release(&s->cl,&s->isai_cache);
            if(!lis_native_isai_factor(s,n,0,l,pct*.01,threads,lc,li,lv,di,spent[0]) ||
               !lis_native_isai_factor(s,n,1,u,pct*.01,threads,uc,ui,uv,di,spent[1]))goto fail;
        }
        lis_native_isai_cache_key(s,policy,lc,li,lv,uc,ui,uv,di);
        if(s->isai_cache.key) {
            s->isai_cache.refreshed=refreshed;
            s->isai_cache.refresh_pct=refreshed?refresh_pct:0;
            s->isai_cache.refresh_age=age;
        }
    }
    for(int k=0;k<2;++k){
        p->isai_tmp[k]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)n*sizeof(double),NULL,&err);
        if(err!=CL_SUCCESS || !p->isai_tmp[k])goto fail;
    }
    p->isai_enabled=1;
    if(lis_opencl_verbose()){
        fprintf(stderr,"LIS OpenCL: native ISAI selected L_cap=%d U_cap=%d target_pct=%d exact_factor_uploads=0\n",l,u,pct);
        fprintf(stderr,"LIS OpenCL: native ISAI storage=%s lanes=%d local=%zu payload_L=%zu payload_U=%zu\n",
            p->isai_storage==3?"bf16":p->isai_storage==2?"fp16":p->isai_storage==1?"fp32":"fp64",lanes,p->isai_local,p->isai_payload[0],p->isai_payload[1]);
    }
    return 1;
fail:
    /* Preserve the exact factor on candidate rejection. A failed release
     * is a runtime failure, not a successful rollback. */
    if(adaptive){
        if(!lis_opencl_adaptive_isai_drop(s))s->disabled=1;
    }else lis_opencl_ilu_destroy(s);
    return 0;
}

static inline int lis_native_isai_prepare(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    return lis_native_isai_prepare_impl(s,n,lc,li,lv,uc,ui,uv,di,0);
}

static inline int lis_native_isai_prepare_candidate(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    return lis_native_isai_prepare_impl(s,n,lc,li,lv,uc,ui,uv,di,1);
}

static inline int lis_opencl_ilu_setup_packed(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *diagonal,
    const int *perm,const int *colperm,const double *row_scale,const double *col_scale,
    const float *fl,const float *fu,uint16_t *const *hl,uint16_t *const *hu,
    const int16_t *sl,const int16_t *su)
{
    lis_opencl_ilu *p=&s->ilu;
    int i,j,ok=0;
    int *map=NULL,*seen=NULL;
    double *scale=NULL;
    cl_int err;
    size_t ni,nd;
    if(n<=0 || n==INT_MAX || !diagonal || p->ready ||
       (!!fl!=!!fu) || (!!hl!=!!hu) || (fl && hl) ||
       (size_t)n >= (size_t)-1/sizeof(int) ||
       (size_t)n > (size_t)-1/sizeof(double) ||
       (!perm && (colperm || row_scale || col_scale)) ||
       (perm && !row_scale)) return 0;
    ni=(size_t)n*sizeof(int); nd=(size_t)n*sizeof(double);
    for(i=0;i<n;++i)
        if(!isfinite(diagonal[i]) || diagonal[i]==0) return 0;
    if(!lis_opencl_state_init(s)) return 0;
    {
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
        if(isai && strcmp(isai,"0")){
            const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
            if(strcmp(isai,"1") || fl || fu || hl || hu || sl || su ||
               (cmd && strcmp(cmd,"0")) ||
               !lis_native_isai_prepare(s,n,lc,li,lv,uc,ui,uv,diagonal))goto done;
        }else{
            if(!lis_opencl_tri_setup(s,&p->tri[0],n,lc,li,lv,0,fl,hl,sl) ||
               !lis_opencl_tri_setup(s,&p->tri[1],n,uc,ui,uv,1,fu,hu,su)) goto done;
            p->diag=lis_opencl_const_buffer(s,nd,diagonal);
            p->level=s->cl.clCreateKernel(s->program,"lis_ilu_level",&err);
            if(!p->diag || err!=CL_SUCCESS || !p->level) goto done;
        }
    }
    if(perm) {
        map=malloc(ni); seen=calloc((size_t)n,sizeof(int)); scale=malloc(nd);
        if(!map || !seen || !scale) goto done;
        for(i=0;i<n;++i) {
            j=perm[i];
            if(j<0 || j>=n || seen[j]++ || !isfinite(row_scale[i]) ||
               row_scale[i]==0) goto done;
            map[i]=j; scale[i]=row_scale[i];
        }
        p->in_map=lis_opencl_const_buffer(s,ni,map);
        p->in_scale=lis_opencl_const_buffer(s,nd,scale);
        memset(seen,0,ni);
        for(i=0;i<n;++i) {
            j=colperm?colperm[i]:i;
            if(j<0 || j>=n || seen[j]++) goto done;
            map[i]=perm[j]; scale[i]=col_scale?col_scale[j]:1.0;
            if(!isfinite(scale[i]) || scale[i]==0) goto done;
        }
        p->out_map=lis_opencl_const_buffer(s,ni,map);
        p->out_scale=lis_opencl_const_buffer(s,nd,scale);
        p->work=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,nd,NULL,&err);
        if(err!=CL_SUCCESS || !p->work) goto done;
        p->map=s->cl.clCreateKernel(s->program,"lis_ilu_map",&err);
        if(err!=CL_SUCCESS || !p->map || !p->in_map || !p->in_scale ||
           !p->out_map || !p->out_scale) goto done;
    }
    {
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        p->cmd_policy=cmd && (!strcmp(cmd,"1") || !strcmp(cmd,"auto"));
    }
    {
        const char *batch=getenv("LIS_OPENCL_ILU_BATCH_LEVELS");
        if(!p->isai_enabled && batch && (!strcmp(batch,"1") || !strcmp(batch,"hybrid") || !strcmp(batch,"auto")) && !p->cmd_policy) {
            p->batch_auto=!strcmp(batch,"auto");
            p->batch_hybrid=p->batch_auto || !strcmp(batch,"hybrid");
            lis_opencl_ilu_batch_prepare(s);
        }
    }
    p->n=n; p->ready=1; ok=1;
    /* Report the schedule before the first solve, including runs that time out.
     * End-of-solve counters remain separate and keep their existing format. */
    if(lis_opencl_verbose()) {
        int k,l,max_width[2]={0,0};
        for(k=0;k<2;++k) {
            const lis_opencl_tri *t=&p->tri[k];
            for(l=0;l<t->levels;++l) {
                int width=t->offset[l+1]-t->offset[l];
                if(width>max_width[k]) max_width[k]=width;
            }
        }
        fprintf(stderr,"LIS OpenCL: ILU setup schedule n=%d levels_L=%d levels_U=%d max_width_L=%d max_width_U=%d batch_local_L=%zu batch_local_U=%zu\n",
            n,p->tri[0].levels,p->tri[1].levels,max_width[0],max_width[1],
            p->tri[0].batch_local,p->tri[1].batch_local);
        fflush(stderr);
    }
done:
    free(map);free(seen);free(scale);
    if(!ok) lis_opencl_ilu_destroy(s);
    return ok;
}

static inline int lis_opencl_ilu_setup(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *diagonal,
    const int *perm,const int *colperm,const double *row_scale,const double *col_scale)
{
    return lis_opencl_ilu_setup_packed(s,n,lc,li,lv,uc,ui,uv,diagonal,perm,colperm,
                                      row_scale,col_scale,NULL,NULL,NULL,NULL,NULL,NULL);
}

/* Adapt the private sparse ParILUT builder to the existing device
 * triangular scheduler. A row-normalized factor approximates D A;
 * apply (LU)^-1 D through the qualified identity-permutation map.
 * Never modify the matrix or the native CPU ILUT fallback object. */
static inline int lis_opencl_parilut_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int fill)
{
    enum {CAP=16,SWEEPS=24,CYCLES=1};
    int *fp=NULL,*fj=NULL,*perm=NULL,*lc=NULL,*uc=NULL,**li=NULL,**ui=NULL;
    double *fa=NULL,*lu=NULL,*scale=NULL,*diag=NULL,**lv=NULL,**uv=NULL;
    int i,q,k,nz=0,limit,ok=0;
    uint64_t work=0;double defect=HUGE_VAL,largest;
    if(!s || s->disabled || s->ilu.ready || n<1 || n>LIS_PARILUT_SPARSE_N ||
       nnz<n || !p || !j || !a || fill<1 || fill>4 || p[0]!=0 || p[n]!=nnz)return 0;
    limit=n*(2*CAP+1);
    if(nnz>limit)return 0;
    fp=malloc(((size_t)n+1)*sizeof(int));fj=malloc((size_t)limit*sizeof(int));
    perm=malloc((size_t)n*sizeof(int));lc=malloc((size_t)n*sizeof(int));uc=malloc((size_t)n*sizeof(int));
    li=malloc((size_t)n*sizeof(*li));ui=malloc((size_t)n*sizeof(*ui));
    fa=malloc((size_t)nnz*sizeof(double));lu=malloc((size_t)limit*sizeof(double));
    scale=malloc((size_t)n*sizeof(double));diag=malloc((size_t)n*sizeof(double));
    lv=malloc((size_t)n*sizeof(*lv));uv=malloc((size_t)n*sizeof(*uv));
    if(!fp || !fj || !perm || !lc || !uc || !li || !ui ||
       !fa || !lu || !scale || !diag || !lv || !uv)goto done;
    for(i=0;i<n;++i){
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz || p[i+1]-p[i]>2*CAP+1)goto done;
        largest=0.;
        for(q=p[i];q<p[i+1];++q){
            if(j[q]<0 || j[q]>=n || (q>p[i] && j[q]<=j[q-1]) || !isfinite(a[q]))goto done;
            largest=fmax(largest,fabs(a[q]));
        }
        if(largest<=0.)goto done;
        scale[i]=1./largest;perm[i]=i;
        if(!isfinite(scale[i]) || scale[i]<=0.)goto done;
        for(q=p[i];q<p[i+1];++q)fa[q]=a[q]/largest;
    }
    if(!lis_opencl_parilut_sparse(s,n,nnz,p,j,fa,CAP,fill,SWEEPS,CYCLES,
            1e-4,1e-10,1e-7,limit,fp,fj,lu,&nz,&work,&defect)){
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: native ParILUT factor rejected fill=%d rows=%d charged=%llu defect=%.17g\n",
                fill,n,(unsigned long long)work,defect);
        goto done;
    }
    for(i=0;i<n;++i){
        k=fp[i];while(k<fp[i+1] && fj[k]<i)++k;
        if(k>=fp[i+1] || fj[k]!=i || !isfinite(lu[k]) || fabs(lu[k])<1e-10)goto done;
        diag[i]=1./lu[k];if(!isfinite(diag[i]))goto done;
        lc[i]=k-fp[i];li[i]=fj+fp[i];lv[i]=lu+fp[i];
        uc[i]=fp[i+1]-k-1;ui[i]=fj+k+1;uv[i]=lu+k+1;
    }
    if(!lis_opencl_ilu_setup(s,n,lc,li,lv,uc,ui,uv,diag,perm,NULL,scale,NULL))goto done;
    s->ilu.parilut_enabled=1;s->ilu.parilut_fill=fill;s->ilu.parilut_nnz=nz;
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native ParILUT selected fill=%d rows=%d original=%d nnz=%d defect=%.17g work=%llu\n",
            fill,n,nnz,nz,defect,(unsigned long long)work);
    ok=1;
done:
    free(fp);free(fj);free(perm);free(lc);free(uc);free(li);free(ui);
    free(fa);free(lu);free(scale);free(diag);free(lv);free(uv);
    return ok;
}

static inline cl_int lis_opencl_ilu_enqueue(lis_opencl_state *s,cl_kernel k,const size_t *global)
{
    lis_opencl_ilu *p=&s->ilu;
    lis_cl_sync_point next;
    cl_int err;
    if(!p->cmd_recording)
        return s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,global,NULL,0,NULL,NULL);
    err=p->cmd_api.ndrange(p->cmd,NULL,NULL,k,1,NULL,global,NULL,
        p->cmd_has_sync?1:0,p->cmd_has_sync?&p->cmd_last:NULL,&next,NULL);
    if(err==CL_SUCCESS) {
        p->cmd_last=next;p->cmd_has_sync=1;++p->cmd_kernels;
    }
    return err;
}

static inline int lis_opencl_ilu_map(lis_opencl_state *s,int n,int scatter,
    cl_mem map,cl_mem scale,cl_mem x,cl_mem y)
{
    cl_int rows=n,mode=scatter;
    size_t global=(size_t)n;
    cl_kernel k=s->ilu.map;
    return s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(mode),&mode)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(map),&map)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(scale),&scale)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,4,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,5,sizeof(y),&y)==CL_SUCCESS &&
        lis_opencl_ilu_enqueue(s,k,&global)==CL_SUCCESS;
}

static inline int lis_opencl_ilu_factor_args(lis_opencl_state *s,cl_kernel k,
    lis_opencl_tri *t,cl_int upper,cl_mem x)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int mode=t->mode;
    if(s->cl.clSetKernelArg(k,1,sizeof(upper),&upper)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(t->order),&t->order)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(t->ptr),&t->ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(t->idx),&t->idx)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(t->val),&t->val)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,6,sizeof(p->diag),&p->diag)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,7,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,8,sizeof(mode),&mode)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,9,sizeof(t->scale),&t->scale)!=CL_SUCCESS) return 0;
    return 1;
}

static inline size_t lis_opencl_ilu_cooperative_lanes(const lis_opencl_tri *t,int n,size_t local)
{
    size_t item=t->mode==2?sizeof(uint16_t):t->mode==1?sizeof(float):sizeof(double);
    size_t avg=n>0?t->coeff_bytes/item/(size_t)n:0,lanes=1;
    while(lanes<=local/2 && lanes<=avg/2) lanes*=2;
    return lanes;
}

static inline int lis_opencl_ilu_apply_direct(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_mem x=p->work?p->work:z;
    cl_kernel k;
    cl_int first,upper;
    int l;
    size_t global;
    if(p->isai_enabled || p->tns_enabled || !p->ready || p->n!=n || !r || !z) return 0;
    if(p->work) {
        if(!lis_opencl_ilu_map(s,n,0,p->in_map,p->in_scale,r,x)) return 0;
    } else if(r!=x && !lis_opencl_vec_copy(s,n,r,x)) return 0;
    for(upper=0;upper<2;++upper) {
        lis_opencl_tri *t=&p->tri[upper];
        int batched=t->batch_local && t->batch_offset && p->batch &&
                    !p->cmd_policy && !p->cmd_recording;
        k=batched?p->batch:p->level;
        if(!lis_opencl_ilu_factor_args(s,k,t,upper,x)) return 0;
        if(batched) {
            if(t->batch_hybrid && !lis_opencl_ilu_factor_args(s,p->level,t,upper,x)) return 0;
            if(s->cl.clSetKernelArg(k,11,sizeof(t->batch_offset),&t->batch_offset)!=CL_SUCCESS) return 0;
        }
        for(l=0;l<t->levels;) {
            size_t local=t->batch_local;
            cl_int end=l;
            if(batched) {
                if(t->batch_hybrid) end=lis_opencl_ilu_batch_end(t,l,&local);
                else end=l+(t->levels-l>LIS_OPENCL_ILU_BATCH_CHUNK?
                    LIS_OPENCL_ILU_BATCH_CHUNK:t->levels-l);
            }
            if(end>l) {
                cl_kernel batch=p->batch;
                size_t coop_lanes=1;
                if(p->cooperative_enabled && p->cooperative && p->cooperative_local>=local)
                    coop_lanes=lis_opencl_ilu_cooperative_lanes(t,n,p->cooperative_local);
                if(coop_lanes>1 && coop_lanes<=INT_MAX) {
                    cl_int lanes=(cl_int)coop_lanes;
                    batch=p->cooperative;local=p->cooperative_local;
                    if(!lis_opencl_ilu_factor_args(s,batch,t,upper,x) ||
                       s->cl.clSetKernelArg(batch,11,sizeof(t->batch_offset),&t->batch_offset)!=CL_SUCCESS ||
                       s->cl.clSetKernelArg(batch,12,sizeof(lanes),&lanes)!=CL_SUCCESS ||
                       s->cl.clSetKernelArg(batch,13,local*sizeof(cl_double),NULL)!=CL_SUCCESS) return 0;
                }
                first=l;
                if(s->cl.clSetKernelArg(batch,0,sizeof(first),&first)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(batch,10,sizeof(end),&end)!=CL_SUCCESS ||
                   s->cl.clEnqueueNDRangeKernel(s->queue,batch,1,NULL,&local,&local,0,NULL,NULL)!=CL_SUCCESS)
                    return 0;
                if(batch==p->cooperative) ++p->cooperative_launches;
                ++p->direct_batch_launches;
                p->direct_batched_levels+=(size_t)(end-l);
                l=end;
                continue;
            }
            first=t->offset[l];
            global=(size_t)(t->offset[l+1]-t->offset[l]);
            ++l;
            if(!global) continue;
            if(s->cl.clSetKernelArg(p->level,0,sizeof(first),&first)!=CL_SUCCESS ||
               lis_opencl_ilu_enqueue(s,p->level,&global)!=CL_SUCCESS) return 0;
            if(!p->cmd_recording) ++p->direct_level_launches;
        }
    }
    if(p->work && !lis_opencl_ilu_map(s,n,1,p->out_map,p->out_scale,x,z)) return 0;
    if(!p->cmd_recording) ++p->direct_applies;
    return 1;
}

/* Fixed input/output staging avoids mutable dispatch. Unordered ILU
 * substitutes in place, so only one staging vector is needed there.
 * Each dependency level is recorded once, with explicit sync points. */
static inline int lis_opencl_ilu_cmd_prepare(lis_opencl_state *s,int n)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int err;
    size_t bytes=(size_t)n*sizeof(double);
    int ok;
    if(p->cmd_checked) return p->cmd!=NULL;
    p->cmd_checked=1;
    if(!p->cmd_policy) return 0;
    if(s->api_version<300 || !lis_cl_command_load(&s->cl,s->device,&p->cmd_api)) goto fail;
    p->cmd_out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd_out) goto fail;
    if(p->work) {
        p->cmd_in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !p->cmd_in) goto fail;
    }
    p->cmd=p->cmd_api.create(1,&s->queue,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd) goto fail;
    p->cmd_recording=1;p->cmd_has_sync=0;p->cmd_kernels=0;
    ok=lis_opencl_ilu_apply_direct(s,n,p->work?p->cmd_in:p->cmd_out,p->cmd_out);
    p->cmd_recording=0;
    if(!ok || !p->cmd_kernels || p->cmd_api.finalize(p->cmd)!=CL_SUCCESS) goto fail;
    ++p->cmd_records;
    return 1;
fail:
    lis_opencl_ilu_cmd_release(s);
    ++p->cmd_fallbacks;
    return 0;
}

static inline void lis_opencl_ilu_select_mode(lis_opencl_ilu *p,int mode)
{
    int k;
    for(k=0;k<2;++k) {
        p->tri[k].batch_local=mode==1?p->full_local[k]:mode>=2?p->hybrid_local[k]:0;
        p->tri[k].batch_hybrid=mode>=2;
    }
    p->cooperative_enabled=mode==3;
}

/* Check that at least one actual hybrid batch can run multiple lanes. */
static inline int lis_opencl_ilu_has_cooperative(const lis_opencl_ilu *p,int n)
{
    int k,l;
    if(!p->cooperative || p->cooperative_local<2) return 0;
    for(k=0;k<2;++k) {
        lis_opencl_tri t=p->tri[k];
        if(!t.batch_offset || !p->hybrid_local[k] ||
           lis_opencl_ilu_cooperative_lanes(&t,n,p->cooperative_local)<2) continue;
        t.batch_local=p->hybrid_local[k];
        for(l=0;l<t.levels;) {
            size_t local;
            int end=lis_opencl_ilu_batch_end(&t,l,&local);
            if(end>l && local<=p->cooperative_local) {
                int level;
                for(level=l;level<end;++level)
                    if((size_t)(t.offset[level+1]-t.offset[level])<=p->cooperative_local/2)
                        return 1;
            }
            l=end>l?end:l+1;
        }
    }
    return 0;
}

/* The RHS must remain immutable across all probes. An enqueue/finish
 * failure rejects the entire resident trial, never a partial CPU result. */
static inline int lis_opencl_ilu_auto_select(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;
    int mode,round,j,chosen=0,ok=0,probes=0;
    double sample[4][3]={{-1,-1,-1},{-1,-1,-1},{-1,-1,-1},{-1,-1,-1}},times[4]={-1,-1,-1,-1};
    int available[4]={1,!!(p->full_local[0] || p->full_local[1]),!!(p->hybrid_local[0] || p->hybrid_local[1]),
                      lis_opencl_ilu_has_cooperative(p,n)};
    double started=lis_opencl_spmv_tune_now();
    double deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_ILU_TUNE_MAX_SECONDS"),started);
    size_t applies=p->direct_applies,levels=p->direct_level_launches,batches=p->direct_batch_launches;
    size_t batched=p->direct_batched_levels,coop=p->cooperative_launches;
    p->batch_decided=1;
    if(r==z || deadline<0 || started<0 || (!available[1] && !available[2] && !available[3])) { lis_opencl_ilu_select_mode(p,0);return 1; }
    if(s->cl.clFinish(s->queue)!=CL_SUCCESS) goto done;
    for(round=-1;round<3;++round) for(j=0;j<4;++j) {
        double start,end;
        mode=(j+(round<0?0:round))%4;
        if(!available[mode]) continue;
        start=lis_opencl_spmv_tune_now();
        if(start<0 || (deadline>0 && start>=deadline)) goto measured;
        lis_opencl_ilu_select_mode(p,mode);
        if(!lis_opencl_ilu_apply_direct(s,n,r,z) || s->cl.clFinish(s->queue)!=CL_SUCCESS) goto done;
        end=lis_opencl_spmv_tune_now();
        ++probes;
        if(round>=0 && end>start) sample[mode][round]=end-start;
    }
measured:
    for(mode=0;mode<4;++mode) times[mode]=lis_opencl_spmv_tune_median(sample[mode][0],sample[mode][1],sample[mode][2]);
    chosen=lis_opencl_spmv_tune_choice(times,0);
    if(lis_opencl_verbose()) {
        double end=lis_opencl_spmv_tune_now();
        fprintf(stderr,"LIS OpenCL: ILU tune selected=%d direct_s=%.9g batch_s=%.9g hybrid_s=%.9g cooperative_s=%.9g probes=%d overhead_s=%.9g\n",
            chosen,times[0],times[1],times[2],times[3],probes,end>=started?end-started:-1.0);
    }
    ok=1;
done:
    lis_opencl_ilu_select_mode(p,chosen);
    p->direct_applies=applies;p->direct_level_launches=levels;p->direct_batch_launches=batches;
    p->direct_batched_levels=batched;p->cooperative_launches=coop;
    return ok;
}

static inline int lis_opencl_tns_prepare_impl(lis_opencl_state *s,int degree,int announce)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int err;
    size_t bytes;
    int i;
    if(degree<0 || degree>16 || !p->ready || p->n<=0 ||
       p->isai_enabled || p->tns_enabled || p->tns_kernel || p->work || p->cmd_policy || p->batch ||
       p->in_map || p->out_map || p->in_scale || p->out_scale || p->cooperative_enabled ||
       p->tri[0].mode || p->tri[1].mode ||
       !lis_opencl_size_mul((uintmax_t)p->n,sizeof(double),&bytes) ||
       bytes>SIZE_MAX/3 || 3*(uint64_t)bytes>UINT64_C(128)*1024*1024)return 0;
    p->tns_kernel=lis_opencl_optional_kernel(s,"lis_tns_step",&err);
    if(!p->tns_kernel || err!=CL_SUCCESS)goto fail;
    for(i=0;i<3;++i) {
        p->tns_tmp[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(!p->tns_tmp[i] || err!=CL_SUCCESS)goto fail;
    }
    p->tns_enabled=1;p->tns_degree=degree;
    if(announce && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native TNS selected degree=%d\n",degree);
    return 1;
fail:
    /* Preserve the exact ILU factors, discard only the partial TNS setup. */
    for(i=0;i<3;++i) {
        if(p->tns_tmp[i])s->cl.clReleaseMemObject(p->tns_tmp[i]);
        p->tns_tmp[i]=NULL;
    }
    if(p->tns_kernel)s->cl.clReleaseKernel(p->tns_kernel);
    p->tns_kernel=NULL;
    return 0;
}

static inline int lis_opencl_tns_prepare(lis_opencl_state *s,int degree)
{ return lis_opencl_tns_prepare_impl(s,degree,1); }

/* A very accurate single direct action is evidence to avoid further
 * measurement, not permission to publish a solution. */
static inline int lis_opencl_adaptive_short_guard(double defect,double tol)
{
    return isfinite(defect) && defect>=0. && isfinite(tol) && tol>0. &&
        tol<=1. && defect<=.1*tol;
}

/* Same per-vector numerical gate for initial selection and fresh RHS. */
static inline int lis_opencl_adaptive_tns_quality(double exact,double approx)
{
    return isfinite(exact) && exact>=0. && isfinite(approx) &&
        approx>=0. && approx<=.9 && approx<=1.1*exact+.001;
}

/* Proxy quality is relative action defect, NOT predicted convergence.
 * Penalize measured preparation by the bounded assumed apply count. */
static inline int lis_opencl_adaptive_tns_choice(double direct,double tns,double setup,
    int expected,const double exact[2],const double approx[2])
{
    int i;
    if(!isfinite(direct) || direct<=0. || !isfinite(tns) || tns<=0. ||
       !isfinite(setup) || setup<0. || expected<8 || expected>64)return 0;
    for(i=0;i<2;++i)
        if(!lis_opencl_adaptive_tns_quality(exact[i],approx[i]))return 0;
    return tns+setup/expected<.9*direct;
}
static inline int lis_opencl_tns_drop_candidate(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;int i,ok=1;
    for(i=0;i<3;++i)if(p->tns_tmp[i]){
        if(s->cl.clReleaseMemObject(p->tns_tmp[i])!=CL_SUCCESS)ok=0;
        p->tns_tmp[i]=NULL;
    }
    if(p->tns_kernel && s->cl.clReleaseKernel(p->tns_kernel)!=CL_SUCCESS)ok=0;
    p->tns_kernel=NULL;p->tns_enabled=p->tns_degree=0;
    return ok;
}
/* Release only the measured ISAI candidate, preserving the exact
 * triangular factor and schedule. Cache/refresh are excluded by caller. */
static inline int lis_opencl_adaptive_isai_drop(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;int i,j,ok=1;
    for(i=0;i<2;++i){
        for(j=0;j<3;++j)if(p->isai_csr[i][j]){
            if(s->cl.clReleaseMemObject(p->isai_csr[i][j])!=CL_SUCCESS)ok=0;
            p->isai_csr[i][j]=NULL;
        }
        if(p->isai_scale[i] && s->cl.clReleaseMemObject(p->isai_scale[i])!=CL_SUCCESS)ok=0;
        if(p->isai_tmp[i] && s->cl.clReleaseMemObject(p->isai_tmp[i])!=CL_SUCCESS)ok=0;
        p->isai_scale[i]=p->isai_tmp[i]=NULL;
        p->isai_nnz[i]=0;p->isai_payload[i]=0;
    }
    if(p->isai_kernel && s->cl.clReleaseKernel(p->isai_kernel)!=CL_SUCCESS)ok=0;
    p->isai_kernel=NULL;p->isai_enabled=0;
    p->isai_storage=p->isai_lanes=0;p->isai_local=0;
    p->isai_applies=p->isai_launches=0;
    return ok;
}

static inline cl_mem lis_opencl_tns_factor(lis_opencl_state *s,int n,int upper,
    cl_mem rhs,cl_mem a,cl_mem b)
{
    lis_opencl_ilu *p=&s->ilu;lis_opencl_tri *t=&p->tri[upper];
    cl_kernel k=p->tns_kernel;cl_int initial,step,rows=n,u=upper;
    size_t global=(size_t)n;cl_mem old=b,next=a,tmp;
    if(!rhs || !a || !b || rhs==a || rhs==b || a==b)return NULL;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(u),&u)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,3,sizeof(t->ptr),&t->ptr)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,4,sizeof(t->idx),&t->idx)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,5,sizeof(t->val),&t->val)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,sizeof(p->diag),&p->diag)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,7,sizeof(rhs),&rhs)!=CL_SUCCESS)return NULL;
    for(step=0;step<=p->tns_degree;++step) {
        initial=step==0;
        if(s->cl.clSetKernelArg(k,2,sizeof(initial),&initial)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,8,sizeof(old),&old)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,9,sizeof(next),&next)!=CL_SUCCESS ||
           s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)return NULL;
        ++p->tns_launches;tmp=old;old=next;next=tmp;
    }
    return old;
}

static inline int lis_opencl_tns_apply(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;cl_mem low,high,other;
    int i;
    if(!p->tns_enabled || n!=p->n || !r || !z)return 0;
    for(i=0;i<3;++i)if(r==p->tns_tmp[i] || z==p->tns_tmp[i])return 0;
    low=lis_opencl_tns_factor(s,n,0,r,p->tns_tmp[0],p->tns_tmp[1]);
    if(!low)return 0;
    other=low==p->tns_tmp[0]?p->tns_tmp[1]:p->tns_tmp[0];
    high=lis_opencl_tns_factor(s,n,1,low,other,p->tns_tmp[2]);
    if(!high || !lis_opencl_vec_copy(s,n,high,z))return 0;
    ++p->tns_applies;return 1;
}

static inline int lis_native_isai_spmv(lis_opencl_state *s,int n,int upper,cl_mem x,cl_mem y)
{
    lis_opencl_ilu *p=&s->ilu;cl_kernel k=p->isai_kernel;cl_int rows=n;size_t g=(size_t)n;
    if(!k || !x || !y || x==y || n<=0)return 0;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS)return 0;
    for(int j=0;j<3;++j)if(s->cl.clSetKernelArg(k,(cl_uint)j+1,sizeof(cl_mem),&p->isai_csr[upper][j])!=CL_SUCCESS)return 0;
    if(s->cl.clSetKernelArg(k,4,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,5,sizeof(y),&y)!=CL_SUCCESS)return 0;
    if(p->isai_local){
        cl_int mode=p->isai_storage,lanes=p->isai_lanes;
        size_t local=p->isai_local;
        if((size_t)n>(SIZE_MAX-(local-1))/(size_t)lanes)return 0;
        g=(((size_t)n*(size_t)lanes+local-1)/local)*local;
        if(s->cl.clSetKernelArg(k,6,sizeof(mode),&mode)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,7,sizeof(cl_mem),&p->isai_scale[upper])!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,8,sizeof(lanes),&lanes)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,9,local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,k,&g,&local)!=CL_SUCCESS)return 0;
    }else if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&g,NULL,0,NULL,NULL)!=CL_SUCCESS)return 0;
    ++p->isai_launches;return 1;
}
static inline int lis_native_isai_apply(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;cl_mem rhs=r;
    if(p->work){
        if(!lis_opencl_ilu_map(s,n,0,p->in_map,p->in_scale,r,p->work))return 0;
        rhs=p->work;
    }
    if(!lis_native_isai_spmv(s,n,0,rhs,p->isai_tmp[0]) ||
       !lis_native_isai_spmv(s,n,1,p->isai_tmp[0],p->isai_tmp[1]))return 0;
    if(p->work){
        if(!lis_opencl_ilu_map(s,n,1,p->out_map,p->out_scale,p->isai_tmp[1],z))return 0;
    }else if(!lis_opencl_vec_copy(s,n,p->isai_tmp[1],z))return 0;
    ++p->isai_applies;return 1;
}

static inline int lis_opencl_ilu_apply(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;
    int event;
    if(!p->ready || p->n!=n || !r || !z) return 0;
    if(p->tns_enabled)return lis_opencl_tns_apply(s,n,r,z);
    if(p->isai_enabled)return lis_native_isai_apply(s,n,r,z);
    if(p->batch_auto && !p->batch_decided && !p->cmd_policy && !lis_opencl_ilu_auto_select(s,n,r,z)) return 0;
    if(!lis_opencl_ilu_cmd_prepare(s,n))
        return lis_opencl_ilu_apply_direct(s,n,r,z);
    event=lis_cl_command_event(&s->cl,&p->cmd_event,0);
    if(!event) return 0;
    if(event==2) {
        ++p->cmd_busy;
        return lis_opencl_ilu_apply_direct(s,n,r,z);
    }
    if(!lis_opencl_vec_copy(s,n,r,p->work?p->cmd_in:p->cmd_out)) return 0;
    if(p->cmd_api.enqueue(0,NULL,p->cmd,0,NULL,&p->cmd_event)!=CL_SUCCESS) {
        /* A rejected enqueue does not modify the caller vectors. */
        lis_opencl_ilu_cmd_release(s);
        ++p->cmd_fallbacks;
        return lis_opencl_ilu_apply_direct(s,n,r,z);
    }
    if(!p->cmd_event) return 0;
    ++p->cmd_replays;
    return lis_opencl_vec_copy(s,n,p->cmd_out,z);
}


#define LIS_NATIVE_FSAI_WORK UINT64_C(200000000)
#define LIS_NATIVE_FSAI_BYTES (UINT64_C(256)*1024*1024)
static inline int lis_native_fsai_charge(uint64_t *work,uint64_t count)
{
    if(*work>LIS_NATIVE_FSAI_WORK || count>LIS_NATIVE_FSAI_WORK-*work)return 0;
    *work+=count;return 1;
}
static inline int lis_opencl_factor_spmv_args(lis_opencl_state *s,cl_kernel k,int n,
    const cl_mem csr[3],cl_mem x,cl_mem y)
{
    cl_int rows=n;
    if(!k || !x || !y || x==y || n<=0)return 0;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS)return 0;
    for(int j=0;j<3;++j)if(!csr[j] || s->cl.clSetKernelArg(k,(cl_uint)j+1,sizeof(cl_mem),&csr[j])!=CL_SUCCESS)return 0;
    return s->cl.clSetKernelArg(k,4,sizeof(x),&x)==CL_SUCCESS &&
           s->cl.clSetKernelArg(k,5,sizeof(y),&y)==CL_SUCCESS;
}

#define LIS_NATIVE_FSAI_CAP 32
/* Search validated canonical rows. Missing entries represent zero. */
static inline double lis_opencl_fsai_entry(const int *p,const int *j,const double *a,int row,int col)
{
    int lo=p[row],hi=p[row+1];
    while(lo<hi){int m=lo+(hi-lo)/2;if(j[m]<col)lo=m+1;else hi=m;}
    return lo<p[row+1] && j[lo]==col?a[lo]:0.;
}

/* FSAI reference port. G_i is the normalized restricted inverse row.
 * Normalize the principal block first, solve using Cholesky, then
 * undo diagonal scaling. Local SPD checks do not certify global SPD.
 * Caller owns private candidate arrays of n*cap entries. */
/* Deterministic independent row arithmetic. */
static inline int lis_opencl_fsai_row(int i,const int *p,const int *j,const double *a,
    const double *root,int cap,int *gj,double *gv,const int *frozen,int count)
{
    int k,q,m,pos,t,u,v,cols[LIS_NATIVE_FSAI_CAP],nz=0;
    double score[LIS_NATIVE_FSAI_CAP],c[LIS_NATIVE_FSAI_CAP][LIS_NATIVE_FSAI_CAP],
    l[LIS_NATIVE_FSAI_CAP][LIS_NATIVE_FSAI_CAP],w[LIS_NATIVE_FSAI_CAP];
    if(frozen){
        if(count<1 || count>cap || frozen[count-1]!=i)return 0;
        for(t=0;t<count;++t){
            if(frozen[t]<0 || frozen[t]>i || (t && frozen[t]<=frozen[t-1]))return 0;
            cols[t]=frozen[t];
        }
        m=count;
    }else{
    m=0;
    for(q=p[i];q<p[i+1] && j[q]<i;++q){
        double s=fabs((a[q]/root[i])/root[j[q]]);
        if(!isfinite(s))return 0;
        if(!s || cap==1)continue;
        k=j[q];pos=0;
        while(pos<m && (score[pos]>s || (score[pos]==s && cols[pos]<k)))++pos;
        if(pos>=cap-1)continue;
        if(m<cap-1)++m;
        for(t=m-1;t>pos;--t){cols[t]=cols[t-1];score[t]=score[t-1];}
        cols[pos]=k;score[pos]=s;
    }
    for(t=1;t<m;++t){k=cols[t];u=t;while(u && cols[u-1]>k){cols[u]=cols[u-1];--u;}cols[u]=k;}
    cols[m++]=i;
    }
    memset(l,0,sizeof(l));
    for(t=0;t<m;++t)for(u=0;u<=t;++u){
        double s=t==u?1.:(lis_opencl_fsai_entry(p,j,a,cols[t],cols[u])/root[cols[t]])/root[cols[u]];
        if(!isfinite(s))return 0;
        c[t][u]=c[u][t]=s;
        for(v=0;v<u;++v)s-=l[t][v]*l[u][v];
        if(t==u){
            if(!isfinite(s) || s<=64*DBL_EPSILON)return 0;
            l[t][u]=sqrt(s);
        }else{
            l[t][u]=s/l[u][u];if(!isfinite(l[t][u]))return 0;
        }
    }
    for(t=0;t<m;++t){
        double s=t==m-1?1.:0.;
        for(u=0;u<t;++u)s-=l[t][u]*w[u];
        w[t]=s/l[t][t];if(!isfinite(w[t]))return 0;
    }
    for(t=m-1;t>=0;--t){
        double s=w[t];
        for(u=t+1;u<m;++u)s-=l[u][t]*w[u];
        w[t]=s/l[t][t];if(!isfinite(w[t]))return 0;
    }
    if(!(w[m-1]>0.))return 0;
    {
        double norm=0.,defect=0.,energy=0.,d=sqrt(w[m-1]);
        for(t=0;t<m;++t){
            double s=0.;
            for(u=0;u<m;++u)s+=c[t][u]*w[u];
            if(!isfinite(s))return 0;
            energy+=(w[t]/d)*(s/d);
            norm=fmax(norm,fabs(w[t]));defect=fmax(defect,fabs(s-(t==m-1?1.:0.)));
        }
        if(!isfinite(energy) || fabs(energy-1.)>1e-8 || defect>1e-10*fmax(1.,norm))return 0;
        for(t=0;t<m;++t){
            double x=(w[t]/d)/root[cols[t]];
            if(!isfinite(x) || (t==m-1 && !(x>0.)))return 0;
            gj[nz]=cols[t];gv[nz++]=x;
        }
    }
    return nz;
}

static inline int lis_opencl_fsai_build_budgeted(int n,int nnz,const int *p,const int *j,const double *a,
    int cap,int *gp,int *gj,double *gv,uint64_t initial_work,uint64_t *charged,
    int threads,int *actual,const int *fp,const int *fj,int fnnz)
{
    double *root=NULL;
    int i,k,q,m,nz=0,ok=0;
    uint64_t work=initial_work;
    if(!charged || !actual)return 0;
    *charged=initial_work;*actual=0;
    if(threads<1 || threads>LIS_NATIVE_ISAI_THREADS)return 0;
#ifndef _OPENMP
    if(threads!=1)return 0;
#endif
    if(n<=0 || nnz<n || !p || !j || !a || !gp || !gj || !gv ||
       cap<1 || cap>LIS_NATIVE_FSAI_CAP || n>=INT_MAX/cap ||
       p[0]!=0 || p[n]!=nnz ||
       (uint64_t)n*cap*(sizeof(int)+sizeof(double))>LIS_NATIVE_FSAI_BYTES ||
       /* Charge canonical validation, symmetry lookups (at most 31 bisections
        * for int32 CSR) and both comparisons and shifts in row selection. */
       !lis_native_fsai_charge(&work,(uint64_t)nnz*(4*cap+80)))return 0;
    if((fp && (!fj || fnnz<n || fnnz>n*cap || fp[0]!=0 || fp[n]!=fnnz)) || (!fp && (fj || fnnz)))goto done;
    root=malloc((size_t)n*sizeof(double));if(!root)goto done;
    for(i=0;i<n;++i){
        double diag=0.;
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz)goto done;
        for(q=p[i];q<p[i+1];++q){
            k=j[q];
            if(k<0 || k>=n || (q>p[i] && k<=j[q-1]) || !isfinite(a[q]))goto done;
            if(k==i)diag=a[q];
        }
        if(!(diag>0.))goto done;
        root[i]=sqrt(diag);
    }
    for(i=0;i<n;++i)for(q=p[i];q<p[i+1];++q)
        if(a[q]!=lis_opencl_fsai_entry(p,j,a,j[q],i))goto done;
    /* Charge a deterministic upper bound before starting any row solve.
     * Each row's actual selected count cannot exceed this lower-neighbor
     * count, including normalized-score underflow. */
    for(i=0;i<n;++i){
        if(fp){
            if(fp[i]<0 || fp[i+1]<=fp[i] || fp[i+1]>fnnz || fp[i+1]-fp[i]>cap)goto done;
            m=fp[i+1]-fp[i];
        }else{
            m=1;
            for(q=p[i];q<p[i+1] && j[q]<i && m<cap;++q)if(a[q]!=0.)++m;
        }
        /* Include binary search comparisons/indexing, normalized block assembly,
         * Cholesky, triangular solves and the energy/defect check. */
        if(!lis_native_fsai_charge(&work,(uint64_t)m*m*(2*m+96)+16*(uint64_t)m))goto done;
    }
    ok=1;*actual=1;
    if(threads==1){
        for(i=0;i<n;++i){
            gp[i+1]=lis_opencl_fsai_row(i,p,j,a,root,cap,gj+(size_t)i*cap,gv+(size_t)i*cap,
                    fp?fj+fp[i]:NULL,fp?fp[i+1]-fp[i]:0);
            if(!gp[i+1])ok=0;
        }
    }
#ifdef _OPENMP
    else {
#pragma omp parallel num_threads(threads) reduction(&:ok)
        {
#pragma omp single
            *actual=omp_get_num_threads();
#pragma omp for schedule(static)
            for(i=0;i<n;++i){
                gp[i+1]=lis_opencl_fsai_row(i,p,j,a,root,cap,gj+(size_t)i*cap,gv+(size_t)i*cap,
                    fp?fj+fp[i]:NULL,fp?fp[i+1]-fp[i]:0);
                if(!gp[i+1])ok=0;
            }
        }
    }
#endif
    if(!ok)goto done;
    /* Compact in row order after all rows are computed. Before row i,
     * nz<=i*cap because each preceding row contributed at most cap entries;
     * memmove therefore cannot overwrite any later unconsumed row. */
    gp[0]=0;
    for(i=0;i<n;++i){
        m=gp[i+1];
        memmove(gj+nz,gj+(size_t)i*cap,(size_t)m*sizeof(int));
        memmove(gv+nz,gv+(size_t)i*cap,(size_t)m*sizeof(double));
        nz+=m;gp[i+1]=nz;
    }
done:
    *charged=work;free(root);return ok;
}

/* Canonical host builder remains strict, including duplicate rejection. */
static inline int lis_opencl_fsai_build(int n,int nnz,const int *p,const int *j,const double *a,
    int cap,int *gp,int *gj,double *gv,uint64_t *charged)
{
    int actual;
    return lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,0,charged,1,&actual,NULL,NULL,0);
}

static inline int lis_opencl_fsai_build_parallel(int n,int nnz,const int *p,const int *j,const double *a,
    int cap,int *gp,int *gj,double *gv,uint64_t *charged,int threads,int *actual)
{
    return lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,0,charged,threads,actual,NULL,NULL,0);
}

static inline int lis_opencl_fsai_build_pattern(int n,int nnz,const int *p,const int *j,const double *a,
    int cap,int *gp,int *gj,double *gv,uint64_t *charged,int threads,int *actual,
    const int *fp,const int *fj,int fnnz,uint64_t prior)
{
    return lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,prior,charged,threads,actual,fp,fj,fnnz);
}

/* In-place heap sift on a PRIVATE pair of arrays. The root bound prevents
 * signed overflow in 2*root+1 even for very long int32 CSR rows. */
static inline void lis_opencl_fsai_sift(int *j,double *a,int root,int count)
{
    while(root<count/2) {
        int child=2*root+1,k;
        double v;
        if(child+1<count && j[child]<j[child+1])++child;
        if(j[root]>=j[child])break;
        k=j[root];j[root]=j[child];j[child]=k;
        v=a[root];a[root]=a[child];a[child]=v;
        root=child;
    }
}

static inline void lis_opencl_fsai_sort_row(int *j,double *a,int count)
{
    int i,k;double v;
    for(i=count/2;i>0;--i)lis_opencl_fsai_sift(j,a,i-1,count);
    for(i=count-1;i>0;--i) {
        k=j[0];j[0]=j[i];j[i]=k;
        v=a[0];a[0]=a[i];a[i]=v;
        lis_opencl_fsai_sift(j,a,0,i);
    }
}

/* Inspect before allocation. Reserve the validation/copy charge, then a
 * conservative per-row heapsort charge, all from the existing work cap.
 * Sorted rows use the original arrays; no copy or sort is required. */
static inline int lis_opencl_fsai_input(int n,int nnz,const int *p,const int *j,
    const double *a,int *unsorted,uint64_t *work)
{
    int i,q;
    if(!p || !j || !a || n<=0 || nnz<n || p[0]!=0 || p[n]!=nnz ||
       !lis_native_fsai_charge(work,8*(uint64_t)nnz+4*(uint64_t)n))return 0;
    *unsorted=0;
    for(i=0;i<n;++i) {
        int disorder=0,len,bits=0;
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz)return 0;
        for(q=p[i];q<p[i+1];++q) {
            if(j[q]<0 || j[q]>=n || !isfinite(a[q]))return 0;
            if(q>p[i] && j[q]<=j[q-1])disorder=1;
        }
        if(!disorder)continue;
        *unsorted=1;
        len=p[i+1]-p[i];
        for(q=len;q>1;q/=2)++bits;
        if(!lis_native_fsai_charge(work,(uint64_t)len*(32*(uint64_t)(bits+1)+16)))return 0;
    }
    return 1;
}

/* Exact matrix bytes, not a hash or generation hint. Thread count is
 * intentionally excluded: the qualified builder is deterministic. */
static inline size_t lis_opencl_fsai_key(int n,int nnz,int cap,const int *p,const int *j,
    const double *a,unsigned char *key,size_t size,int compare)
{
    int policy[3]={n,nnz,cap},k;
    size_t off=0,bytes[4];
    const void *parts[4]={policy,p,j,a};
    if(n<=0 || nnz<n || !p || !j || !a || cap<1 || cap>LIS_NATIVE_FSAI_CAP ||
       (uint64_t)(n+1)*sizeof(int)+(uint64_t)nnz*(sizeof(int)+sizeof(double))+sizeof(policy)>LIS_OPENCL_ISAI_CACHE_BYTES)return 0;
    bytes[0]=sizeof(policy);bytes[1]=((size_t)n+1)*sizeof(int);
    bytes[2]=(size_t)nnz*sizeof(int);bytes[3]=(size_t)nnz*sizeof(double);
    for(k=0;k<4;++k){
        if(key){
            if(off>size || bytes[k]>size-off)return 0;
            if(compare){if(memcmp(key+off,parts[k],bytes[k]))return 0;}
            else memcpy(key+off,parts[k],bytes[k]);
        }
        off+=bytes[k];
    }
    return off;
}

/* Exact key prefix is dimensions, cap and CSR structure. Numerical
 * drift uses the same normalized metric as ISAI; no hash-only match. */
static inline int lis_opencl_fsai_refresh_match(const lis_opencl_isai_cache *c,int n,int nnz,int cap,
    const int *p,const int *j,const double *a,size_t keybytes,double *drift)
{
    int policy[3]={n,nnz,cap};
    size_t off=sizeof(policy),rows=((size_t)n+1)*sizeof(int),cols=(size_t)nnz*sizeof(int);
    *drift=0.;
    if(!keybytes || !c->key || c->bytes!=keybytes ||
       memcmp(c->key,policy,sizeof(policy)) || memcmp(c->key+off,p,rows) ||
       memcmp(c->key+off+rows,j,cols))return 0;
    off+=rows+cols;
    return lis_native_isai_drift_part(c->key,&off,c->bytes,a,(size_t)nnz,drift) && off==c->bytes;
}
static inline int lis_opencl_fsai_setup_impl(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int cap,int block)
{
    int *gp=NULL,*gj=NULL,*tp=NULL,*tj=NULL,*next=NULL,*sj=NULL,*fp=NULL,*fj=NULL,i,k,q,nz,ok=0,unsorted=0;
    int refreshed=0,age=0;
    double *gv=NULL,*tv=NULL,*sa=NULL;
    const int *original_j=j;const double *original_a=a;
    size_t rows,capacity,bytes,keybytes=0;
    lis_opencl_isai_cache *cached=NULL;
    uint64_t charged=0,estimate;
    const char *reason="invalid input or sorting work budget";
    int actual=0,threads=lis_native_isai_option(getenv("LIS_OPENCL_FSAI_BUILD_THREADS"),1,1,LIS_NATIVE_ISAI_THREADS);
    const char *refresh=getenv("LIS_OPENCL_FSAI_REFRESH");
    int drift_pct=lis_native_isai_option(getenv("LIS_OPENCL_FSAI_REFRESH_DRIFT_PCT"),10,0,200);
    int age_limit=lis_native_isai_option(getenv("LIS_OPENCL_FSAI_REFRESH_MAX_AGE"),4,0,1000);
    cl_int err;
    if(block && ((block!=3 && block!=6) || cap!=block || n<=0 || n%block))return 0;
    if(threads<1 || (refresh && strcmp(refresh,"0") && strcmp(refresh,"1")) ||
       (refresh && !strcmp(refresh,"1") && (drift_pct<0 || age_limit<0)))return 0;
#ifndef _OPENMP
    if(threads!=1)return 0;
#endif
    if(!s || s->disabled || s->fsai.ready || s->ilu.ready || s->amg.ready ||
       n<=0 || nnz<n || cap<1 || cap>LIS_NATIVE_FSAI_CAP || n>=INT_MAX/cap)return 0;
    capacity=(size_t)n*cap;rows=((size_t)n+1)*sizeof(int);bytes=(size_t)n*sizeof(double);
    /* Host and device candidate/transpose copies plus scratch, excluding
     * unrelated solver/runtime allocations. Bound before any allocation. */
    estimate=4*(uint64_t)capacity*(sizeof(int)+sizeof(double))+4*(uint64_t)rows+4*(uint64_t)bytes;
    if(estimate>LIS_NATIVE_FSAI_BYTES)return 0;
    if(!lis_opencl_fsai_input(n,nnz,p,j,a,&unsorted,&charged))goto done;
    cached=&s->fsai_cache;
    /* Cache key identifies the original CSR, not a sorted temporary copy. */
    if(!block && getenv("LIS_OPENCL_FSAI_CACHE") && !strcmp(getenv("LIS_OPENCL_FSAI_CACHE"),"1")) {
        reason="device initialization";
        if(!lis_opencl_state_init(s))goto done;
        if(lis_opencl_fsai_cache_requested(s)) {
            keybytes=lis_opencl_fsai_key(n,nnz,cap,p,original_j,original_a,NULL,0,0);
            if(keybytes && cached->key && cached->bytes==keybytes &&
               lis_opencl_fsai_key(n,nnz,cap,p,original_j,original_a,cached->key,cached->bytes,1)==keybytes) {
                nz=cached->nnz[0];
                reason="invalid cached FSAI snapshot";
                if(nz<=0 || (size_t)nz>capacity || cached->nnz[1]!=nz)goto done;
                for(i=0;i<2;++i)for(k=0;k<3;++k)if(!cached->csr[i][k])goto done;
                for(i=0;i<2;++i)for(k=0;k<3;++k){s->fsai.csr[i][k]=cached->csr[i][k];cached->csr[i][k]=NULL;}
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: exact FSAI cache hit\n");
                goto workspace;
            }
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: exact FSAI cache miss\n");
        }
    }
    if(!refresh || strcmp(refresh,"1") || !keybytes)lis_opencl_isai_cache_release(&s->cl,cached);
    if(unsorted) {
        /* Include private index/value copies in the same 256 MiB budget.
         * The authoritative CSR, including its summation order, is untouched. */
        reason="private CSR copy memory budget";
        if((uint64_t)nnz*(sizeof(int)+sizeof(double))>LIS_NATIVE_FSAI_BYTES-estimate)goto done;
        estimate+=(uint64_t)nnz*(sizeof(int)+sizeof(double));
        reason="private CSR copy allocation";
        sj=malloc((size_t)nnz*sizeof(int));sa=malloc((size_t)nnz*sizeof(double));
        if(!sj || !sa)goto done;
        memcpy(sj,j,(size_t)nnz*sizeof(int));memcpy(sa,a,(size_t)nnz*sizeof(double));
        for(i=0;i<n;++i) {
            for(q=p[i]+1;q<p[i+1];++q)if(sj[q]<=sj[q-1])break;
            if(q<p[i+1])lis_opencl_fsai_sort_row(sj+p[i],sa+p[i],p[i+1]-p[i]);
        }
        j=sj;a=sa;
    }
    reason="host factor allocation";
    gp=malloc(rows);gj=malloc(capacity*sizeof(int));gv=malloc(capacity*sizeof(double));
    if(!gp || !gj || !gv)goto done;
    reason="duplicate columns, symmetry, local SPD, numerical or work-budget check";
    if(refresh && !strcmp(refresh,"1") && keybytes && cached->key){
        double drift=0.;
        int count=cached->nnz[0];
        if(!lis_opencl_fsai_refresh_match(cached,n,nnz,cap,p,original_j,original_a,keybytes,&drift)){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FSAI refresh rebuild reason=structure-or-policy\n");
        }else if(cached->refresh_age>=age_limit || drift>drift_pct*.01){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FSAI refresh rebuild reason=%s\n",
                cached->refresh_age>=age_limit?"age":"drift");
        }else if(count>=n && count<=n*cap && cached->nnz[1]==count &&
            estimate+cached->bytes+cached->payload[0]+cached->payload[1]+rows+
            (uint64_t)count*sizeof(int)+keybytes<=LIS_NATIVE_FSAI_BYTES){
            for(i=0;i<2;++i)for(k=0;k<3;++k)if(!cached->csr[i][k])goto done;
            fp=malloc(rows);fj=malloc((size_t)count*sizeof(int));
            if(fp && fj){
                if(s->cl.clEnqueueReadBuffer(s->queue,cached->csr[0][0],CL_TRUE,0,rows,fp,0,NULL,NULL)!=CL_SUCCESS ||
                   s->cl.clEnqueueReadBuffer(s->queue,cached->csr[0][1],CL_TRUE,0,(size_t)count*sizeof(int),fj,0,NULL,NULL)!=CL_SUCCESS)goto done;
                refreshed=lis_opencl_fsai_build_pattern(n,nnz,p,j,a,cap,gp,gj,gv,&charged,threads,&actual,fp,fj,count,charged);
                if(refreshed && (memcmp(gp,fp,rows) || memcmp(gj,fj,(size_t)count*sizeof(int))))goto done;
                if(refreshed)age=cached->refresh_age+1;
                if(!refreshed && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FSAI refresh rebuild reason=restricted-row\n");
            }
        }
    }
    free(fp);fp=NULL;free(fj);fj=NULL;
    if(!refreshed){
        lis_opencl_isai_cache_release(&s->cl,cached);
        if(block){
            /* Full lower block pattern, including structurally absent entries. */
            int count=0;
            if((uint64_t)rows+(uint64_t)capacity*sizeof(int)>LIS_NATIVE_FSAI_BYTES-estimate)goto done;
            fp=malloc(rows);fj=malloc(capacity*sizeof(int));
            if(!fp || !fj)goto done;
            fp[0]=0;
            for(i=0;i<n;++i){
                for(k=i-i%block;k<=i;++k)fj[count++]=k;
                fp[i+1]=count;
            }
            if(!lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,charged,&charged,threads,&actual,fp,fj,count))goto done;
            free(fp);fp=NULL;free(fj);fj=NULL;
        }else if(!lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,charged,&charged,threads,&actual,NULL,NULL,0))goto done;
    }
    if(lis_opencl_verbose() && threads>1)
        fprintf(stderr,"LIS OpenCL: FSAI builder requested=%d actual=%d\n",threads,actual);
    reason="device initialization";
    if(!lis_opencl_state_init(s))goto done;
    reason="transpose or device allocation";
    nz=gp[n];tp=calloc((size_t)n+1,sizeof(int));tj=malloc((size_t)nz*sizeof(int));
    tv=malloc((size_t)nz*sizeof(double));next=malloc(rows);
    if(!tp || !tj || !tv || !next)goto done;
    for(q=0;q<nz;++q)++tp[gj[q]+1];
    for(i=0;i<n;++i)tp[i+1]+=tp[i];
    memcpy(next,tp,rows);
    for(i=0;i<n;++i)for(q=gp[i];q<gp[i+1];++q){
        k=next[gj[q]]++;tj[k]=i;tv[k]=gv[q];
    }
    s->fsai.csr[0][2]=lis_opencl_const_buffer(s,(size_t)nz*sizeof(double),gv);
    s->fsai.csr[1][2]=lis_opencl_const_buffer(s,(size_t)nz*sizeof(double),tv);
    if(refreshed){
        if(!s->fsai.csr[0][2] || !s->fsai.csr[1][2])goto done;
        for(i=0;i<2;++i)for(k=0;k<2;++k){s->fsai.csr[i][k]=cached->csr[i][k];cached->csr[i][k]=NULL;}
        lis_opencl_isai_cache_release(&s->cl,cached);
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FSAI frozen refresh accepted age=%d pattern_buffers_reused=4\n",age);
    }else{
        s->fsai.csr[0][0]=lis_opencl_const_buffer(s,rows,gp);
        s->fsai.csr[0][1]=lis_opencl_const_buffer(s,(size_t)nz*sizeof(int),gj);
        s->fsai.csr[1][0]=lis_opencl_const_buffer(s,rows,tp);
        s->fsai.csr[1][1]=lis_opencl_const_buffer(s,(size_t)nz*sizeof(int),tj);
    }
    for(i=0;i<2;++i)for(k=0;k<3;++k)if(!s->fsai.csr[i][k])goto done;
    if(keybytes) {
        uint64_t payload=(uint64_t)rows+(uint64_t)nz*(sizeof(int)+sizeof(double));
        if(2*payload+keybytes<=LIS_OPENCL_ISAI_CACHE_BYTES &&
           keybytes<=LIS_NATIVE_FSAI_BYTES-estimate) {
            cached->key=malloc(keybytes);
            if(cached->key && lis_opencl_fsai_key(n,nnz,cap,p,original_j,original_a,cached->key,keybytes,0)==keybytes){
                cached->bytes=keybytes;cached->payload[0]=cached->payload[1]=(size_t)payload;
                cached->nnz[0]=cached->nnz[1]=nz;cached->refresh_age=age;
            }else lis_opencl_isai_cache_release(&s->cl,cached);
        }
    }
workspace:
    reason="device workspace allocation";
    s->fsai.kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
    if(!s->fsai.kernel || err!=CL_SUCCESS)goto done;
    s->fsai.tmp=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(!s->fsai.tmp || err!=CL_SUCCESS)goto done;
    s->fsai.n=n;s->fsai.cap=cap;s->fsai.nnz=nz;s->fsai.ready=1;ok=1;
    if(lis_opencl_verbose()){
        if(block)fprintf(stderr,"LIS OpenCL: native block Jacobi selected dof=%d blocks=%d factor_nnz=%d work=%llu\n",
            block,n/block,nz,(unsigned long long)charged);
        else fprintf(stderr,"LIS OpenCL: native FSAI selected cap=%d nnz=%d work=%llu sorted_copy=%d\n",
            cap,nz,(unsigned long long)charged,unsorted);
    }
done:
    free(sj);free(sa);free(gp);free(gj);free(gv);free(tp);free(tj);free(tv);free(next);free(fp);free(fj);
    if(!ok) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native FSAI rejection: %s\n",reason);
        lis_opencl_fsai_destroy(s);
        lis_opencl_isai_cache_release(&s->cl,&s->fsai_cache);
    }
    return ok;
}

static inline int lis_opencl_fsai_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int cap)
{ return lis_opencl_fsai_setup_impl(s,n,nnz,p,j,a,cap,0); }

static inline int lis_opencl_block_jacobi_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int block)
{ return (block==3 || block==6) && lis_opencl_fsai_setup_impl(s,n,nnz,p,j,a,block,block); }

/* FGMRES only: require local SPD blocks, not global SPD.
 * Validate the complete original CSR before extracting a bounded
 * diagonal-block matrix. Existing setup independently checks local
 * symmetry and positive Cholesky pivots; the original CSR is untouched. */
static inline int lis_opencl_block_jacobi_local_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int block)
{
    int *bp=NULL,*bj=NULL,i,k,nz=0,ok=0;
    double *bv=NULL;
    size_t capacity;
    if((block!=3 && block!=6) || n<=0 || n>8192 || n%block ||
       nnz<n || nnz>262144 || !p || !j || !a || p[0]!=0 || p[n]!=nnz)return 0;
    for(i=0;i<n;++i){
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz)return 0;
        for(k=p[i];k<p[i+1];++k)
            if(j[k]<0 || j[k]>=n || (k>p[i] && j[k]<=j[k-1]) || !isfinite(a[k]))return 0;
    }
    capacity=(size_t)n*block;
    bp=malloc(((size_t)n+1)*sizeof(int));bj=malloc(capacity*sizeof(int));
    bv=malloc(capacity*sizeof(double));
    if(!bp || !bj || !bv)goto done;
    bp[0]=0;
    for(i=0;i<n;++i){
        for(k=p[i];k<p[i+1];++k)if(j[k]/block==i/block){
            if((size_t)nz>=capacity)goto done;
            bj[nz]=j[k];bv[nz++]=a[k];
        }
        bp[i+1]=nz;
    }
    ok=lis_opencl_block_jacobi_setup(s,n,nz,bp,bj,bv,block);
    if(ok && lis_opencl_verbose())fprintf(stderr,
        "LIS OpenCL: native block Jacobi local-only dof=%d block_csr_nnz=%d original_nnz=%d\n",block,nz,nnz);
done:
    free(bp);free(bj);free(bv);return ok;
}

/* Tiny dense partial-pivot LU, normalized by max |B_ij|.
 * Reject poorly conditioned blocks, and independently check both
 * products of the computed inverse before uploading any factor. */
static inline int lis_opencl_block_lu_inverse(int bs,const double b[6][6],
    double inv[6][6],int *swaps)
{
    double lu[6][6],v[6],norm=0.,scale=0.,ainorm=0.;
    int perm[6],i,j,k,p;
    if((bs!=3 && bs!=6) || !swaps)return 0;
    for(i=0;i<bs;++i)for(j=0;j<bs;++j){
        if(!isfinite(b[i][j]))return 0;
        scale=fmax(scale,fabs(b[i][j]));
    }
    if(!(scale>0.))return 0;
    for(i=0;i<bs;++i){
        double row=0.;
        perm[i]=i;
        for(j=0;j<bs;++j){lu[i][j]=b[i][j]/scale;row+=fabs(lu[i][j]);}
        norm=fmax(norm,row);
    }
    for(k=0;k<bs;++k){
        p=k;
        for(i=k+1;i<bs;++i)if(fabs(lu[i][k])>fabs(lu[p][k]))p=i;
        if(!isfinite(lu[p][k]) || fabs(lu[p][k])<=64*DBL_EPSILON)return 0;
        if(p!=k){
            int ip=perm[k];perm[k]=perm[p];perm[p]=ip;
            for(j=0;j<bs;++j){double tmp=lu[k][j];lu[k][j]=lu[p][j];lu[p][j]=tmp;}
            ++*swaps;
        }
        for(i=k+1;i<bs;++i){
            lu[i][k]/=lu[k][k];
            for(j=k+1;j<bs;++j)lu[i][j]-=lu[i][k]*lu[k][j];
        }
    }
    for(j=0;j<bs;++j){
        for(i=0;i<bs;++i){
            double x=perm[i]==j?1.:0.;
            for(k=0;k<i;++k)x-=lu[i][k]*v[k];
            v[i]=x;
        }
        for(i=bs-1;i>=0;--i){
            double x=v[i];
            for(k=i+1;k<bs;++k)x-=lu[i][k]*v[k];
            v[i]=x/lu[i][i];
            if(!isfinite(v[i]))return 0;
        }
        for(i=0;i<bs;++i)inv[i][j]=v[i];
    }
    for(i=0;i<bs;++i){
        double row=0.;
        for(j=0;j<bs;++j)row+=fabs(inv[i][j]);
        ainorm=fmax(ainorm,row);
    }
    if(!isfinite(norm*ainorm) || norm*ainorm>1e8)return 0;
    for(i=0;i<bs;++i)for(j=0;j<bs;++j){
        inv[i][j]/=scale;
        if(!isfinite(inv[i][j]))return 0;
    }
    for(i=0;i<bs;++i)for(j=0;j<bs;++j){
        double left=0.,right=0.,target=i==j?1.:0.;
        for(k=0;k<bs;++k){
            left+=b[i][k]*inv[k][j];right+=inv[i][k]*b[k][j];
        }
        if(!isfinite(left) || !isfinite(right) ||
           fabs(left-target)>1e-10 || fabs(right-target)>1e-10)return 0;
    }
    return 1;
}

/* Bounded host reference for true block ILU(0), not block Jacobi.
 * The pattern is the union of original scalar entries by node pair.
 * Unit block L and block U share one immutable sparse pattern; U's
 * diagonal inverse is computed with the checked local pivoted LU above.
 * No runtime policy/device publication until separately qualified. */
#define LIS_OPENCL_BLOCK_ILU0_COEFFS 1048576
#define LIS_OPENCL_BLOCK_ILU0_WORK UINT64_C(200000000)
typedef struct {
    int n,bs,blocks,nnzb,swaps;
    int *p,*j,*diag;
    double *v,*inv;
    uint64_t work,dropped;
} lis_opencl_block_ilu0;

static inline void lis_opencl_block_ilu0_free(lis_opencl_block_ilu0 *f)
{
    if(!f)return;
    free(f->p);free(f->j);free(f->diag);free(f->v);free(f->inv);
    memset(f,0,sizeof(*f));
}

static inline int lis_opencl_block_ilu0_cmp(const void *a,const void *b)
{
    int x=*(const int *)a,y=*(const int *)b;
    return (x>y)-(x<y);
}

static inline int lis_opencl_block_ilu0_find(const lis_opencl_block_ilu0 *f,int row,int col)
{
    int lo=f->p[row],hi=f->p[row+1],end=hi;
    while(lo<hi){
        int mid=lo+(hi-lo)/2;
        if(f->j[mid]<col)lo=mid+1;else hi=mid;
    }
    return lo<end && f->j[lo]==col?lo:-1;
}

static inline int lis_opencl_block_ilu0_charge(lis_opencl_block_ilu0 *f,uint64_t limit,uint64_t cost)
{
    if(f->work>limit || cost>limit-f->work)return 0;
    f->work+=cost;return 1;
}

static inline int lis_opencl_block_ilu0_mul(int bs,const double *a,const double *b,double *c)
{
    int i,j,k;
    for(i=0;i<bs;++i)for(j=0;j<bs;++j){
        double x=0.;
        for(k=0;k<bs;++k)x+=a[i*bs+k]*b[k*bs+j];
        if(!isfinite(x))return 0;
        c[i*bs+j]=x;
    }
    return 1;
}

static inline int lis_opencl_block_ilu0_build(lis_opencl_block_ilu0 *out,int n,int nnz,
    const int *p,const int *j,const double *a,int bs,uint64_t limit)
{
    lis_opencl_block_ilu0 f={0};
    int *mark=NULL,i,k,q,r,c,cap,area,ok=0;
    double tmp[36],b[6][6],inv[6][6];
    uint64_t cube;
    if(!out || out->p || out->j || out->diag || out->v || out->inv ||
       (bs!=3 && bs!=6) || n<=0 || n>8192 || n%bs || nnz<n || nnz>262144 ||
       !p || !j || !a || p[0]!=0 || p[n]!=nnz ||
       !limit || limit>LIS_OPENCL_BLOCK_ILU0_WORK)return 0;
    for(i=0;i<n;++i){
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz)return 0;
        for(k=p[i];k<p[i+1];++k)
            if(j[k]<0 || j[k]>=n || (k>p[i] && j[k]<=j[k-1]) || !isfinite(a[k]))return 0;
    }
    f.n=n;f.bs=bs;f.blocks=n/bs;area=bs*bs;cube=(uint64_t)area*bs;
    cap=LIS_OPENCL_BLOCK_ILU0_COEFFS/area;
    if(cap>nnz)cap=nnz;
    f.p=malloc(((size_t)f.blocks+1)*sizeof(int));f.j=malloc((size_t)cap*sizeof(int));
    f.diag=malloc((size_t)f.blocks*sizeof(int));mark=calloc((size_t)f.blocks,sizeof(int));
    if(!f.p || !f.j || !f.diag || !mark)goto done;
    f.p[0]=0;
    /* Sparse block union: one marker per node, sorted columns per row. */
    for(r=0;r<f.blocks;++r){
        for(i=r*bs;i<(r+1)*bs;++i)for(k=p[i];k<p[i+1];++k){
            c=j[k]/bs;
            if(mark[c]!=r+1){
                if(f.nnzb>=cap)goto done;
                mark[c]=r+1;f.j[f.nnzb++]=c;
            }
        }
        f.p[r+1]=f.nnzb;
        qsort(f.j+f.p[r],(size_t)(f.p[r+1]-f.p[r]),sizeof(int),lis_opencl_block_ilu0_cmp);
        f.diag[r]=lis_opencl_block_ilu0_find(&f,r,r);
        if(f.diag[r]<0)goto done;
    }
    f.v=calloc((size_t)f.nnzb*area,sizeof(double));
    f.inv=malloc((size_t)f.blocks*area*sizeof(double));
    if(!f.v || !f.inv)goto done;
    for(i=0;i<n;++i)for(k=p[i];k<p[i+1];++k){
        q=lis_opencl_block_ilu0_find(&f,i/bs,j[k]/bs);
        if(q<0)goto done;
        f.v[(size_t)q*area+(i%bs)*bs+j[k]%bs]=a[k];
    }
    for(i=0;i<f.blocks;++i)mark[i]=-1;
    /* Block Gaussian elimination in original node order. Drop fill
     * only at missing node pairs; never allocate a dense global matrix. */
    for(r=0;r<f.blocks;++r){
        for(k=f.p[r];k<f.p[r+1];++k)mark[f.j[k]]=k;
        for(k=f.p[r];k<f.diag[r];++k){
            int col=f.j[k],u;
            double *lower=f.v+(size_t)k*area;
            if(!lis_opencl_block_ilu0_charge(&f,limit,cube) ||
               !lis_opencl_block_ilu0_mul(bs,lower,f.inv+(size_t)col*area,tmp))goto done;
            memcpy(lower,tmp,(size_t)area*sizeof(double));
            for(u=f.diag[col]+1;u<f.p[col+1];++u){
                q=mark[f.j[u]];
                if(!lis_opencl_block_ilu0_charge(&f,limit,1))goto done;
                if(q<0){++f.dropped;continue;}
                if(!lis_opencl_block_ilu0_charge(&f,limit,cube) ||
                   !lis_opencl_block_ilu0_mul(bs,lower,f.v+(size_t)u*area,tmp))goto done;
                for(i=0;i<area;++i){
                    double *x=f.v+(size_t)q*area+i;
                    *x-=tmp[i];if(!isfinite(*x))goto done;
                }
            }
        }
        if(!lis_opencl_block_ilu0_charge(&f,limit,8*cube))goto done;
        for(i=0;i<bs;++i)for(c=0;c<bs;++c)b[i][c]=f.v[(size_t)f.diag[r]*area+i*bs+c];
        if(!lis_opencl_block_lu_inverse(bs,b,inv,&f.swaps))goto done;
        for(i=0;i<bs;++i)for(c=0;c<bs;++c)f.inv[(size_t)r*area+i*bs+c]=inv[i][c];
        for(k=f.p[r];k<f.p[r+1];++k)mark[f.j[k]]=-1;
    }
    *out=f;memset(&f,0,sizeof(f));ok=1;
done:
    free(mark);lis_opencl_block_ilu0_free(&f);return ok;
}

/* Private host reference action, transactional also for aliased r/z.
 * The factor is builder-owned; no device transfer or CPU solver routing. */
static inline int lis_opencl_block_ilu0_apply_host(const lis_opencl_block_ilu0 *f,
    const double *r,double *z)
{
    double *w=NULL,t[6],v;
    int b,bs,area,i,j,k,col,ok=0;
    if(!f || !f->p || !f->j || !f->diag || !f->v || !f->inv || !r || !z ||
       (f->bs!=3 && f->bs!=6) || f->n<=0 || f->n>8192 || f->n%f->bs ||
       f->blocks!=f->n/f->bs)return 0;
    bs=f->bs;area=bs*bs;
    w=malloc((size_t)f->n*sizeof(double));if(!w)return 0;
    for(i=0;i<f->n;++i){if(!isfinite(r[i]))goto done;w[i]=r[i];}
    for(b=0;b<f->blocks;++b)for(k=f->p[b];k<f->diag[b];++k){
        const double *m=f->v+(size_t)k*area;
        col=f->j[k];
        for(i=0;i<bs;++i){
            v=w[b*bs+i];
            for(j=0;j<bs;++j)v-=m[i*bs+j]*w[col*bs+j];
            if(!isfinite(v))goto done;
            w[b*bs+i]=v;
        }
    }
    for(b=f->blocks-1;b>=0;--b){
        for(i=0;i<bs;++i)t[i]=w[b*bs+i];
        for(k=f->diag[b]+1;k<f->p[b+1];++k){
            const double *m=f->v+(size_t)k*area;
            col=f->j[k];
            for(i=0;i<bs;++i)for(j=0;j<bs;++j)t[i]-=m[i*bs+j]*w[col*bs+j];
        }
        for(i=0;i<bs;++i){
            v=0.;
            for(j=0;j<bs;++j)v+=f->inv[(size_t)b*area+i*bs+j]*t[j];
            if(!isfinite(v))goto done;
            w[b*bs+i]=v;
        }
    }
    memcpy(z,w,(size_t)f->n*sizeof(double));ok=1;
done:
    free(w);return ok;
}

/* Exact block dependency levels, independent in each triangular sweep.
 * Device object is explicitly owned by its caller and must be released
 * before the solve-scoped context. No runtime policy/cache yet. */
#define LIS_OPENCL_BLOCK_ILU0_LEVELS 512
/* Builder-owned factor pattern. Compute topological depth in natural
 * forward/reverse order, then stable-counting-sort nodes by depth. */
static inline int lis_opencl_block_ilu0_schedule(const lis_opencl_block_ilu0 *f,
    int upper,int cap,int *order,int *offset,int *levels,int *width)
{
    int *level=NULL,*next=NULL,i,k,b,col,depth,maxlevel=0,ok=0;
    if(!f || !f->p || !f->j || !f->diag || !order || !offset ||
       !levels || !width || (upper!=0 && upper!=1) ||
       cap<1 || cap>LIS_OPENCL_BLOCK_ILU0_LEVELS ||
       f->blocks<1 || f->blocks>8192/3 || f->nnzb<f->blocks ||
       f->p[0]!=0 || f->p[f->blocks]!=f->nnzb)return 0;
    level=calloc((size_t)f->blocks,sizeof(int));
    next=calloc((size_t)cap,sizeof(int));if(!level || !next)goto done;
    for(i=0;i<f->blocks;++i){
        b=upper?f->blocks-1-i:i;
        if(f->p[b]<0 || f->p[b+1]>f->nnzb ||
           f->diag[b]<f->p[b] || f->diag[b]>=f->p[b+1] ||
           f->j[f->diag[b]]!=b)goto done;
        depth=0;
        for(k=upper?f->diag[b]+1:f->p[b];k<(upper?f->p[b+1]:f->diag[b]);++k){
            col=f->j[k];
            if(col<0 || col>=f->blocks || (upper?col<=b:col>=b))goto done;
            if(depth<=level[col])depth=level[col]+1;
        }
        if(depth>=cap)goto done;
        level[b]=depth;++next[depth];if(depth>maxlevel)maxlevel=depth;
    }
    *levels=maxlevel+1;*width=0;offset[0]=0;
    for(i=0;i<*levels;++i){
        if(next[i]>*width)*width=next[i];
        offset[i+1]=offset[i]+next[i];next[i]=offset[i];
    }
    for(b=0;b<f->blocks;++b)order[next[level[b]]++]=b;
    ok=1;
done:
    free(level);free(next);return ok;
}

static inline int lis_opencl_block_ilu0_device_setup(lis_opencl_state *s,
    const lis_opencl_block_ilu0 *f,lis_opencl_block_ilu0_device *out)
{
    lis_opencl_block_ilu0_device d={0};
    int *order=NULL,k,ok=0;
    size_t ni,area;
    cl_int err;
    if(!s || s->disabled || !f || !out || out->kernel || out->p ||
       !f->p || !f->j || !f->diag || !f->v || !f->inv ||
       (f->bs!=3 && f->bs!=6) || f->n<1 || f->n>8192 ||
       f->n%f->bs || f->blocks!=f->n/f->bs ||
       f->nnzb<f->blocks || f->nnzb>LIS_OPENCL_BLOCK_ILU0_COEFFS/(f->bs*f->bs))return 0;
    d.n=f->n;d.bs=f->bs;d.blocks=f->blocks;area=(size_t)f->bs*f->bs;
    ni=(size_t)f->blocks*sizeof(int);
    order=malloc(ni);
    if(!order || !lis_opencl_state_init(s))goto done;
    for(k=0;k<2;++k){
        d.offset[k]=malloc((LIS_OPENCL_BLOCK_ILU0_LEVELS+1)*sizeof(int));
        if(!d.offset[k] || !lis_opencl_block_ilu0_schedule(f,k,LIS_OPENCL_BLOCK_ILU0_LEVELS,
           order,d.offset[k],&d.levels[k],&d.width[k]))goto done;
        d.order[k]=lis_opencl_const_buffer(s,ni,order);
        if(!d.order[k])goto done;
    }
    d.p=lis_opencl_const_buffer(s,ni+sizeof(int),f->p);
    d.j=lis_opencl_const_buffer(s,(size_t)f->nnzb*sizeof(int),f->j);
    d.diag=lis_opencl_const_buffer(s,ni,f->diag);
    d.v=lis_opencl_const_buffer(s,(size_t)f->nnzb*area*sizeof(double),f->v);
    d.inv=lis_opencl_const_buffer(s,(size_t)f->blocks*area*sizeof(double),f->inv);
    if(!d.p || !d.j || !d.diag || !d.v || !d.inv)goto done;
    d.kernel=lis_opencl_optional_kernel(s,"lis_block_ilu0_level",&err);
    if(!d.kernel || err!=CL_SUCCESS)goto done;
    *out=d;memset(&d,0,sizeof(d));ok=1;
done:
    free(order);lis_opencl_block_ilu0_device_free(s,&d);return ok;
}

/* In-order queue supplies inter-level ordering. One work-item owns a
 * complete node; r==z is safe since it reads only its own original RHS.
 * On enqueue failure z is private/undefined, never a published solution. */
static inline int lis_opencl_block_ilu0_device_apply(lis_opencl_state *s,
    lis_opencl_block_ilu0_device *d,int n,cl_mem r,cl_mem z)
{
    int upper,l,first;size_t global;cl_kernel k;
    if(!s || !d || !d->kernel || n!=d->n || !r || !z)return 0;
    k=d->kernel;
    if(s->cl.clSetKernelArg(k,0,sizeof(d->bs),&d->bs)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,4,sizeof(d->p),&d->p)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,5,sizeof(d->j),&d->j)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,sizeof(d->diag),&d->diag)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,7,sizeof(d->v),&d->v)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,8,sizeof(d->inv),&d->inv)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,9,sizeof(r),&r)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,10,sizeof(z),&z)!=CL_SUCCESS)return 0;
    for(upper=0;upper<2;++upper){
        if(s->cl.clSetKernelArg(k,1,sizeof(upper),&upper)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(d->order[upper]),&d->order[upper])!=CL_SUCCESS)return 0;
        for(l=0;l<d->levels[upper];++l){
            first=d->offset[upper][l];global=(size_t)(d->offset[upper][l+1]-first);
            if(!global || s->cl.clSetKernelArg(k,2,sizeof(first),&first)!=CL_SUCCESS ||
               lis_opencl_optional_enqueue(s,k,&global,NULL)!=CL_SUCCESS)return 0;
            ++d->launches;
        }
    }
    ++d->applies;return 1;
}

/* Only the explicit resident FGMRES policy calls this wrapper. Host
 * reference factors are private and released after immutable upload. */
static inline int lis_opencl_block_ilu0_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int bs)
{
    lis_opencl_block_ilu0 f={0};
    int ok=0;
    if(!s || s->disabled || s->block_ilu0.kernel || s->fsai.ready ||
       s->ilu.ready || s->amg.ready)return 0;
    if(!lis_opencl_block_ilu0_build(&f,n,nnz,p,j,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK))goto done;
    if(!lis_opencl_block_ilu0_device_setup(s,&f,&s->block_ilu0))goto done;
    if(lis_opencl_verbose())fprintf(stderr,
        "LIS OpenCL: native block ILU0 selected dof=%d blocks=%d nnzb=%d levels_L=%d levels_U=%d dropped=%llu pivot_swaps=%d\n",
        bs,f.blocks,f.nnzb,s->block_ilu0.levels[0],s->block_ilu0.levels[1],
        (unsigned long long)f.dropped,f.swaps);
    ok=1;
done:
    lis_opencl_block_ilu0_free(&f);return ok;
}

/* Explicit inverse block Jacobi via partial-pivot LU, NOT block ILU.
 * Store only the inverse CSR. Disjoint vectors use one SpMV;
 * aliasing uses private workspace and a vector copy.
 * No factor key or cache publication. */
static inline int lis_opencl_block_lu_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int bs)
{
    int *ip=NULL,*ij=NULL,i,k,q,base,nz=0,swaps=0,ok=0;
    double *iv=NULL,b[6][6],inv[6][6];
    size_t rows,bytes,capacity;
    cl_int err;
    if(!s || s->disabled || s->fsai.ready || s->ilu.ready || s->amg.ready ||
       (bs!=3 && bs!=6) || n<=0 || n>8192 || n%bs || nnz<n || nnz>262144 ||
       !p || !j || !a || p[0]!=0 || p[n]!=nnz)return 0;
    for(i=0;i<n;++i){
        if(p[i]<0 || p[i+1]<=p[i] || p[i+1]>nnz)return 0;
        for(k=p[i];k<p[i+1];++k)
            if(j[k]<0 || j[k]>=n || (k>p[i] && j[k]<=j[k-1]) || !isfinite(a[k]))return 0;
    }
    rows=((size_t)n+1)*sizeof(int);bytes=(size_t)n*sizeof(double);capacity=(size_t)n*bs;
    ip=malloc(rows);ij=malloc(capacity*sizeof(int));iv=malloc(capacity*sizeof(double));
    if(!ip || !ij || !iv)goto done;
    ip[0]=0;
    for(base=0;base<n;base+=bs){
        memset(b,0,sizeof(b));
        for(i=0;i<bs;++i)for(k=p[base+i];k<p[base+i+1];++k){
            q=j[k]-base;if(q>=0 && q<bs)b[i][q]=a[k];
        }
        if(!lis_opencl_block_lu_inverse(bs,b,inv,&swaps))goto done;
        for(i=0;i<bs;++i){
            for(k=0;k<bs;++k){ij[nz]=base+k;iv[nz++]=inv[i][k];}
            ip[base+i+1]=nz;
        }
    }
    if(!lis_opencl_state_init(s))goto done;
    lis_opencl_isai_cache_release(&s->cl,&s->fsai_cache);
    s->fsai.csr[0][0]=lis_opencl_const_buffer(s,rows,ip);
    s->fsai.csr[0][1]=lis_opencl_const_buffer(s,capacity*sizeof(int),ij);
    s->fsai.csr[0][2]=lis_opencl_const_buffer(s,capacity*sizeof(double),iv);
    for(k=0;k<3;++k)if(!s->fsai.csr[0][k])goto done;
    s->fsai.kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
    if(!s->fsai.kernel || err!=CL_SUCCESS)goto done;
    s->fsai.tmp=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(!s->fsai.tmp || err!=CL_SUCCESS)goto done;
    s->fsai.n=n;s->fsai.cap=bs;s->fsai.nnz=nz;s->fsai.single_stage=1;s->fsai.ready=1;ok=1;
    if(lis_opencl_verbose())fprintf(stderr,
        "LIS OpenCL: native block LU selected dof=%d blocks=%d inverse_nnz=%d pivot_swaps=%d\n",bs,n/bs,nz,swaps);
done:
    free(ip);free(ij);free(iv);
    if(!ok){lis_opencl_fsai_destroy(s);lis_opencl_isai_cache_release(&s->cl,&s->fsai_cache);}
    return ok;
}

static inline int lis_opencl_fsai_apply(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    int k;size_t global=(size_t)n;
    if(!s->fsai.ready || s->fsai.n!=n || !r || !z || r==s->fsai.tmp || z==s->fsai.tmp)return 0;
    if(s->fsai.single_stage){
        cl_mem dst=r==z?s->fsai.tmp:z;
        if(!lis_opencl_factor_spmv_args(s,s->fsai.kernel,n,s->fsai.csr[0],r,dst) ||
           s->cl.clEnqueueNDRangeKernel(s->queue,s->fsai.kernel,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)return 0;
        ++s->fsai.launches;
        if(r==z && !lis_opencl_vec_copy(s,n,dst,z))return 0;
        ++s->fsai.applies;return 1;
    }
    for(k=0;k<2;++k){
        if(!lis_opencl_factor_spmv_args(s,s->fsai.kernel,n,s->fsai.csr[k],k?s->fsai.tmp:r,k?z:s->fsai.tmp) ||
           s->cl.clEnqueueNDRangeKernel(s->queue,s->fsai.kernel,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)return 0;
        ++s->fsai.launches;
    }
    ++s->fsai.applies;return 1;
}

