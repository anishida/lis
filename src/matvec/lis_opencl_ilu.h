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

/* Return success only after all rows are complete. Caller owns output. */
static inline int lis_native_isai_rows(int n,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di,
    int *mp,int *mj,double *mv,uint64_t *visits)
{
    int i,k,j,q,c,t,used=0,stamp=0,ok=0;
    int *seen=NULL,*touched=NULL;
    double *res=NULL;
    uint64_t work=0;
    *visits=0;
    if(cap<1 || cap>LIS_NATIVE_ISAI_CAP || n<=0 || n>=INT_MAX/cap ||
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
    seen=calloc((size_t)n,sizeof(int));touched=malloc((size_t)n*sizeof(int));res=malloc((size_t)n*sizeof(double));
    if(!seen || !touched || !res)goto done;
    mp[0]=0;
    for(i=0;i<n;++i){
        int sel[LIS_NATIVE_ISAI_CAP],count=1;
        double x[LIS_NATIVE_ISAI_CAP];
        sel[0]=i;
        for(;;){
            int nt=1,best=-1;
            double norm=0.,largest=0.;
            ++stamp;seen[i]=stamp;res[i]=1.;touched[0]=i;
            /* sel sorted in triangular substitution order. Off-pattern
             * residuals are accumulated without assuming sorted native rows. */
            for(q=0;q<count;++q){
                j=sel[q];
                if(seen[j]!=stamp){seen[j]=stamp;res[j]=0.;touched[nt++]=j;}
                x[q]=res[j]*(upper?di[j]:1.);
                if(!isfinite(x[q]))goto done;
                res[j]=0.;
                if(!lis_native_isai_charge(&work,(uint64_t)counts[j]+1))goto done;
                for(k=0;k<counts[j];++k){
                    c=indices[j][k];
                    if(seen[c]!=stamp){seen[c]=stamp;res[c]=0.;touched[nt++]=c;}
                    res[c]-=x[q]*values[j][k];
                    if(!isfinite(res[c]))goto done;
                }
            }
            if(!lis_native_isai_charge(&work,(uint64_t)nt))goto done;
            for(t=0;t<nt;++t){
                c=touched[t];double a=fabs(res[c]);
                norm=hypot(norm,a);
                if(a>largest || (a>0. && a==largest && c<best)){largest=a;best=c;}
            }
            if(!isfinite(norm))goto done;
            if(norm<=target || count==cap || best<0)break;
            /* Strict triangularity means selected residuals are zero. */
            for(q=0;q<count;++q)if(sel[q]==best)goto done;
            q=count++;
            while(q>0 && (upper?sel[q-1]>best:sel[q-1]<best)){sel[q]=sel[q-1];--q;}
            sel[q]=best;
        }
        /* CSR columns ascending for both factors; x follows sel order. */
        for(q=0;q<count;++q){
            k=upper?q:count-1-q;
            mj[used]=sel[k];mv[used++]=x[k];
        }
        mp[i+1]=used;
    }
    ok=1;
done:
    *visits=work;free(seen);free(touched);free(res);return ok;
}
static inline int lis_native_isai_factor(lis_opencl_state *s,int n,int upper,int cap,double target,
    const int *counts,int *const *indices,double *const *values,const double *di)
{
    lis_opencl_ilu *p=&s->ilu;
    int *mp=NULL,*mj=NULL,ok=0;
    double *mv=NULL;
    size_t capacity=(size_t)n*cap;
    uint64_t visits=0;
    mp=malloc(((size_t)n+1)*sizeof(int));mj=malloc(capacity*sizeof(int));mv=malloc(capacity*sizeof(double));
    if(!mp || !mj || !mv)goto done;
    if(!lis_native_isai_rows(n,upper,cap,target,counts,indices,values,di,mp,mj,mv,&visits))goto done;
    p->isai_csr[upper][0]=lis_opencl_const_buffer(s,((size_t)n+1)*sizeof(int),mp);
    p->isai_csr[upper][1]=lis_opencl_const_buffer(s,(size_t)mp[n]*sizeof(int),mj);
    p->isai_csr[upper][2]=lis_opencl_const_buffer(s,(size_t)mp[n]*sizeof(double),mv);
    if(!p->isai_csr[upper][0] || !p->isai_csr[upper][1] || !p->isai_csr[upper][2])goto done;
    p->isai_nnz[upper]=mp[n];ok=1;
done:
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native ISAI factor upper=%d cap=%d nnz=%d visits=%llu status=%s\n",
        upper,cap,p->isai_nnz[upper],(unsigned long long)visits,ok?"ok":"rejected");
    free(mp);free(mj);free(mv);return ok;
}
static inline int lis_native_isai_prepare(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    lis_opencl_ilu *p=&s->ilu;
    int l=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP"),12,1,64);
    int u=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP"),24,1,64);
    int pct=lis_native_isai_option(getenv("LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT"),20,0,100);
    uint64_t bytes;cl_int err;
    if(p->ready || p->isai_enabled || p->isai_kernel ||
       l<1 || u<1 || pct<0 || n<=0 || n>=INT_MAX/(l>u?l:u))return 0;
    /* Conservative payload bound: host+device copies of both CSR factors,
     * scratch and work vectors, including possible permutation workspace.
     * Excludes native matrix/factors and driver overhead. */
    bytes=2*((uint64_t)(n+1)*2*sizeof(int)+(uint64_t)n*(l+u)*(sizeof(int)+sizeof(double)))+
          (uint64_t)n*(6*sizeof(int)+8*sizeof(double));
    if(bytes>LIS_NATIVE_ISAI_BYTES || bytes>SIZE_MAX)return 0;
    p->isai_kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
    if(err!=CL_SUCCESS || !p->isai_kernel)goto fail;
    if(!lis_native_isai_factor(s,n,0,l,pct*.01,lc,li,lv,di) ||
       !lis_native_isai_factor(s,n,1,u,pct*.01,uc,ui,uv,di))goto fail;
    for(int k=0;k<2;++k){
        p->isai_tmp[k]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)n*sizeof(double),NULL,&err);
        if(err!=CL_SUCCESS || !p->isai_tmp[k])goto fail;
    }
    p->isai_enabled=1;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native ISAI selected L_cap=%d U_cap=%d target_pct=%d exact_factor_uploads=0\n",l,u,pct);
    return 1;
fail:
    /* A direct prepare caller may retry without relying on outer setup cleanup. */
    lis_opencl_ilu_destroy(s);
    return 0;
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
    if(p->isai_enabled || !p->ready || p->n!=n || !r || !z) return 0;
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

static inline int lis_opencl_tns_prepare(lis_opencl_state *s,int degree)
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
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native TNS selected degree=%d\n",degree);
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
       s->cl.clSetKernelArg(k,5,sizeof(y),&y)!=CL_SUCCESS ||
       s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&g,NULL,0,NULL,NULL)!=CL_SUCCESS)return 0;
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
    const double *root,int cap,int *gj,double *gv)
{
    int k,q,m,pos,t,u,v,cols[LIS_NATIVE_FSAI_CAP],nz=0;
    double score[LIS_NATIVE_FSAI_CAP],c[LIS_NATIVE_FSAI_CAP][LIS_NATIVE_FSAI_CAP],
    l[LIS_NATIVE_FSAI_CAP][LIS_NATIVE_FSAI_CAP],w[LIS_NATIVE_FSAI_CAP];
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
    int cap,int *gp,int *gj,double *gv,uint64_t initial_work,uint64_t *charged)
{
    double *root=NULL;
    int i,k,q,m,nz=0,ok=0;
    uint64_t work=initial_work;
    if(!charged)return 0;
    *charged=initial_work;
    if(n<=0 || nnz<n || !p || !j || !a || !gp || !gj || !gv ||
       cap<1 || cap>LIS_NATIVE_FSAI_CAP || n>=INT_MAX/cap ||
       p[0]!=0 || p[n]!=nnz ||
       (uint64_t)n*cap*(sizeof(int)+sizeof(double))>LIS_NATIVE_FSAI_BYTES ||
       /* Charge canonical validation, symmetry lookups (at most 31 bisections
        * for int32 CSR) and both comparisons and shifts in row selection. */
       !lis_native_fsai_charge(&work,(uint64_t)nnz*(4*cap+80)))return 0;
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
        m=1;
        for(q=p[i];q<p[i+1] && j[q]<i && m<cap;++q)if(a[q]!=0.)++m;
        /* Include binary search comparisons/indexing, normalized block assembly,
         * Cholesky, triangular solves and the energy/defect check. */
        if(!lis_native_fsai_charge(&work,(uint64_t)m*m*(2*m+96)+16*(uint64_t)m))goto done;
    }
    ok=1;
    for(i=0;i<n;++i){
        gp[i+1]=lis_opencl_fsai_row(i,p,j,a,root,cap,gj+(size_t)i*cap,gv+(size_t)i*cap);
        if(!gp[i+1])ok=0;
    }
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
    return lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,0,charged);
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

static inline int lis_opencl_fsai_setup(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,const double *a,int cap)
{
    int *gp=NULL,*gj=NULL,*tp=NULL,*tj=NULL,*next=NULL,*sj=NULL,i,k,q,nz,ok=0,unsorted=0;
    double *gv=NULL,*tv=NULL,*sa=NULL;
    size_t rows,capacity,bytes;
    uint64_t charged=0,estimate;
    const char *reason="invalid input or sorting work budget";
    cl_int err;
    if(!s || s->disabled || s->fsai.ready || s->ilu.ready || s->amg.ready ||
       n<=0 || nnz<n || cap<1 || cap>LIS_NATIVE_FSAI_CAP || n>=INT_MAX/cap)return 0;
    capacity=(size_t)n*cap;rows=((size_t)n+1)*sizeof(int);bytes=(size_t)n*sizeof(double);
    /* Host and device candidate/transpose copies plus scratch, excluding
     * unrelated solver/runtime allocations. Bound before any allocation. */
    estimate=4*(uint64_t)capacity*(sizeof(int)+sizeof(double))+4*(uint64_t)rows+4*(uint64_t)bytes;
    if(estimate>LIS_NATIVE_FSAI_BYTES)return 0;
    if(!lis_opencl_fsai_input(n,nnz,p,j,a,&unsorted,&charged))goto done;
    if(unsorted) {
        /* Include private index/value copies in the same 256 MiB budget.
         * The authoritative CSR, including its summation order, is untouched. */
        reason="private CSR copy memory budget";
        if((uint64_t)nnz*(sizeof(int)+sizeof(double))>LIS_NATIVE_FSAI_BYTES-estimate)goto done;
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
    if(!lis_opencl_fsai_build_budgeted(n,nnz,p,j,a,cap,gp,gj,gv,charged,&charged))goto done;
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
    s->fsai.csr[0][0]=lis_opencl_const_buffer(s,rows,gp);
    s->fsai.csr[0][1]=lis_opencl_const_buffer(s,(size_t)nz*sizeof(int),gj);
    s->fsai.csr[1][0]=lis_opencl_const_buffer(s,rows,tp);
    s->fsai.csr[1][1]=lis_opencl_const_buffer(s,(size_t)nz*sizeof(int),tj);
    for(i=0;i<2;++i)for(k=0;k<3;++k)if(!s->fsai.csr[i][k])goto done;
    s->fsai.kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
    if(!s->fsai.kernel || err!=CL_SUCCESS)goto done;
    s->fsai.tmp=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(!s->fsai.tmp || err!=CL_SUCCESS)goto done;
    s->fsai.n=n;s->fsai.cap=cap;s->fsai.nnz=nz;s->fsai.ready=1;ok=1;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native FSAI selected cap=%d nnz=%d work=%llu sorted_copy=%d\n",
        cap,nz,(unsigned long long)charged,unsorted);
done:
    free(sj);free(sa);free(gp);free(gj);free(gv);free(tp);free(tj);free(tv);free(next);
    if(!ok) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native FSAI rejection: %s\n",reason);
        lis_opencl_fsai_destroy(s);
    }
    return ok;
}

static inline int lis_opencl_fsai_apply(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    int k;size_t global=(size_t)n;
    if(!s->fsai.ready || s->fsai.n!=n || !r || !z || r==s->fsai.tmp || z==s->fsai.tmp)return 0;
    for(k=0;k<2;++k){
        if(!lis_opencl_factor_spmv_args(s,s->fsai.kernel,n,s->fsai.csr[k],k?s->fsai.tmp:r,k?z:s->fsai.tmp) ||
           s->cl.clEnqueueNDRangeKernel(s->queue,s->fsai.kernel,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)return 0;
        ++s->fsai.launches;
    }
    ++s->fsai.applies;return 1;
}

