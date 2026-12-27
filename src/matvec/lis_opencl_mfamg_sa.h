/* Device copy of the smoothed-aggregation hierarchy and its V-cycle.
 * Private implementation, included by lis_opencl_mfamg.h.
 *
 * All operators share one block SELL form: slices of block rows sorted by
 * length inside windows of LIS_SA_SIGMA, one column index per block, and one
 * work-item per scalar row. The cycle repeats lis_mfamg_sa_apply(). */
#define LIS_SA_SIGMA 256
/* binary32 keeps relative accuracy only inside its normal range. */
static inline int lis_opencl_sa_range_ok(const double *v,size_t n,double limit)
{
    double top=0.;
    long long i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:top)
#endif
    for(i=0;i<(long long)n;++i) if(!(fabs(v[i])<=top)) top=fabs(v[i]);
    return top>1./limit && top<limit;
}
static inline int lis_opencl_sa_narrow_ok(const double *v,size_t n)
{ return lis_opencl_sa_range_ok(v,n,1e30); }
/* Products and residuals have to fit, too, when the cycle runs in binary32. */
static inline int lis_opencl_sa_single_ok(const lis_mfamg_sa *h)
{
    int k;
    for(k=0;k<h->nlevels-1;++k) {
        const lis_sa_level *a=&h->level[k];
        const lis_sa_bsr *m[]={&a->A,&a->P,&a->R};
        int i;
        for(i=0;i<3;++i) if(!lis_opencl_sa_range_ok(m[i]->val,
            (size_t)m[i]->ptr[m[i]->nr]*m[i]->br*m[i]->bc,1e15)) return 0;
        if(!lis_opencl_sa_range_ok(a->dinv,(size_t)a->A.nr*a->A.br*a->A.br,1e15) ||
           (a->patch && !lis_opencl_sa_range_ok(a->patch->inv,a->patch->at[a->patch->n],1e15))) return 0;
    }
    return lis_opencl_sa_range_ok(h->inv,(size_t)h->nd*h->nd,1e15);
}

/* Writes bytes into *mem, or into a new buffer when there is none that fits. */
static inline int lis_opencl_sa_write(lis_opencl_state *s,const void *v,size_t bytes,int fits,cl_mem *mem)
{
    if(*mem && fits)
        return s->cl.clEnqueueWriteBuffer(s->queue,*mem,CL_TRUE,0,bytes,v,0,NULL,NULL)==CL_SUCCESS;
    if(*mem) s->cl.clReleaseMemObject(*mem);
    *mem=lis_opencl_const_buffer(s,bytes,v);
    return *mem!=NULL;
}
static inline int lis_opencl_sa_store(lis_opencl_state *s,const double *v,size_t n,int fp32,
    int old,cl_mem *mem)
{
    float *f;
    long long i;
    int ok;
    if(!fp32) return lis_opencl_sa_write(s,v,n*sizeof(double),!old,mem);
    if(!(f=malloc(n*sizeof(float)))) return 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(i=0;i<(long long)n;++i) f[i]=(float)v[i];
    ok=lis_opencl_sa_write(s,f,n*sizeof(float),old,mem);
    free(f);
    return ok;
}
/* Copies the values of a into the layout of op; idx, if given, gets the block
 * columns. order holds (block row,length) pairs. wide, if given, receives the
 * FP64 values when op holds binary32 ones. */
#define LIS_SA_PACK(type,out) do { type *to_=(out);int i_,j_,p_,q_; \
    LIS_SA_PACK_LOOP for(i_=0;i_<a->nr;++i_) for(j_=0;j_<op->order[2*i_+1];++j_) { \
        const double *v_=a->val+(size_t)(a->ptr[op->order[2*i_]]+j_)*size; \
        type *w_=to_+((size_t)op->offset[i_/c]+(size_t)j_*c)*size+(size_t)(i_%c)*a->br; \
        for(q_=0;q_<a->bc;++q_) for(p_=0;p_<a->br;++p_) \
            w_[(size_t)q_*c*a->br+p_]=(type)v_[p_*a->bc+q_]; } } while(0)
#ifdef _OPENMP
#define LIS_SA_PACK_LOOP _Pragma("omp parallel for private(j_,p_,q_) schedule(static)")
#else
#define LIS_SA_PACK_LOOP
#endif
static inline int lis_opencl_sa_fill(lis_opencl_state *s,const lis_sa_bsr *a,int fp32,
    lis_opencl_sa_op *op,int *idx,cl_mem *wide)
{
    int c=op->c,size=a->br*a->bc,slices=1+(a->nr-1)/c,i,j,old=op->fp32,ok=1;
    size_t n=(size_t)op->offset[slices]*size;
    if(idx) for(i=0;i<a->nr;++i) for(j=0;j<op->order[2*i+1];++j)
        idx[(size_t)op->offset[i/c]+(size_t)j*c+i%c]=a->idx[a->ptr[op->order[2*i]]+j];
    op->fp32=fp32 && lis_opencl_sa_narrow_ok(a->val,(size_t)a->ptr[a->nr]*size);
    if(op->fp32) {
        float *val=calloc(n+1,sizeof(float));
        if(!val) return 0;
        LIS_SA_PACK(float,val);
        ok=lis_opencl_sa_write(s,val,(n+1)*sizeof(float),old,&op->mem[3]);
        free(val);
    }
    if(ok && (!op->fp32 || wide)) {
        double *val=calloc(n+1,sizeof(double));
        if(!val) return 0;
        LIS_SA_PACK(double,val);
        ok=lis_opencl_sa_write(s,val,(n+1)*sizeof(double),op->fp32 || !old,op->fp32?wide:&op->mem[3]);
        free(val);
    }
    return ok;
}
#undef LIS_SA_PACK
#undef LIS_SA_PACK_LOOP
static inline int lis_opencl_sa_matrix(lis_opencl_state *s,const lis_sa_bsr *a,int fp32,
    lis_opencl_sa_op *op,cl_mem *wide)
{
    int c=a->br<=3?32:a->br<=6?16:8,slices=1+(a->nr-1)/c,b,i,ok,size=a->br*a->bc;
    lis_sell_row *rows=malloc((size_t)a->nr*sizeof(*rows));
    int *idx=NULL;
    long long slots=0;
    /* the caller releases a partial op */
    op->rows=a->nr;op->br=a->br;op->bc=a->bc;op->c=c;
    op->order=malloc((size_t)a->nr*2*sizeof(int));
    op->offset=malloc(((size_t)slices+1)*sizeof(int));
    if(!rows || !op->order || !op->offset) { free(rows);return 0; }
    for(i=0;i<a->nr;++i) rows[i]=(lis_sell_row){i,a->ptr[i+1]-a->ptr[i]};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(b=0;b<a->nr;b+=LIS_SA_SIGMA)
        qsort(rows+b,(size_t)(a->nr-b<LIS_SA_SIGMA?a->nr-b:LIS_SA_SIGMA),sizeof(*rows),lis_sell_compare);
    for(i=0;i<a->nr;++i) { op->order[2*i]=rows[i].row;op->order[2*i+1]=rows[i].len; }
    free(rows);
    for(i=0;i<slices;++i) {
        op->offset[i]=(int)slots;
        slots+=(long long)c*op->order[2*i*c+1]; /* a window is sorted, so the first is longest */
        if(slots>INT_MAX/size) return 0;
    }
    op->offset[slices]=(int)slots;
    idx=calloc((size_t)slots+1,sizeof(int));
    if(!idx) return 0;
    ok=lis_opencl_sa_fill(s,a,fp32,op,idx,wide);
    op->mem[0]=lis_opencl_const_buffer(s,((size_t)slices+1)*sizeof(int),op->offset);
    op->mem[1]=lis_opencl_const_buffer(s,(size_t)a->nr*2*sizeof(int),op->order);
    op->mem[2]=lis_opencl_const_buffer(s,((size_t)slots+1)*sizeof(int),idx);
    free(idx);
    return ok && op->mem[0] && op->mem[1] && op->mem[2];
}

static inline int lis_opencl_sa_launch(lis_opencl_state *s,cl_kernel k,size_t n)
{
    size_t local=lis_opencl_local_width(s,k,128,1);
    if(local) n=((n+local-1)/local)*local;
    return s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&n,local?&local:NULL,0,NULL,NULL)==CL_SUCCESS;
}
#define LIS_SA_ARG(i,v) (s->cl.clSetKernelArg(k,(i),sizeof(v),&(v))==CL_SUCCESS)
/* y = cu*u + sign*A*x */
static inline int lis_opencl_sa_product(lis_opencl_state *s,const lis_opencl_sa_op *op,
    double cu,cl_mem u,double sign,cl_mem x,cl_mem y)
{
    cl_kernel k=op->fp32?s->amg.sa_spmv_fp32:s->amg.sa_spmv;
    cl_int rows=op->rows,br=op->br,bc=op->bc,c=op->c;
    cl_double a=cu,b=sign;
    if(!u) u=y;
    return LIS_SA_ARG(0,rows) && LIS_SA_ARG(1,br) && LIS_SA_ARG(2,bc) && LIS_SA_ARG(3,c) &&
        LIS_SA_ARG(4,a) && LIS_SA_ARG(5,b) && LIS_SA_ARG(6,op->mem[0]) && LIS_SA_ARG(7,op->mem[1]) &&
        LIS_SA_ARG(8,op->mem[2]) && LIS_SA_ARG(9,op->mem[3]) && LIS_SA_ARG(10,x) &&
        LIS_SA_ARG(11,u) && LIS_SA_ARG(12,y) && lis_opencl_sa_launch(s,k,(size_t)rows*br);
}
/* The block diagonal with the inverses of tightly coupled groups in place, as
 * an ordinary block matrix. */
static inline int lis_opencl_sa_groups(lis_opencl_state *s,const lis_sa_level *l,int fp32,
    lis_opencl_sa_op *op)
{
    const lis_sa_patch *t=l->patch;
    int n=l->A.nr,bs=l->A.br,s2=bs*bs,i,j,g,p,q,ok=0;
    lis_sa_bsr m={n,n,bs,bs,NULL,NULL,NULL};
    m.ptr=malloc(((size_t)n+1)*sizeof(int));
    if(!m.ptr) return 0;
    for(i=0;i<=n;++i) m.ptr[i]=i>0;
    for(g=0;g<t->n;++g) for(i=t->ptr[g];i<t->ptr[g+1];++i) m.ptr[t->node[i]+1]=t->ptr[g+1]-t->ptr[g];
    for(i=0;i<n;++i) m.ptr[i+1]+=m.ptr[i];
    m.idx=malloc((size_t)m.ptr[n]*sizeof(int));m.val=malloc((size_t)m.ptr[n]*s2*sizeof(double));
    if(!m.idx || !m.val) goto done;
    for(i=0;i<n;++i) if(!t->in[i]) {
        m.idx[m.ptr[i]]=i;
        memcpy(m.val+(size_t)m.ptr[i]*s2,l->dinv+(size_t)i*s2,(size_t)s2*sizeof(double));
    }
    for(g=0;g<t->n;++g) {
        const int *node=t->node+t->ptr[g];
        const double *v=t->inv+t->at[g];
        int c=t->ptr[g+1]-t->ptr[g];
        for(i=0;i<c;++i) for(j=0;j<c;++j) {
            int to=m.ptr[node[i]]+j;
            m.idx[to]=node[j];
            for(p=0;p<bs;++p) for(q=0;q<bs;++q)
                m.val[((size_t)to*bs+p)*bs+q]=v[(size_t)(i*bs+p)*(c*bs)+j*bs+q];
        }
    }
    ok=lis_opencl_sa_matrix(s,&m,fp32,op,NULL);
done:
    free(m.ptr);free(m.idx);free(m.val);
    return ok;
}
/* r0 holds b-A*x on entry; with zero set x is the zero vector and r0 is b. */
static inline int lis_opencl_sa_smooth(lis_opencl_state *s,lis_opencl_sa_level *l,
    cl_mem r0,cl_mem x,int zero)
{
    int i,degree=s->amg.sa_degree;
    cl_mem r=r0;
    for(i=1;i<=degree;++i) {
        cl_kernel k=l->dinv_fp32?s->amg.sa_smooth_fp32:s->amg.sa_smooth;
        cl_double c1,c2,beta;
        double a,b,c;
        cl_int n=l->n,br=l->A.br,first=i==1,clear=zero && i==1;
        lis_sa_chebyshev(degree,i,l->rho,&a,&b,&c);
        c1=a;c2=b;beta=c;
        if(l->M.rows) { /* z is complete after this product; the kernel only adds it to x */
            if(!lis_opencl_sa_product(s,&l->M,first?0.:a,l->z,b,r,l->z)) return 0;
            c1=1.;c2=0.;first=0;
        }
        if(!LIS_SA_ARG(0,n) || !LIS_SA_ARG(1,br) || !LIS_SA_ARG(2,first) || !LIS_SA_ARG(3,clear) ||
           !LIS_SA_ARG(4,c1) || !LIS_SA_ARG(5,c2) || !LIS_SA_ARG(6,beta) || !LIS_SA_ARG(7,l->dinv) ||
           !LIS_SA_ARG(8,r) || !LIS_SA_ARG(9,l->z) || !LIS_SA_ARG(10,x) ||
           !lis_opencl_sa_launch(s,k,(size_t)n)) return 0;
        if(i<degree) {
            if(!lis_opencl_sa_product(s,&l->A,1.,r,-1.,l->z,l->r)) return 0;
            r=l->r;
        }
    }
    return 1;
}
/* Between the FP64 vectors of the solver and the binary32 ones of level 0. */
static inline int lis_opencl_sa_convert(lis_opencl_state *s,cl_kernel k,cl_int n,cl_double scale,
    cl_mem from,cl_mem to)
{
    cl_int map=s->amg.sa_pos!=NULL;
    cl_mem pos=map?s->amg.sa_pos:s->amg.sa_inv; /* any buffer: not read without a map */
    return LIS_SA_ARG(0,n) && LIS_SA_ARG(1,map) && LIS_SA_ARG(2,scale) && LIS_SA_ARG(3,pos) &&
        LIS_SA_ARG(4,from) && LIS_SA_ARG(5,to) && lis_opencl_sa_launch(s,k,(size_t)n);
}
/* Between system order and level 0 slots. Empty slots keep their zeros. */
static inline int lis_opencl_sa_move(lis_opencl_state *s,cl_kernel k,cl_int n,cl_mem from,cl_mem to)
{
    return LIS_SA_ARG(0,n) && LIS_SA_ARG(1,s->amg.sa_pos) && LIS_SA_ARG(2,from) &&
        LIS_SA_ARG(3,to) && lis_opencl_sa_launch(s,k,(size_t)n);
}
static inline int lis_opencl_sa_apply(lis_opencl_state *s,int n,cl_mem input,cl_mem output)
{
    lis_opencl_amg *p=&s->amg;
    int i;
    cl_mem b,x,system=output;
    if(p->sa_n!=n) return 0;
    if(p->sa_to_single) {
        if(!lis_opencl_sa_convert(s,p->sa_to_single,n,p->sa_scale>0?p->sa_scale:1.,input,p->sa_level[0].b)) return 0;
        input=p->sa_level[0].b;output=p->sa_level[0].x;
    } else if(p->sa_pos) {
        if(!lis_opencl_sa_move(s,p->sa_scatter,n,input,p->sa_level[0].b)) return 0;
        input=p->sa_level[0].b;output=p->sa_level[0].x;
    }
    for(i=0;i<p->sa_levels-1;++i) {
        lis_opencl_sa_level *l=&p->sa_level[i];
        b=i?l->b:input;x=i?l->x:output;
        if(!lis_opencl_sa_smooth(s,l,b,x,1) ||
           !lis_opencl_sa_product(s,&l->A,1.,b,-1.,x,l->r) ||
           !lis_opencl_sa_product(s,&l->R,0.,NULL,1.,l->r,p->sa_level[i+1].b)) return 0;
    }
    {
        lis_opencl_sa_level *l=&p->sa_level[i];
        cl_kernel k=p->sa_dense;
        cl_int nd=l->n;
        b=i?l->b:input;x=i?l->x:output;
        if(!LIS_SA_ARG(0,nd) || !LIS_SA_ARG(1,p->sa_inv) || !LIS_SA_ARG(2,b) || !LIS_SA_ARG(3,x) ||
           !lis_opencl_sa_launch(s,k,(size_t)nd)) return 0;
    }
    for(i=p->sa_levels-2;i>=0;--i) {
        lis_opencl_sa_level *l=&p->sa_level[i];
        b=i?l->b:input;x=i?l->x:output;
        if(!lis_opencl_sa_product(s,&l->P,1.,x,1.,p->sa_level[i+1].x,x) ||
           !lis_opencl_sa_product(s,&l->A,1.,b,-1.,x,l->r) ||
           !lis_opencl_sa_smooth(s,l,l->r,x,0)) return 0;
    }
    if(p->sa_from_single) {
        if(!lis_opencl_sa_convert(s,p->sa_from_single,n,p->sa_scale>0?1./p->sa_scale:1.,output,system)) return 0;
    } else if(p->sa_pos && !lis_opencl_sa_move(s,p->sa_gather,n,output,system)) return 0;
    ++p->sa_calls;
    return 1;
}
#undef LIS_SA_ARG

/* Everything that depends on the matrix values. */
static inline int lis_opencl_sa_set_values(lis_opencl_state *s,const lis_mfamg_sa *h,int fp32,
    int outer,int *narrow)
{
    lis_opencl_amg *p=&s->amg;
    double *t;
    int i,j,k,q,ok;
    for(k=0;k<h->nlevels-1;++k) {
        const lis_sa_level *a=&h->level[k];
        lis_opencl_sa_level *l=&p->sa_level[k];
        const lis_sa_bsr *from[]={&a->A,&a->P,&a->R};
        lis_opencl_sa_op *to[]={&l->A,&l->P,&l->R};
        int bs=a->A.br,old=l->dinv_fp32;
        size_t n=(size_t)a->A.nr*bs;
        l->rho=a->patch?a->patch->rho:a->rho;
        for(i=0;i<3;++i) {
            cl_mem *wide=outer && !k && !i?&l->wide:NULL;
            if(to[i]->order?!lis_opencl_sa_fill(s,from[i],fp32,to[i],NULL,wide):
                            !lis_opencl_sa_matrix(s,from[i],fp32,to[i],wide)) return 0;
        }
        if(l->wide && (!outer || !l->A.fp32)) { /* stale */
            s->cl.clReleaseMemObject(l->wide);l->wide=NULL;
        }
        lis_opencl_sa_op_release(&s->cl,&l->M);  /* new values may form other groups */
        if(a->patch && !lis_opencl_sa_groups(s,a,fp32,&l->M)) return 0;
        t=malloc(n*bs*sizeof(double));
        if(!t) return 0;
        for(i=0;i<a->A.nr;++i) for(j=0;j<bs;++j) for(q=0;q<bs;++q)
            t[(size_t)q*n+(size_t)i*bs+j]=a->dinv[((size_t)i*bs+j)*bs+q];
        l->dinv_fp32=fp32 && lis_opencl_sa_narrow_ok(t,n*bs);
        ok=lis_opencl_sa_store(s,t,n*bs,l->dinv_fp32,old,&l->dinv);
        free(t);
        if(!ok) return 0;
        *narrow+=l->A.fp32 && l->P.fp32 && l->R.fp32 && l->dinv_fp32;
    }
    t=malloc((size_t)h->nd*h->nd*sizeof(double));
    if(!t) return 0;
    for(i=0;i<h->nd;++i) for(j=0;j<h->nd;++j) t[(size_t)j*h->nd+i]=h->inv[(size_t)i*h->nd+j];
    ok=lis_opencl_sa_store(s,t,(size_t)h->nd*h->nd,fp32==2,fp32==2,&p->sa_inv);
    free(t);
    return ok;
}

/* The caller destroys a partial copy. With LIS_OPENCL_MFAMG_CACHE=1 the copy of
 * the last solve is taken over: as it is for the same values, with new values
 * in the old layout after a refresh of the host hierarchy. */
static inline int lis_opencl_sa_setup(lis_opencl_state *s,lis_mfamg_sa *h,int outer)
{
    static const char *const names[]={"lis_sa_spmv","lis_sa_spmv_fp32","lis_sa_smooth","lis_sa_smooth_fp32","lis_sa_dense",
        "lis_sa_scatter","lis_sa_gather"};
    static const char *const single[]={"lis_sa_spmv","lis_sa_spmv_single","lis_sa_smooth","lis_sa_smooth_single",
        "lis_sa_dense_single","lis_sa_to_single","lis_sa_from_single"};
    lis_opencl_amg *p=&s->amg;
    cl_kernel *kernels[]={&p->sa_spmv,&p->sa_spmv_fp32,&p->sa_smooth,&p->sa_smooth_fp32,&p->sa_dense,
        &p->sa_scatter,&p->sa_gather};
    cl_kernel *single_kernels[]={&p->sa_spmv,&p->sa_spmv_fp32,&p->sa_smooth,&p->sa_smooth_fp32,&p->sa_dense,
        &p->sa_to_single,&p->sa_from_single};
    const char *storage=getenv("LIS_OPENCL_MFAMG_STORAGE");
    const char *cycle=getenv("LIS_OPENCL_MFAMG_CYCLE");
    int fp32=storage && !strcmp(storage,"fp32"),i,k,narrow=0,same=0;
    cl_int err;
    lis_opencl_sa_cache *c=&s->sa_cache;
    if(h->level[0].zone) return 0; /* the contact zone is solved on the host */
    if(h->nlevels<1 || h->nlevels>LIS_MFAMG_SA_MAX_LEVELS) return 0;
    if(cycle?!strcmp(cycle,"fp32"):!storage) fp32=lis_opencl_sa_single_ok(h)?2:1;
    for(i=0;i<(h->pos || fp32==2?7:5);++i) {
        cl_kernel *to=fp32==2?single_kernels[i]:kernels[i];
        *to=lis_opencl_optional_kernel(s,fp32==2?single[i]:names[i],&err);
        if(err!=CL_SUCCESS || !*to) return 0;
    }
    p->sa_keep=h->sequence;
    p->sa_levels=h->nlevels;p->sa_degree=h->degree;p->sa_n=h->n;
#ifdef LIS_CL_CONTEXT_CACHE
    if(lis_opencl_sa_cache_requested(s)) {
        static atomic_ullong last;
        if(!h->device_id) h->device_id=atomic_fetch_add(&last,1)+1;
        p->sa_id=h->device_id;p->sa_refreshes=h->refreshes;p->sa_fp32=fp32;
    }
#endif
    if(c->id && c->id==p->sa_id && c->levels==h->nlevels && c->fp32==fp32) {
        memcpy(p->sa_level,c->level,sizeof(p->sa_level));memset(c->level,0,sizeof(c->level));
        p->sa_inv=c->inv;p->sa_pos=c->pos;c->inv=c->pos=NULL;
        same=c->refreshes==h->refreshes;
        p->sa_kept=same?1:2;
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: MFAMG kept on the device, values %s\n",same?"unchanged":"written");
        lis_opencl_sa_cache_release(&s->cl,c);
        return same || lis_opencl_sa_set_values(s,h,fp32,outer,&narrow);
    }
    lis_opencl_sa_cache_release(&s->cl,c);   /* before the new one needs the memory */
    for(k=0;k<h->nlevels;++k) {
        const lis_sa_level *a=&h->level[k];
        lis_opencl_sa_level *l=&p->sa_level[k];
        int last=k==h->nlevels-1;
        size_t n=(size_t)a->A.nr*a->A.br,bytes=n*(fp32==2?sizeof(float):sizeof(double));
        cl_mem *work[]={&l->r,&l->z,&l->b,&l->x};
        l->n=(int)n;
        for(i=last?2:0;i<(k || h->pos || fp32==2?4:2);++i) {
            *work[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !*work[i]) return 0;
        }
        if(!k && h->pos) { /* zero the slots that no unknown writes */
            void *zero=calloc(1,bytes);
            int ok=zero && s->cl.clEnqueueWriteBuffer(s->queue,l->b,CL_TRUE,0,bytes,zero,0,NULL,NULL)==CL_SUCCESS;
            free(zero);
            p->sa_pos=lis_opencl_const_buffer(s,(size_t)h->n*sizeof(int),h->pos);
            if(!ok || !p->sa_pos) return 0;
        }
    }
    if(!lis_opencl_sa_set_values(s,h,fp32,outer,&narrow)) return 0;
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: MFAMG levels=%d smoothed aggregation degree=%d dense=%d complexity=%.2f (binary32 levels: %d%s)\n",
                h->nlevels,h->degree,h->nd,h->complexity,narrow,fp32==2?", whole cycle":"");
    return 1;
}
