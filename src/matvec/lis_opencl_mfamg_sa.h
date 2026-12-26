/* Device copy of the smoothed-aggregation hierarchy and its V-cycle.
 * Private implementation, included by lis_opencl_mfamg.h.
 *
 * All operators share one block SELL form: slices of block rows sorted by
 * length inside windows of LIS_SA_SIGMA, one column index per block, and one
 * work-item per scalar row. The cycle repeats lis_mfamg_sa_apply(). */
#define LIS_SA_SIGMA 256
static inline cl_mem lis_opencl_sa_values(lis_opencl_state *s,const double *v,size_t n,int fp32)
{
    cl_mem out=NULL;
    if(!fp32) return lis_opencl_const_buffer(s,n*sizeof(double),v);
    {
        float *f=malloc(n*sizeof(float));
        size_t i;
        if(!f) return NULL;
        for(i=0;i<n;++i) f[i]=(float)v[i];
        out=lis_opencl_const_buffer(s,n*sizeof(float),f);
        free(f);
    }
    return out;
}
/* binary32 keeps relative accuracy only inside its normal range. */
static inline int lis_opencl_sa_narrow_ok(const double *v,size_t n)
{
    double top=0.;
    size_t i;
    for(i=0;i<n;++i) if(fabs(v[i])>top) top=fabs(v[i]);
    return top>1e-30 && top<1e30;
}

static inline int lis_opencl_sa_matrix(lis_opencl_state *s,const lis_sa_bsr *a,int fp32,
    lis_opencl_sa_op *op)
{
    int c=a->br<=3?32:a->br<=6?16:8,slices=1+(a->nr-1)/c,b,i,j,k,q,p,ok=0;
    lis_sell_row *rows=malloc((size_t)a->nr*sizeof(*rows));
    int *offset=malloc(((size_t)slices+1)*sizeof(int)),*idx=NULL,size=a->br*a->bc;
    double *val=NULL;
    long long slots=0;
    if(!rows || !offset) goto done;
    for(i=0;i<a->nr;++i) rows[i]=(lis_sell_row){i,a->ptr[i+1]-a->ptr[i]};
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(b=0;b<a->nr;b+=LIS_SA_SIGMA)
        qsort(rows+b,(size_t)(a->nr-b<LIS_SA_SIGMA?a->nr-b:LIS_SA_SIGMA),sizeof(*rows),lis_sell_compare);
    for(i=0;i<slices;++i) {
        offset[i]=(int)slots;
        slots+=(long long)c*rows[i*c].len; /* a window is sorted, so the first is longest */
        if(slots>INT_MAX/size) goto done;
    }
    offset[slices]=(int)slots;
    idx=calloc((size_t)slots+1,sizeof(int));val=calloc((size_t)slots*size+1,sizeof(double));
    if(!idx || !val) goto done;
#ifdef _OPENMP
#pragma omp parallel for private(j,p,q) schedule(static)
#endif
    for(i=0;i<a->nr;++i) for(j=0;j<rows[i].len;++j) {
        int from=a->ptr[rows[i].row]+j;
        size_t slot=(size_t)offset[i/c]+(size_t)j*c,to;
        idx[slot+i%c]=a->idx[from];
        for(q=0;q<a->bc;++q) for(p=0;p<a->br;++p) {
            to=slot*size+(size_t)q*c*a->br+(size_t)(i%c)*a->br+p;
            val[to]=a->val[(size_t)from*size+p*a->bc+q];
        }
    }
    op->fp32=fp32 && lis_opencl_sa_narrow_ok(val,(size_t)slots*size);
    op->rows=a->nr;op->br=a->br;op->bc=a->bc;op->c=c;
    op->mem[0]=lis_opencl_const_buffer(s,((size_t)slices+1)*sizeof(int),offset);
    op->mem[1]=lis_opencl_const_buffer(s,(size_t)a->nr*sizeof(*rows),rows);
    op->mem[2]=lis_opencl_const_buffer(s,((size_t)slots+1)*sizeof(int),idx);
    op->mem[3]=lis_opencl_sa_values(s,val,(size_t)slots*size+1,op->fp32);
    ok=1;
    for(k=0;k<4;++k) if(!op->mem[k]) ok=0;
done:
    free(rows);free(offset);free(idx);free(val);
    return ok;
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
    ok=lis_opencl_sa_matrix(s,&m,fp32,op);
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
    if(p->sa_pos) {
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
    if(p->sa_pos && !lis_opencl_sa_move(s,p->sa_gather,n,output,system)) return 0;
    ++p->sa_calls;
    return 1;
}
#undef LIS_SA_ARG

/* The caller destroys a partial copy. */
static inline int lis_opencl_sa_setup(lis_opencl_state *s,const lis_mfamg_sa *h)
{
    static const char *const names[]={"lis_sa_spmv","lis_sa_spmv_fp32","lis_sa_smooth","lis_sa_smooth_fp32","lis_sa_dense",
        "lis_sa_scatter","lis_sa_gather"};
    lis_opencl_amg *p=&s->amg;
    cl_kernel *kernels[]={&p->sa_spmv,&p->sa_spmv_fp32,&p->sa_smooth,&p->sa_smooth_fp32,&p->sa_dense,
        &p->sa_scatter,&p->sa_gather};
    const char *storage=getenv("LIS_OPENCL_MFAMG_STORAGE");
    int fp32=storage && !strcmp(storage,"fp32"),i,j,k,q,narrow=0;
    cl_int err;
    double *t;
    if(h->level[0].zone) return 0; /* the contact zone is solved on the host */
    if(h->nlevels<1 || h->nlevels>LIS_MFAMG_SA_MAX_LEVELS) return 0;
    for(i=0;i<(h->pos?7:5);++i) {
        *kernels[i]=lis_opencl_optional_kernel(s,names[i],&err);
        if(err!=CL_SUCCESS || !*kernels[i]) return 0;
    }
    p->sa_levels=h->nlevels;p->sa_degree=h->degree;p->sa_n=h->n;
    for(k=0;k<h->nlevels;++k) {
        const lis_sa_level *a=&h->level[k];
        lis_opencl_sa_level *l=&p->sa_level[k];
        int bs=a->A.br,last=k==h->nlevels-1;
        size_t n=(size_t)a->A.nr*bs,bytes=n*sizeof(double);
        cl_mem *work[]={&l->r,&l->z,&l->b,&l->x};
        l->n=(int)n;l->rho=a->patch?a->patch->rho:a->rho;
        for(i=last?2:0;i<(k || h->pos?4:2);++i) {
            *work[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !*work[i]) return 0;
        }
        if(!k && h->pos) { /* zero the slots that no unknown writes */
            double *zero=calloc(n,sizeof(double));
            int ok=zero && s->cl.clEnqueueWriteBuffer(s->queue,l->b,CL_TRUE,0,bytes,zero,0,NULL,NULL)==CL_SUCCESS;
            free(zero);
            p->sa_pos=lis_opencl_const_buffer(s,(size_t)h->n*sizeof(int),h->pos);
            if(!ok || !p->sa_pos) return 0;
        }
        if(last) break;
        if(!lis_opencl_sa_matrix(s,&a->A,fp32,&l->A) || !lis_opencl_sa_matrix(s,&a->P,fp32,&l->P) ||
           !lis_opencl_sa_matrix(s,&a->R,fp32,&l->R)) return 0;
        if(a->patch && !lis_opencl_sa_groups(s,a,fp32,&l->M)) return 0;
        t=malloc(n*bs*sizeof(double));
        if(!t) return 0;
        for(i=0;i<a->A.nr;++i) for(j=0;j<bs;++j) for(q=0;q<bs;++q)
            t[(size_t)q*n+(size_t)i*bs+j]=a->dinv[((size_t)i*bs+j)*bs+q];
        l->dinv_fp32=fp32 && lis_opencl_sa_narrow_ok(t,n*bs);
        l->dinv=lis_opencl_sa_values(s,t,n*bs,l->dinv_fp32);
        free(t);
        if(!l->dinv) return 0;
        narrow+=l->A.fp32 && l->P.fp32 && l->R.fp32 && l->dinv_fp32;
    }
    t=malloc((size_t)h->nd*h->nd*sizeof(double));
    if(!t) return 0;
    for(i=0;i<h->nd;++i) for(j=0;j<h->nd;++j) t[(size_t)j*h->nd+i]=h->inv[(size_t)i*h->nd+j];
    p->sa_inv=lis_opencl_const_buffer(s,(size_t)h->nd*h->nd*sizeof(double),t);
    free(t);
    if(!p->sa_inv) return 0;
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: MFAMG levels=%d smoothed aggregation degree=%d dense=%d complexity=%.2f (binary32 levels: %d)\n",
                h->nlevels,h->degree,h->nd,h->complexity,narrow);
    return 1;
}
