/* Resident GMRES/FGMRES, orthogonalization and certification.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Two CGS passes. All projections in a pass see the same w; the
 * Hessenberg coefficients accumulate both passes. Separate basis buffers
 * avoid a packed-basis allocation. The opt-in device path retains both
 * coefficient batches until a single blocking read after both passes. */
enum { LIS_OPENCL_GMRES_LIMIT=LIS_OPENCL_RECYCLE_LIMIT };

static inline int lis_opencl_cgs2(lis_opencl_state *s,int n,int count,
    const cl_mem *v,cl_mem w,double *h,double *norm)
{
    cl_int err,rows=n,groups32;
    size_t groups,global,local,finish_local,batches;
    double coeff[2*LIS_OPENCL_GMRES_LIMIT],total[LIS_OPENCL_GMRES_LIMIT]={0};
    const char *device_policy=getenv("LIS_OPENCL_GMRES_DEVICE_CGS2");
    int device=device_policy && !strcmp(device_policy,"1");
    int pass,i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || count<=0 || count>LIS_OPENCL_GMRES_LIMIT || !v || !w || !h || !norm) return 0;
    for(i=0;i<count;++i) {
        if(!v[i] || v[i]==w) return 0;
        for(j=0;j<i;++j) if(v[i]==v[j]) return 0;
    }
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->cgs4_dot) {
        s->cgs4_dot=lis_opencl_optional_kernel(s,"lis_cgs4_dot",&err);
        if(err!=CL_SUCCESS || !s->cgs4_dot) return 0;
    }
    if(!s->cgs4_finish) {
        s->cgs4_finish=lis_opencl_optional_kernel(s,"lis_cgs4_finish",&err);
        if(err!=CL_SUCCESS || !s->cgs4_finish) return 0;
    }
    if(!s->cgs4_update) {
        s->cgs4_update=lis_opencl_optional_kernel(s,"lis_cgs4_update",&err);
        if(err!=CL_SUCCESS || !s->cgs4_update) return 0;
    }
    if(!s->cgs4_dot_local) s->cgs4_dot_local=lis_opencl_local_width(s,s->cgs4_dot,128,4*sizeof(cl_double));
    if(!s->cgs4_finish_local) s->cgs4_finish_local=lis_opencl_local_width(s,s->cgs4_finish,128,4*sizeof(cl_double));
    local=s->cgs4_dot_local; finish_local=s->cgs4_finish_local;
    if(!local || !finish_local) return 0;
    if(device) {
        if(!s->cgs4_finish_at) s->cgs4_finish_at=lis_opencl_optional_kernel(s,"lis_cgs4_finish_at",&err);
        if(!s->cgs4_update_device) s->cgs4_update_device=lis_opencl_optional_kernel(s,"lis_cgs4_update_device",&err);
        if(s->cgs4_finish_at && !s->cgs4_finish_at_local)
            s->cgs4_finish_at_local=lis_opencl_local_width(s,s->cgs4_finish_at,128,4*sizeof(cl_double));
        if(!s->cgs4_finish_at_local || !s->cgs4_update_device) device=0;
        else finish_local=s->cgs4_finish_at_local;
    }
    groups=((size_t)n+2*local-1)/(2*local); batches=((size_t)count+3)/4;
    if(groups>INT_MAX || groups>(size_t)-1/(4*batches) ||
       !lis_opencl_reduction_reserve(s,4*batches*(device && groups<2?2:groups))) return 0;
    groups32=(cl_int)groups;
    for(pass=0;pass<2;++pass) {
        cl_kernel dot=s->cgs4_dot,finish=s->cgs4_finish,update=s->cgs4_update;
        global=groups*local;
        for(i=0;i<count;i+=4) {
            cl_int active=count-i<4?count-i:4,batch=i/4;
            if(s->cl.clSetKernelArg(dot,0,sizeof(rows),&rows)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,1,sizeof(active),&active)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,2,sizeof(batch),&batch)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,3,sizeof(w),&w)!=CL_SUCCESS) return 0;
            for(j=0;j<4;++j) {
                cl_mem a=v[i+(j<active?j:0)];
                if(s->cl.clSetKernelArg(dot,(cl_uint)(4+j),sizeof(a),&a)!=CL_SUCCESS) return 0;
            }
            if(s->cl.clSetKernelArg(dot,8,sizeof(cl_mem),&s->reduction[0])!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,9,4*local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
               lis_opencl_optional_enqueue(s,dot,&global,&local)!=CL_SUCCESS) return 0;
        }
        global=batches*finish_local;
        if(device) {
            cl_int offset=(cl_int)(pass*batches);
            finish=s->cgs4_finish_at;
            if(s->cl.clSetKernelArg(finish,0,sizeof(groups32),&groups32)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(finish,1,sizeof(offset),&offset)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(finish,2,sizeof(cl_mem),&s->reduction[0])!=CL_SUCCESS ||
               s->cl.clSetKernelArg(finish,3,sizeof(cl_mem),&s->reduction[1])!=CL_SUCCESS ||
               s->cl.clSetKernelArg(finish,4,4*finish_local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
               lis_opencl_optional_enqueue(s,finish,&global,&finish_local)!=CL_SUCCESS) return 0;
            global=(size_t)n;update=s->cgs4_update_device;
            for(i=0;i<count;i+=4) {
                cl_int active=count-i<4?count-i:4,batch=offset+i/4;
                if(s->cl.clSetKernelArg(update,0,sizeof(rows),&rows)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(update,1,sizeof(active),&active)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(update,2,sizeof(batch),&batch)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(update,3,sizeof(cl_mem),&s->reduction[1])!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(update,4,sizeof(w),&w)!=CL_SUCCESS) return 0;
                for(j=0;j<4;++j) {
                    cl_mem b=v[i+(j<active?j:0)];
                    if(s->cl.clSetKernelArg(update,(cl_uint)(5+j),sizeof(b),&b)!=CL_SUCCESS) return 0;
                }
                if(lis_opencl_optional_enqueue(s,update,&global,NULL)!=CL_SUCCESS) return 0;
            }
            continue;
        }
        if(s->cl.clSetKernelArg(finish,0,sizeof(groups32),&groups32)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(finish,1,sizeof(cl_mem),&s->reduction[0])!=CL_SUCCESS ||
           s->cl.clSetKernelArg(finish,2,sizeof(cl_mem),&s->reduction[1])!=CL_SUCCESS ||
           s->cl.clSetKernelArg(finish,3,4*finish_local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,finish,&global,&finish_local)!=CL_SUCCESS ||
           s->cl.clEnqueueReadBuffer(s->queue,s->reduction[1],CL_TRUE,0,4*batches*sizeof(cl_double),coeff,0,NULL,NULL)!=CL_SUCCESS) return 0;
        for(i=0;i<count;++i) {
            total[i]+=coeff[i];
            if(!isfinite(coeff[i]) || !isfinite(total[i])) return 0;
        }
        global=(size_t)n;
        for(i=0;i<count;i+=4) {
            cl_int active=count-i<4?count-i:4;
            if(s->cl.clSetKernelArg(update,0,sizeof(rows),&rows)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(update,1,sizeof(active),&active)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(update,6,sizeof(w),&w)!=CL_SUCCESS) return 0;
            for(j=0;j<4;++j) {
                cl_double a=j<active?coeff[i+j]:0;
                cl_mem b=v[i+(j<active?j:0)];
                if(s->cl.clSetKernelArg(update,(cl_uint)(2+j),sizeof(a),&a)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(update,(cl_uint)(7+j),sizeof(b),&b)!=CL_SUCCESS) return 0;
            }
            if(lis_opencl_optional_enqueue(s,update,&global,NULL)!=CL_SUCCESS) return 0;
        }
    }
    if(device) {
        if(s->cl.clEnqueueReadBuffer(s->queue,s->reduction[1],CL_TRUE,0,
            8*batches*sizeof(cl_double),coeff,0,NULL,NULL)!=CL_SUCCESS) return 0;
        for(i=0;i<count;++i) {
            double first=coeff[i],second=coeff[4*batches+i];
            total[i]=first+second;
            if(!isfinite(first) || !isfinite(second) || !isfinite(total[i])) return 0;
        }
    }
    if(!lis_opencl_vec_nrm2(s,n,w,norm) || !isfinite(*norm)) return 0;
    memcpy(h,total,(size_t)count*sizeof(*h));
    s->cgs2_reads+=device?1:2;
    return 1;
}

/* x += sum(a[i]*z[i]), preserving the order of the scalar AXPYs.
 * Reuse the CGS update kernel with negated coefficients. Validate the
 * entire list before enqueueing; a runtime failure rejects the trial. */
static inline int lis_opencl_gmres_update(lis_opencl_state *s,int n,int count,
    const cl_mem *z,const double *a,cl_mem x)
{
    cl_int err,rows=n;
    size_t global=(size_t)n;
    int i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || count<=0 || count>LIS_OPENCL_GMRES_LIMIT || !z || !a || !x) return 0;
    for(i=0;i<count;++i)
        if(!z[i] || z[i]==x || !isfinite(a[i])) return 0;
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->cgs4_update) {
        s->cgs4_update=lis_opencl_optional_kernel(s,"lis_cgs4_update",&err);
        if(err!=CL_SUCCESS || !s->cgs4_update) return 0;
    }
    for(i=0;i<count;i+=4) {
        cl_int active=count-i<4?count-i:4;
        cl_kernel update=s->cgs4_update;
        if(s->cl.clSetKernelArg(update,0,sizeof(rows),&rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(update,1,sizeof(active),&active)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(update,6,sizeof(x),&x)!=CL_SUCCESS) return 0;
        for(j=0;j<4;++j) {
            cl_double coeff=j<active?-a[i+j]:0.0;
            cl_mem basis=z[i+(j<active?j:0)];
            if(s->cl.clSetKernelArg(update,(cl_uint)(2+j),sizeof(coeff),&coeff)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(update,(cl_uint)(7+j),sizeof(basis),&basis)!=CL_SUCCESS) return 0;
        }
        if(lis_opencl_optional_enqueue(s,update,&global,NULL)!=CL_SUCCESS) return 0;
    }
    s->gmres_update_launches+=((size_t)count+3)/4;
    return 1;
}

/* Recycle-space projection for a future resident GCRO-DR/FGCRO-DR trial.
 * C has orthonormal columns and C = A*ZU for the current operator.
 * Apply x <- x + ZU*a, r <- r - C*a, with a second MGS pass
 * to reduce loss of orthogonality. All large vectors remain on device.
 * The caller owns scratch/trial x and r: a runtime failure can leave them
 * partially updated and must cause the entire trial to be discarded.
 * This primitive neither owns nor validates the recycle space itself.
 */
static inline int lis_opencl_recycle_project(lis_opencl_state *s,int n,int count,
    const cl_mem *c,const cl_mem *zu,cl_mem x,cl_mem r)
{
    int i,j,pass;
    double a;
    if(!s || s->disabled || n<=0 || count<0 || count>LIS_OPENCL_GMRES_LIMIT ||
       count>n || !x || !r || x==r) return 0;
    if(!count) return 1;
    if(!c || !zu) return 0;
    /* Reject aliases before enqueueing any operation. */
    for(i=0;i<count;++i) {
        if(!c[i] || !zu[i] || c[i]==x || c[i]==r || zu[i]==x || zu[i]==r) return 0;
        for(j=0;j<i;++j)
            if(c[i]==c[j] || zu[i]==zu[j]) return 0;
    }
    for(pass=0;pass<2;++pass) {
        for(i=0;i<count;++i) {
            if(!lis_opencl_vec_dot(s,n,c[i],r,&a) || !isfinite(a)) return 0;
            if(a!=0.0 && (!lis_opencl_vec_axpy(s,n,a,zu[i],x) ||
                          !lis_opencl_vec_axpy(s,n,-a,c[i],r))) return 0;
        }
    }
    return 1;
}

/* Project one Arnoldi column w=A*z against the orthonormal recycle
 * image basis C. Accumulate B(:,j) from both MGS passes, preserving
 * A*z = w_projected + C*B(:,j) to working precision.
 * The caller owns w as trial scratch; on error discard it. Host B is
 * published only after the complete projection succeeds.
 */
static inline int lis_opencl_recycle_arnoldi(lis_opencl_state *s,int n,int count,
    const cl_mem *c,cl_mem w,double *b)
{
    double total[LIS_OPENCL_GMRES_LIMIT]={0},a;
    int i,j,pass;
    if(!s || s->disabled || n<=0 || count<0 || count>LIS_OPENCL_GMRES_LIMIT ||
       count>n || !w) return 0;
    if(!count) return 1;
    if(!c || !b) return 0;
    for(i=0;i<count;++i) {
        if(!c[i] || c[i]==w) return 0;
        for(j=0;j<i;++j) if(c[i]==c[j]) return 0;
    }
    for(pass=0;pass<2;++pass) {
        for(i=0;i<count;++i) {
            if(!lis_opencl_vec_dot(s,n,c[i],w,&a) || !isfinite(a)) return 0;
            total[i]+=a;
            if(!isfinite(total[i])) return 0;
            if(a!=0.0 && !lis_opencl_vec_axpy(s,n,-a,c[i],w)) return 0;
        }
    }
    /* A final blocking norm reduction also checks the projected vector. */
    if(!lis_opencl_vec_nrm2(s,n,w,&a) || !isfinite(a)) return 0;
    memcpy(b,total,(size_t)count*sizeof(*b));
    return 1;
}

/* Given gamma=B*y, apply the augmented solution correction -ZU*gamma
 * after the ordinary Z*y update. Validate all scalars and handles before
 * enqueueing. As with the projection, failure discards the caller trial.
 */
static inline int lis_opencl_recycle_correct(lis_opencl_state *s,int n,int count,
    const cl_mem *zu,const double *gamma,cl_mem x)
{
    int i,j;
    if(!s || s->disabled || n<=0 || count<0 || count>LIS_OPENCL_GMRES_LIMIT ||
       count>n || !x) return 0;
    if(!count) return 1;
    if(!zu || !gamma) return 0;
    for(i=0;i<count;++i) {
        if(!zu[i] || zu[i]==x || !isfinite(gamma[i])) return 0;
        for(j=0;j<i;++j) if(zu[i]==zu[j]) return 0;
    }
    for(i=0;i<count;++i)
        if(gamma[i]!=0.0 && !lis_opencl_vec_axpy(s,n,-gamma[i],zu[i],x)) return 0;
    return 1;
}

/* Solve-local matrix operator. Never retained by the context cache.
 * A custom operator must commit y only after its complete multiply. */
typedef struct {
    void *ctx;
    int (*multiply)(void *,lis_opencl_state *,int,cl_mem,cl_mem);
} lis_opencl_recycle_operator;

static inline int lis_opencl_recycle_multiply(lis_opencl_state *s,
    const lis_opencl_recycle_operator *op,int n,cl_mem x,cl_mem y)
{
    return op && op->multiply?op->multiply(op->ctx,s,n,x,y):lis_opencl_spmv_device(s,n,x,y);
}

/* Prepare an orthonormal image space for the current uploaded CSR.
 * seed contains physical solution-space directions (preconditioned U).
 * Preserve C=A*ZU by applying every MGS transformation to both columns.
 * All output buffers are private to the trial and released by its caller
 * even on partial allocation or rank failure. No old C is trusted.
 */
static inline int lis_opencl_recycle_prepare(lis_opencl_state *s,int n,int count,
    const double *const *seed,cl_mem *c,cl_mem *zu,
    const double *const *seedw,cl_mem *rw,const lis_opencl_recycle_operator *op)
{
    size_t bytes;
    cl_int err;
    double initial,norm,a,inv;
    int i,j,k,pass;
    if(!s || s->disabled || n<=0 || count<=0 || count>n ||
       count>LIS_OPENCL_GMRES_LIMIT || !seed || !c || !zu ||
       (size_t)n>SIZE_MAX/sizeof(double)) return 0;
    bytes=(size_t)n*sizeof(double);
    for(i=0;i<count;++i) {
        if(!seed[i] || c[i] || zu[i] || (rw && (!seedw || !seedw[i] || rw[i]))) return 0;
        for(k=0;k<n;++k) if(!isfinite(seed[i][k]) || (rw && !isfinite(seedw[i][k]))) return 0;
    }
    for(i=0;i<count;++i) {
        zu[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
            bytes,(void *)seed[i],&err);
        if(err!=CL_SUCCESS || !zu[i]) return 0;
        if(rw) {
            rw[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,(void *)seedw[i],&err);
            if(err!=CL_SUCCESS || !rw[i]) return 0;
        }
        c[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !c[i] ||
           !lis_opencl_recycle_multiply(s,op,n,zu[i],c[i]) ||
           !lis_opencl_vec_nrm2(s,n,c[i],&initial) || !isfinite(initial) || initial<=0) return 0;
        for(pass=0;pass<2;++pass) {
            for(j=0;j<i;++j) {
                if(!lis_opencl_vec_dot(s,n,c[j],c[i],&a) || !isfinite(a)) return 0;
                if(a!=0.0 && (!lis_opencl_vec_axpy(s,n,-a,c[j],c[i]) ||
                              !lis_opencl_vec_axpy(s,n,-a,zu[j],zu[i]) ||
                              (rw && !lis_opencl_vec_axpy(s,n,-a,rw[j],rw[i])))) return 0;
            }
        }
        if(!lis_opencl_vec_nrm2(s,n,c[i],&norm) || !isfinite(norm) || norm<=0 ||
           norm/initial<=64.0*DBL_EPSILON) return 0;
        inv=1.0/norm;
        if(!isfinite(inv) || !lis_opencl_vec_scale(s,n,inv,c[i]) ||
           !lis_opencl_vec_scale(s,n,inv,zu[i]) ||
           !lis_opencl_vec_nrm2(s,n,zu[i],&a) || !isfinite(a) ||
           (rw && (!lis_opencl_vec_scale(s,n,inv,rw[i]) ||
            !lis_opencl_vec_nrm2(s,n,rw[i],&a) || !isfinite(a)))) return 0;
    }
    return 1;
}

/* Construct the augmented harmonic pencil for a flexible physical
 * search space W=[ZU,Z]. Q=[C,Vnext], A*W=Q*G. Unlike the identity
 * preconditioned special case, F=Q^T*W needs actual Z inner products.
 * Only the small column-major G,F matrices leave the device.
 * Caller guarantees a valid normalized final Arnoldi vector.
 */
static inline int lis_opencl_recycle_pencil(lis_opencl_state *s,int n,int oldk,int used,
    const cl_mem *rc,const cl_mem *rzu,const cl_mem *v,const cl_mem *z,
    const double *hraw,int hld,const double *bc,int bld,double *G,double *F)
{
    int p,q,i,j;
    double a;
    cl_mem qi,wj;
    if(!s || s->disabled || n<=0 || oldk<0 || used<1 ||
       oldk>LIS_OPENCL_GMRES_LIMIT || used>LIS_OPENCL_GMRES_LIMIT-oldk ||
       oldk+used>=n || hld<used+1 || hld>LIS_OPENCL_GMRES_LIMIT+1 ||
       !v || !z || !hraw || !G || !F || G==F ||
       (oldk && (!rc || !rzu || !bc || bld<oldk || bld>LIS_OPENCL_GMRES_LIMIT))) return 0;
    p=oldk+used;q=p+1;
    for(i=0;i<oldk;++i) if(!rc[i] || !rzu[i]) return 0;
    for(i=0;i<=used;++i) if(!v[i] || (i<used && !z[i])) return 0;
    for(j=0;j<used;++j) {
        for(i=0;i<oldk;++i) if(!isfinite(bc[i+j*bld])) return 0;
        for(i=0;i<=j+1;++i) if(!isfinite(hraw[i+j*hld])) return 0;
    }
    memset(G,0,(size_t)p*q*sizeof(*G));
    for(i=0;i<oldk;++i) G[i+i*q]=1;
    for(j=0;j<used;++j) {
        for(i=0;i<oldk;++i) G[i+(oldk+j)*q]=bc[i+j*bld];
        for(i=0;i<=j+1;++i) G[oldk+i+(oldk+j)*q]=hraw[i+j*hld];
    }
    for(j=0;j<p;++j) {
        wj=j<oldk?rzu[j]:z[j-oldk];
        for(i=0;i<q;++i) {
            qi=i<oldk?rc[i]:v[i-oldk];
            if(!lis_opencl_vec_dot(s,n,qi,wj,&a) || !isfinite(a)) return 0;
            F[i+j*q]=a;
        }
    }
    return 1;
}

typedef int (*lis_opencl_ritz_selector)(int,int,const double *,const double *,int,double *);

/* Reconstruct physical Ritz directions from W=[ZU,Z]. Recompute their
 * images using the current operator and jointly orthonormalize (C,ZU).
 * Return 1 on a usable new basis, 0 on numerical rejection, -1 on a
 * runtime error. Caller owns all newly allocated handles on every exit.
 */
static inline int lis_opencl_recycle_build(lis_opencl_state *s,int n,int oldk,int used,
    const cl_mem *rzu,const cl_mem *z,int count,const double *coef,
    cl_mem *newc,cl_mem *newzu,const cl_mem *rw,const cl_mem *v,cl_mem *neww,
    const lis_opencl_recycle_operator *op)
{
    int p=oldk+used,i,j,k,pass,have;
    cl_int err;
    cl_mem w,ww;
    double a,initial,norm,inv;
    size_t bytes=(size_t)n*sizeof(double);
    if(!s || s->disabled || n<=0 || oldk<0 || used<1 ||
       oldk>LIS_OPENCL_GMRES_LIMIT || used>LIS_OPENCL_GMRES_LIMIT-oldk ||
       count<1 || count>p || count>=n || (oldk && !rzu) ||
       !z || !coef || !newc || !newzu || (size_t)n>SIZE_MAX/sizeof(double)) return 0;
    for(i=0;i<oldk;++i) if(!rzu[i] || (neww && (!rw || !rw[i]))) return 0;
    for(i=0;i<used;++i) if(!z[i] || (neww && (!v || !v[i]))) return 0;
    for(i=0;i<count;++i) if(newc[i] || newzu[i] || (neww && neww[i])) return 0;
    for(i=0;i<p*count;++i) if(!isfinite(coef[i])) return 0;
    for(i=0;i<count;++i) {
        newzu[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !newzu[i]) return -1;
        newc[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !newc[i]) return -1;
        if(neww) {
            neww[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !neww[i]) return -1;
        }
        have=0;
        for(j=0;j<p;++j) {
            a=coef[j+i*p];
            if(a==0) continue;
            w=j<oldk?rzu[j]:z[j-oldk];
            ww=neww?(j<oldk?rw[j]:v[j-oldk]):NULL;
            if(!have) {
                if(!lis_opencl_vec_copy(s,n,w,newzu[i]) ||
                   !lis_opencl_vec_scale(s,n,a,newzu[i]) ||
                   (neww && (!lis_opencl_vec_copy(s,n,ww,neww[i]) ||
                    !lis_opencl_vec_scale(s,n,a,neww[i])))) return -1;
                have=1;
            } else if(!lis_opencl_vec_axpy(s,n,a,w,newzu[i]) ||
                       (neww && !lis_opencl_vec_axpy(s,n,a,ww,neww[i]))) return -1;
        }
        if(!have) return 0;
        if(!lis_opencl_recycle_multiply(s,op,n,newzu[i],newc[i]) ||
           !lis_opencl_vec_nrm2(s,n,newc[i],&initial)) return -1;
        if(!isfinite(initial) || initial<=0) return 0;
        for(pass=0;pass<2;++pass) for(k=0;k<i;++k) {
            if(!lis_opencl_vec_dot(s,n,newc[k],newc[i],&a)) return -1;
            if(!isfinite(a)) return 0;
            if(a!=0 && (!lis_opencl_vec_axpy(s,n,-a,newc[k],newc[i]) ||
                         !lis_opencl_vec_axpy(s,n,-a,newzu[k],newzu[i]) ||
                         (neww && !lis_opencl_vec_axpy(s,n,-a,neww[k],neww[i])))) return -1;
        }
        if(!lis_opencl_vec_nrm2(s,n,newc[i],&norm)) return -1;
        if(!isfinite(norm) || norm<=0 || norm/initial<=64*DBL_EPSILON) return 0;
        inv=1.0/norm;
        if(!isfinite(inv)) return 0;
        if(!lis_opencl_vec_scale(s,n,inv,newc[i]) ||
           !lis_opencl_vec_scale(s,n,inv,newzu[i]) ||
           !lis_opencl_vec_nrm2(s,n,newzu[i],&a)) return -1;
        if(!isfinite(a)) return 0;
        if(neww) {
            if(!lis_opencl_vec_scale(s,n,inv,neww[i]) || !lis_opencl_vec_nrm2(s,n,neww[i],&a)) return -1;
            if(!isfinite(a)) return 0;
        }
    }
    return 1;
}

/* Host-owned snapshot is published only after the solution and the
 * recycle relation have passed independent CPU checks. Device handles
 * remain solve-local; a later solve can refresh the CPU-owned directions.
 */
typedef struct {
    int capacity,count,updates,rejects;
    double **zu,**c,**u; /* optional fixed-preconditioner domain */
    double **w; /* companion domain, transformed with physical Z */
    int domain_pencil; /* fixed M: use [W,V], not [ZU,Z], in F */
    const double *const *seedw;
    lis_opencl_recycle_operator op;
} lis_opencl_recycle_export;

static inline int lis_opencl_recycle_snapshot(lis_opencl_state *s,int n,int count,
    const int *ptr,const int *idx,const double *val,const cl_mem *rc,const cl_mem *rzu,
    const double *diagonal,const cl_mem *rw,lis_opencl_recycle_export *out)
{
    size_t bytes,total;
    double *tmp=NULL,*z,*c,*w,ax,err,norm,dot;
    int i,j,k,l,ok=0;
    if(!out) return 1;
    if(!s || n<=0 || count<0 || count>out->capacity ||
       count>LIS_OPENCL_GMRES_LIMIT || !ptr || !idx || !val ||
       (size_t)n>SIZE_MAX/sizeof(double)) return 0;
    if(!count) {out->count=0;return 1;}
    if(!out->zu || !out->c || !rc || !rzu) return 0;
    bytes=(size_t)n*sizeof(double);
    if(bytes>SIZE_MAX/((out->w?3u:2u)*(size_t)count)) return 0;
    total=bytes*count;
    for(i=0;i<count;++i) {
        if(!out->zu[i] || !out->c[i] || out->zu[i]==out->c[i] || !rc[i] || !rzu[i] ||
           (out->u && (!out->u[i] || out->u[i]==out->zu[i] || out->u[i]==out->c[i]))) return 0;
        for(j=0;j<i;++j)
            if(out->zu[i]==out->zu[j] || out->zu[i]==out->c[j] ||
               out->c[i]==out->zu[j] || out->c[i]==out->c[j] ||
               (out->u && (out->u[i]==out->u[j] || out->u[i]==out->zu[j] ||
                out->u[i]==out->c[j] || out->zu[i]==out->u[j] || out->c[i]==out->u[j]))) return 0;
    }
    if(out->w && (!rw || out->u)) return 0;
    for(i=0;out->w && i<count;++i) {
        if(!out->w[i] || !rw[i]) return 0;
        for(j=0;j<count;++j)
            if(out->w[i]==out->zu[j] || out->w[i]==out->c[j] || (i!=j && out->w[i]==out->w[j])) return 0;
    }
    tmp=malloc((out->w?3u:2u)*total);
    if(!tmp) return 0;
    z=tmp;c=tmp+(size_t)n*count;w=out->w?c+(size_t)n*count:NULL;
    for(i=0;i<count;++i) {
        if(s->cl.clEnqueueReadBuffer(s->queue,rzu[i],CL_TRUE,0,bytes,z+(size_t)i*n,0,NULL,NULL)!=CL_SUCCESS ||
           s->cl.clEnqueueReadBuffer(s->queue,rc[i],CL_TRUE,0,bytes,c+(size_t)i*n,0,NULL,NULL)!=CL_SUCCESS) goto done;
        if(w && s->cl.clEnqueueReadBuffer(s->queue,rw[i],CL_TRUE,0,bytes,w+(size_t)i*n,0,NULL,NULL)!=CL_SUCCESS) goto done;
        for(j=0;j<n;++j)
            if(!isfinite(z[j+(size_t)i*n]) || !isfinite(c[j+(size_t)i*n]) ||
               (w && !isfinite(w[j+(size_t)i*n]))) goto done;
        if(out->u && diagonal) for(j=0;j<n;++j) {
            double physical=z[j+(size_t)i*n],domain=physical/diagonal[j];
            if(!isfinite(domain) || !isfinite(domain*diagonal[j]) ||
               fabs(domain*diagonal[j]-physical)>64*DBL_EPSILON*fabs(physical)) goto done;
        }
        err=norm=0;
        for(j=0;j<n;++j) {
            ax=0;
            for(k=ptr[j];k<ptr[j+1];++k) ax+=val[k]*z[idx[k]+(size_t)i*n];
            if(!isfinite(ax)) goto done;
            err=hypot(err,ax-c[j+(size_t)i*n]);
            norm=hypot(norm,ax);
        }
        if(!isfinite(err) || !isfinite(norm) || err>1e-8*fmax(1.0,norm)) goto done;
        for(l=0;l<=i;++l) {
            dot=0;
            for(j=0;j<n;++j) dot+=c[j+(size_t)i*n]*c[j+(size_t)l*n];
            if(!isfinite(dot) || fabs(dot-(l==i?1.0:0.0))>1e-8) goto done;
        }
    }
    for(i=0;i<count;++i) {
        memcpy(out->zu[i],z+(size_t)i*n,bytes);
        memcpy(out->c[i],c+(size_t)i*n,bytes);
        if(w) memcpy(out->w[i],w+(size_t)i*n,bytes);
        if(out->u) for(j=0;j<n;++j)
            out->u[i][j]=diagonal?z[j+(size_t)i*n]/diagonal[j]:z[j+(size_t)i*n];
    }
    out->count=count;ok=1;
done:
    free(tmp);
    return ok;
}

/* Exact content cache. It retains only accepted C/Z/W and the immutable
 * bytes of the matrix plus physical/companion host directions. The
 * device/context match is enforced by the existing idle-context cache.
 * Changed values deliberately miss: old images must never be reused.
 * Combined approximate device and host footprint is capped at 128 MiB.
 */
static inline int lis_opencl_recycle_cache_requested(const lis_opencl_state *s)
{
#ifdef LIS_CL_CONTEXT_CACHE
    const char *on=getenv("LIS_OPENCL_RECYCLE_CACHE");
    return on && !strcmp(on,"1") && lis_opencl_cache_enabled(s);
#else
    (void)s;return 0;
#endif
}

static inline size_t lis_opencl_recycle_key_size(int n,int nnz,int count,int companion)
{
    const size_t cap=128u*1024u*1024u;
    size_t csr,vec,slots=companion?5u:3u;
    if(n<=0 || nnz<=0 || count<=0 || count>LIS_OPENCL_RECYCLE_LIMIT ||
       (size_t)n>=cap/sizeof(int) || (size_t)nnz>cap/(sizeof(int)+sizeof(double))) return 0;
    csr=((size_t)n+1)*sizeof(int)+(size_t)nnz*(sizeof(int)+sizeof(double));
    if(csr>=cap || (size_t)n>(cap-csr)/sizeof(double)/(size_t)count/slots) return 0;
    vec=(size_t)n*sizeof(double)*count;
    return csr+vec*(companion?2u:1u);
}

/* Read or write the exact key in the same canonical ordering. */
static inline int lis_opencl_recycle_key_part(unsigned char **cursor,const void *src,size_t bytes,int write)
{
    if(!src) return 0;
    if(write) memcpy(*cursor,src,bytes);
    else if(memcmp(*cursor,src,bytes)) return 0;
    *cursor+=bytes;return 1;
}

static inline int lis_opencl_recycle_key_matrix(unsigned char **p,int n,int nnz,
    const int *ptr,const int *idx,const double *val,int write)
{
    return lis_opencl_recycle_key_part(p,ptr,((size_t)n+1)*sizeof(int),write) &&
        lis_opencl_recycle_key_part(p,idx,(size_t)nnz*sizeof(int),write) &&
        lis_opencl_recycle_key_part(p,val,(size_t)nnz*sizeof(double),write);
}

static inline int lis_opencl_recycle_cache_take_basis(lis_opencl_state *s,int n,int nnz,int count,
    const int *ptr,const int *idx,const double *val,const double *const *seed,const double *const *seedw,
    cl_mem *rc,cl_mem *rzu,cl_mem *rw)
{
    lis_opencl_recycle_cache *r=&s->recycle;
    unsigned char *p;
    int i,companion=rw!=NULL;
    size_t bytes=lis_opencl_recycle_key_size(n,nnz,count,companion),vbytes=(size_t)n*sizeof(double);
    if(!lis_opencl_recycle_cache_requested(s) || !bytes || !r->key ||
       r->bytes!=bytes || r->n!=n || r->nnz!=nnz || r->count!=count ||
       r->companion!=companion || !seed || (companion && !seedw)) goto miss;
    p=r->key;
    if(!lis_opencl_recycle_key_matrix(&p,n,nnz,ptr,idx,val,0)) goto miss;
    for(i=0;i<count;++i) {
        if(!r->c[i] || !r->z[i] || !lis_opencl_recycle_key_part(&p,seed[i],vbytes,0) ||
           (companion && (!r->w[i] || !lis_opencl_recycle_key_part(&p,seedw[i],vbytes,0)))) goto miss;
    }
    for(i=0;i<count;++i) {
        rc[i]=r->c[i];rzu[i]=r->z[i];
        if(companion) rw[i]=r->w[i];
    }
    free(r->key);memset(r,0,sizeof(*r));++s->recycle_cache_hits;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: exact recycle cache hit count=%d\n",count);
    return 1;
miss:
    lis_opencl_recycle_cache_release(&s->cl,r);
    return 0;
}

static inline void lis_opencl_recycle_cache_store_basis(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,cl_mem *rc,cl_mem *rzu,cl_mem *rw,
    const lis_opencl_recycle_export *out)
{
    lis_opencl_recycle_cache *r=&s->recycle,next={0};
    unsigned char *p;
    int i,companion=rw!=NULL,count=out->count;
    size_t bytes=lis_opencl_recycle_key_size(n,nnz,count,companion),vbytes=(size_t)n*sizeof(double);
    lis_opencl_recycle_cache_release(&s->cl,r);
    if(!lis_opencl_recycle_cache_requested(s) || !bytes) return;
    next.key=malloc(bytes);
    if(!next.key) return;
    p=next.key;
    if(!lis_opencl_recycle_key_matrix(&p,n,nnz,ptr,idx,val,1)) goto fail;
    for(i=0;i<count;++i) {
        if(!rc[i] || !rzu[i] || !lis_opencl_recycle_key_part(&p,out->zu[i],vbytes,1) ||
           (companion && (!rw[i] || !lis_opencl_recycle_key_part(&p,out->w[i],vbytes,1)))) goto fail;
    }
    next.bytes=bytes;next.n=n;next.nnz=nnz;next.count=count;next.companion=companion;
    for(i=0;i<count;++i) {
        next.c[i]=rc[i];next.z[i]=rzu[i];rc[i]=rzu[i]=NULL;
        if(companion) {next.w[i]=rw[i];rw[i]=NULL;}
    }
    *r=next;
    return;
fail:
    free(next.key);
}

/* Restarted right-preconditioned GMRES / FGMRES with a fixed identity or
 * Jacobi preconditioner. Arnoldi V and preconditioned Z stay on device.
 * CPU handles the small Hessenberg least-squares problem and control.
 * Limit restart to keep an experimental trial's allocations bounded.
 */
/* Conservative device payload bound for recycling: CSR, both Krylov bases,
 * old and new recycle bases simultaneously, domain companions and scratch.
 * This is not a bound on total driver/context memory. */
static inline int lis_opencl_recycle_workspace_ok(int n,int nnz,int restart,int k)
{
    uint64_t vectors,bytes;
    if(n<=0 || nnz<=0 || restart<=0 || restart>LIS_OPENCL_GMRES_LIMIT ||
       k<0 || k>=restart || k>=n)return 0;
    if(!k)return 1;
    vectors=2*(uint64_t)restart+7*(uint64_t)k+32;
    bytes=((uint64_t)n+1)*sizeof(cl_int)+(uint64_t)nnz*(sizeof(cl_int)+sizeof(cl_double))+
          vectors*(uint64_t)n*sizeof(cl_double);
    return bytes<=UINT64_C(1024)*1024*1024;
}

/* Per-rank conservative payload bound includes the ghost-extended vector
 * length and detached W/Z/C candidates. The global recycle dimension may
 * exceed the local owned row count. This is not a driver memory bound. */
static inline int lis_opencl_mpi_recycle_workspace_ok(int n,int np,int nnz,int restart,int k)
{
    uint64_t vectors,bytes;
    if(n<=0 || np<n || nnz<=0 || restart<=0 || restart>LIS_OPENCL_GMRES_LIMIT ||
       k<=0 || k>=restart)return 0;
    vectors=2*(uint64_t)restart+10*(uint64_t)k+32;
    bytes=((uint64_t)n+1)*sizeof(cl_int)+(uint64_t)nnz*(sizeof(cl_int)+sizeof(cl_double))+
          vectors*(uint64_t)np*sizeof(cl_double);
    return bytes<=UINT64_C(1024)*1024*1024;
}

/* Basis-only payload limit, not a free-device-memory estimate. Parse
 * decimal bytes strictly (including an explicit zero-byte budget). */
static inline int lis_opencl_gmres_basis_limit(const char *text,uint64_t *cap)
{
    uint64_t value=0;
    if(!text) { *cap=UINT64_MAX; return 1; }
    if(!*text)return 0;
    for(;*text;++text) {
        unsigned digit;
        if(*text<'0' || *text>'9')return 0;
        digit=(unsigned)(*text-'0');
        if(value>(UINT64_MAX-digit)/10)return 0;
        value=value*10+digit;
    }
    *cap=value;
    return 1;
}

/* Only an ordinary scalar solve supplies this stack-owned policy. No
 * context/cache/recycling state can retain its options or history pointer. */
typedef struct {
    int lazy; /* -1: legacy switch */
    int cap_configured,print;
    uint64_t max_bytes;
    double *history_out;
} lis_opencl_gmres_options;

/* Resolve the lazy option and diagnostic policy once, before trial allocation.
 * Explicit lazy mode replaces the legacy flag and cap together; the standalone
 * cap option also overrides the legacy cap, with explicit zero meaning unlimited. */
static inline int lis_opencl_gmres_basis_policy(const lis_opencl_gmres_options *options,int eligible,
    int *lazy,int *basis_trace,uint64_t *cap)
{
    const int explicit_policy=eligible && options!=NULL;
    const char *legacy_lazy=explicit_policy && options->lazy>=0 ? NULL :
        getenv("LIS_OPENCL_GMRES_LAZY");
    const char *legacy_trace=explicit_policy ? NULL : getenv("LIS_OPENCL_GMRES_BASIS_TRACE");
    *lazy=eligible && (explicit_policy && options->lazy>=0 ?
        options->lazy==1 : legacy_lazy && !strcmp(legacy_lazy,"1"));
    *basis_trace=explicit_policy ? options->print :
        legacy_trace && !strcmp(legacy_trace,"1");
    *cap=UINT64_MAX;
    if(!*lazy)return 1;
    if(explicit_policy) {
        if(options->cap_configured && options->max_bytes)
            *cap=options->max_bytes;
        return 1;
    }
    return lis_opencl_gmres_basis_limit(getenv("LIS_OPENCL_GMRES_LAZY_MAX_BYTES"),cap);
}

/* Full-solve timing choices (not reusable numerical factors) depend on
 * allocation and trace policy. Serialize effective values, so equivalent
 * explicit/legacy profiles share a key. The bounded append keeps the
 * existing two-pass cache size contract. */
static inline int lis_opencl_gmres_basis_key(unsigned char *dst,size_t *used,
    size_t capacity,const lis_opencl_gmres_options *options)
{
    int lazy,summary,trace;
    uint64_t cap;
    const char *v=getenv("LIS_OPENCL_GMRES_TRACE");
    if(!lis_opencl_gmres_basis_policy(options,1,&lazy,&summary,&cap))return 0;
    trace=v && !strcmp(v,"1");
    if(!options && lazy && (trace || lis_opencl_verbose()))summary=1;
    return lis_opencl_precon_key_append(dst,used,capacity,&lazy,sizeof(lazy)) &&
        lis_opencl_precon_key_append(dst,used,capacity,&summary,sizeof(summary)) &&
        lis_opencl_precon_key_append(dst,used,capacity,&trace,sizeof(trace)) &&
        lis_opencl_precon_key_append(dst,used,capacity,&cap,sizeof(cap));
}

/* Compile-time unit-test seam: fault injection targets only V/Z allocation,
 * independently of driver scratch buffers of the same size. No production
 * ABI, runtime switch or additional indirection is introduced. */
#ifdef LIS_OPENCL_TEST_GMRES_BASIS_ALLOC
static cl_mem lis_opencl_test_gmres_basis_create(lis_opencl_state *s,size_t bytes,cl_int *err);
#endif

/* Return 1 on success, 0 on allocation failure, -1 on payload rejection.
 * A successful slot is owned by the trial until its common cleanup. */
static inline int lis_opencl_gmres_basis_ensure(lis_opencl_state *s,cl_mem *slot,
    size_t bytes,uint64_t cap,uint64_t *allocated,int *count)
{
    cl_int err;
    cl_mem buffer;
    if(*slot)return 1;
    if(*allocated>cap || (uint64_t)bytes>cap-*allocated)return -1;
#ifdef LIS_OPENCL_TEST_GMRES_BASIS_ALLOC
    buffer=lis_opencl_test_gmres_basis_create(s,bytes,&err);
#else
    buffer=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
#endif
    if(err!=CL_SUCCESS || !buffer) {
        if(buffer)s->cl.clReleaseMemObject(buffer);
        return 0;
    }
    *slot=buffer;
    *allocated+=(uint64_t)bytes;
    ++*count;
    return 1;
}

static inline int lis_opencl_gmres_trial_policy_impl(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual,
    int recycle_count,const double *const *recycle_seed,
    int recycle_target,lis_opencl_ritz_selector select,int *updates_out,
    lis_opencl_recycle_export *snapshot,const lis_opencl_gmres_options *options)
{
    enum { LIMIT=LIS_OPENCL_GMRES_LIMIT };
    cl_mem v[LIMIT+1]={0}, z[LIMIT]={0}, dx=NULL, db=NULL, d=NULL;
    cl_mem composite_rhs=NULL,composite_z=NULL;
    size_t composite_applies=0,correction_attempts=0,correction_updates=0,correction_clipped=0;
    size_t correction_pair_reads=0;
    double correction_min=0.,correction_max=0.;
    const char *correction_option=getenv("LIS_OPENCL_ISAI_RESIDUAL_CORRECTION");
    int correction=correction_option && strcmp(correction_option,"0");
    int correction_paired=correction_option && !strcmp(correction_option,"2");
    const char *ls_option=getenv("LIS_OPENCL_ISAI_LS");
    int correction_ls_fp32=s && !s->composite_isai && s->ilu.isai_storage==1 &&
        ls_option && (!strcmp(ls_option,"1") || !strcmp(ls_option,"2"));
    cl_mem rc[LIMIT]={0},rzu[LIMIT]={0},newc[LIMIT]={0},newzu[LIMIT]={0};
    cl_mem domain[LIMIT]={0},inverse_d=NULL,rw[LIMIT]={0},neww[LIMIT]={0};
    const lis_opencl_recycle_operator *op=snapshot && snapshot->op.multiply?&snapshot->op:NULL;
    int companion=snapshot && snapshot->w;
    int fixed_companion=companion && snapshot->domain_pencil;
    int flexible=companion && !fixed_companion;
    int fixed_domain=snapshot && snapshot->u && diagonal;
    double *h=NULL,*g=NULL,*c=NULL,*sn=NULL,*candidate=NULL,*bc=NULL;
    double *hraw=NULL,*G=NULL,*F=NULL,*coef=NULL;
    int capacity,bld,updates=0,rejects=0,ritz_ready=0,p,wanted,selected,built;
    double gamma[LIMIT];
    size_t sizes[3],bytes,ld;
    int i,j,k,m,iter=0,used,ok=0;
    const char *trace_option=getenv("LIS_OPENCL_GMRES_TRACE");
    int trace=trace_option && !strcmp(trace_option,"1");
    int basis_trace=0,lazy=0;
    uint64_t basis_cap=UINT64_MAX,basis_bytes=0;
    double *history=NULL; /* private until the original-CSR certificate passes */
    const int eligible=!snapshot && !recycle_count && !recycle_target;
    const int explicit_policy=eligible && options!=NULL;
    double *history_out=explicit_policy?options->history_out:NULL;
    int basis_v=0,basis_z=0,basis_result=1;
    const char *fusion=getenv("LIS_OPENCL_GMRES_FUSED_NORM");
    const char *orthog=getenv("LIS_OPENCL_GMRES_CGS2");
    const char *update=getenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
    int batched=update && !strcmp(update,"1");
    size_t update_start=0;
    int cgs2=orthog && !strcmp(orthog,"1");
    const char *reuse=getenv("LIS_OPENCL_GMRES_REUSE_NORM");
    int reuse_norm=reuse && !strcmp(reuse,"1"),have_norm=0;
    size_t reused_norm=0;
    size_t cgs2_start=0;
    int fused=fusion && !strcmp(fusion,"1");
    size_t fused_calls=0;
    cl_int err;
    int profile_phase=-1;
    double profile_start=-1.0;
    double norm,t,a,f,rot,certified,deadline;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || restart<=0 || restart>LIMIT ||
        recycle_count<0 || recycle_count>=n || recycle_count>=restart ||
        recycle_target<0 || recycle_target>=n || recycle_target>=restart ||
        (recycle_target && (!select || recycle_count>recycle_target)) ||
        (snapshot && snapshot->capacity<(recycle_target>recycle_count?recycle_target:recycle_count)) ||
        (recycle_count && !recycle_seed) ||
        !ptr || !idx || !val || !b || !r0 || !x || !iterations || !residual ||
        !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    /* Internal backstop: an ISAI snapshot is legal only for the flexible
     * physical basis, never the fixed domain relation or a custom operator. */
    if(correction && ((strcmp(correction_option,"1") && !correction_paired) || !s->ilu.ready ||
       !s->ilu.isai_enabled || (s->ilu.isai_storage && !correction_ls_fp32) ||
       (s->amg.ready && !s->composite_isai) ||
       snapshot || op || recycle_count || recycle_target ||
       diagonal || (uint64_t)n*2*sizeof(cl_double)>UINT64_C(128)*1024*1024))return 0;
    if(s->composite_isai && (!s->amg.ready || !s->ilu.ready || !s->ilu.isai_enabled ||
       op || diagonal || (uint64_t)n*2*sizeof(cl_double)>UINT64_C(128)*1024*1024))return 0;
    if(s->composite_isai && (snapshot || recycle_count || recycle_target)) {
        const char *combine=getenv("LIS_OPENCL_RECYCLE_MFAMG_ISAI");
        if(!combine || strcmp(combine,"1") || !flexible || !snapshot ||
           !recycle_target || correction || s->ilu.isai_storage>1 || s->cache_allowed ||
           !ls_option || (strcmp(ls_option,"1") && strcmp(ls_option,"2")))return 0;
    }
    if(s->block_ilu0.kernel && (snapshot || op || recycle_count || recycle_target))return 0;
    if(s->ilu.isai_enabled && snapshot && (!flexible || op))return 0;
    if((s->ilu.tns_enabled || s->fsai.ready) && (snapshot || op || recycle_count || recycle_target) &&
       (!snapshot || !flexible || op))return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    capacity=restart-(recycle_target?0:recycle_count);
    if(capacity>maxiter) capacity=maxiter;
    if(capacity>n-(recycle_target?0:recycle_count)) capacity=n-(recycle_target?0:recycle_count);
    m=capacity;
    bld=recycle_target>recycle_count?recycle_target:recycle_count;
    if(bld && !lis_opencl_recycle_workspace_ok(n,nnz,restart,bld)) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: recycle workspace budget exceeded\n");
        return 0;
    }
    if(bld) reuse_norm=0;
    ld=(size_t)capacity+1;
    bytes=(size_t)n*sizeof(cl_double);
    /* All trial-owned host/device allocations and profiling begin below.
     * Invalid policy can return without cleanup or changing caller state. */
    if(!lis_opencl_gmres_basis_policy(options,eligible,
            &lazy,&basis_trace,&basis_cap)) {
        if(trace || basis_trace || lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: invalid GMRES lazy basis byte limit\n");
        return 0;
    }
    if(history_out) {
        if((size_t)maxiter>(SIZE_MAX/sizeof(*history))-1)return 0;
        history=malloc(((size_t)maxiter+1)*sizeof(*history));
        if(!history)return 0;
    }
    h=malloc(ld*(size_t)m*sizeof(*h));
    g=malloc(ld*sizeof(*g));
    c=malloc((size_t)m*sizeof(*c));
    sn=malloc((size_t)m*sizeof(*sn));
    candidate=malloc(bytes);
    if(bld) bc=malloc((size_t)bld*capacity*sizeof(*bc));
    if(recycle_target) {
        hraw=calloc(ld*(size_t)capacity,sizeof(*hraw));
        G=malloc((size_t)(LIMIT+1)*LIMIT*sizeof(*G));
        F=malloc((size_t)(LIMIT+1)*LIMIT*sizeof(*F));
        coef=malloc((size_t)LIMIT*recycle_target*sizeof(*coef));
    }
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_TRIAL_MAX_SECONDS"),lis_opencl_spmv_tune_now());
    if (!h || !g || !c || !sn || !candidate || (bld && !bc) ||
        (recycle_target && (!hraw || !G || !F || !coef)) || deadline<0 ||
        !lis_opencl_state_init(s)) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_BUFFERS);
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    if(!op) {
        for (i=0;i<3;++i) if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
        if (!lis_opencl_upload_matrix(s,0,ptr) ||
            !lis_opencl_upload_matrix(s,1,idx) || !lis_opencl_upload_matrix(s,2,val)) goto done;
    } else lis_opencl_recycle_cache_release(&s->cl,&s->recycle);
    if(recycle_count &&
       !(snapshot && !op && lis_opencl_recycle_cache_take_basis(s,n,nnz,recycle_count,ptr,idx,val,
           recycle_seed,companion?snapshot->seedw:NULL,rc,rzu,companion?rw:NULL)) &&
       !lis_opencl_recycle_prepare(s,n,recycle_count,recycle_seed,rc,rzu,
           companion?snapshot->seedw:NULL,companion?rw:NULL,op)) goto done;
    if(snapshot && !recycle_count) lis_opencl_recycle_cache_release(&s->cl,&s->recycle);
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,x,&err);
    if (err!=CL_SUCCESS || !dx) goto done;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)b,&err);
    if (err!=CL_SUCCESS || !db) goto done;
    if(fixed_domain) {
        /* GCRO-DR extracts Ritz directions of A*M^-1 in residual space.
         * The existing physical basis is mapped back by M before F=Q^T W.
         * FGCRO-DR continues to use its physical Z basis instead. */
        for(i=0;i<n;++i) {
            candidate[i]=1.0/diagonal[i];
            if(!isfinite(candidate[i]) || candidate[i]==0) goto done;
        }
        inverse_d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,candidate,&err);
        if(err!=CL_SUCCESS || !inverse_d) goto done;
        for(i=0;i<recycle_target;++i) {
            domain[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !domain[i]) goto done;
        }
    }
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    /* Eager allocation remains the default (and mandatory for recycling).
     * Lazy mode starts with V[0]; each Arnoldi step grows V/Z only when
     * needed, retaining the already allocated slots across restarts. */
    for (i=0;i<=(lazy?0:m);++i) {
        basis_result=lis_opencl_gmres_basis_ensure(s,&v[i],bytes,basis_cap,&basis_bytes,&basis_v);
        if(basis_result!=1)goto done;
        if (!lazy && i<m) {
            basis_result=lis_opencl_gmres_basis_ensure(s,&z[i],bytes,basis_cap,&basis_bytes,&basis_z);
            if(basis_result!=1)goto done;
        }
    }
    if(s->composite_isai || correction) {
        composite_rhs=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !composite_rhs) goto done;
        composite_z=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !composite_z) goto done;
    }
    /* A custom operator must actually execute even when the initial
     * guess is already accurate; do not certify an unused device list. */
    if(op) {
        if(!lis_opencl_recycle_multiply(s,op,n,dx,v[0]) ||
           !lis_opencl_vec_xpay(s,n,-1,db,v[0])) goto done;
    } else if (s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_PREPARE);
    if(fused && (!lis_opencl_reduction_init(s) ||
       !lis_opencl_optional_prepare(s,&s->axpy_norm,"lis_axpy_norm",&s->axpy_norm_local,
            s->reduction_local,1,n,1))) fused=0;
    if((cgs2 || batched) && !lis_opencl_optional_prepare(s,&s->cgs4_update,
            "lis_cgs4_update",NULL,0,0,n,0)) cgs2=batched=0;
    if(cgs2 && (!lis_opencl_optional_prepare(s,&s->cgs4_dot,"lis_cgs4_dot",&s->cgs4_dot_local,
            128,4,n,((size_t)m+3)/4) ||
       !lis_opencl_optional_prepare(s,&s->cgs4_finish,"lis_cgs4_finish",&s->cgs4_finish_local,
            128,4,1,1))) cgs2=0;
    cgs2_start=s->cgs2_reads;
    update_start=s->gmres_update_launches;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_ITERATIONS);
    while (iter<maxiter) {
        if(lis_opencl_trial_expired(deadline)) goto done;
        if(recycle_count && !lis_opencl_recycle_project(s,n,recycle_count,rc,rzu,dx,v[0])) goto done;
        if(have_norm) { ++reused_norm;++s->gmres_reused_norm_reads; }
        else if(!lis_opencl_vec_nrm2(s,n,v[0],&norm)) goto done;
        have_norm=0;
        if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if(trace && iter==0) fprintf(stderr,"LIS OpenCL: GMRES trace phase=initial iter=0 relative_residual=%.17g tol=%.17g\n",norm*bnrm,tol);
        if (norm*bnrm<=tol) goto certify;
        if (norm<=0 || !isfinite(1.0/norm) ||
            !lis_opencl_vec_scale(s,n,1.0/norm,v[0])) goto done;
        memset(g,0,ld*sizeof(*g));
        g[0]=norm;
        used=0;ritz_ready=0;
        m=restart-recycle_count;
        if(m>capacity) m=capacity;
        if(m>n-recycle_count) m=n-recycle_count;
        for (j=0;j<m && iter<maxiter;++j) {
            double *col=h+(size_t)j*ld;
            if(lis_opencl_trial_expired(deadline)) goto done;
            if(lazy) {
                basis_result=lis_opencl_gmres_basis_ensure(s,&z[j],bytes,basis_cap,&basis_bytes,&basis_z);
                if(basis_result!=1)goto done;
                basis_result=lis_opencl_gmres_basis_ensure(s,&v[j+1],bytes,basis_cap,&basis_bytes,&basis_v);
                if(basis_result!=1)goto done;
            }
            if(s->composite_isai && !correction) {
                /* z1=M(r); r1=r-A*z1; z=z1+ISAI(r1).
                 * All vectors are disjoint, resident and in physical order. */
                if(!lis_opencl_amg_apply(s,n,v[j],z[j]) ||
                   !lis_opencl_spmv_device(s,n,z[j],composite_rhs) ||
                   !lis_opencl_vec_xpay(s,n,-1.0,v[j],composite_rhs) ||
                   !lis_opencl_ilu_apply(s,n,composite_rhs,composite_z) ||
                   !lis_opencl_vec_axpy(s,n,1.0,composite_z,z[j])) goto done;
                ++composite_applies;
            } else if(correction) {
                /* Right-preconditioned FGMRES, original physical coordinates.
                 * z0=M r; e=r-A z0; d=ISAI(e); w=A d.
                 * M is ISAI for standalone or MFAMG for the composite.
                 * Minimize ||e-alpha w|| over alpha in [-2,2].
                 * No exact factors, additional host vectors or changed CSR.
                 * Recompute A*z below, not a separately rounded recurrence. */
                double cross,ww,alpha=0.;
                if(!(s->composite_isai?lis_opencl_amg_apply(s,n,v[j],z[j]):
                       lis_opencl_ilu_apply(s,n,v[j],z[j])) ||
                   !lis_opencl_spmv_device(s,n,z[j],composite_rhs) ||
                   !lis_opencl_vec_xpay(s,n,-1.,v[j],composite_rhs) ||
                   !lis_opencl_ilu_apply(s,n,composite_rhs,composite_z) ||
                   !lis_opencl_spmv_device(s,n,composite_z,v[j+1]))goto done;
                if(correction_paired) {
                    double wn,ratio;
                    /* Reuse the existing scaled DOT/NRM2 reduction:
                     * x=w, y=e, returning (w^T e, ||w||) together.
                     * Divide by the norm twice, clipping before the second
                     * division; do not form ||w||^2 (overflow/underflow).
                     * A failed optional kernel rejects the device trial. */
                    if(!lis_opencl_vec_dot_norm_scaled(s,n,v[j+1],composite_rhs,&cross,&wn) ||
                       !isfinite(cross) || !isfinite(wn) || wn<0.)goto done;
                    ++correction_pair_reads;
                    if(wn>0.) {
                        ratio=cross/wn;
                        if(fabs(ratio)*.5>wn) {
                            alpha=cross>0.?2.:-2.;
                            ++correction_clipped;
                        } else alpha=ratio/wn;
                        if(!isfinite(alpha))goto done;
                    }
                } else {
                    if(!lis_opencl_vec_dot(s,n,composite_rhs,v[j+1],&cross) ||
                       !lis_opencl_vec_dot(s,n,v[j+1],v[j+1],&ww) ||
                       !isfinite(cross) || !isfinite(ww) || ww<0.)goto done;
                    if(ww>0.) {
                        /* Avoid overflowing the quotient before clipping. */
                        if(fabs(cross)*.5>ww) {
                            alpha=cross>0.?2.:-2.;
                            ++correction_clipped;
                        } else alpha=cross/ww;
                        if(!isfinite(alpha))goto done;
                    }
                }
                if(alpha!=0.) {
                    if(!lis_opencl_vec_axpy(s,n,alpha,composite_z,z[j]))goto done;
                    ++correction_updates;
                }
                if(!correction_attempts || alpha<correction_min)correction_min=alpha;
                if(!correction_attempts || alpha>correction_max)correction_max=alpha;
                ++correction_attempts;
                if(s->composite_isai)++composite_applies;
            } else if(!lis_opencl_apply_diag(s,n,d,v[j],z[j])) goto done;
            if(!lis_opencl_recycle_multiply(s,op,n,z[j],v[j+1])) goto done;
            if(recycle_count && !lis_opencl_recycle_arnoldi(s,n,recycle_count,rc,v[j+1],
                bc+(size_t)j*bld)) goto done;
            if(cgs2 && j>=3 && !lis_opencl_cgs2(s,n,j+1,v,v[j+1],col,&norm)) {
                if(!lis_opencl_optional_fallback(s,"GMRES CGS2")) goto done;
                cgs2=0;
            }
            if(!cgs2 || j<3) {
                for (k=0;k<=j;++k) {
                    if (!lis_opencl_vec_dot(s,n,v[k],v[j+1],&t) || !isfinite(t)) goto done;
                    if(fused && k==j) {
                        if(!lis_opencl_vec_axpy_norm(s,n,-t,v[k],v[j+1],&norm)) {
                            if(!lis_opencl_optional_fallback(s,"GMRES AXPY/NRM2")) goto done;
                            fused=0;
                        } else ++fused_calls;
                    }
                    if((!fused || k!=j) && !lis_opencl_vec_axpy(s,n,-t,v[k],v[j+1])) goto done;
                    col[k]=t;
                }
                if ((!fused && !lis_opencl_vec_nrm2(s,n,v[j+1],&norm)) || !isfinite(norm)) goto done;
            }
            col[j+1]=norm;
            if(recycle_target) {
                double cn=0;
                for(k=0;k<=j+1;++k) cn=hypot(cn,col[k]);
                memcpy(hraw+(size_t)j*ld,col,(size_t)(j+2)*sizeof(*col));
                ritz_ready=isfinite(cn) && cn>0 && norm/cn>64*DBL_EPSILON;
            }
            if (norm>0 && (!isfinite(1.0/norm) ||
                !lis_opencl_vec_scale(s,n,1.0/norm,v[j+1]))) goto done;
            for (k=0;k<j;++k) {
                a=col[k]; f=col[k+1];
                col[k]=c[k]*a+sn[k]*f;
                col[k+1]=-sn[k]*a+c[k]*f;
            }
            rot=hypot(col[j],col[j+1]);
            if (!isfinite(rot) || rot==0) goto done;
            c[j]=col[j]/rot; sn[j]=col[j+1]/rot;
            col[j]=rot; col[j+1]=0;
            g[j+1]=-sn[j]*g[j]; g[j]*=c[j];
            ++iter; used=j+1;
            if (!isfinite(g[j+1])) goto done;
            if(history) {
                history[iter]=fabs(g[j+1])*bnrm;
                if(!isfinite(history[iter]))goto done;
            }
            if (fabs(g[j+1])*bnrm<=tol || norm==0) break;
        }
        if (!used) goto done;
        for (i=used-1;i>=0;--i) {
            t=g[i];
            for (j=i+1;j<used;++j) t-=h[i+(size_t)j*ld]*g[j];
            a=h[i+(size_t)i*ld];
            if (!isfinite(a) || a==0) goto done;
            g[i]=t/a;
            if (!isfinite(g[i])) goto done;
        }
        if(batched && !lis_opencl_gmres_update(s,n,used,z,g,dx)) {
            if(!lis_opencl_optional_fallback(s,"GMRES batch update")) goto done;
            batched=0;
        }
        if(!batched) {
            for (i=0;i<used;++i)
                if (!lis_opencl_vec_axpy(s,n,g[i],z[i],dx)) goto done;
        }
        if(recycle_count) {
            for(i=0;i<recycle_count;++i) {
                gamma[i]=0.0;
                for(j=0;j<used;++j) gamma[i]+=bc[i+(size_t)j*bld]*g[j];
                if(!isfinite(gamma[i])) goto done;
            }
            if(!lis_opencl_recycle_correct(s,n,recycle_count,rzu,gamma,dx)) goto done;
        }
        /* Build the next recycle space before V[0] is overwritten. A
         * rejected small pencil or dependent candidate keeps the old basis. */
        p=recycle_count+used;
        if(recycle_target && ritz_ready && p<n) {
            wanted=recycle_target<p?recycle_target:p;
            if(fixed_domain) {
                for(i=0;i<recycle_count;++i)
                    if(!lis_opencl_apply_diag(s,n,inverse_d,rzu[i],domain[i])) goto done;
            }
            if(!lis_opencl_recycle_pencil(s,n,recycle_count,used,rc,
                fixed_domain?domain:fixed_companion?rw:rzu,v,
                (fixed_domain || fixed_companion)?v:z,hraw,(int)ld,bc,bld,G,F)) goto done;
            selected=select(p,p+1,G,F,wanted,coef);
            if(selected<0 || selected>wanted) goto done;
            if(selected>0 && (!flexible || !recycle_count || selected==wanted)) {
                built=lis_opencl_recycle_build(s,n,recycle_count,used,rzu,z,
                    selected,coef,newc,newzu,companion?rw:NULL,v,companion?neww:NULL,op);
                if(built<0) goto done;
                if(built>0) {
                    for(i=0;i<recycle_count;++i) {
                        s->cl.clReleaseMemObject(rc[i]);s->cl.clReleaseMemObject(rzu[i]);
                        rc[i]=rzu[i]=NULL;
                        if(rw[i]) s->cl.clReleaseMemObject(rw[i]);
                        rw[i]=NULL;
                    }
                    recycle_count=selected;++updates;
                    for(i=0;i<selected;++i) {
                        rc[i]=newc[i];rzu[i]=newzu[i];newc[i]=newzu[i]=NULL;
                        rw[i]=neww[i];neww[i]=NULL;
                    }
                } else {
                    ++rejects;
                    for(i=0;i<selected;++i) {
                        if(newc[i]) s->cl.clReleaseMemObject(newc[i]);
                        if(newzu[i]) s->cl.clReleaseMemObject(newzu[i]);
                        newc[i]=newzu[i]=NULL;
                        if(neww[i]) s->cl.clReleaseMemObject(neww[i]);
                        neww[i]=NULL;
                    }
                }
            } else ++rejects;
        }
        /* Recompute true residual on GPU after every restart. */
        if (!lis_opencl_recycle_multiply(s,op,n,dx,v[0]) ||
            !lis_opencl_vec_xpay(s,n,-1,db,v[0]) ||
            !lis_opencl_vec_nrm2(s,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if(trace) fprintf(stderr,"LIS OpenCL: GMRES trace phase=restart iter=%d relative_residual=%.17g tol=%.17g\n",iter,norm*bnrm,tol);
        if (norm*bnrm<=tol) goto certify;
        have_norm=reuse_norm;
    }
    goto done;
certify:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_READBACK);
    if (lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1 ||
        !lis_opencl_amg_coarse_ok(s)) goto done;
    if (s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,candidate,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_CERTIFY);
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified) || certified>tol) goto done;
    /* A flexible build that produced no basis uses the native CPU fallback. */
    if(flexible && !recycle_count) goto done;
    /* A fixed non-diagonal preconditioner must preserve Z=M^-1 U.
     * Reapply the same device factors to every accepted companion before
     * publishing the host snapshot; CPU certifies A*Z independently. */
    if(fixed_companion) for(i=0;i<recycle_count;++i) {
        double zn,delta;
        if(!lis_opencl_apply_diag(s,n,d,rw[i],v[0]) ||
           !lis_opencl_vec_nrm2(s,n,rzu[i],&zn) ||
           !lis_opencl_vec_axpy(s,n,-1.0,rzu[i],v[0]) ||
           !lis_opencl_vec_nrm2(s,n,v[0],&delta) ||
           !isfinite(zn) || !isfinite(delta) || delta>1e-8*fmax(1.0,zn)) goto done;
    }
    if(fixed_companion && (lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1 ||
       !lis_opencl_amg_coarse_ok(s))) goto done;
    if(snapshot && !lis_opencl_recycle_snapshot(s,n,recycle_count,ptr,idx,val,rc,rzu,diagonal,companion?rw:NULL,snapshot)) goto done;
    if(snapshot) {
        snapshot->updates=updates;snapshot->rejects=rejects;
        if(!op) lis_opencl_recycle_cache_store_basis(s,n,nnz,ptr,idx,val,rc,rzu,companion?rw:NULL,snapshot);
    }
    memcpy(x,candidate,bytes);
    *iterations=iter; *residual=certified;
    if(history && iter>0) {
        history[iter]=certified;
        memcpy(history_out+1,history+1,(size_t)iter*sizeof(*history));
    }
    if(updates_out) *updates_out=updates;
    ok=1;
    if(reuse_norm && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES reused restart norm reads=%zu\n",reused_norm);
    if((batched || s->gmres_update_launches!=update_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES batched solution update launches=%zu\n",s->gmres_update_launches-update_start);
    if((cgs2 || s->cgs2_reads!=cgs2_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES CGS2 coefficient reads=%zu\n",s->cgs2_reads-cgs2_start);
    if((fused || fused_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES fused AXPY/NRM2 reads=%zu\n",fused_calls);
done:
    if(correction && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native ISAI residual correction attempts=%zu updates=%zu clipped=%zu alpha_min=%.17g alpha_max=%.17g accepted=%d\n",
            correction_attempts,correction_updates,correction_clipped,correction_min,correction_max,ok);
    if(correction_paired && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native ISAI correction paired_reductions=%zu\n",correction_pair_reads);
    if(s->composite_isai && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native MFAMG+ISAI applications=%zu accepted=%d\n",composite_applies,ok);
    if(trace) fprintf(stderr,"LIS OpenCL: GMRES trace phase=exit iter=%d budget=%d accepted=%d\n",iter,maxiter,ok);
    if(basis_trace || (!explicit_policy && lazy && (trace || lis_opencl_verbose())))
        fprintf(stderr,"LIS OpenCL: GMRES basis lazy=%d v=%d z=%d bytes=%llu capacity=%d accepted=%d budget_reject=%d allocation_reject=%d\n",
            lazy,basis_v,basis_z,(unsigned long long)basis_bytes,capacity,ok,basis_result<0,!basis_result);
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_TRIAL_CLEANUP);
    if (s->queue) s->cl.clFinish(s->queue);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (db) s->cl.clReleaseMemObject(db);
    if (d) s->cl.clReleaseMemObject(d);
    if(composite_rhs) s->cl.clReleaseMemObject(composite_rhs);
    if(composite_z) s->cl.clReleaseMemObject(composite_z);
    if(inverse_d) s->cl.clReleaseMemObject(inverse_d);
    for (i=0;i<=LIMIT;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    for (i=0;i<LIMIT;++i) if (z[i]) s->cl.clReleaseMemObject(z[i]);
    for(i=0;i<LIMIT;++i) {
        if(rc[i]) s->cl.clReleaseMemObject(rc[i]);
        if(rzu[i]) s->cl.clReleaseMemObject(rzu[i]);
        if(newc[i]) s->cl.clReleaseMemObject(newc[i]);
        if(newzu[i]) s->cl.clReleaseMemObject(newzu[i]);
        if(domain[i]) s->cl.clReleaseMemObject(domain[i]);
        if(rw[i]) s->cl.clReleaseMemObject(rw[i]);
        if(neww[i]) s->cl.clReleaseMemObject(neww[i]);
    }
    free(hraw);free(G);free(F);free(coef);
    free(history); free(bc); free(candidate); free(h); free(g); free(c); free(sn);
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,-1);
    return ok;
}

/* All recycle/snapshot callers retain the legacy policy and can never
 * inherit a borrowed history pointer from an ordinary resident solve. */
static inline int lis_opencl_gmres_trial_recycle_export(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual,
    int recycle_count,const double *const *recycle_seed,
    int recycle_target,lis_opencl_ritz_selector select,int *updates_out,
    lis_opencl_recycle_export *snapshot)
{
    return lis_opencl_gmres_trial_policy_impl(s,n,nnz,ptr,idx,val,b,r0,diagonal,x,
        bnrm,tol,maxiter,restart,iterations,residual,recycle_count,recycle_seed,
        recycle_target,select,updates_out,snapshot,NULL);
}

static inline int lis_opencl_gmres_trial_with_policy(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual,
    const lis_opencl_gmres_options *options)
{
    return lis_opencl_gmres_trial_policy_impl(s,n,nnz,ptr,idx,val,b,r0,diagonal,x,
        bnrm,tol,maxiter,restart,iterations,residual,0,NULL,0,NULL,NULL,NULL,options);
}

/* Private dynamic entry point without a persistent snapshot. */
static inline int lis_opencl_gmres_trial_recycle_impl(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual,
    int recycle_count,const double *const *recycle_seed,
    int recycle_target,lis_opencl_ritz_selector select,int *updates_out)
{
    return lis_opencl_gmres_trial_recycle_export(s,n,nnz,ptr,idx,val,b,r0,diagonal,x,
        bnrm,tol,maxiter,restart,iterations,residual,recycle_count,recycle_seed,
        recycle_target,select,updates_out,NULL);
}

/* Existing fixed-seed entry point remains unchanged. */
static inline int lis_opencl_gmres_trial_recycled(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual,
    int recycle_count,const double *const *recycle_seed)
{
    return lis_opencl_gmres_trial_recycle_impl(s,n,nnz,ptr,idx,val,b,r0,diagonal,x,
        bnrm,tol,maxiter,restart,iterations,residual,recycle_count,recycle_seed,0,NULL,NULL);
}

/* Preserve the existing non-recycling entry point and numerical policy. */
static inline int lis_opencl_gmres_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual)
{
    return lis_opencl_gmres_trial_recycled(s,n,nnz,ptr,idx,val,b,r0,diagonal,x,
        bnrm,tol,maxiter,restart,iterations,residual,0,NULL);
}
