/* Private collective FP32 corrections; blocking MPI_FLOAT halo and FP64 certification. */
#ifndef LIS_OPENCL_FP32_MPI_H
#define LIS_OPENCL_FP32_MPI_H
typedef struct {
    MPI_Comm comm;
    int size,n,np,ns,nr;
    int *counts,*sc,*sd,*rc,*rd,*check;
    const int *si,*ri;
    float *send,*recv;
    cl_mem si_dev,ri_dev,send_dev,recv_dev;
    cl_kernel gather,scatter,split;
    int overlap;
    size_t exchanges,overlapped;
    lis_opencl_fp32_multi multi;
    const char *devices;
    const int *ptr,*idx;
    const float *val;
    int nnz;
    float *multi_x,*multi_y;
} lis_opencl_halo;

static int lis_opencl_mpi_vote(MPI_Comm comm,int local)
{
    int all=0;
    return MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm)==MPI_SUCCESS && all;
}

static void lis_opencl_halo_destroy(lis_opencl_state *s,lis_opencl_halo *h)
{
    if(h->gather) s->cl.clReleaseKernel(h->gather);
    if(h->scatter) s->cl.clReleaseKernel(h->scatter);
    if(h->split) s->cl.clReleaseKernel(h->split);
    if(h->si_dev) s->cl.clReleaseMemObject(h->si_dev);
    if(h->ri_dev) s->cl.clReleaseMemObject(h->ri_dev);
    if(h->send_dev) s->cl.clReleaseMemObject(h->send_dev);
    if(h->recv_dev) s->cl.clReleaseMemObject(h->recv_dev);
    lis_opencl_fp32_multi_destroy(&h->multi);
    free(h->multi_x);free(h->multi_y);
    free(h->counts);free(h->send);free(h->recv);
}

/* Construct Alltoallv displacements directly from native LIS maps.
 * This conservative first version supports unpadded CSR and validates
 * the exact contiguous import layout used by lis_send_recv.
 * All allocations and validation here are local, with no collectives. */
static int lis_opencl_halo_setup(lis_opencl_state *s,lis_opencl_halo *h,LIS_MATRIX A)
{
    LIS_COMMTABLE t=A->commtable;
    int i,j,r,rank,cmp;
    cl_int err;
    if(MPI_Comm_size(h->comm,&h->size)!=MPI_SUCCESS ||
       MPI_Comm_rank(h->comm,&rank)!=MPI_SUCCESS ||
       h->size<=0 || (size_t)h->size>SIZE_MAX/(5*sizeof(int))) return 0;
    h->n=A->n;h->np=A->np;
    h->counts=calloc((size_t)h->size*5,sizeof(int));
    if(!h->counts) return 0;
    h->sc=h->counts;h->sd=h->sc+h->size;
    h->rc=h->sd+h->size;h->rd=h->rc+h->size;h->check=h->rd+h->size;
    if(t) {
        if(MPI_Comm_compare(h->comm,t->comm,&cmp)!=MPI_SUCCESS ||
           (cmp!=MPI_IDENT && cmp!=MPI_CONGRUENT) ||
           t->pad!=0 || t->neibpetot<0 || t->neibpetot>=h->size ||
           t->exnnz<0 || t->imnnz!=h->np-h->n ||
           (t->exnnz && !t->export_index) || (t->imnnz && !t->import_index)) return 0;
        h->ns=t->exnnz;h->nr=t->imnnz;h->si=t->export_index;h->ri=t->import_index;
        if(t->neibpetot) {
            if(!t->neibpe || !t->export_ptr || !t->import_ptr ||
               t->export_ptr[0]!=0 || t->import_ptr[0]!=0 ||
               t->export_ptr[t->neibpetot]!=h->ns ||
               t->import_ptr[t->neibpetot]!=h->nr) return 0;
            for(i=0;i<t->neibpetot;++i) {
                r=t->neibpe[i];
                if(r<0 || r>=h->size || r==rank || h->check[r]++) return 0;
                if(t->export_ptr[i]<0 || t->export_ptr[i+1]<t->export_ptr[i] ||
                   t->export_ptr[i+1]>h->ns || t->import_ptr[i]<0 ||
                   t->import_ptr[i+1]<t->import_ptr[i] || t->import_ptr[i+1]>h->nr) return 0;
                h->sd[r]=t->export_ptr[i];h->sc[r]=t->export_ptr[i+1]-h->sd[r];
                h->rd[r]=t->import_ptr[i];h->rc[r]=t->import_ptr[i+1]-h->rd[r];
            }
        } else if(h->ns || h->nr) return 0;
        for(i=0;i<h->ns;++i) if(h->si[i]<0 || h->si[i]>=h->n) return 0;
        for(j=0;j<h->nr;++j) if(h->ri[j]!=h->n+j) return 0;
    } else if(h->np!=h->n) return 0;
    if((size_t)h->ns>SIZE_MAX/sizeof(float) || (size_t)h->nr>SIZE_MAX/sizeof(float)) return 0;
    h->send=malloc((size_t)(h->ns?h->ns:1)*sizeof(float));
    h->recv=malloc((size_t)(h->nr?h->nr:1)*sizeof(float));
    if(!h->send || !h->recv) return 0;
    if(h->ns) {
        h->si_dev=lis_fp32_buffer(s,(size_t)h->ns*sizeof(int),h->si);
        h->send_dev=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->ns*sizeof(float),NULL,&err);
        if(err!=CL_SUCCESS || !h->si_dev || !h->send_dev) return 0;
        h->gather=s->cl.clCreateKernel(s->program,"lis_halo_gather32",&err);
        if(err!=CL_SUCCESS || !h->gather) return 0;
    }
    if(h->nr) {
        h->ri_dev=lis_fp32_buffer(s,(size_t)h->nr*sizeof(int),h->ri);
        h->recv_dev=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->nr*sizeof(float),NULL,&err);
        if(err!=CL_SUCCESS || !h->ri_dev || !h->recv_dev) return 0;
        h->scatter=s->cl.clCreateKernel(s->program,"lis_halo_scatter32",&err);
        if(err!=CL_SUCCESS || !h->scatter) return 0;
    }
    return 1;
}

static int lis_opencl_halo_kernel(lis_opencl_state *s,cl_kernel k,int n,
    cl_mem map,cl_mem x,cl_mem y)
{
    cl_int count=n;
    size_t global=(size_t)n;
    if(!n) return 1;
    return s->cl.clSetKernelArg(k,0,sizeof(count),&count)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(map),&map)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(y),&y)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

static int lis_opencl_mpi_spmv(lis_opencl_state *s,lis_opencl_halo *h,cl_mem x,cl_mem y)
{
    int ok=1;
    if(h->ns) ok=lis_opencl_halo_kernel(s,h->gather,h->ns,h->si_dev,x,h->send_dev) &&
        s->cl.clEnqueueReadBuffer(s->queue,h->send_dev,CL_TRUE,0,(size_t)h->ns*sizeof(float),h->send,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok))return 0;
    ok=MPI_Alltoallv(h->send,h->sc,h->sd,MPI_FLOAT,h->recv,h->rc,h->rd,MPI_FLOAT,h->comm)==MPI_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok))return 0;
    if(h->nr) ok=s->cl.clEnqueueWriteBuffer(s->queue,h->recv_dev,CL_TRUE,0,(size_t)h->nr*sizeof(float),h->recv,0,NULL,NULL)==CL_SUCCESS &&
        lis_opencl_halo_kernel(s,h->scatter,h->nr,h->ri_dev,h->recv_dev,x);
    if(ok && h->devices){
        size_t inbytes=(size_t)h->np*sizeof(float),outbytes=(size_t)h->n*sizeof(float);
        ok=s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,inbytes,h->multi_x,0,NULL,NULL)==CL_SUCCESS &&
           lis_opencl_fp32_multi_spmv_local(&h->multi,h->n,h->np,h->nnz,h->ptr,h->idx,h->val,h->multi_x,h->multi_y,h->devices) &&
           s->cl.clEnqueueWriteBuffer(s->queue,y,CL_TRUE,0,outbytes,h->multi_y,0,NULL,NULL)==CL_SUCCESS;
    }else if(ok)ok=lis_opencl_spmv_device(s,h->n,x,y);
    if(!lis_opencl_mpi_vote(h->comm,ok))return 0;
    ++h->exchanges;return 1;
}
static int lis_opencl_mpi_dot(lis_opencl_fp32_state *owner,MPI_Comm comm,int n,cl_mem x,cl_mem y,double *result)
{
    double local=0;
    int ok=lis_opencl_fp32_dot(owner,n,x,y,&local) && isfinite(local);
    if(!lis_opencl_mpi_vote(comm,ok))return 0;
    return MPI_Allreduce(&local,result,1,MPI_DOUBLE,MPI_SUM,comm)==MPI_SUCCESS && isfinite(*result);
}
static inline int lis_fp32_mpi_xpay(lis_opencl_fp32_state *o,int n,double a,cl_mem x,cl_mem y)
{ return lis_fp32_xpay(o,n,a,x,y); }
static inline int lis_fp32_mpi_pair(lis_opencl_fp32_state *o,int n,double a,cl_mem p,cl_mem q,cl_mem x,cl_mem r)
{ return lis_fp32_pair(o,n,a,p,q,x,r); }
static inline int lis_fp32_mpi_direction(lis_opencl_fp32_state *o,int n,double beta,double omega,cl_mem r,cl_mem q,cl_mem p)
{ return lis_fp32_direction(o,n,beta,omega,r,q,p); }
/* Stable norm of disjoint local norms; avoid squaring huge values. */
static int lis_opencl_mpi_norm(MPI_Comm comm,int ok,double local,double *result)
{
    double scale,sum,ratio;
    if(!lis_opencl_mpi_vote(comm,ok && isfinite(local) && local>=0)) return 0;
    if(MPI_Allreduce(&local,&scale,1,MPI_DOUBLE,MPI_MAX,comm)!=MPI_SUCCESS) return 0;
    if(scale==0) { *result=0;return 1; }
    ratio=local/scale;ratio*=ratio;
    if(MPI_Allreduce(&ratio,&sum,1,MPI_DOUBLE,MPI_SUM,comm)!=MPI_SUCCESS) return 0;
    *result=scale*sqrt(sum);
    return isfinite(*result);
}

static int lis_fp32_mpi_inner_cg(lis_opencl_fp32_state *owner,lis_opencl_halo *h,
    int method,const float *rhs,float *dx,cl_mem d,double bnrm,double tol,int maxiter,int *iterations)
{
    enum { X,R,P,Q,Z,SHADOW,H,T,NV };
    lis_opencl_state *s=&owner->inner;
    cl_mem v[NV]={0};cl_int err;
    double rho,old=1,pq,alpha=1,beta,omega=1,ts,tt,norm=0,local=0;
    int n=h->n,np=h->np,i,iter,ok=1,accepted=0,count=method?NV:Z+1;
    size_t bytes=(size_t)n*sizeof(float);
    for(i=0;ok && i<count;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,
          (i==P || (method && (i==Z || i==H)))?(size_t)np*sizeof(float):bytes,NULL,&err);
        ok=err==CL_SUCCESS && v[i];
    }
    memset(dx,0,bytes);
    if(ok)ok=s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,dx,0,NULL,NULL)==CL_SUCCESS &&
             s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,rhs,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok))goto done;
    if(method && !lis_opencl_mpi_vote(h->comm,lis_opencl_fp32_copy(owner,n,v[R],v[SHADOW]))) goto done;
    for(iter=1;iter<=maxiter;++iter) {
        ok=1;
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
        /* CI-only rank-local failure after successful setup and one
         * complete iteration; never enabled in production builds. */
        if(iter==2) {
            const char *fail=getenv("LIS_OPENCL_TEST_MPI_FAIL_ITER");
            if(fail && !strcmp(fail,"2")) ok=0;
        }
#endif
        if(!lis_opencl_mpi_vote(h->comm,ok)) goto done;
        if(!method) {
            ok=lis_opencl_fp32_apply_diag(owner,n,d,v[R],v[Z]);
            if(!lis_opencl_mpi_vote(h->comm,ok) ||
               !lis_opencl_mpi_dot(owner,h->comm,n,v[R],v[Z],&rho) || rho<=0) goto done;
            beta=rho/old;
            ok=iter==1?lis_opencl_fp32_copy(owner,n,v[Z],v[P]):
                       lis_fp32_mpi_xpay(owner,n,beta,v[Z],v[P]);
            if(!lis_opencl_mpi_vote(h->comm,ok) ||
               !lis_opencl_mpi_spmv(s,h,v[P],v[Q]) ||
               !lis_opencl_mpi_dot(owner,h->comm,n,v[P],v[Q],&pq) || pq<=0) goto done;
            alpha=rho/pq;
            ok=lis_fp32_mpi_pair(owner,n,alpha,v[P],v[Q],v[X],v[R]);
        } else {
            if(!lis_opencl_mpi_dot(owner,h->comm,n,v[SHADOW],v[R],&rho) || rho==0) goto done;
            beta=(rho/old)*(alpha/omega);
            ok=iter==1?lis_opencl_fp32_copy(owner,n,v[R],v[P]):
                lis_fp32_mpi_direction(owner,n,beta,omega,v[R],v[Q],v[P]);
            ok=ok && lis_opencl_fp32_apply_diag(owner,n,d,v[P],v[Z]);
            if(!lis_opencl_mpi_vote(h->comm,ok) ||
               !lis_opencl_mpi_spmv(s,h,v[Z],v[Q]) ||
               !lis_opencl_mpi_dot(owner,h->comm,n,v[SHADOW],v[Q],&pq) || pq==0) goto done;
            alpha=rho/pq;
            ok=lis_fp32_mpi_pair(owner,n,alpha,v[Z],v[Q],v[X],v[R]) &&
               lis_opencl_fp32_nrm2(owner,n,v[R],&local);
            if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
            if(norm*bnrm<=tol) break;
            ok=lis_opencl_fp32_apply_diag(owner,n,d,v[R],v[H]);
            if(!lis_opencl_mpi_vote(h->comm,ok) ||
               !lis_opencl_mpi_spmv(s,h,v[H],v[T])) goto done;
            {
                double pair[2]={0,0},global[2];
                ok=lis_opencl_fp32_dot(owner,n,v[T],v[R],&pair[0]) &&
                   lis_opencl_fp32_dot(owner,n,v[T],v[T],&pair[1]) &&
                   isfinite(pair[0]) && isfinite(pair[1]);
                if(!lis_opencl_mpi_vote(h->comm,ok) ||
                   MPI_Allreduce(pair,global,2,MPI_DOUBLE,MPI_SUM,h->comm)!=MPI_SUCCESS) goto done;
                ts=global[0];tt=global[1];
            }
            if(!isfinite(ts) || !isfinite(tt) || ts==0 || tt<=0) goto done;
            omega=ts/tt;
            if(!isfinite(omega) || omega==0) goto done;
            ok=lis_fp32_mpi_pair(owner,n,omega,v[H],v[T],v[X],v[R]);
        }
        ok=ok && lis_opencl_fp32_nrm2(owner,n,v[R],&local);
        if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) break;
        old=rho;
    }
    if(iter>maxiter) goto done;
    ok=s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,dx,0,NULL,NULL)==CL_SUCCESS;
    for(i=0;ok && i<n;++i) ok=isfinite(dx[i]);
    if(!lis_opencl_mpi_vote(h->comm,ok)) goto done;
    *iterations=iter;accepted=1;

done:
    if(s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)accepted=0;
    lis_fp32_command_clear(s);
    for(i=0;i<NV;++i)if(v[i])s->cl.clReleaseMemObject(v[i]);
    return accepted;
}
/* Collective augmented FP32 inner solve. */
extern int lis_opencl_harmonic_select(int,int,const double *,const double *,int,double *);
static int lis_fp32_mpi_recycle_alloc(lis_opencl_state *s,lis_opencl_halo *h,int i,cl_mem *c,cl_mem *z,cl_mem *w)
{
    cl_int err;
    int ok;
    c[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->n*sizeof(float),NULL,&err);
    ok=err==CL_SUCCESS && c[i];
    if(ok){z[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->np*sizeof(float),NULL,&err);
        ok=err==CL_SUCCESS && z[i];}
    if(ok){w[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->n*sizeof(float),NULL,&err);
        ok=err==CL_SUCCESS && w[i];}
    return lis_opencl_mpi_vote(h->comm,ok);
}

static int lis_fp32_mpi_recycle_norm(lis_opencl_fp32_state *owner,lis_opencl_halo *h,cl_mem v,double *norm)
{
    double local=0;int ok=lis_opencl_fp32_nrm2(owner,h->n,v,&local);
    return lis_opencl_mpi_norm(h->comm,ok,local,norm);
}

/* 1=usable, 0=numerical rejection on every rank, -1=runtime error. */
static int lis_fp32_mpi_recycle_orth(lis_opencl_fp32_state *owner,lis_opencl_halo *h,int i,cl_mem *c,cl_mem *z,cl_mem *w)
{
    int n=h->n,j,pass;double initial,norm,a,inv;
    if(!lis_opencl_mpi_spmv(&owner->inner,h,z[i],c[i]) || !lis_fp32_mpi_recycle_norm(owner,h,c[i],&initial))return -1;
    if(initial<=0)return 0;
    for(pass=0;pass<2;++pass)for(j=0;j<i;++j) {
        if(!lis_opencl_mpi_dot(owner,h->comm,n,c[j],c[i],&a))return -1;
        if(a!=0 && !lis_opencl_mpi_vote(h->comm,
           lis_opencl_fp32_axpy(owner,n,-a,c[j],c[i]) &&
           lis_opencl_fp32_axpy(owner,n,-a,z[j],z[i]) &&
           lis_opencl_fp32_axpy(owner,n,-a,w[j],w[i])))return -1;
    }
    if(!lis_fp32_mpi_recycle_norm(owner,h,c[i],&norm))return -1;
    if(norm<=0 || norm/initial<=64*FLT_EPSILON)return 0;
    inv=1.0/norm;if(!isfinite(inv))return 0;
    if(!lis_opencl_mpi_vote(h->comm,lis_opencl_fp32_scale(owner,n,inv,c[i]) &&
       lis_opencl_fp32_scale(owner,n,inv,z[i]) && lis_opencl_fp32_scale(owner,n,inv,w[i])) ||
       !lis_fp32_mpi_recycle_norm(owner,h,z[i],&a) || !lis_fp32_mpi_recycle_norm(owner,h,w[i],&a))return -1;
    return 1;
}

static int lis_fp32_mpi_recycle_prepare(lis_opencl_fp32_state *owner,lis_opencl_halo *h,const lis_fp32_recycle *r,
    cl_mem *c,cl_mem *z,cl_mem *w)
{
    lis_opencl_state *s=&owner->inner;
    int i,j,ok;
    size_t bytes=(size_t)h->n*sizeof(float);
    for(i=0;i<r->count;++i) {
        ok=r->z && r->w && r->z[i] && r->w[i];
        for(j=0;ok && j<h->n;++j)ok=isfinite(r->z[i][j]) && isfinite(r->w[i][j]);
        if(!lis_opencl_mpi_vote(h->comm,ok) || !lis_fp32_mpi_recycle_alloc(&owner->inner,h,i,c,z,w))return 0;
        ok=s->cl.clEnqueueWriteBuffer(s->queue,z[i],CL_TRUE,0,bytes,r->z[i],0,NULL,NULL)==CL_SUCCESS &&
           s->cl.clEnqueueWriteBuffer(s->queue,w[i],CL_TRUE,0,bytes,r->w[i],0,NULL,NULL)==CL_SUCCESS;
        if(!lis_opencl_mpi_vote(h->comm,ok) || lis_fp32_mpi_recycle_orth(owner,h,i,c,z,w)!=1)return 0;
    }
    return 1;
}

static int lis_fp32_mpi_recycle_project(lis_opencl_fp32_state *owner,lis_opencl_halo *h,int count,
    const cl_mem *c,const cl_mem *z,cl_mem x,cl_mem r)
{
    int i,pass,n=h->n;double a;
    for(pass=0;pass<2;++pass)for(i=0;i<count;++i) {
        if(!lis_opencl_mpi_dot(owner,h->comm,n,c[i],r,&a))return 0;
        if(a!=0 && !lis_opencl_mpi_vote(h->comm,lis_opencl_fp32_axpy(owner,n,a,z[i],x) &&
           lis_opencl_fp32_axpy(owner,n,-a,c[i],r)))return 0;
    }
    return 1;
}

static int lis_fp32_mpi_recycle_arnoldi(lis_opencl_fp32_state *owner,lis_opencl_halo *h,int count,
    const cl_mem *c,cl_mem w,double *b)
{
    int i,pass,n=h->n;double a;
    for(i=0;i<count;++i)b[i]=0;
    for(pass=0;pass<2;++pass)for(i=0;i<count;++i) {
        if(!lis_opencl_mpi_dot(owner,h->comm,n,c[i],w,&a))return 0;
        b[i]+=a;
        if(!isfinite(b[i]) || (a!=0 && !lis_opencl_mpi_vote(h->comm,
           lis_opencl_fp32_axpy(owner,n,-a,c[i],w))))return 0;
    }
    return 1;
}

static int lis_fp32_mpi_recycle_pencil(lis_opencl_fp32_state *owner,lis_opencl_halo *h,int fixed,int old,int used,
    const cl_mem *rc,const cl_mem *rz,const cl_mem *rw,const cl_mem *v,const cl_mem *z,
    const double *raw,int ld,const double *bc,int bld,double *G,double *F)
{
    int p=old+used,q=p+1,i,j;cl_mem row,col;double a;
    memset(G,0,(size_t)p*q*sizeof(*G));
    for(i=0;i<old;++i)G[i+i*q]=1;
    for(j=0;j<used;++j) {
        for(i=0;i<old;++i)G[i+(old+j)*q]=bc[i+j*bld];
        for(i=0;i<=j+1;++i)G[old+i+(old+j)*q]=raw[i+j*ld];
    }
    for(j=0;j<p;++j) {
        col=j<old?(fixed?rw[j]:rz[j]):(fixed?v[j-old]:z[j-old]);
        for(i=0;i<q;++i) {
            row=i<old?rc[i]:v[i-old];
            if(!lis_opencl_mpi_dot(owner,h->comm,h->n,row,col,&a))return 0;
            F[i+j*q]=a;
        }
    }
    return 1;
}

static int lis_fp32_mpi_recycle_build(lis_opencl_fp32_state *owner,lis_opencl_halo *h,int old,int used,int count,
    const cl_mem *rz,const cl_mem *rw,const cl_mem *v,const cl_mem *z,const double *coef,
    cl_mem *nc,cl_mem *nz,cl_mem *nw)
{
    int n=h->n,i,j,p=old+used,have,ok,status;double a;cl_mem zz,ww;
    for(i=0;i<count;++i) {
        if(!lis_fp32_mpi_recycle_alloc(&owner->inner,h,i,nc,nz,nw))return -1;
        have=0;
        for(j=0;j<p;++j) {
            a=coef[j+i*p];if(!isfinite(a))return 0;if(a==0)continue;
            zz=j<old?rz[j]:z[j-old];ww=j<old?rw[j]:v[j-old];
            if(!have) {
                ok=lis_opencl_fp32_copy(owner,n,zz,nz[i]) && lis_opencl_fp32_scale(owner,n,a,nz[i]) &&
                   lis_opencl_fp32_copy(owner,n,ww,nw[i]) && lis_opencl_fp32_scale(owner,n,a,nw[i]);
                have=1;
            }else ok=lis_opencl_fp32_axpy(owner,n,a,zz,nz[i]) && lis_opencl_fp32_axpy(owner,n,a,ww,nw[i]);
            if(!lis_opencl_mpi_vote(h->comm,ok))return -1;
        }
        if(!have)return 0;
        status=lis_fp32_mpi_recycle_orth(owner,h,i,nc,nz,nw);
        if(status!=1)return status;
    }
    return 1;
}

static int lis_fp32_mpi_inner_gmres(lis_opencl_fp32_state *owner,lis_opencl_halo *h,
    const float *rhs,float *out,cl_mem d,double bnrm,double tol,int maxiter,int m,int *iterations,
    int restart,int gn,lis_fp32_recycle *recycle)
{
    enum { LIMIT=128 };
    lis_opencl_state *s=&owner->inner;
    cl_mem v[LIMIT+1]={0},z[LIMIT]={0},dx=NULL,db=NULL;
    cl_mem rc[LIMIT]={0},rz[LIMIT]={0},rw[LIMIT]={0},nc[LIMIT]={0},nz[LIMIT]={0},nw[LIMIT]={0};
    double *hh=NULL,*g=NULL,*cs=NULL,*sn=NULL,norm=0,local=0,t,aa,ff,rot;
    double *raw=NULL,*bc=NULL,*G=NULL,*F=NULL,*coef=NULL;
    int old=recycle?recycle->count:0,target=recycle?recycle->target:0,capacity=m;
    int p,wanted,selected,built,ready,pass,rank=0,updates=0,rejects=0;
    int n=h->n,np=h->np,i,j,k,iter=0,used,ok=1,accepted=0;
    size_t bytes=(size_t)n*sizeof(float),ld=(size_t)m+1;
    if(!lis_opencl_mpi_vote(h->comm,m>=1 && m<=LIMIT &&
       (!recycle || (target>0 && target<restart && target<gn && old>=0 && old<=target))))return 0;
    if(MPI_Comm_rank(h->comm,&rank)!=MPI_SUCCESS)return 0;
    hh=malloc(ld*(size_t)m*sizeof(double));g=malloc(ld*sizeof(double));cs=malloc((size_t)m*sizeof(double));sn=malloc((size_t)m*sizeof(double));
    if(recycle) {
        raw=calloc(ld*capacity,sizeof(*raw));bc=malloc((size_t)target*capacity*sizeof(*bc));
        G=malloc((size_t)(LIMIT+1)*LIMIT*sizeof(*G));F=malloc((size_t)(LIMIT+1)*LIMIT*sizeof(*F));
        coef=malloc((size_t)LIMIT*target*sizeof(*coef));
    }
    ok=hh && g && cs && sn && (!recycle || (raw && bc && G && F && coef));
    if(ok){dx=lis_fp32_buffer(s,(size_t)np*sizeof(float),NULL);db=lis_fp32_buffer(s,bytes,rhs);ok=dx && db;}
    for(i=0;ok && i<=m;++i){
        v[i]=lis_fp32_buffer(s,bytes,NULL);ok=v[i]!=NULL;
        if(ok && i<m){z[i]=lis_fp32_buffer(s,(size_t)np*sizeof(float),NULL);ok=z[i]!=NULL;}
    }
    memset(out,0,bytes);
    if(ok)ok=s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,bytes,out,0,NULL,NULL)==CL_SUCCESS &&
             s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,rhs,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok))goto done;
    if(old && !lis_fp32_mpi_recycle_prepare(owner,h,recycle,rc,rz,rw))goto done;
    while(iter<maxiter) {
        if(old && !lis_fp32_mpi_recycle_project(owner,h,old,rc,rz,dx,v[0]))goto done;
        ok=lis_opencl_fp32_nrm2(owner,n,v[0],&local);
        if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) goto certify;
        if(!lis_opencl_mpi_vote(h->comm,norm>0 && isfinite(1.0/norm) &&
            lis_opencl_fp32_scale(owner,n,1.0/norm,v[0]))) goto done;
        memset(g,0,ld*sizeof(*g));g[0]=norm;used=0;ready=0;
        m=capacity;if(recycle){if(m>restart-old)m=restart-old;if(m>gn-old)m=gn-old;}
        for(j=0;j<m && iter<maxiter;++j) {
            double *col=hh+(size_t)j*ld;
            ok=lis_opencl_fp32_apply_diag(owner,n,d,v[j],z[j]);
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
            if(iter==1) {
                const char *fail=getenv("LIS_OPENCL_TEST_MPI_FAIL_ITER");
                if(fail && !strcmp(fail,"2")) ok=0;
            }
#endif
            if(!lis_opencl_mpi_vote(h->comm,ok) ||
               !lis_opencl_mpi_spmv(s,h,z[j],v[j+1])) goto done;
            if(old && !lis_fp32_mpi_recycle_arnoldi(owner,h,old,rc,v[j+1],bc+(size_t)j*target))goto done;
            for(k=0;k<=j;++k)col[k]=0;
            for(pass=0;pass<(recycle?2:1);++pass)for(k=0;k<=j;++k) {
                if(!lis_opencl_mpi_dot(owner,h->comm,n,v[k],v[j+1],&t) ||
                   !lis_opencl_mpi_vote(h->comm,lis_opencl_fp32_axpy(owner,n,-t,v[k],v[j+1])))goto done;
                col[k]+=t;
            }
            ok=lis_opencl_fp32_nrm2(owner,n,v[j+1],&local);
            if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm)) goto done;
            col[j+1]=norm;
            if(recycle) {
                double cn=0;for(k=0;k<=j+1;++k)cn=hypot(cn,col[k]);
                memcpy(raw+(size_t)j*ld,col,(size_t)(j+2)*sizeof(*col));
                ready=isfinite(cn) && cn>0 && norm/cn>64*FLT_EPSILON;
            }
            if(norm>0 && !lis_opencl_mpi_vote(h->comm,isfinite(1.0/norm) &&
                lis_opencl_fp32_scale(owner,n,1.0/norm,v[j+1]))) goto done;
            for(k=0;k<j;++k) {
                aa=col[k];ff=col[k+1];
                col[k]=cs[k]*aa+sn[k]*ff;
                col[k+1]=-sn[k]*aa+cs[k]*ff;
            }
            rot=hypot(col[j],col[j+1]);
            if(!lis_opencl_mpi_vote(h->comm,isfinite(rot) && rot>0)) goto done;
            cs[j]=col[j]/rot;sn[j]=col[j+1]/rot;
            col[j]=rot;col[j+1]=0;
            g[j+1]=-sn[j]*g[j];g[j]*=cs[j];
            ++iter;used=j+1;
            if(!lis_opencl_mpi_vote(h->comm,isfinite(g[j+1]))) goto done;
            if(fabs(g[j+1])*bnrm<=tol || norm==0) break;
        }
        if(!used) goto done;
        ok=1;
        for(i=used-1;i>=0;--i) {
            t=g[i];
            for(j=i+1;j<used;++j) t-=hh[i+(size_t)j*ld]*g[j];
            aa=hh[i+(size_t)i*ld];
            if(!isfinite(aa) || aa==0) { ok=0;break; }
            g[i]=t/aa;
            if(!isfinite(g[i])) { ok=0;break; }
        }
        for(i=0;ok && i<used;++i) ok=lis_opencl_fp32_axpy(owner,n,g[i],z[i],dx);
        for(i=0;ok && i<old;++i) {
            double gamma=0;for(j=0;j<used;++j)gamma+=bc[i+(size_t)j*target]*g[j];
            ok=isfinite(gamma) && lis_opencl_fp32_axpy(owner,n,-gamma,rz[i],dx);
        }
        if(!lis_opencl_mpi_vote(h->comm,ok))goto done;
        p=old+used;
        if(recycle && ready && p<gn) {
            wanted=target<p?target:p;
            if(!lis_fp32_mpi_recycle_pencil(owner,h,recycle->fixed,old,used,rc,rz,rw,v,z,raw,(int)ld,bc,target,G,F))goto done;
            selected=rank==0?recycle->select(p,p+1,G,F,wanted,coef):0;
            if(MPI_Bcast(&selected,1,MPI_INT,0,h->comm)!=MPI_SUCCESS || selected<0 || selected>wanted)goto done;
            if(selected>0 && (recycle->fixed || !old || selected==wanted)) {
                if(MPI_Bcast(coef,p*selected,MPI_DOUBLE,0,h->comm)!=MPI_SUCCESS)goto done;
                built=lis_fp32_mpi_recycle_build(owner,h,old,used,selected,rz,rw,v,z,coef,nc,nz,nw);
                if(built<0)goto done;
                if(built) {
                    lis_fp32_recycle_release(s,old,rc,rz,rw);old=selected;++updates;
                    for(i=0;i<old;++i){rc[i]=nc[i];rz[i]=nz[i];rw[i]=nw[i];nc[i]=nz[i]=nw[i]=NULL;}
                }else{++rejects;lis_fp32_recycle_release(s,selected,nc,nz,nw);}
            }else ++rejects;
        }
        if(!lis_opencl_mpi_spmv(s,h,dx,v[0]))goto done;
        ok=lis_fp32_mpi_xpay(owner,n,-1,db,v[0]) &&
           lis_opencl_fp32_nrm2(owner,n,v[0],&local);
        if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) goto certify;
    }
    goto done;
certify:
    ok=s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,out,0,NULL,NULL)==CL_SUCCESS;
    for(i=0;ok && i<n;++i) ok=isfinite(out[i]);
    if(!lis_opencl_mpi_vote(h->comm,ok)) goto done;
    if(recycle) {
        for(i=0,ok=1;ok && i<old;++i) {
            ok=recycle->z[i] && recycle->w[i] &&
               s->cl.clEnqueueReadBuffer(s->queue,rz[i],CL_TRUE,0,bytes,recycle->z[i],0,NULL,NULL)==CL_SUCCESS &&
               s->cl.clEnqueueReadBuffer(s->queue,rw[i],CL_TRUE,0,bytes,recycle->w[i],0,NULL,NULL)==CL_SUCCESS;
            for(j=0;ok && j<n;++j)ok=isfinite(recycle->z[i][j]) && isfinite(recycle->w[i][j]);
        }
        if(!lis_opencl_mpi_vote(h->comm,ok))goto done;
        recycle->count=old;recycle->updates+=updates;recycle->rejects+=rejects;
    }
    *iterations=iter;accepted=1;

done:
    if(s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)accepted=0;
    lis_fp32_command_clear(s);
    if(dx)s->cl.clReleaseMemObject(dx);if(db)s->cl.clReleaseMemObject(db);
    for(i=0;i<=LIMIT;++i)if(v[i])s->cl.clReleaseMemObject(v[i]);
    for(i=0;i<LIMIT;++i)if(z[i])s->cl.clReleaseMemObject(z[i]);
    lis_fp32_recycle_release(s,LIMIT,rc,rz,rw);lis_fp32_recycle_release(s,LIMIT,nc,nz,nw);
    free(raw);free(bc);free(G);free(F);free(coef);
    free(hh);free(g);free(cs);free(sn);return accepted;
}

/* FP64 certification exchanges the original double candidate, not its
 * rounded device representation. Every rank votes before publication. */
static int lis_fp32_mpi_residual(lis_opencl_halo *h,LIS_MATRIX A,const double *b,
    double *x,double *r,double *send,double *recv,double *norm)
{
    int i,j,ok=1;double local;lis_fp32_norm_acc acc={0};
    for(i=0;i<h->ns;++i)send[i]=x[h->si[i]];
    ok=MPI_Alltoallv(send,h->sc,h->sd,MPI_DOUBLE,recv,h->rc,h->rd,MPI_DOUBLE,h->comm)==MPI_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok))return 0;
    for(i=0;i<h->nr;++i)x[h->ri[i]]=recv[i];
    for(i=0;i<h->n;++i){
        double ax=0;
        for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x[A->index[j]];
        r[i]=b[i]-ax;if(!lis_fp32_norm_add(&acc,r[i])){ok=0;break;}
    }
    local=lis_fp32_norm_value(&acc);
    return lis_opencl_mpi_norm(h->comm,ok,local,norm);
}
/* Detached host FP64 basis rebuild: global C=A*Z, two-pass global
 * MGS and an independent second operator application. For fixed
 * GCRO-DR remap U with original FP64 Jacobi before normalization. */
static int lis_fp32_mpi_host_basis(lis_opencl_halo *h,LIS_MATRIX A,const double *diagonal,
    const lis_fp32_recycle *r,double *w,double *z,double *c,
    double *ghost,double *zeros,double *work,double *send,double *recv)
{
    int n=h->n,i,j,l,pass,ok;
    double initial,norm,local,dot,a,inv,err;
    size_t off,lo;
    for(i=0;i<r->count;++i) {
        off=(size_t)i*n;ok=1;
        for(j=0;j<n;++j) {
            w[off+j]=r->w[i][j];
            z[off+j]=r->fixed?(diagonal?diagonal[j]*w[off+j]:w[off+j]):(double)r->z[i][j];
            if(!isfinite(w[off+j]) || !isfinite(z[off+j]))ok=0;
        }
        if(!lis_opencl_mpi_vote(h->comm,ok))return 0;
        memcpy(ghost,z+off,(size_t)n*sizeof(double));
        if(!lis_fp32_mpi_residual(h,A,zeros,ghost,c+off,send,recv,&initial) || initial<=0)return 0;
        for(j=0;j<n;++j)c[off+j]=-c[off+j];
        for(pass=0;pass<2;++pass)for(l=0;l<i;++l) {
            lo=(size_t)l*n;local=0;
            for(j=0;j<n;++j)local+=c[off+j]*c[lo+j];
            if(!lis_opencl_mpi_vote(h->comm,isfinite(local)) ||
               MPI_Allreduce(&local,&dot,1,MPI_DOUBLE,MPI_SUM,h->comm)!=MPI_SUCCESS || !isfinite(dot))return 0;
            for(j=0;j<n;++j){c[off+j]-=dot*c[lo+j];z[off+j]-=dot*z[lo+j];w[off+j]-=dot*w[lo+j];}
        }
        local=0;for(j=0;j<n;++j)local=hypot(local,c[off+j]);
        if(!lis_opencl_mpi_norm(h->comm,1,local,&norm) || norm<=0 || norm/initial<=64*DBL_EPSILON)return 0;
        inv=1.0/norm;if(!isfinite(inv))return 0;
        for(j=0;j<n;++j){w[off+j]*=inv;z[off+j]*=inv;c[off+j]*=inv;}
    }
    for(i=0;i<r->count;++i) {
        off=(size_t)i*n;ok=1;
        for(j=0;j<n;++j) {
            if(!isfinite(w[off+j]) || !isfinite(z[off+j]) || !isfinite(c[off+j]))ok=0;
            if(r->fixed) {
                a=diagonal?diagonal[j]*w[off+j]:w[off+j];
                if(!isfinite(a) || fabs(a-z[off+j])>1e-8*fmax(1.0,fabs(z[off+j])))ok=0;
            }
        }
        if(!lis_opencl_mpi_vote(h->comm,ok))return 0;
        memcpy(ghost,z+off,(size_t)n*sizeof(double));
        if(!lis_fp32_mpi_residual(h,A,zeros,ghost,work,send,recv,&norm))return 0;
        local=0;for(j=0;j<n;++j)local=hypot(local,-work[j]-c[off+j]);
        if(!lis_opencl_mpi_norm(h->comm,1,local,&err) || err>1e-8*fmax(1.0,norm))return 0;
        for(l=0;l<=i;++l) {
            local=0;for(j=0;j<n;++j)local+=c[off+j]*c[(size_t)l*n+j];
            if(!lis_opencl_mpi_vote(h->comm,isfinite(local)) ||
               MPI_Allreduce(&local,&dot,1,MPI_DOUBLE,MPI_SUM,h->comm)!=MPI_SUCCESS ||
               !isfinite(dot) || fabs(dot-(l==i?1.0:0.0))>1e-8)return 0;
        }
    }
    return 1;
}

typedef struct {
    int target,old,fixed;
    const double *const *seed,*const *seedw;
    double **w,**z,**c;
    int *count,*updates,*rejects;
} lis_fp32_mpi_export;

static int lis_opencl_fp32_mpi_trial_ex(LIS_SOLVER solver,int method,int mode,const double *diagonal,
    int budget,int *iterations,double *residual,lis_fp32_mpi_export *snapshot)
{
    LIS_MATRIX A=solver->A;lis_opencl_fp32_state owner={0};lis_opencl_state *s=&owner.inner;
    lis_opencl_halo h={0};cl_mem d=NULL;
    float *af=NULL,*rhs=NULL,*dx=NULL,*basis=NULL;
    double *candidate=NULL,*r=NULL,*send=NULL,*recv=NULL,*hostbasis=NULL,*ghost=NULL,*zeros=NULL,*work=NULL;
    lis_fp32_recycle recycle={0};size_t slots=0;
    double norm,old,scale,local,inner_norm,relative,bnrm=solver->bnrm,tol=solver->tol,root[2]={bnrm,tol};
    int n=A->n,np=A->np,nnz=A->nnz,i,j,step,used=0,iter,ok=1,accepted=0;
    int restart=solver->options[LIS_OPTIONS_RESTART],rootrestart=restart;
    size_t fb,db,ab,pi,ai,nb;
    h.comm=A->comm;
    h.devices=getenv("LIS_OPENCL_DEVICES");
    if(MPI_Bcast(root,2,MPI_DOUBLE,0,h.comm)!=MPI_SUCCESS || MPI_Bcast(&rootrestart,1,MPI_INT,0,h.comm)!=MPI_SUCCESS)return 0;
    ok=n>0 && np>=n && nnz>0 && budget>0 && budget<INT_MAX && A->ptr && A->index && A->value &&
       solver->x->value && solver->b->value && isfinite(bnrm) && bnrm>0 && isfinite(tol) && tol>=0 &&
       bnrm==root[0] && tol==root[1] && (method<2 || (restart==rootrestart && restart>0 && restart<=128)) &&
       lis_opencl_size_mul(n,sizeof(float),&fb) && lis_opencl_size_mul(n,sizeof(double),&nb) &&
       lis_opencl_size_mul(np,sizeof(double),&db) && lis_opencl_size_mul(nnz,sizeof(float),&ab) &&
       lis_opencl_size_mul((uintmax_t)n+1,sizeof(int),&pi) && lis_opencl_size_mul(nnz,sizeof(int),&ai);
    if(ok && snapshot) {
        ok=snapshot->target>0 && snapshot->target<restart && snapshot->target<A->gn &&
           snapshot->old>=0 && snapshot->old<=snapshot->target && snapshot->w && snapshot->z && snapshot->c &&
           snapshot->count && snapshot->updates && snapshot->rejects &&
           (!snapshot->old || (snapshot->seed && snapshot->seedw)) &&
           lis_opencl_size_mul((uintmax_t)n,snapshot->target,&slots) && slots<=SIZE_MAX/(3*sizeof(double));
        for(i=0;ok && i<snapshot->target;++i)ok=snapshot->w[i] && snapshot->z[i] && snapshot->c[i] &&
            (i>=snapshot->old || (snapshot->seed[i] && snapshot->seedw[i]));
    }
    if(ok)ok=A->ptr[0]==0 && A->ptr[n]==nnz;
    for(i=0;ok && i<n;++i)ok=A->ptr[i]>=0 && A->ptr[i]<=A->ptr[i+1] && A->ptr[i+1]<=nnz &&
        isfinite(solver->x->value[i]) && isfinite(solver->b->value[i]) &&
        (!diagonal || (isfinite(diagonal[i]) && diagonal[i]!=0 && (method || diagonal[i]>0)));
    for(j=0;ok && j<nnz;++j)ok=A->index[j]>=0 && A->index[j]<np && isfinite(A->value[j]);
    if(!lis_opencl_mpi_vote(h.comm,ok))goto done;
    af=malloc(ab);rhs=malloc(fb);dx=malloc(fb);candidate=malloc(db);r=malloc(nb);
    ok=af && rhs && dx && candidate && r;
    if(ok && snapshot) {
        basis=malloc(2*slots*sizeof(float));hostbasis=malloc(3*slots*sizeof(double));
        ghost=malloc(db);zeros=calloc((size_t)n,sizeof(double));work=malloc(nb);
        ok=basis && hostbasis && ghost && zeros && work;
        recycle.target=snapshot->target;recycle.count=snapshot->old;recycle.fixed=snapshot->fixed;
        recycle.select=lis_opencl_harmonic_select;
        for(i=0;ok && i<recycle.target;++i) {
            recycle.z[i]=basis+(size_t)i*n;recycle.w[i]=basis+slots+(size_t)i*n;
            if(i<recycle.count)ok=lis_opencl_fp32_convert(snapshot->seed[i],recycle.z[i],n) &&
                lis_opencl_fp32_convert(snapshot->seedw[i],recycle.w[i],n);
        }
    }
    if(ok)ok=lis_opencl_fp32_convert(A->value,af,nnz) && lis_opencl_fp32_init(&owner);
    if(ok)ok=lis_opencl_reserve(s,0,pi) && lis_opencl_reserve(s,1,ai) && lis_opencl_reserve(s,2,ab) &&
        lis_opencl_upload_matrix(s,0,A->ptr) && lis_opencl_upload_matrix(s,1,A->index) && lis_opencl_upload_matrix(s,2,af) &&
        lis_opencl_halo_setup(s,&h,A);
    if(ok && h.devices){
        long ord[LIS_OPENCL_MULTI_LIMIT];size_t inbytes;
        int count=lis_opencl_fp32_multi_parse(h.devices,ord);
        ok=count>=2 && count<=n && lis_opencl_size_mul(np,sizeof(float),&inbytes);
        if(ok){h.multi_x=malloc(inbytes);h.multi_y=malloc(fb);ok=h.multi_x && h.multi_y;}
        h.ptr=A->ptr;h.idx=A->index;h.val=af;h.nnz=nnz;
    }
    if(ok && diagonal){d=lis_fp32_upload_double(s,n,diagonal);ok=d!=NULL;}
    if(ok){size_t sb,rb;ok=lis_opencl_size_mul(h.ns?h.ns:1,sizeof(double),&sb) && lis_opencl_size_mul(h.nr?h.nr:1,sizeof(double),&rb);
        if(ok){send=malloc(sb);recv=malloc(rb);ok=send && recv;}}
    if(!lis_opencl_mpi_vote(h.comm,ok))goto done;
    ok=MPI_Alltoall(h.sc,1,MPI_INT,h.check,1,MPI_INT,h.comm)==MPI_SUCCESS;
    for(i=0;ok && i<h.size;++i)ok=h.check[i]==h.rc[i];
    if(!lis_opencl_mpi_vote(h.comm,ok))goto done;
    memcpy(candidate,solver->x->value,nb);
    if(!lis_fp32_mpi_residual(&h,A,solver->b->value,candidate,r,send,recv,&norm))goto done;
    for(step=0;step<(mode==1?1:8) && used<budget;++step){
        old=norm;relative=norm*bnrm;if(!isfinite(relative) || relative<=tol || norm<=0)goto done;
        local=0;for(i=0;i<n;++i)if(fabs(r[i])>local)local=fabs(r[i]);
        if(MPI_Allreduce(&local,&scale,1,MPI_DOUBLE,MPI_MAX,h.comm)!=MPI_SUCCESS || !isfinite(scale) || scale<=0)goto done;
        { lis_fp32_norm_acc acc={0};ok=1;
        for(i=0;ok && i<n;++i){double q=r[i]/scale;ok=lis_opencl_fp32_convert(&q,&rhs[i],1);if(ok)ok=lis_fp32_norm_add(&acc,(double)rhs[i]);}
        local=lis_fp32_norm_value(&acc); }
        if(!lis_opencl_mpi_norm(h.comm,ok,local,&inner_norm) || inner_norm<=0)goto done;
        if(method>=2) {
            int m=restart;if(m>A->gn)m=A->gn;if(m>budget-used)m=budget-used;
            ok=lis_fp32_mpi_inner_gmres(&owner,&h,rhs,dx,d,1/inner_norm,lis_fp32_inner_target(mode,tol,relative),budget-used,m,&iter,restart,A->gn,snapshot?&recycle:NULL);
        } else ok=lis_fp32_mpi_inner_cg(&owner,&h,method,rhs,dx,d,1/inner_norm,lis_fp32_inner_target(mode,tol,relative),budget-used,&iter);
        if(!lis_opencl_mpi_vote(h.comm,ok && iter>=(snapshot?0:1) && iter<=budget-used))goto done;
        used+=iter;ok=1;
        for(i=0;i<n;++i){candidate[i]+=scale*(double)dx[i];if(!isfinite(candidate[i]))ok=0;}
        if(!lis_opencl_mpi_vote(h.comm,ok) || !lis_fp32_mpi_residual(&h,A,solver->b->value,candidate,r,send,recv,&norm))goto done;
        relative=norm*bnrm;if(!isfinite(relative))goto done;
        if(relative<=tol){
            ok=s->queue && s->cl.clFinish(s->queue)==CL_SUCCESS;
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
            {const char *fail=getenv("LIS_OPENCL_TEST_MPI_FAIL_FINISH");if(fail && !strcmp(fail,"1"))ok=0;}
#endif
            if(!lis_opencl_mpi_vote(h.comm,ok))goto done;
            if(snapshot) {
                double *hw=hostbasis,*hz=hw+slots,*hc=hz+slots;
                if(!recycle.fixed && !recycle.count)goto done;
                if(!lis_fp32_mpi_host_basis(&h,A,diagonal,&recycle,hw,hz,hc,ghost,zeros,work,send,recv))goto done;
                for(i=0;i<recycle.count;++i) {
                    memcpy(snapshot->w[i],hw+(size_t)i*n,nb);memcpy(snapshot->z[i],hz+(size_t)i*n,nb);
                    memcpy(snapshot->c[i],hc+(size_t)i*n,nb);
                }
                *snapshot->count=recycle.count;*snapshot->updates=recycle.updates;*snapshot->rejects=recycle.rejects;
            }
            memcpy(solver->x->value,candidate,nb);*iterations=used;*residual=relative;accepted=1;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: MPI resident %s certified rank=%d iterations=%d (%s) halo=%zu local_devices=%d\n",
                snapshot?(snapshot->fixed?"GCRO-DR":"FGCRO-DR"):(method==0?"CG":method==1?"BiCGSTAB":method==2?"GMRES":"FGMRES"),(int)A->my_rank,used,mode==1?"FP32":"mixed",h.exchanges,h.devices?h.multi.count:1);
            break;
        }
        if(norm>=0.9*old)goto done;
    }
done:
    if(s->queue)s->cl.clFinish(s->queue);
    lis_fp32_command_clear(s);
    lis_opencl_halo_destroy(s,&h);if(d)s->cl.clReleaseMemObject(d);lis_opencl_fp32_destroy(&owner);
    free(af);free(rhs);free(dx);free(candidate);free(r);free(send);free(recv);
    free(basis);free(hostbasis);free(ghost);free(zeros);free(work);return accepted;
}
static int lis_opencl_fp32_mpi_trial(LIS_SOLVER solver,int method,int mode,const double *diagonal,
    int budget,int *iterations,double *residual)
{
    return lis_opencl_fp32_mpi_trial_ex(solver,method,mode,diagonal,budget,iterations,residual,NULL);
}
#endif
