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
static int lis_fp32_mpi_inner_gmres(lis_opencl_fp32_state *owner,lis_opencl_halo *h,
    const float *rhs,float *out,cl_mem d,double bnrm,double tol,int maxiter,int m,int *iterations)
{
    enum { LIMIT=128 };
    lis_opencl_state *s=&owner->inner;
    cl_mem v[LIMIT+1]={0},z[LIMIT]={0},dx=NULL,db=NULL;cl_int err;
    double *hh=NULL,*g=NULL,*cs=NULL,*sn=NULL,norm=0,local=0,t,aa,ff,rot;
    int n=h->n,np=h->np,i,j,k,iter=0,used,ok=1,accepted=0;
    size_t bytes=(size_t)n*sizeof(float),ld=(size_t)m+1;
    if(m<1 || m>LIMIT)return 0;
    hh=malloc(ld*(size_t)m*sizeof(double));g=malloc(ld*sizeof(double));cs=malloc((size_t)m*sizeof(double));sn=malloc((size_t)m*sizeof(double));
    ok=hh && g && cs && sn;
    if(ok){dx=lis_fp32_buffer(s,(size_t)np*sizeof(float),NULL);db=lis_fp32_buffer(s,bytes,rhs);ok=dx && db;}
    for(i=0;ok && i<=m;++i){
        v[i]=lis_fp32_buffer(s,bytes,NULL);ok=v[i]!=NULL;
        if(ok && i<m){z[i]=lis_fp32_buffer(s,(size_t)np*sizeof(float),NULL);ok=z[i]!=NULL;}
    }
    memset(out,0,bytes);
    if(ok)ok=s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,bytes,out,0,NULL,NULL)==CL_SUCCESS &&
             s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,rhs,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok))goto done;
    while(iter<maxiter) {
        ok=lis_opencl_fp32_nrm2(owner,n,v[0],&local);
        if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) goto certify;
        if(!lis_opencl_mpi_vote(h->comm,norm>0 && isfinite(1.0/norm) &&
            lis_opencl_fp32_scale(owner,n,1.0/norm,v[0]))) goto done;
        memset(g,0,ld*sizeof(*g));g[0]=norm;used=0;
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
            for(k=0;k<=j;++k) {
                if(!lis_opencl_mpi_dot(owner,h->comm,n,v[k],v[j+1],&t) ||
                   !lis_opencl_mpi_vote(h->comm,lis_opencl_fp32_axpy(owner,n,-t,v[k],v[j+1]))) goto done;
                col[k]=t;
            }
            ok=lis_opencl_fp32_nrm2(owner,n,v[j+1],&local);
            if(!lis_opencl_mpi_norm(h->comm,ok,local,&norm)) goto done;
            col[j+1]=norm;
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
        if(!lis_opencl_mpi_vote(h->comm,ok) ||
           !lis_opencl_mpi_spmv(s,h,dx,v[0])) goto done;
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
    *iterations=iter;accepted=1;

done:
    if(s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)accepted=0;
    lis_fp32_command_clear(s);
    if(dx)s->cl.clReleaseMemObject(dx);if(db)s->cl.clReleaseMemObject(db);
    for(i=0;i<=LIMIT;++i)if(v[i])s->cl.clReleaseMemObject(v[i]);
    for(i=0;i<LIMIT;++i)if(z[i])s->cl.clReleaseMemObject(z[i]);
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
static int lis_opencl_fp32_mpi_trial(LIS_SOLVER solver,int method,int mode,const double *diagonal,
    int budget,int *iterations,double *residual)
{
    LIS_MATRIX A=solver->A;lis_opencl_fp32_state owner={0};lis_opencl_state *s=&owner.inner;
    lis_opencl_halo h={0};cl_mem d=NULL;
    float *af=NULL,*rhs=NULL,*dx=NULL;
    double *candidate=NULL,*r=NULL,*send=NULL,*recv=NULL;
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
    if(ok)ok=A->ptr[0]==0 && A->ptr[n]==nnz;
    for(i=0;ok && i<n;++i)ok=A->ptr[i]>=0 && A->ptr[i]<=A->ptr[i+1] && A->ptr[i+1]<=nnz &&
        isfinite(solver->x->value[i]) && isfinite(solver->b->value[i]) &&
        (!diagonal || (isfinite(diagonal[i]) && diagonal[i]!=0 && (method || diagonal[i]>0)));
    for(j=0;ok && j<nnz;++j)ok=A->index[j]>=0 && A->index[j]<np && isfinite(A->value[j]);
    if(!lis_opencl_mpi_vote(h.comm,ok))goto done;
    af=malloc(ab);rhs=malloc(fb);dx=malloc(fb);candidate=malloc(db);r=malloc(nb);
    ok=af && rhs && dx && candidate && r && lis_opencl_fp32_convert(A->value,af,nnz) && lis_opencl_fp32_init(&owner);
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
            ok=lis_fp32_mpi_inner_gmres(&owner,&h,rhs,dx,d,1/inner_norm,lis_fp32_inner_target(mode,tol,relative),budget-used,m,&iter);
        } else ok=lis_fp32_mpi_inner_cg(&owner,&h,method,rhs,dx,d,1/inner_norm,lis_fp32_inner_target(mode,tol,relative),budget-used,&iter);
        if(!lis_opencl_mpi_vote(h.comm,ok && iter>0 && iter<=budget-used))goto done;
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
            memcpy(solver->x->value,candidate,nb);*iterations=used;*residual=relative;accepted=1;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: MPI resident %s certified rank=%d iterations=%d (%s) halo=%zu local_devices=%d\n",
                method==0?"CG":method==1?"BiCGSTAB":method==2?"GMRES":"FGMRES",(int)A->my_rank,used,mode==1?"FP32":"mixed",h.exchanges,h.devices?h.multi.count:1);
            break;
        }
        if(norm>=0.9*old)goto done;
    }
done:
    if(s->queue)s->cl.clFinish(s->queue);
    lis_fp32_command_clear(s);
    lis_opencl_halo_destroy(s,&h);if(d)s->cl.clReleaseMemObject(d);lis_opencl_fp32_destroy(&owner);
    free(af);free(rhs);free(dx);free(candidate);free(r);free(send);free(recv);return accepted;
}
#endif
