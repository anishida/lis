/* Private experimental MPI Krylov backend. Included only from CSR.
 * MPI uses host buffers; only halo entries and reduction scalars cross
 * the device boundary in an iteration. No GPU-aware MPI is required.
 * Every local OpenCL error is voted on before another collective.
 * MPI transport failures themselves follow the MPI error handler.
 */
#ifndef LIS_OPENCL_MPI_H
#define LIS_OPENCL_MPI_H

typedef struct {
    MPI_Comm comm;
    int size,n,np,ns,nr;
    int *counts,*sc,*sd,*rc,*rd,*check;
    const int *si,*ri;
    double *send,*recv;
    cl_mem si_dev,ri_dev,send_dev,recv_dev;
    cl_kernel gather,scatter,split;
    int overlap;
    size_t exchanges,overlapped;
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
    if((size_t)h->ns>SIZE_MAX/sizeof(double) || (size_t)h->nr>SIZE_MAX/sizeof(double)) return 0;
    h->send=malloc((size_t)(h->ns?h->ns:1)*sizeof(double));
    h->recv=malloc((size_t)(h->nr?h->nr:1)*sizeof(double));
    if(!h->send || !h->recv) return 0;
    if(h->ns) {
        h->si_dev=lis_opencl_const_buffer(s,(size_t)h->ns*sizeof(int),h->si);
        h->send_dev=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->ns*sizeof(double),NULL,&err);
        if(err!=CL_SUCCESS || !h->si_dev || !h->send_dev) return 0;
        h->gather=s->cl.clCreateKernel(s->program,"lis_halo_gather",&err);
        if(err!=CL_SUCCESS || !h->gather) return 0;
    }
    if(h->nr) {
        h->ri_dev=lis_opencl_const_buffer(s,(size_t)h->nr*sizeof(int),h->ri);
        h->recv_dev=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)h->nr*sizeof(double),NULL,&err);
        if(err!=CL_SUCCESS || !h->ri_dev || !h->recv_dev) return 0;
        h->scatter=s->cl.clCreateKernel(s->program,"lis_halo_scatter",&err);
        if(err!=CL_SUCCESS || !h->scatter) return 0;
    }
    return 1;
}

/* Enable overlap only if every rank requests it and can create the
 * split kernel. An optional optimization failure retains blocking halo. */
static int lis_opencl_halo_overlap_setup(lis_opencl_state *s,lis_opencl_halo *h)
{
    int local=0,all=0;
#if MPI_VERSION >= 3
    const char *opt=getenv("LIS_OPENCL_MPI_OVERLAP");
    cl_int err;
    if(opt && !strcmp(opt,"1") && s->cl.clFlush) {
        h->split=s->cl.clCreateKernel(s->program,"lis_halo_spmv",&err);
        local=err==CL_SUCCESS && h->split;
    }
#endif
    if(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,h->comm)!=MPI_SUCCESS) return 0;
    h->overlap=all;
    return 1;
}

static int lis_opencl_halo_split(lis_opencl_state *s,lis_opencl_halo *h,int remote,cl_mem x,cl_mem y)
{
    cl_int n=h->n,owned=h->n,mode=remote;
    cl_kernel k=h->split;
    size_t global=(size_t)n;
    int i;
    if(s->cl.clSetKernelArg(k,0,sizeof(n),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(owned),&owned)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,2,sizeof(mode),&mode)!=CL_SUCCESS) return 0;
    for(i=0;i<3;++i)
        if(s->cl.clSetKernelArg(k,3+i,sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS) return 0;
    return s->cl.clSetKernelArg(k,6,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,7,sizeof(y),&y)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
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

static int lis_opencl_halo_exchange(lis_opencl_halo *h)
{
    int ok=MPI_Alltoallv(h->send,h->sc,h->sd,MPI_DOUBLE,
                        h->recv,h->rc,h->rd,MPI_DOUBLE,h->comm)==MPI_SUCCESS;
    return lis_opencl_mpi_vote(h->comm,ok);
}

static int lis_opencl_mpi_spmv(lis_opencl_state *s,lis_opencl_halo *h,cl_mem x,cl_mem y)
{
    int ok=1;
    if(h->ns) ok=lis_opencl_halo_kernel(s,h->gather,h->ns,h->si_dev,x,h->send_dev) &&
        s->cl.clEnqueueReadBuffer(s->queue,h->send_dev,CL_TRUE,0,
          (size_t)h->ns*sizeof(double),h->send,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h->comm,ok)) return 0;
#if MPI_VERSION >= 3
    if(h->overlap) {
        MPI_Request request;
        if(MPI_Ialltoallv(h->send,h->sc,h->sd,MPI_DOUBLE,h->recv,h->rc,h->rd,MPI_DOUBLE,
                          h->comm,&request)!=MPI_SUCCESS) return 0;
        ok=lis_opencl_halo_split(s,h,0,x,y) && s->cl.clFlush(s->queue)==CL_SUCCESS;
        /* Complete the request even when the local device submission failed. */
        if(MPI_Wait(&request,MPI_STATUS_IGNORE)!=MPI_SUCCESS) ok=0;
        if(!lis_opencl_mpi_vote(h->comm,ok)) return 0;
    } else
#endif
    if(!lis_opencl_halo_exchange(h)) return 0;
    if(h->nr) ok=s->cl.clEnqueueWriteBuffer(s->queue,h->recv_dev,CL_TRUE,0,
        (size_t)h->nr*sizeof(double),h->recv,0,NULL,NULL)==CL_SUCCESS &&
        lis_opencl_halo_kernel(s,h->scatter,h->nr,h->ri_dev,h->recv_dev,x);
    ok=ok && (h->overlap?lis_opencl_halo_split(s,h,1,x,y):lis_opencl_spmv_device(s,h->n,x,y));
    if(!lis_opencl_mpi_vote(h->comm,ok)) return 0;
    ++h->exchanges;
    if(h->overlap) ++h->overlapped;
    return 1;
}

/* Combine finite local dots. All ranks get identical branch decisions. */
static int lis_opencl_mpi_dot(lis_opencl_state *s,MPI_Comm comm,int n,
    cl_mem x,cl_mem y,double *result)
{
    double local=0;
    int ok=lis_opencl_vec_dot(s,n,x,y,&local) && isfinite(local);
    if(!lis_opencl_mpi_vote(comm,ok)) return 0;
    return MPI_Allreduce(&local,result,1,MPI_DOUBLE,MPI_SUM,comm)==MPI_SUCCESS &&
        isfinite(*result);
}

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

/* No rank changes the host solution until all ranks certify the same
 * candidate. Failure/exhaustion leaves original x and r intact. */
static int lis_opencl_mpi_krylov_trial(lis_opencl_state *s,LIS_SOLVER solver,LIS_VECTOR r,int method,
    const double *diagonal,int budget,int *iterations,double *residual)
{
    enum { X,R,P,Q,Z,SHADOW,H,T,NV };
    LIS_MATRIX A=solver->A;
    lis_opencl_halo h={0};
    cl_mem v[NV]={0},d=NULL;
    double *candidate=NULL,rho,old=1,pq,alpha=1,beta,omega=1,ts,tt,norm=0,local=0;
    double bnrm=solver->bnrm,tol=solver->tol,params[2]={bnrm,tol},root[2];
    int maxiter=solver->options[LIS_OPTIONS_MAXITER],rootiter=maxiter;
    int n=A->n,np=A->np,nnz=A->nnz,i,j,iter,ok=1,accepted=0;
    int count=method?NV:Z+1;
    size_t bytes,sizes[3];
    cl_int err;
    h.comm=A->comm;
    /* Check identical stopping policy before entering the iteration loop. */
    memcpy(root,params,sizeof(root));
    if(MPI_Bcast(root,2,MPI_DOUBLE,0,h.comm)!=MPI_SUCCESS ||
       MPI_Bcast(&rootiter,1,MPI_INT,0,h.comm)!=MPI_SUCCESS) return 0;
    if(!s || s->disabled || n<=0 || np<n || nnz<=0 || maxiter<=0 || maxiter==INT_MAX ||
       !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
       bnrm!=root[0] || tol!=root[1] || maxiter!=rootiter ||
       !A->ptr || !A->index || !A->value || !solver->x->value || !solver->b->value || !r->value ||
       sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
       (size_t)np>SIZE_MAX/sizeof(double) || (size_t)n>=SIZE_MAX/sizeof(int) ||
       (size_t)nnz>SIZE_MAX/sizeof(double)) ok=0;
    if(ok && (A->ptr[0]!=0 || A->ptr[n]!=nnz)) ok=0;
    for(i=0;ok && i<n;++i)
        if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] || A->ptr[i+1]>nnz ||
           !isfinite(solver->x->value[i]) || !isfinite(solver->b->value[i]) ||
           !isfinite(r->value[i]) || (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0 || (!method && diagonal[i]<0)))) ok=0;
    for(j=0;ok && j<nnz;++j)
        if(A->index[j]<0 || A->index[j]>=np || !isfinite(A->value[j])) ok=0;
    if(!lis_opencl_mpi_vote(h.comm,ok && budget>0 && budget<=maxiter)) return 0;
    maxiter=budget;
    bytes=(size_t)n*sizeof(double);
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)nnz*sizeof(int);
    sizes[2]=(size_t)nnz*sizeof(double);
    candidate=malloc((size_t)np*sizeof(double));
    ok=candidate && lis_opencl_state_init(s);
    for(i=0;ok && i<3;++i) ok=lis_opencl_reserve(s,i,sizes[i]);
    if(ok) ok=lis_opencl_upload_matrix(s,0,A->ptr) &&
        lis_opencl_upload_matrix(s,1,A->index) && lis_opencl_upload_matrix(s,2,A->value);
    for(i=0;ok && i<count;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,
            (i==P || (method && (i==Z || i==H)))?(size_t)np*sizeof(double):bytes,NULL,&err);
        ok=err==CL_SUCCESS && v[i];
    }
    if(ok && diagonal) {
        d=lis_opencl_const_buffer(s,bytes,diagonal);ok=d!=NULL;
    }
    if(ok) ok=s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,solver->x->value,0,NULL,NULL)==CL_SUCCESS &&
        s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,r->value,0,NULL,NULL)==CL_SUCCESS &&
        lis_opencl_halo_setup(s,&h,A);
    if(!lis_opencl_mpi_vote(h.comm,ok)) goto done;
    /* Verify cross-rank message counts before using Alltoallv. */
    ok=MPI_Alltoall(h.sc,1,MPI_INT,h.check,1,MPI_INT,h.comm)==MPI_SUCCESS;
    for(i=0;ok && i<h.size;++i) if(h.check[i]!=h.rc[i]) ok=0;
    if(!lis_opencl_mpi_vote(h.comm,ok) || !lis_opencl_halo_overlap_setup(s,&h)) goto done;

    if(method && !lis_opencl_mpi_vote(h.comm,lis_opencl_vec_copy(s,n,v[R],v[SHADOW]))) goto done;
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
        if(!lis_opencl_mpi_vote(h.comm,ok)) goto done;
        if(!method) {
            ok=lis_opencl_apply_diag(s,n,d,v[R],v[Z]);
            if(!lis_opencl_mpi_vote(h.comm,ok) ||
               !lis_opencl_mpi_dot(s,h.comm,n,v[R],v[Z],&rho) || rho<=0) goto done;
            beta=rho/old;
            ok=iter==1?lis_opencl_vec_copy(s,n,v[Z],v[P]):
                       lis_opencl_vec_xpay(s,n,beta,v[Z],v[P]);
            if(!lis_opencl_mpi_vote(h.comm,ok) ||
               !lis_opencl_mpi_spmv(s,&h,v[P],v[Q]) ||
               !lis_opencl_mpi_dot(s,h.comm,n,v[P],v[Q],&pq) || pq<=0) goto done;
            alpha=rho/pq;
            ok=lis_opencl_vec_pair(s,n,alpha,v[P],v[Q],v[X],v[R]);
        } else {
            if(!lis_opencl_mpi_dot(s,h.comm,n,v[SHADOW],v[R],&rho) || rho==0) goto done;
            beta=(rho/old)*(alpha/omega);
            ok=iter==1?lis_opencl_vec_copy(s,n,v[R],v[P]):
                lis_opencl_bicg_direction(s,n,beta,omega,v[R],v[Q],v[P]);
            ok=ok && lis_opencl_apply_diag(s,n,d,v[P],v[Z]);
            if(!lis_opencl_mpi_vote(h.comm,ok) ||
               !lis_opencl_mpi_spmv(s,&h,v[Z],v[Q]) ||
               !lis_opencl_mpi_dot(s,h.comm,n,v[SHADOW],v[Q],&pq) || pq==0) goto done;
            alpha=rho/pq;
            ok=lis_opencl_vec_pair(s,n,alpha,v[Z],v[Q],v[X],v[R]) &&
               lis_opencl_vec_nrm2(s,n,v[R],&local);
            if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
            if(norm*bnrm<=tol) break;
            ok=lis_opencl_apply_diag(s,n,d,v[R],v[H]);
            if(!lis_opencl_mpi_vote(h.comm,ok) ||
               !lis_opencl_mpi_spmv(s,&h,v[H],v[T])) goto done;
            {
                double pair[2]={0,0},global[2];
                ok=lis_opencl_vec_dot_pair(s,n,v[T],v[R],v[T],&pair[0],&pair[1]) &&
                   isfinite(pair[0]) && isfinite(pair[1]);
                if(!lis_opencl_mpi_vote(h.comm,ok) ||
                   MPI_Allreduce(pair,global,2,MPI_DOUBLE,MPI_SUM,h.comm)!=MPI_SUCCESS) goto done;
                ts=global[0];tt=global[1];
            }
            if(!isfinite(ts) || !isfinite(tt) || ts==0 || tt<=0) goto done;
            omega=ts/tt;
            if(!isfinite(omega) || omega==0) goto done;
            ok=lis_opencl_vec_pair(s,n,omega,v[H],v[T],v[X],v[R]);
        }
        ok=ok && lis_opencl_vec_nrm2(s,n,v[R],&local);
        if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) break;
        old=rho;
    }
    if(iter>maxiter) goto done;
    ok=s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,candidate,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h.comm,ok)) goto done;
    /* Independent CPU CSR residual with the same validated halo maps. */
    for(i=0;i<h.ns;++i) h.send[i]=candidate[h.si[i]];
    if(!lis_opencl_halo_exchange(&h)) goto done;
    for(i=0;i<h.nr;++i) candidate[h.ri[i]]=h.recv[i];
    local=0;
    for(i=0;i<n;++i) {
        double ax=0;
        if(!isfinite(candidate[i])) { ok=0;break; }
        for(j=A->ptr[i];j<A->ptr[i+1];++j) ax+=A->value[j]*candidate[A->index[j]];
        if(!isfinite(ax)) { ok=0;break; }
        local=hypot(local,solver->b->value[i]-ax);
    }
    if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm) || !isfinite(norm*bnrm) || norm*bnrm>tol) goto done;
    memcpy(solver->x->value,candidate,bytes);
    *iterations=iter;*residual=norm*bnrm;accepted=1;
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: MPI resident %s certified rank=%d iterations=%d halo=%zu exports=%d imports=%d overlap=%zu\n",
            method?"BiCGSTAB":"CG",(int)A->my_rank,iter,h.exchanges,h.ns,h.nr,h.overlapped);
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_halo_destroy(s,&h);
    if(d) s->cl.clReleaseMemObject(d);
    for(i=0;i<NV;++i) if(v[i]) s->cl.clReleaseMemObject(v[i]);
    free(candidate);
    return accepted;
}

/* Restarted right-preconditioned GMRES/FGMRES, fixed identity/Jacobi.
 * All Arnoldi vectors are device-resident; small Hessenberg is replicated
 * on host, with identical globally reduced coefficients on all ranks. */
static int lis_opencl_mpi_gmres_trial(lis_opencl_state *s,LIS_SOLVER solver,LIS_VECTOR r,
    int method,const double *diagonal,int budget,int *iterations,double *residual)
{
    enum { LIMIT=128 };
    LIS_MATRIX A=solver->A;
    lis_opencl_halo h={0};
    cl_mem v[LIMIT+1]={0},z[LIMIT]={0},dx=NULL,db=NULL,d=NULL;
    double *candidate=NULL,*hh=NULL,*g=NULL,*cs=NULL,*sn=NULL;
    double bnrm=solver->bnrm,tol=solver->tol,params[2]={bnrm,tol},root[2];
    int maxiter=solver->options[LIS_OPTIONS_MAXITER],rootiter=maxiter;
    int m=solver->options[LIS_OPTIONS_RESTART],rootm=m;
    int n=A->n,np=A->np,nnz=A->nnz,i,j,k,iter=0,used,ok=1,accepted=0;
    double norm=0,local=0,t,aa,ff,rot;
    size_t bytes,sizes[3],ld;
    cl_int err;
    h.comm=A->comm;
    if(MPI_Bcast(&rootm,1,MPI_INT,0,h.comm)!=MPI_SUCCESS) return 0;
    if(!lis_opencl_mpi_vote(h.comm,m==rootm && m>0 && m<=LIMIT)) return 0;
    if(m>budget) m=budget;
    if(m>A->gn) m=A->gn;
    if(!lis_opencl_mpi_vote(h.comm,m>0)) return 0;
    ld=(size_t)m+1;
    /* Check identical stopping policy before entering the iteration loop. */
    memcpy(root,params,sizeof(root));
    if(MPI_Bcast(root,2,MPI_DOUBLE,0,h.comm)!=MPI_SUCCESS ||
       MPI_Bcast(&rootiter,1,MPI_INT,0,h.comm)!=MPI_SUCCESS) return 0;
    if(!s || s->disabled || n<=0 || np<n || nnz<=0 || maxiter<=0 || maxiter==INT_MAX ||
       !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
       bnrm!=root[0] || tol!=root[1] || maxiter!=rootiter ||
       !A->ptr || !A->index || !A->value || !solver->x->value || !solver->b->value || !r->value ||
       sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
       (size_t)np>SIZE_MAX/sizeof(double) || (size_t)n>=SIZE_MAX/sizeof(int) ||
       (size_t)nnz>SIZE_MAX/sizeof(double)) ok=0;
    if(ok && (A->ptr[0]!=0 || A->ptr[n]!=nnz)) ok=0;
    for(i=0;ok && i<n;++i)
        if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] || A->ptr[i+1]>nnz ||
           !isfinite(solver->x->value[i]) || !isfinite(solver->b->value[i]) ||
           !isfinite(r->value[i]) || (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0))) ok=0;
    for(j=0;ok && j<nnz;++j)
        if(A->index[j]<0 || A->index[j]>=np || !isfinite(A->value[j])) ok=0;
    if(!lis_opencl_mpi_vote(h.comm,ok && budget>0 && budget<=maxiter)) return 0;
    maxiter=budget;
    bytes=(size_t)n*sizeof(double);
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)nnz*sizeof(int);
    sizes[2]=(size_t)nnz*sizeof(double);
    candidate=malloc((size_t)np*sizeof(double));
    ok=candidate && lis_opencl_state_init(s);
    for(i=0;ok && i<3;++i) ok=lis_opencl_reserve(s,i,sizes[i]);
    if(ok) ok=lis_opencl_upload_matrix(s,0,A->ptr) &&
        lis_opencl_upload_matrix(s,1,A->index) && lis_opencl_upload_matrix(s,2,A->value);

    hh=malloc(ld*(size_t)m*sizeof(double));g=malloc(ld*sizeof(double));
    cs=malloc((size_t)m*sizeof(double));sn=malloc((size_t)m*sizeof(double));
    ok=ok && hh && g && cs && sn;
    if(ok) {
        dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)np*sizeof(double),NULL,&err);
        ok=err==CL_SUCCESS && dx;
    }
    if(ok) { db=lis_opencl_const_buffer(s,bytes,solver->b->value);ok=db!=NULL; }
    if(ok && diagonal) { d=lis_opencl_const_buffer(s,bytes,diagonal);ok=d!=NULL; }
    for(i=0;ok && i<=m;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        ok=err==CL_SUCCESS && v[i];
        if(ok && i<m) {
            z[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)np*sizeof(double),NULL,&err);
            ok=err==CL_SUCCESS && z[i];
        }
    }
    if(ok) ok=s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,bytes,solver->x->value,0,NULL,NULL)==CL_SUCCESS &&
        s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,r->value,0,NULL,NULL)==CL_SUCCESS &&
        lis_opencl_halo_setup(s,&h,A);
    if(!lis_opencl_mpi_vote(h.comm,ok)) goto done;
    ok=MPI_Alltoall(h.sc,1,MPI_INT,h.check,1,MPI_INT,h.comm)==MPI_SUCCESS;
    for(i=0;ok && i<h.size;++i) if(h.check[i]!=h.rc[i]) ok=0;
    if(!lis_opencl_mpi_vote(h.comm,ok) || !lis_opencl_halo_overlap_setup(s,&h)) goto done;
    while(iter<maxiter) {
        ok=lis_opencl_vec_nrm2(s,n,v[0],&local);
        if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) goto certify;
        if(!lis_opencl_mpi_vote(h.comm,norm>0 && isfinite(1.0/norm) &&
            lis_opencl_vec_scale(s,n,1.0/norm,v[0]))) goto done;
        memset(g,0,ld*sizeof(*g));g[0]=norm;used=0;
        for(j=0;j<m && iter<maxiter;++j) {
            double *col=hh+(size_t)j*ld;
            ok=lis_opencl_apply_diag(s,n,d,v[j],z[j]);
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
            if(iter==1) {
                const char *fail=getenv("LIS_OPENCL_TEST_MPI_FAIL_ITER");
                if(fail && !strcmp(fail,"2")) ok=0;
            }
#endif
            if(!lis_opencl_mpi_vote(h.comm,ok) ||
               !lis_opencl_mpi_spmv(s,&h,z[j],v[j+1])) goto done;
            for(k=0;k<=j;++k) {
                if(!lis_opencl_mpi_dot(s,h.comm,n,v[k],v[j+1],&t) ||
                   !lis_opencl_mpi_vote(h.comm,lis_opencl_vec_axpy(s,n,-t,v[k],v[j+1]))) goto done;
                col[k]=t;
            }
            ok=lis_opencl_vec_nrm2(s,n,v[j+1],&local);
            if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm)) goto done;
            col[j+1]=norm;
            if(norm>0 && !lis_opencl_mpi_vote(h.comm,isfinite(1.0/norm) &&
                lis_opencl_vec_scale(s,n,1.0/norm,v[j+1]))) goto done;
            for(k=0;k<j;++k) {
                aa=col[k];ff=col[k+1];
                col[k]=cs[k]*aa+sn[k]*ff;
                col[k+1]=-sn[k]*aa+cs[k]*ff;
            }
            rot=hypot(col[j],col[j+1]);
            if(!lis_opencl_mpi_vote(h.comm,isfinite(rot) && rot>0)) goto done;
            cs[j]=col[j]/rot;sn[j]=col[j+1]/rot;
            col[j]=rot;col[j+1]=0;
            g[j+1]=-sn[j]*g[j];g[j]*=cs[j];
            ++iter;used=j+1;
            if(!lis_opencl_mpi_vote(h.comm,isfinite(g[j+1]))) goto done;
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
        for(i=0;ok && i<used;++i) ok=lis_opencl_vec_axpy(s,n,g[i],z[i],dx);
        if(!lis_opencl_mpi_vote(h.comm,ok) ||
           !lis_opencl_mpi_spmv(s,&h,dx,v[0])) goto done;
        ok=lis_opencl_vec_xpay(s,n,-1,db,v[0]) &&
           lis_opencl_vec_nrm2(s,n,v[0],&local);
        if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm) || !isfinite(norm*bnrm)) goto done;
        if(norm*bnrm<=tol) goto certify;
    }
    goto done;
certify:
    ok=s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,candidate,0,NULL,NULL)==CL_SUCCESS;
    if(!lis_opencl_mpi_vote(h.comm,ok)) goto done;
    /* Independent CPU CSR residual with the same validated halo maps. */
    for(i=0;i<h.ns;++i) h.send[i]=candidate[h.si[i]];
    if(!lis_opencl_halo_exchange(&h)) goto done;
    for(i=0;i<h.nr;++i) candidate[h.ri[i]]=h.recv[i];
    local=0;
    for(i=0;i<n;++i) {
        double ax=0;
        if(!isfinite(candidate[i])) { ok=0;break; }
        for(j=A->ptr[i];j<A->ptr[i+1];++j) ax+=A->value[j]*candidate[A->index[j]];
        if(!isfinite(ax)) { ok=0;break; }
        local=hypot(local,solver->b->value[i]-ax);
    }
    if(!lis_opencl_mpi_norm(h.comm,ok,local,&norm) || !isfinite(norm*bnrm) || norm*bnrm>tol) goto done;

    memcpy(solver->x->value,candidate,bytes);
    *iterations=iter;*residual=norm*bnrm;accepted=1;
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: MPI resident %s certified rank=%d iterations=%d halo=%zu exports=%d imports=%d overlap=%zu\n",
            method==3?"FGMRES":"GMRES",(int)A->my_rank,iter,h.exchanges,h.ns,h.nr,h.overlapped);
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_halo_destroy(s,&h);
    if(dx) s->cl.clReleaseMemObject(dx);
    if(db) s->cl.clReleaseMemObject(db);
    if(d) s->cl.clReleaseMemObject(d);
    for(i=0;i<=LIMIT;++i) if(v[i]) s->cl.clReleaseMemObject(v[i]);
    for(i=0;i<LIMIT;++i) if(z[i]) s->cl.clReleaseMemObject(z[i]);
    free(candidate);free(hh);free(g);free(cs);free(sn);
    return accepted;
}

#endif
