/* Resident GMRES/FGMRES, orthogonalization and certification.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Two CGS passes. All projections in a pass see the same w; the
 * Hessenberg coefficients accumulate both passes. Separate basis buffers
 * avoid a packed-basis allocation. The opt-in device path retains both
 * coefficient batches until a single blocking read after both passes. */
enum { LIS_OPENCL_GMRES_LIMIT=128 };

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

/* Restarted right-preconditioned GMRES / FGMRES with a fixed identity or
 * Jacobi preconditioner. Arnoldi V and preconditioned Z stay on device.
 * CPU handles the small Hessenberg least-squares problem and control.
 * Limit restart to keep an experimental trial's allocations bounded.
 */
static inline int lis_opencl_gmres_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual)
{
    enum { LIMIT=LIS_OPENCL_GMRES_LIMIT };
    cl_mem v[LIMIT+1]={0}, z[LIMIT]={0}, dx=NULL, db=NULL, d=NULL;
    double *h=NULL,*g=NULL,*c=NULL,*sn=NULL,*candidate=NULL;
    size_t sizes[3],bytes,ld;
    int i,j,k,m,iter=0,used,ok=0;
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
        !ptr || !idx || !val || !b || !r0 || !x || !iterations || !residual ||
        !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    m=restart<maxiter?restart:maxiter;
    if (m>n) m=n;
    ld=(size_t)m+1;
    bytes=(size_t)n*sizeof(cl_double);
    h=malloc(ld*(size_t)m*sizeof(*h));
    g=malloc(ld*sizeof(*g));
    c=malloc((size_t)m*sizeof(*c));
    sn=malloc((size_t)m*sizeof(*sn));
    candidate=malloc(bytes);
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_TRIAL_MAX_SECONDS"),lis_opencl_spmv_tune_now());
    if (!h || !g || !c || !sn || !candidate || deadline<0 ||
        !lis_opencl_state_init(s)) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_BUFFERS);
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,x,&err);
    if (err!=CL_SUCCESS || !dx) goto done;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)b,&err);
    if (err!=CL_SUCCESS || !db) goto done;
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    for (i=0;i<=m;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
        if (i<m) {
            z[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if (err!=CL_SUCCESS || !z[i]) goto done;
        }
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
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
        if(have_norm) { ++reused_norm;++s->gmres_reused_norm_reads; }
        else if(!lis_opencl_vec_nrm2(s,n,v[0],&norm)) goto done;
        have_norm=0;
        if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        if (norm<=0 || !isfinite(1.0/norm) ||
            !lis_opencl_vec_scale(s,n,1.0/norm,v[0])) goto done;
        memset(g,0,ld*sizeof(*g));
        g[0]=norm;
        used=0;
        for (j=0;j<m && iter<maxiter;++j) {
            double *col=h+(size_t)j*ld;
            if(lis_opencl_trial_expired(deadline)) goto done;
            if (!lis_opencl_apply_diag(s,n,d,v[j],z[j]) ||
                !lis_opencl_spmv_device(s,n,z[j],v[j+1])) goto done;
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
        /* Recompute true residual on GPU after every restart. */
        if (!lis_opencl_spmv_device(s,n,dx,v[0]) ||
            !lis_opencl_vec_xpay(s,n,-1,db,v[0]) ||
            !lis_opencl_vec_nrm2(s,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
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
    memcpy(x,candidate,bytes);
    *iterations=iter; *residual=certified; ok=1;
    if(reuse_norm && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES reused restart norm reads=%zu\n",reused_norm);
    if((batched || s->gmres_update_launches!=update_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES batched solution update launches=%zu\n",s->gmres_update_launches-update_start);
    if((cgs2 || s->cgs2_reads!=cgs2_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES CGS2 coefficient reads=%zu\n",s->cgs2_reads-cgs2_start);
    if((fused || fused_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES fused AXPY/NRM2 reads=%zu\n",fused_calls);
done:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_TRIAL_CLEANUP);
    if (s->queue) s->cl.clFinish(s->queue);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (db) s->cl.clReleaseMemObject(db);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<=LIMIT;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    for (i=0;i<LIMIT;++i) if (z[i]) s->cl.clReleaseMemObject(z[i]);
    free(candidate); free(h); free(g); free(c); free(sn);
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,-1);
    return ok;
}
