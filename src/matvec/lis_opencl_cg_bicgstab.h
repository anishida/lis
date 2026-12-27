/* Transactional resident CG and BiCGSTAB, including certification.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* A NULL diagonal denotes identity; otherwise use the exact reciprocal
 * diagonal already owned by LIS, including a deliberately reused precon.
 */
static inline int lis_opencl_apply_diag(lis_opencl_state *s, int n,
    cl_mem d, cl_mem r, cl_mem z)
{
    cl_int rows = n, err;
    size_t global = (size_t)n;
    if (s->block_ilu0.kernel) return lis_opencl_block_ilu0_device_apply(s,&s->block_ilu0,n,r,z);
    if (s->fsai.ready) return lis_opencl_fsai_apply(s,n,r,z);
    if (s->amg.ready) return lis_opencl_amg_apply(s,n,r,z);
    if (s->ilu.ready) return lis_opencl_ilu_apply(s,n,r,z);
    if (!d) return lis_opencl_vec_copy(s,n,r,z);
    if (!s->jacobi) {
        s->jacobi = s->cl.clCreateKernel(s->program,"lis_jacobi",&err);
        if (err != CL_SUCCESS || !s->jacobi) return 0;
    }
    return s->cl.clSetKernelArg(s->jacobi,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,1,sizeof(d),&d)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,2,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,3,sizeof(z),&z)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->jacobi,1,NULL,&global,
                                      NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Transactional PCG / right-preconditioned BiCGSTAB.
 * All vector recurrences reside on device; the CPU owns scalar control.
 * No host output is changed unless independent CSR certification succeeds.
 * Caller discards the state on a rejected attempt.
 */
static inline int lis_opencl_krylov_trial(lis_opencl_state *s, int bicgstab,
    int n, int nnz, const int *ptr, const int *idx, const double *val,
    const double *b, const double *r0, const double *diagonal, double *x,
    double bnrm, double tol, int maxiter, int *iterations, double *residual)
{
    lis_slow_guard slow={0.,0.,0};
    enum { X,R,P,Q,Z,SHADOW,H,T,NV };
    cl_mem v[NV] = {0}, d = NULL;
    double *candidate = NULL;
    double rho = 0, old = 1, pq, alpha = 1, beta, omega = 1;
    double norm, certified, ts, tt,deadline;
    size_t sizes[3], bytes;
    cl_int err;
    int profile_phase=-1;
    double profile_start=-1.0;
    int i,j,iter,ok=0, count=bicgstab ? NV : Z+1;
    const char *fusion=getenv("LIS_OPENCL_CG_FUSED");
    const char *jacobi_fusion=getenv("LIS_OPENCL_CG_FUSED_JACOBI");
    const char *spmv_fusion=getenv("LIS_OPENCL_CG_FUSED_SPMV");
    const char *fast_nrm2=getenv("LIS_OPENCL_CG_FAST_NRM2");
    const char *spmv_tune=getenv("LIS_OPENCL_CG_SPMV_TUNE");
    const char *bicg_fusion=getenv("LIS_OPENCL_BICGSTAB_FUSED_RHO");
    const char *bicg_spmv=getenv("LIS_OPENCL_BICGSTAB_FUSED_SPMV");
    const char *bicg_jacobi=getenv("LIS_OPENCL_BICGSTAB_FUSED_JACOBI");
    int bicg_fused=0,bicg_spmv_fused=0,bicg_jacobi_fused=0;
    size_t bicg_jacobi_start=0;
    size_t bicg_spmv_start=0;
    size_t bicg_fused_reads=0;
    int tune=0,tuned_mode=-1,previous_policy=-1;
    int fused=0,fused_jacobi=0,fused_spmv=0,scaled_nrm2=0;
    size_t scaled_start=0;
    size_t fused_reads=0,fused_jacobi_calls=0,fused_spmv_calls=0;
    if (!s || s->disabled || s->fsai.ready || s->block_ilu0.kernel || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || !ptr || !idx || !val || !b || !r0 || !x ||
        !iterations || !residual || !isfinite(bnrm) || bnrm<=0 ||
        !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0 ||
                          (!bicgstab && diagonal[i]<0)))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_TRIAL_MAX_SECONDS"),lis_opencl_spmv_tune_now());
    if(deadline<0 || !lis_opencl_state_init(s)) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_BUFFERS);
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    bytes=(size_t)n*sizeof(cl_double);
    candidate=malloc(bytes);
    if (!candidate) goto done;
    s->amg.sa_scale=bnrm;
    if(spmv_tune || !lis_opencl_sa_serves(s,n)) {
        for (i=0;i<3;++i)
            if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
        if (!lis_opencl_upload_matrix(s,0,ptr) ||
            !lis_opencl_upload_matrix(s,1,idx) ||
            !lis_opencl_upload_matrix(s,2,val)) goto done;
    }
    for (i=0;i<count;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
    }
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,x,0,NULL,NULL)!=CL_SUCCESS ||
        s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    if (bicgstab && !lis_opencl_vec_copy(s,n,v[R],v[SHADOW])) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_PREPARE);
    fused=!bicgstab && !s->ilu.ready && !s->amg.ready && fusion && !strcmp(fusion,"1");
    fused_jacobi=fused && d && jacobi_fusion && !strcmp(jacobi_fusion,"1");
    scaled_nrm2=fused && fast_nrm2 && !strcmp(fast_nrm2,"1");
    scaled_start=s->dot_norm_scaled_calls;
    bicg_fused=bicgstab && bicg_fusion && !strcmp(bicg_fusion,"1");
    fused_spmv=!bicgstab && lis_opencl_spmv_allows_fusion(s,n) &&
               spmv_fusion && !strcmp(spmv_fusion,"1");
    bicg_spmv_fused=bicgstab && lis_opencl_spmv_allows_fusion(s,n) &&
                    bicg_spmv && !strcmp(bicg_spmv,"1");
    bicg_spmv_start=s->bicg_spmv_dots_calls;
    bicg_jacobi_fused=bicgstab && d && !s->ilu.ready && !s->amg.ready &&
                      bicg_jacobi && !strcmp(bicg_jacobi,"1");
    bicg_jacobi_start=s->bicg_jacobi_calls;
    tune=!bicgstab && s->spmv_policy==2 && maxiter>=32 &&
         spmv_tune && !strcmp(spmv_tune,"1");

    /* Resolve optional capabilities and scratch before the recurrence. A
     * failed preparation is not a failed GPU solve. After an enqueue, the
     * transactional failure path still discards the entire candidate. */
    if(scaled_nrm2 && !lis_opencl_optional_prepare(s,&s->dot_norm_scaled,"lis_dot_norm_scaled",
            &s->dot_norm_scaled_local,128,4,n,1)) scaled_nrm2=0;
    if(fused && !scaled_nrm2 && !lis_opencl_optional_prepare(s,&s->dot_norm,"lis_dot_norm",
            &s->dot_norm_local,128,2,n,1)) fused=fused_jacobi=0;
    if(bicg_fused && !lis_opencl_optional_prepare(s,&s->dot_norm_scaled,"lis_dot_norm_scaled",
            &s->dot_norm_scaled_local,128,4,n,1)) bicg_fused=0;
    if((fused_jacobi || bicg_jacobi_fused) &&
       !lis_opencl_optional_prepare(s,&s->cg_pair_jacobi,"lis_cg_pair_jacobi",NULL,0,0,n,0))
        fused_jacobi=bicg_jacobi_fused=0;
    if(bicg_jacobi_fused && !lis_opencl_optional_prepare(s,&s->bicg_direction_jacobi,
            "lis_bicg_direction_jacobi",NULL,0,0,n,0)) bicg_jacobi_fused=0;
    if(fused_spmv && !lis_opencl_optional_prepare(s,&s->cg_spmv_dot,"lis_cg_spmv_dot",
            &s->cg_spmv_dot_local,128,1,n,1)) fused_spmv=0;
    if(bicg_spmv_fused && !lis_opencl_optional_prepare(s,&s->bicg_spmv_dots,"lis_bicg_spmv_dots",
            &s->bicg_spmv_dots_local,128,2,n,1)) bicg_spmv_fused=0;

    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_ITERATIONS);
    s->slow_iter=0;
    for (iter=1;iter<=maxiter;++iter) {
        if(lis_opencl_trial_expired(deadline)) goto done;
        if (!bicgstab) {
            if ((!fused || iter==1) &&
                (!lis_opencl_apply_diag(s,n,d,v[R],v[Z]) ||
                 !lis_opencl_vec_dot(s,n,v[R],v[Z],&rho))) goto done;
            if (!isfinite(rho) || rho<=0) goto done;
            if (iter==1) {
                if (!lis_opencl_vec_copy(s,n,v[Z],v[P])) goto done;
            } else {
                beta=rho/old;
                if (!lis_opencl_vec_xpay(s,n,beta,v[Z],v[P])) goto done;
            }
            if(tune && iter==1) {
                previous_policy=s->spmv_policy;
                {
                    double started=lis_opencl_profile_now(&s->profile);
                    int tuned=lis_opencl_cg_spmv_tune(s,n,v[P],v[Q],
                        spmv_fusion && !strcmp(spmv_fusion,"1"),&tuned_mode);
                    lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_TUNE,started);
                    if(!tuned) goto done;
                }
                s->spmv_policy=tuned_mode==1?1:tuned_mode==3?3:0;
                fused_spmv=tuned_mode==2;
            }
            if (fused_spmv) {
                if (!lis_opencl_cg_spmv_dot(s,n,v[P],v[Q],&pq)) {
                    if(!lis_opencl_optional_fallback(s,"CG SpMV/DOT")) goto done;
                    fused_spmv=0;s->tune_cached=0;
                } else ++fused_spmv_calls;
            }
            if (!fused_spmv && (!lis_opencl_spmv_device(s,n,v[P],v[Q]) ||
                       !lis_opencl_vec_dot(s,n,v[P],v[Q],&pq))) goto done;
            if (!isfinite(pq) || pq<=0) goto done;
            alpha=rho/pq;
            if (fused_jacobi && iter<maxiter) {
                if (!lis_opencl_cg_pair_jacobi(s,n,alpha,v[P],v[Q],v[X],v[R],d,v[Z])) {
                    if(!lis_opencl_optional_fallback(s,"CG Jacobi")) goto done;
                    fused_jacobi=0;
                } else ++fused_jacobi_calls;
            }
            if ((!fused_jacobi || iter==maxiter) &&
                !lis_opencl_vec_pair(s,n,alpha,v[P],v[Q],v[X],v[R])) goto done;
        } else {
            if ((!bicg_fused || iter==1) &&
                !lis_opencl_vec_dot(s,n,v[SHADOW],v[R],&rho)) goto done;
            if (!isfinite(rho) || rho==0) goto done;
            if (bicg_jacobi_fused) {
                beta=iter==1?0:(rho/old)*(alpha/omega);
                if (!lis_opencl_bicg_direction_jacobi(s,n,iter==1,beta,omega,
                        v[R],v[Q],v[P],d,v[Z])) {
                    if(!lis_opencl_optional_fallback(s,"BiCGSTAB direction/Jacobi")) goto done;
                    bicg_jacobi_fused=0;
                }
            }
            if (!bicg_jacobi_fused) {
                if (iter==1) {
                    if (!lis_opencl_vec_copy(s,n,v[R],v[P])) goto done;
                } else {
                    beta=(rho/old)*(alpha/omega);
                    if (!lis_opencl_bicg_direction(s,n,beta,omega,v[R],v[Q],v[P])) goto done;
                }
                if (!lis_opencl_apply_diag(s,n,d,v[P],v[Z])) goto done;
            }
            if (bicg_spmv_fused && !lis_opencl_bicg_spmv_dots(s,n,0,v[Z],v[SHADOW],v[Q],&pq,&tt)) {
                if(!lis_opencl_optional_fallback(s,"BiCGSTAB alpha SpMV/DOT")) goto done;
                bicg_spmv_fused=0;
            }
            if (!bicg_spmv_fused && (!lis_opencl_spmv_device(s,n,v[Z],v[Q]) ||
                       !lis_opencl_vec_dot(s,n,v[SHADOW],v[Q],&pq))) goto done;
            if (!isfinite(pq) || pq==0) goto done;
            alpha=rho/pq;
            if (bicg_jacobi_fused) {
                /* Reuse the CG update: H=D*(R-alpha*Q). The norm still
                 * decides whether the omega step is needed. */
                if (!lis_opencl_cg_pair_jacobi(s,n,alpha,v[Z],v[Q],v[X],v[R],d,v[H])) {
                    if(!lis_opencl_optional_fallback(s,"BiCGSTAB alpha/Jacobi")) goto done;
                    bicg_jacobi_fused=0;
                } else ++s->bicg_jacobi_calls;
            }
            if (!bicg_jacobi_fused && !lis_opencl_vec_pair(s,n,alpha,v[Z],v[Q],v[X],v[R])) goto done;
            if (!lis_opencl_vec_nrm2(s,n,v[R],&norm) ||
                !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
            if (norm*bnrm<=tol) goto certify;
            if (!bicg_jacobi_fused && !lis_opencl_apply_diag(s,n,d,v[R],v[H])) goto done;
            if (bicg_spmv_fused && !lis_opencl_bicg_spmv_dots(s,n,1,v[H],v[R],v[T],&ts,&tt)) {
                if(!lis_opencl_optional_fallback(s,"BiCGSTAB omega SpMV/DOT")) goto done;
                bicg_spmv_fused=0;
            }
            if (!bicg_spmv_fused && (!lis_opencl_spmv_device(s,n,v[H],v[T]) ||
                       !lis_opencl_vec_dot_pair(s,n,v[T],v[R],v[T],&ts,&tt))) goto done;
            if (!isfinite(ts) || !isfinite(tt) || ts==0 || tt<=0) goto done;
            omega=ts/tt;
            if (omega==0 || !lis_opencl_vec_pair(s,n,omega,v[H],v[T],v[X],v[R])) goto done;
        }
        if (bicg_fused && iter<maxiter) {
            /* Preserve this iteration's rho for beta; compute the next rho
             * together with the norm of the updated residual. Convergence
             * must be checked before interpreting the next rho as a breakdown.
             * The intermediate (alpha-step) convergence test stays unchanged. */
            old=rho;
            if (!lis_opencl_vec_dot_norm_scaled(s,n,v[R],v[SHADOW],&rho,&norm)) {
                if(!lis_opencl_optional_fallback(s,"BiCGSTAB RHO/NRM2")) goto done;
                bicg_fused=0;
            } else {
                if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
                ++bicg_fused_reads;
                if (norm*bnrm<=tol) goto certify;
                continue;
            }
        }
        if (fused && iter<maxiter) {
            /* Compute rho for the next iteration alongside the current
             * residual norm. Convergence is checked before testing rho:
             * an exactly zero residual is a valid converged solution. */
            old=rho;
            if (!fused_jacobi && !lis_opencl_apply_diag(s,n,d,v[R],v[Z])) goto done;
            if (!(scaled_nrm2?lis_opencl_vec_dot_norm_scaled(s,n,v[R],v[Z],&rho,&norm):
                              lis_opencl_vec_dot_norm(s,n,v[R],v[Z],&rho,&norm))) {
                if(!lis_opencl_optional_fallback(s,"CG DOT/NRM2")) goto done;
                fused=fused_jacobi=scaled_nrm2=0;
            } else {
                if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
                ++fused_reads;
                if (norm*bnrm<=tol) goto certify;
                continue;
            }
        }
        if (!lis_opencl_vec_nrm2(s,n,v[R],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        if (!bicgstab && lis_slow_check(&slow,iter,norm*bnrm,tol,s->slow_limit)) {
            s->slow_iter=iter;
            *iterations=iter;*residual=norm*bnrm;
            goto done;
        }
        old=rho;
    }
    goto done;

certify:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_READBACK);
    if (lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1) goto done;
    if (s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,
                                  candidate,0,NULL,NULL)!=CL_SUCCESS) goto done;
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
    *iterations=iter;
    *residual=certified;
    if((bicg_jacobi_fused || s->bicg_jacobi_calls!=bicg_jacobi_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: BiCGSTAB fused Jacobi launches=%zu\n",s->bicg_jacobi_calls-bicg_jacobi_start);
    if((bicg_spmv_fused || s->bicg_spmv_dots_calls!=bicg_spmv_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: BiCGSTAB fused SpMV/DOT launches=%zu\n",s->bicg_spmv_dots_calls-bicg_spmv_start);
    if((bicg_fused || bicg_fused_reads) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: BiCGSTAB fused RHO/NRM2 reads=%zu\n",bicg_fused_reads);
    if((fused || fused_reads) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG fused DOT/NRM2 reads=%zu\n",fused_reads);
    if((scaled_nrm2 || s->dot_norm_scaled_calls!=scaled_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG scaled NRM2 reads=%zu\n",s->dot_norm_scaled_calls-scaled_start);
    if((fused_jacobi || fused_jacobi_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG fused Jacobi launches=%zu\n",fused_jacobi_calls);
    if((fused_spmv || fused_spmv_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG fused SpMV/DOT launches=%zu\n",fused_spmv_calls);
    ok=1;
done:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_TRIAL_CLEANUP);
    if(previous_policy>=0) s->spmv_policy=previous_policy;
    if (s->queue) s->cl.clFinish(s->queue);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<NV;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    free(candidate);
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,-1);
    return ok;
}

static inline int lis_opencl_cg_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,double *x,double bnrm,double tol,int maxiter,
    int *iterations,double *residual)
{
    return lis_opencl_krylov_trial(s,0,n,nnz,ptr,idx,val,b,r0,NULL,x,
                                   bnrm,tol,maxiter,iterations,residual);
}
