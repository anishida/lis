/* Private FP64 adaptive preconditioner implementation.
 * Included once by lis_matvec_csr.c in the serial OpenCL section.
 * Keep the existing exclusive context/cache ownership in that translation
 * unit; do not compile this file independently until the context API is
 * separated from its static implementation. No public API is introduced.
 */

/* First v40 runtime policy: choose once, before the FGMRES recurrence.
 * Two immutable inputs (initial residual and deterministic signs)
 * are measured with three completed warm samples each. Check r-Az on
 * original CSR independently on CPU. No probe output becomes a solve
 * iterate and no timings/choices are persisted. */
/* Move complete ownership of a triangular schedule, not its buffers.
 * Both schedules belong to the same exclusive context and queue. */
static void lis_opencl_adaptive_ilu_swap(lis_opencl_ilu *a,lis_opencl_ilu *b)
{
    lis_opencl_ilu tmp=*a;*a=*b;*b=tmp;
}

static int lis_opencl_precon_auto_tns(lis_opencl_state *s,LIS_MATRIX A,
    const double *r,int budget,int guarded,double tol,int revalidate,LIS_PRECON isai_pc,int parilut,int *measured)
{
    enum {DEGREE=4};
    lis_opencl_ilu *p=&s->ilu;int n=A->n,i,j,k,mode,round,chosen=0,ok=1,expected=budget<64?budget:64;
    double *rhs=NULL,*z=NULL,quality[2][2]={{HUGE_VAL,HUGE_VAL},{HUGE_VAL,HUGE_VAL}},
        time[2]={0.,0.},samples[3],started,setup=-1.,end,norm,defect,ax,med;
    cl_mem in=NULL,out=NULL;cl_int err;
    lis_opencl_ilu alternate={0};
    int alternate_active=0,alternate_ready=0;
    double pilot_started=lis_opencl_spmv_tune_now();
    size_t bytes,applies=p->direct_applies,levels=p->direct_level_launches,
        batches=p->direct_batch_launches,batched=p->direct_batched_levels,coop=p->cooperative_launches;
    *measured=0;
    if(s->disabled)return 0;
    if(n<=0 || n>8192 || A->nnz<=0 || A->nnz>262144 || expected<8 ||
       !p->ready || p->n!=n || p->isai_enabled || p->tns_enabled || p->work ||
       p->cmd_policy || p->batch || p->tri[0].mode || p->tri[1].mode ||
       p->tri[0].levels>512 || p->tri[1].levels>512 || !r ||
       !A->ptr || !A->index || !A->value || A->ptr[0]!=0 || A->ptr[n]!=A->nnz){
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive precon skipped bounds; selected=exact\n");
        return 1;
    }
    for(i=0;i<n;++i)if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] ||
       A->ptr[i+1]>A->nnz || !isfinite(r[i]))return 0;
    for(j=0;j<A->nnz;++j)if(A->index[j]<0 || A->index[j]>=n || !isfinite(A->value[j]))return 0;
    bytes=(size_t)n*sizeof(double);
    rhs=malloc(bytes);z=malloc(bytes);
    if(!rhs || !z)goto done;
    in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY,bytes,NULL,&err);
    if(!in || err!=CL_SUCCESS)goto done;
    out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(!out || err!=CL_SUCCESS)goto done;
    /* Opt-in short-solve guard: a single exact apply can demonstrate
     * that another expensive candidate is not worth measuring. This
     * is a heuristic only, not a convergence or solution certificate. */
    if(guarded){
        norm=0.;
        for(i=0;i<n;++i)norm=hypot(norm,r[i]);
        if(!(norm>0.) || !isfinite(norm))goto done;
        if(s->cl.clEnqueueWriteBuffer(s->queue,in,CL_TRUE,0,bytes,r,0,NULL,NULL)!=CL_SUCCESS ||
           !lis_opencl_ilu_apply_direct(s,n,in,out) ||
           s->cl.clFinish(s->queue)!=CL_SUCCESS ||
           s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,bytes,z,0,NULL,NULL)!=CL_SUCCESS){ok=0;goto done;}
        defect=0.;
        for(i=0;i<n;++i){
            ax=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*z[A->index[j]];
            if(!isfinite(ax) || !isfinite(r[i]-ax)){ok=0;goto done;}
            defect=hypot(defect,r[i]-ax);
        }
        defect/=norm;
        if(!isfinite(defect)){ok=0;goto done;}
        if(lis_opencl_adaptive_short_guard(defect,tol)){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive precon short guard selected=exact defect=%.9g tol=%.9g\n",defect,tol);
            goto done;
        }
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive precon short guard continue defect=%.9g tol=%.9g\n",defect,tol);
    }
    started=lis_opencl_spmv_tune_now();
    if(parilut){
        /* The existing builder requires an empty ILU object. Save the
         * exact schedule without changing native host factors. */
        lis_opencl_adaptive_ilu_swap(p,&alternate);alternate_active=1;
        if(!lis_opencl_parilut_setup(s,n,A->nnz,A->ptr,A->index,A->value,1)){
            /* A failed builder may have enqueued numeric kernels.
             * Reject the entire resident trial, never publish its data. */
            ok=0;goto done;
        }
        lis_opencl_adaptive_ilu_swap(p,&alternate);alternate_active=0;
        alternate_ready=1;
        if(alternate.tri[0].levels>512 || alternate.tri[1].levels>512 ||
           alternate.cmd_policy || alternate.batch)goto done;
    }else if(isai_pc){
        /* ISAI builder may have attempted transfers; on any failed
         * preparation reject the trial rather than risk partial state. */
        if(!lis_native_isai_prepare_candidate(s,n,isai_pc->L->nnz,isai_pc->L->index,isai_pc->L->value,
            isai_pc->U->nnz,isai_pc->U->index,isai_pc->U->value,isai_pc->D->value)){ok=0;goto done;}
    }else if(!lis_opencl_tns_prepare_impl(s,DEGREE,0))goto done;
    end=lis_opencl_spmv_tune_now();setup=started>=0. && end>=started?end-started:-1.;
    if(setup<0. || !isfinite(setup))goto done;
    for(k=0;k<(revalidate?1:2);++k){
        norm=0.;
        for(i=0;i<n;++i){rhs[i]=k?((i%7)<3?-1.:1.):r[i];norm=hypot(norm,rhs[i]);}
        if(!(norm>0.) || !isfinite(norm))goto done;
        if(s->cl.clEnqueueWriteBuffer(s->queue,in,CL_TRUE,0,bytes,rhs,0,NULL,NULL)!=CL_SUCCESS){ok=0;goto done;}
        for(mode=0;mode<2;++mode){
            if(parilut){
                if(alternate_active!=mode){
                    lis_opencl_adaptive_ilu_swap(p,&alternate);alternate_active=mode;
                }
            }else if(isai_pc)p->isai_enabled=mode;else p->tns_enabled=mode;
            for(round=revalidate?0:-1;round<(revalidate?1:3);++round){
                started=lis_opencl_spmv_tune_now();
                if(!(mode && !parilut?(isai_pc?lis_native_isai_apply(s,n,in,out):lis_opencl_tns_apply(s,n,in,out)):
                    lis_opencl_ilu_apply_direct(s,n,in,out)) ||
                   s->cl.clFinish(s->queue)!=CL_SUCCESS){ok=0;goto done;}
                end=lis_opencl_spmv_tune_now();
                if(round>=0)samples[round]=started>=0. && end>started?end-started:-1.;
            }
            if(!revalidate){
                med=lis_opencl_spmv_tune_median(samples[0],samples[1],samples[2]);
                if(!isfinite(med) || med<=0.)goto done;
                time[mode]+=.5*med;
            }
            if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,bytes,z,0,NULL,NULL)!=CL_SUCCESS){ok=0;goto done;}
            defect=0.;
            for(i=0;i<n;++i){
                ax=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*z[A->index[j]];
                if(!isfinite(ax) || !isfinite(rhs[i]-ax)){defect=HUGE_VAL;break;}
                defect=hypot(defect,rhs[i]-ax);
            }
            quality[mode][k]=defect/norm;
            if(!isfinite(quality[mode][k]) && !mode){ok=0;goto done;}
        }
    }
    if(revalidate){
        chosen=lis_opencl_adaptive_tns_quality(quality[0][0],quality[1][0]);
        *measured=chosen;
        if(lis_opencl_verbose()){
            if(isai_pc || parilut)
                fprintf(stderr,"LIS OpenCL: adaptive alternative recheck operator=%s selected=%s exact_q0=%.9g alternative_q0=%.9g\n",
                    parilut?"parilut":"isai",chosen?"alternative":"exact",quality[0][0],quality[1][0]);
            else
                fprintf(stderr,"LIS OpenCL: adaptive precon fresh RHS selected=%s exact_q0=%.9g tns_q0=%.9g\n",
                    chosen?"tns":"exact",quality[0][0],quality[1][0]);
        }
        goto done;
    }
    chosen=lis_opencl_adaptive_tns_choice(time[0],time[1],setup,expected,quality[0],quality[1]);
    *measured=isfinite(quality[0][0]) && isfinite(quality[0][1]) &&
        isfinite(quality[1][0]) && isfinite(quality[1][1]);
    if(parilut && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive ParILUT selected=%s direct_s=%.9g parilut_s=%.9g setup_s=%.9g exact_q0=%.9g exact_q1=%.9g parilut_q0=%.9g parilut_q1=%.9g expected=%d\n",
            chosen?"parilut":"exact",time[0],time[1],setup,quality[0][0],quality[0][1],quality[1][0],quality[1][1],expected);
    else if(isai_pc && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive ISAI selected=%s direct_s=%.9g isai_s=%.9g setup_s=%.9g exact_q0=%.9g exact_q1=%.9g isai_q0=%.9g isai_q1=%.9g expected=%d\n",
            chosen?"isai":"exact",time[0],time[1],setup,quality[0][0],quality[0][1],quality[1][0],quality[1][1],expected);
    else if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive precon selected=%s degree=%d direct_s=%.9g tns_s=%.9g setup_s=%.9g exact_q0=%.9g exact_q1=%.9g tns_q0=%.9g tns_q1=%.9g expected=%d\n",
            chosen?"tns":"exact",DEGREE,time[0],time[1],setup,quality[0][0],quality[0][1],quality[1][0],quality[1][1],expected);
done:
    /* Pilot calls never enter actual solve statistics. Any driver failure
     * after an enqueue rejects the whole trial. Pre-enqueue preparation
     * rejection may keep the ordinary exact schedule. */
    if(parilut && alternate_active){
        lis_opencl_adaptive_ilu_swap(p,&alternate);alternate_active=0;
    }
    p->direct_applies=applies;p->direct_level_launches=levels;p->direct_batch_launches=batches;
    p->direct_batched_levels=batched;p->cooperative_launches=coop;
    p->tns_applies=p->tns_launches=0;
    p->isai_applies=p->isai_launches=0;
    if(in && s->cl.clReleaseMemObject(in)!=CL_SUCCESS)ok=0;
    if(out && s->cl.clReleaseMemObject(out)!=CL_SUCCESS)ok=0;
    if(parilut){
        /* Queue completion precedes disposal of either measured schedule.
         * On rejection preserve exact for normal state cleanup. */
        if(s->cl.clFinish(s->queue)!=CL_SUCCESS)ok=0;
        if(alternate_ready){
            alternate.direct_applies=alternate.direct_level_launches=0;
            alternate.direct_batch_launches=alternate.direct_batched_levels=alternate.cooperative_launches=0;
        }
        if(chosen && ok && alternate_ready){
            lis_opencl_adaptive_ilu_swap(p,&alternate);
        }
        lis_opencl_ilu_destroy_owned(s,&alternate);
    }else if(isai_pc){
        if(!chosen || !ok){if(!lis_opencl_adaptive_isai_drop(s))ok=0;}
        else p->isai_enabled=1;
    }else if(!chosen || !ok){if(!lis_opencl_tns_drop_candidate(s))ok=0;}
    else p->tns_enabled=1;
    free(rhs);free(z);
    end=lis_opencl_spmv_tune_now();
    if(lis_opencl_verbose() && isfinite(pilot_started) && pilot_started>=0. && isfinite(end) && end>=pilot_started)
        fprintf(stderr,"LIS OpenCL: adaptive precon pilot_s=%.9g status=%s\n",end-pilot_started,ok?"completed":"rejected");
    return ok;
}

/* Serialize exact input, including actual host factor coefficients and
 * the residual/RHS/initial iterate. Two passes bound allocation; no hash
 * collision or borrowed matrix storage. Device/loader/version ownership
 * is inherited from the exclusive idle context. */
/* A retained timing choice is specific to the execution policy too.
 * Serialize bounded raw option values in a fixed order, distinguishing
 * unset from empty. An oversized value disables retention, not the
 * ordinary certified pilot. The idle context separately owns device,
 * loader and program identity. No promise about external device load.
 * Keep this list in sync with adaptive FP64 dispatch and builders. */
static int lis_opencl_precon_execution_key(unsigned char *dst,size_t *used,size_t capacity)
{
    static const char *const names[]={
        "LIS_OPENCL","LIS_OPENCL_DEVICE","LIS_OPENCL_MIN_VERSION",
        "LIS_OPENCL_PRECISION","LIS_OPENCL_GMRES","LIS_OPENCL_ADAPTIVE",
        "LIS_OPENCL_SPMV","LIS_OPENCL_REDUCE","LIS_OPENCL_SELL_C","LIS_OPENCL_SELL_SIGMA",
        "LIS_OPENCL_SELL_MAX_MB","LIS_OPENCL_MFAMG_SPMV","LIS_OPENCL_MFAMG_STORAGE",
        "LIS_OPENCL_SELL_CACHE","LIS_OPENCL_SELL_TUNE_CACHE","LIS_OPENCL_TUNE_CACHE",
        "LIS_OPENCL_CG_SPMV_TUNE_MAX_SECONDS","LIS_OPENCL_GMRES_DEVICE_CGS2",
        "LIS_OPENCL_GMRES_FUSED_NORM","LIS_OPENCL_GMRES_CGS2",
        "LIS_OPENCL_GMRES_BATCH_UPDATE","LIS_OPENCL_GMRES_REUSE_NORM",
        "LIS_OPENCL_TRIAL_MAX_SECONDS","LIS_OPENCL_ILU_TUNE_MAX_SECONDS",
        "LIS_OPENCL_ILU_COOPERATIVE","LIS_OPENCL_ILU_BATCH_LEVELS",
        "LIS_OPENCL_COMMAND_BUFFER","LIS_OPENCL_ILU_NATIVE_ISAI",
        "LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","LIS_OPENCL_ILU_NATIVE_ISAI_LANES",
        "LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP","LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP",
        "LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT","LIS_OPENCL_ISAI_BUILD_THREADS",
        "LIS_OPENCL_ISAI_CACHE","LIS_OPENCL_ISAI_REFRESH","LIS_OPENCL_ISAI_REFRESH_AUTO",
        "LIS_OPENCL_ISAI_REFRESH_DEVICE","LIS_OPENCL_ISAI_REFRESH_MAX_PCT",
        "LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT","LIS_OPENCL_ISAI_REFRESH_MAX_AGE",
        "LIS_OPENCL_FSAI_CACHE","LIS_OPENCL_FSAI_REFRESH","LIS_OPENCL_FSAI_REFRESH_DRIFT_PCT",
        "LIS_OPENCL_FSAI_REFRESH_MAX_AGE","LIS_OPENCL_FSAI_BUILD_THREADS",
        "LIS_OPENCL_ISAI_LS","LIS_OPENCL_ISAI_LS_BUDGET_PCT",
        "LIS_OPENCL_ISAI_RESIDUAL_CORRECTION","LIS_OPENCL_TRIAL_MAXITER",
        "LIS_OPENCL_PRECON_AUTO","LIS_OPENCL_PROFILE","LIS_OPENCL_VERBOSE",
        "LIS_OPENCL_LOCAL_SIZE"
    };
    size_t i,n;
    for(i=0;i<sizeof(names)/sizeof(names[0]);++i){
        const char *v=getenv(names[i]);
        int len=-1;
        if(v){
            for(n=0;n<=256 && v[n];++n){}
            if(n>256)return 0;
            len=(int)n;
        }
        if(!lis_opencl_precon_key_append(dst,used,capacity,&len,sizeof(len)) ||
           (len>0 && !lis_opencl_precon_key_append(dst,used,capacity,v,(size_t)len)))return 0;
    }
    return 1;
}

static int lis_opencl_precon_key_fill(unsigned char *dst,size_t *used,size_t capacity,LIS_SOLVER solver,
    const double *r,int budget,int policy_tag,const lis_opencl_gmres_options *basis)
{
    LIS_MATRIX A=solver->A;LIS_PRECON pc=solver->precon;
    int n=A->n,k,i,counts[6]={A->n,A->nnz,budget,
        solver->options[LIS_OPTIONS_RESTART],solver->options[LIS_OPTIONS_CONV_COND],policy_tag};
    int revalidate=policy_tag==1;
    size_t ni,nd;
    *used=0;
    if(n<=0 || n>8192 || A->nnz<=0 || A->nnz>262144 ||
       !pc || !pc->L || !pc->U || !pc->D || !isfinite(solver->tol) ||
       !isfinite(solver->bnrm))return 0;
    ni=(size_t)n*sizeof(int);nd=(size_t)n*sizeof(double);
#define LIS_PRECON_KEY_ADD(p,b) do { if(!lis_opencl_precon_key_append(dst,used,capacity,(p),(b)))return 0; } while(0)
    LIS_PRECON_KEY_ADD(counts,sizeof(counts));
    /* Tag 43 measures complete solves. Tags 0..3 measure only
     * preconditioner actions and must not depend on basis allocation. */
    if(policy_tag==43 && !lis_opencl_gmres_basis_key(dst,used,capacity,basis))return 0;
    if(!lis_opencl_precon_execution_key(dst,used,capacity))return 0;
    LIS_PRECON_KEY_ADD(&solver->tol,sizeof(solver->tol));
    if(!revalidate){LIS_PRECON_KEY_ADD(&solver->bnrm,sizeof(solver->bnrm));}
    LIS_PRECON_KEY_ADD(A->ptr,ni+sizeof(int));
    LIS_PRECON_KEY_ADD(A->index,(size_t)A->nnz*sizeof(int));
    LIS_PRECON_KEY_ADD(A->value,(size_t)A->nnz*sizeof(double));
    LIS_PRECON_KEY_ADD(pc->D->value,nd);
    if(!revalidate){
        LIS_PRECON_KEY_ADD(r,nd);
        LIS_PRECON_KEY_ADD(solver->b->value,nd);
        LIS_PRECON_KEY_ADD(solver->x->value,nd);
    }
    for(k=0;k<2;++k){
        LIS_MATRIX_ILU f=k?pc->U:pc->L;
        LIS_PRECON_KEY_ADD(f->nnz,ni);
        for(i=0;i<n;++i){
            int m=f->nnz[i];
            if(m<0 || m>=n)return 0;
            LIS_PRECON_KEY_ADD(f->index[i],(size_t)m*sizeof(int));
            LIS_PRECON_KEY_ADD(f->value[i],(size_t)m*sizeof(double));
        }
    }
#undef LIS_PRECON_KEY_ADD
    return 1;
}

static int lis_opencl_precon_auto_cached(lis_opencl_state *s,LIS_SOLVER solver,
    const double *r,int budget,const char *policy)
{
    lis_opencl_precon_snapshot *p=&s->precon_choice;
    unsigned char *key=NULL;size_t bytes=0,actual=0;
    int measured=0,ok,revalidate=!strcmp(policy,"tns-revalidate");
    int isai=!strcmp(policy,"isai") || !strcmp(policy,"isai-cache");
    int parilut=!strcmp(policy,"parilut") || !strcmp(policy,"parilut-cache");
    int alt_cache=!strcmp(policy,"isai-cache") || !strcmp(policy,"parilut-cache");
    int tag=alt_cache?(isai?2:3):revalidate;
    int cache=revalidate || !strcmp(policy,"tns-cache") || alt_cache;
    const char *selected_name=isai?"isai":parilut?"parilut":"tns";
    /* First narrow policy excludes cooperative dispatch and only caches
     * complete full-pilot choices with exactly matching inputs. */
    if(cache && lis_opencl_cache_enabled(s) && !s->ilu.cooperative_enabled &&
       budget>=8 && lis_opencl_precon_key_fill(NULL,&bytes,LIS_OPENCL_PRECON_KEY_MAX,solver,r,budget,tag,NULL)){
        key=malloc(bytes);
        if(key && (!lis_opencl_precon_key_fill(key,&actual,bytes,solver,r,budget,tag,NULL) || actual!=bytes)){
            free(key);key=NULL;
        }
    }
    if(key && p->certified && p->ready && p->age>=0 && p->age<8 && p->bytes==bytes &&
       p->selected>=0 && p->selected<=1 && p->key && !memcmp(p->key,key,bytes)){
        int selected=p->selected;
        free(key);
        p->certified=0;
        /* A retained TNS decision for a changed RHS must pass the same
         * fresh action-quality gate. The sign probe was already passed
         * for this exact matrix/factors/device; no timings are reused. */
        if(selected && (revalidate || alt_cache)){
            ok=lis_opencl_precon_auto_tns(s,solver->A,r,budget,0,solver->tol,1,
                isai?solver->precon:NULL,parilut,&measured);
            if(!ok || !measured || !(isai?s->ilu.isai_enabled:parilut?s->ilu.parilut_enabled:s->ilu.tns_enabled)){
                lis_opencl_precon_snapshot_free(p);
                return ok;
            }
            ++p->age;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive precon cache hit selected=%s prior_iterations=%d\n",selected_name,p->iterations);
            return 1;
        }
        if(!selected || lis_opencl_tns_prepare_impl(s,4,0)){
            ++p->age;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive precon cache hit selected=%s prior_iterations=%d\n",selected?selected_name:"exact",p->iterations);
            return 1;
        }
        lis_opencl_precon_snapshot_free(p);
        return lis_opencl_tns_drop_candidate(s);
    }
    lis_opencl_precon_snapshot_free(p);
    if(key && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive precon cache miss\n");
    ok=lis_opencl_precon_auto_tns(s,solver->A,r,budget,!strcmp(policy,"tns-guarded"),solver->tol,0,isai?solver->precon:NULL,parilut,&measured);
    if(ok && key && measured){
        p->key=key;p->bytes=bytes;p->selected=isai?s->ilu.isai_enabled:parilut?s->ilu.parilut_enabled:s->ilu.tns_enabled;p->ready=1;
    }else free(key);
    return ok;
}

/* Conservative sufficient SPD condition for the first adaptive FSAI
 * experiment: exact symmetry and strictly positive diagonal dominance.
 * Validate the complete CSR before binary searches. */
static int lis_opencl_adaptive_fsai_eligible(LIS_MATRIX A,const double *d)
{
    int i,j,n=A->n;
    if(n<=0 || n>8192 || A->nnz<n || A->nnz>262144 || !d ||
       !A->ptr || !A->index || !A->value || A->ptr[0]!=0 || A->ptr[n]!=A->nnz)return 0;
    for(i=0;i<n;++i){
        double diag=0.,off=0.;
        if(A->ptr[i]<0 || A->ptr[i+1]<=A->ptr[i] || A->ptr[i+1]>A->nnz ||
           !isfinite(d[i]) || d[i]<=0.)return 0;
        for(j=A->ptr[i];j<A->ptr[i+1];++j){
            int k=A->index[j];double v=A->value[j];
            if(k<0 || k>=n || (j>A->ptr[i] && k<=A->index[j-1]) || !isfinite(v))return 0;
            if(k==i)diag=v;else off+=fabs(v);
        }
        if(!isfinite(off) || !(diag>off))return 0;
    }
    for(i=0;i<n;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
        if(A->value[j]!=lis_opencl_fsai_entry(A->ptr,A->index,A->value,A->index[j],i))return 0;
    return 1;
}

/* Distinct policy namespace; reuse the bounded exact-key allocator.
 * Include the actual Jacobi diagonal, original matrix and complete
 * solve input. No approximate RHS equivalence or borrowed pointers. */
static int lis_opencl_adaptive_fsai_key(unsigned char *dst,size_t *used,size_t capacity,LIS_SOLVER solver,
    const double *r,const double *d,int budget,const lis_opencl_gmres_options *basis)
{
    LIS_MATRIX A=solver->A;
    int n=A->n,counts[6]={n,A->nnz,budget,
        solver->options[LIS_OPTIONS_RESTART],solver->options[LIS_OPTIONS_CONV_COND],42};
    size_t nd=(size_t)n*sizeof(double);
    *used=0;
    if(n<=0 || n>8192 || A->nnz<n || A->nnz>262144 ||
       !isfinite(solver->tol) || !isfinite(solver->bnrm))return 0;
#define LIS_FSAI_KEY_ADD(p,b) do { if(!lis_opencl_precon_key_append(dst,used,capacity,(p),(b)))return 0; } while(0)
    LIS_FSAI_KEY_ADD(counts,sizeof(counts));
    /* Retains a full-solve timing decision, not a factor. */
    if(!lis_opencl_gmres_basis_key(dst,used,capacity,basis))return 0;
    if(!lis_opencl_precon_execution_key(dst,used,capacity))return 0;
    LIS_FSAI_KEY_ADD(&solver->tol,sizeof(solver->tol));
    LIS_FSAI_KEY_ADD(&solver->bnrm,sizeof(solver->bnrm));
    LIS_FSAI_KEY_ADD(A->ptr,((size_t)n+1)*sizeof(int));
    LIS_FSAI_KEY_ADD(A->index,(size_t)A->nnz*sizeof(int));
    LIS_FSAI_KEY_ADD(A->value,(size_t)A->nnz*sizeof(double));
    LIS_FSAI_KEY_ADD(d,nd);
    LIS_FSAI_KEY_ADD(r,nd);
    LIS_FSAI_KEY_ADD(solver->b->value,nd);
    LIS_FSAI_KEY_ADD(solver->x->value,nd);
#undef LIS_FSAI_KEY_ADD
    return 1;
}

/* Return code distinct from a fully measured/selected adaptive trial. */
#define LIS_OPENCL_ADAPTIVE_RECOVERED 2

/* Fault injection is absent from ordinary builds. These hooks exercise
 * rejection/cleanup paths; they do not simulate driver hangs. */
#ifdef LIS_OPENCL_TEST_ADAPTIVE_FAULTS
static int lis_opencl_adaptive_fault(const char *phase,int mode)
{
    const char *request=getenv("LIS_OPENCL_TEST_ADAPTIVE_FAULT");
    char point[32];
    if(!request)return 0;
    snprintf(point,sizeof(point),"%s-%d",phase,mode);
    if(strcmp(request,point))return 0;
    fprintf(stderr,"LIS OpenCL: adaptive test fault point=%s\n",point);
    return 1;
}
#else
#define lis_opencl_adaptive_fault(phase,mode) 0
#endif

/* The synchronized first baseline is private and immutable throughout
 * subsequent trials. A failure invalidates the device and all decisions.
 * Recheck the original CSR immediately before copying a result to x. */
static int lis_opencl_adaptive_recover_baseline(lis_opencl_state *s,LIS_SOLVER solver,
    const double *base,int iterations,double *residual)
{
    LIS_MATRIX A=solver->A;
    double rn=0.,ax;int i,j,k;
    s->disabled=1;s->cache_allowed=0;
    lis_opencl_precon_snapshot_free(&s->precon_choice);
    if(!base || iterations<=0 || !A || A->n<=0 || A->nnz<A->n ||
       !A->ptr || !A->index || !A->value || A->ptr[0]!=0 || A->ptr[A->n]!=A->nnz ||
       !solver->b || !solver->b->value || !solver->x || !solver->x->value ||
       !isfinite(solver->bnrm) || solver->bnrm<=0. ||
       !isfinite(solver->tol) || solver->tol<0.)return 0;
    for(i=0;i<A->n;++i){
        if(!isfinite(base[i]) || !isfinite(solver->b->value[i]) ||
           A->ptr[i]<0 || A->ptr[i+1]<A->ptr[i] || A->ptr[i+1]>A->nnz)return 0;
        ax=0.;
        for(j=A->ptr[i];j<A->ptr[i+1];++j){
            k=A->index[j];if(k<0 || k>=A->n || !isfinite(A->value[j]))return 0;
            ax+=A->value[j]*base[k];
        }
        if(!isfinite(ax))return 0;
        rn=hypot(rn,solver->b->value[i]-ax);
    }
    rn*=solver->bnrm;
    if(!isfinite(rn) || rn>solver->tol)return 0;
    memcpy(solver->x->value,base,(size_t)A->n*sizeof(double));
    *residual=rn;
    return LIS_OPENCL_ADAPTIVE_RECOVERED;
}

/* Compare fully certified private solves, not application timings.
 * Bracket the FSAI trial by two Jacobi trials on the same context.
 * Use the faster baseline (conservative against warm-up bias).
 * Only a complete pilot can retain a timing decision. A later rejection
 * can retain the independently recertified first baseline. This experiment does
 * not claim to save time on the first solve. */
static int lis_opencl_adaptive_fsai_trial(lis_opencl_state *s,LIS_SOLVER solver,
    const double *r,const double *d,int budget,int retain,int *iterations,double *residual,const lis_opencl_gmres_options *basis)
{
    LIS_MATRIX A=solver->A;
    int n=A->n,limit=budget<64?budget:64,mode,its[3]={0,0,0},ok=0,chosen=0,baseline_ok=0;
    double *base=NULL,*last_base=NULL,*candidate=NULL,*initial=solver->x->value,*out;
    double times[3]={0.,0.,0.},res[3]={0.,0.,0.},start,end;
    size_t bytes,applies=0,keybytes=0,actual=0;
    unsigned char *key=NULL;
    lis_opencl_precon_snapshot *p=&s->precon_choice;
    if(s->disabled || limit<1 || !lis_opencl_adaptive_fsai_eligible(A,d)){
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive FSAI ineligible; using CPU\n");
        return 0;
    }
    bytes=(size_t)n*sizeof(double);
    base=malloc(bytes);last_base=malloc(bytes);candidate=malloc(bytes);
    if(!base || !last_base || !candidate)goto done;
    s->cache_allowed=retain;
    if(!lis_opencl_state_init(s))goto done;
    if(retain && lis_opencl_cache_enabled(s) &&
       lis_opencl_adaptive_fsai_key(NULL,&keybytes,LIS_OPENCL_PRECON_KEY_MAX,solver,r,d,budget,basis)){
        key=malloc(keybytes);
        if(key && (!lis_opencl_adaptive_fsai_key(key,&actual,keybytes,solver,r,d,budget,basis) || actual!=keybytes)){
            free(key);key=NULL;
        }
    }
    if(key && p->certified && p->ready && p->age>=0 && p->age<8 && p->bytes==keybytes &&
       p->key && !memcmp(key,p->key,keybytes)){
        chosen=p->selected;
        p->certified=0;
        memcpy(base,initial,bytes);
        start=lis_opencl_spmv_tune_now();
        if(chosen && !lis_opencl_fsai_setup(s,n,A->nnz,A->ptr,A->index,A->value,3))goto done;
        if(lis_opencl_adaptive_fault("cache",0))goto done;
        if(!lis_opencl_gmres_trial_with_policy(s,n,A->nnz,A->ptr,A->index,A->value,
                solver->b->value,r,chosen?NULL:d,base,solver->bnrm,solver->tol,limit,
                solver->options[LIS_OPTIONS_RESTART],&its[0],&res[0],basis) ||
           s->cl.clFinish(s->queue)!=CL_SUCCESS)goto done;
        end=lis_opencl_spmv_tune_now();
        if(s->disabled || !isfinite(start) || start<0. || !isfinite(end) || end<=start ||
           its[0]<=0 || !isfinite(res[0]) || res[0]>solver->tol ||
           (chosen && s->fsai.applies!=(size_t)its[0]))goto done;
        if(chosen)lis_opencl_fsai_destroy(s);
        if(s->disabled)goto done;
        memcpy(initial,base,bytes);
        *iterations=its[0];*residual=res[0];ok=1;
        ++p->age;p->certified=1;p->iterations=its[0];
        if(lis_opencl_verbose())fprintf(stderr,
            "LIS OpenCL: adaptive FSAI cache hit selected=%s age=%d iterations=%d total_s=%.9g\n",
            chosen?"fsai":"jacobi",p->age,its[0],end-start);
        goto done;
    }
    lis_opencl_precon_snapshot_free(p);
    if(key && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive FSAI cache miss\n");
    for(mode=0;mode<3;++mode){
        out=mode==1?candidate:mode==2?last_base:base;
        memcpy(out,initial,bytes);
        start=lis_opencl_spmv_tune_now();
        if(lis_opencl_adaptive_fault("setup",mode) ||
           (mode==1 && !lis_opencl_fsai_setup(s,n,A->nnz,A->ptr,A->index,A->value,3)))goto done;
        if(lis_opencl_adaptive_fault("solve",mode))goto done;
        if(!lis_opencl_gmres_trial_with_policy(s,n,A->nnz,A->ptr,A->index,A->value,
                solver->b->value,r,mode==1?NULL:d,out,solver->bnrm,solver->tol,limit,
                solver->options[LIS_OPTIONS_RESTART],&its[mode],&res[mode],basis) ||
           s->cl.clFinish(s->queue)!=CL_SUCCESS)goto done;
        end=lis_opencl_spmv_tune_now();
        if(lis_opencl_adaptive_fault("result",mode))res[mode]=NAN;
        if(s->disabled || its[mode]<=0 || !isfinite(res[mode]) || res[mode]>solver->tol)goto done;
        if(mode==0){
            baseline_ok=1;
            if(lis_opencl_adaptive_fault("corrupt",0)){base[0]=NAN;goto done;}
        }
        if(!isfinite(start) || start<0. || !isfinite(end) || end<=start)goto done;
        times[mode]=end-start;
        if(mode==1){
            applies=s->fsai.applies;
            if(applies!=(size_t)its[mode])goto done;
            lis_opencl_fsai_destroy(s);
            if(s->disabled)goto done;
        }
    }
    chosen=times[1]<.9*fmin(times[0],times[2]);
    memcpy(initial,chosen?candidate:last_base,bytes);
    *iterations=its[chosen?1:2];*residual=res[chosen?1:2];ok=1;
    if(key){
        p->key=key;key=NULL;p->bytes=keybytes;p->selected=chosen;
        p->ready=p->certified=1;p->iterations=*iterations;
    }
    if(lis_opencl_verbose())fprintf(stderr,
        "LIS OpenCL: adaptive FSAI selected=%s jacobi_first_s=%.9g fsai_total_s=%.9g jacobi_last_s=%.9g jacobi_first_iter=%d fsai_iter=%d jacobi_last_iter=%d fsai_applications=%zu selected_iter=%d\n",
        chosen?"fsai":"jacobi",times[0],times[1],times[2],its[0],its[1],its[2],applies,*iterations);
done:
    if(!ok && baseline_ok){
        ok=lis_opencl_adaptive_recover_baseline(s,solver,base,its[0],residual);
        if(ok)*iterations=its[0];
    }
    if(!ok)lis_opencl_precon_snapshot_free(p);
    free(key);free(base);free(last_base);free(candidate);
    return ok;
}

/* Expensive, explicit full-solve oracle for the ILUT family.
 * Each candidate owns only one device schedule, with separate immutable
 * starting data and private results. All five trials must certify for
 * a timing decision; later failure can retain the recertified first
 * exact baseline. Optional retention stores only
 * the exact-input winning mode, never the factors or solution.
 * The measured setup includes native factor upload but not the common
 * host ILUT construction or context initialization. */
static int lis_opencl_adaptive_multi_trial(lis_opencl_state *s,LIS_SOLVER solver,
    const double *r,int budget,int retain,int *iterations,double *residual,const lis_opencl_gmres_options *basis)
{
    static const char *const names[]={"exact-first","tns","isai","parilut","exact-last"};
    LIS_MATRIX A=solver->A;LIS_PRECON pc=solver->precon;
    int n=A->n,i,k,mode,limit=budget<64?budget:64,chosen=4,ok=0,its[5]={0};
    int hit=0,first=0,last=4,baseline_ok=0;
    lis_opencl_precon_snapshot *p=&s->precon_choice;
    unsigned char *key=NULL;size_t keybytes=0,actual=0;
    double elapsed[5]={0.},res[5]={0.},started,end,best;
    double *outputs=NULL,*out;size_t bytes,applies;
    uint64_t entries=0;
    if(s->disabled || n<=0 || n>8192 || A->nnz<n || A->nnz>262144 ||
       s->ilu.ready || !A->ptr || !A->index || !A->value || A->ptr[0]!=0 ||
       A->ptr[n]!=A->nnz || !pc->L->nnz || !pc->U->nnz)return 0;
    for(i=0;i<n;++i){
        if(A->ptr[i]<0 || A->ptr[i+1]<=A->ptr[i] || A->ptr[i+1]>A->nnz ||
           A->ptr[i+1]-A->ptr[i]>33 || pc->L->nnz[i]<0 || pc->U->nnz[i]<0)return 0;
        entries+=(uint64_t)pc->L->nnz[i]+(uint64_t)pc->U->nnz[i];
        if(entries>262144)return 0;
        for(k=A->ptr[i];k<A->ptr[i+1];++k)
            if(A->index[k]<0 || A->index[k]>=n || !isfinite(A->value[k]) ||
               (k>A->ptr[i] && A->index[k]<=A->index[k-1]))return 0;
    }
    bytes=(size_t)n*sizeof(double);
    s->cache_allowed=retain;
    if(!lis_opencl_state_init(s) || limit<8)goto done;
    if(retain && lis_opencl_cache_enabled(s) &&
       lis_opencl_precon_key_fill(NULL,&keybytes,LIS_OPENCL_PRECON_KEY_MAX,solver,r,budget,43,basis)){
        key=malloc(keybytes);
        if(key && (!lis_opencl_precon_key_fill(key,&actual,keybytes,solver,r,budget,43,basis) || actual!=keybytes)){
            free(key);key=NULL;
        }
    }
    if(key && p->certified && p->ready && p->age>=0 && p->age<8 && p->bytes==keybytes &&
       p->selected>=1 && p->selected<=4 && p->key && !memcmp(p->key,key,keybytes)){
        hit=1;chosen=first=last=p->selected;p->certified=0;
    }else{
        lis_opencl_precon_snapshot_free(p);
        if(key && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive multi cache miss\n");
    }
    outputs=malloc(5*bytes);
    if(!outputs)goto done;
    for(mode=first;mode<=last;++mode){
        out=outputs+(size_t)mode*n;
        memcpy(out,solver->x->value,bytes);
        started=lis_opencl_spmv_tune_now();
        if(!hit && lis_opencl_adaptive_fault("setup",mode))goto done;
        if(mode==3){
            if(!lis_opencl_parilut_setup(s,n,A->nnz,A->ptr,A->index,A->value,1))goto done;
        }else{
            if(!lis_opencl_ilu_setup(s,n,pc->L->nnz,pc->L->index,pc->L->value,
                pc->U->nnz,pc->U->index,pc->U->value,pc->D->value,NULL,NULL,NULL,NULL))goto done;
            if(mode==1 && !lis_opencl_tns_prepare_impl(s,4,0))goto done;
            if(mode==2 && !lis_native_isai_prepare_candidate(s,n,pc->L->nnz,pc->L->index,pc->L->value,
                pc->U->nnz,pc->U->index,pc->U->value,pc->D->value))goto done;
        }
        if(!s->ilu.ready || s->ilu.cmd_policy || s->ilu.batch || s->ilu.cooperative_enabled ||
           s->ilu.tri[0].levels>512 || s->ilu.tri[1].levels>512 ||
           !!s->ilu.tns_enabled!=(mode==1) || !!s->ilu.isai_enabled!=(mode==2) ||
           !!s->ilu.parilut_enabled!=(mode==3))goto done;
        if(hit?lis_opencl_adaptive_fault("cache",0):lis_opencl_adaptive_fault("solve",mode))goto done;
        if(!lis_opencl_gmres_trial_with_policy(s,n,A->nnz,A->ptr,A->index,A->value,
            solver->b->value,r,NULL,out,solver->bnrm,solver->tol,limit,
            solver->options[LIS_OPTIONS_RESTART],&its[mode],&res[mode],basis) ||
           s->cl.clFinish(s->queue)!=CL_SUCCESS)goto done;
        end=lis_opencl_spmv_tune_now();
        applies=mode==1?s->ilu.tns_applies:mode==2?s->ilu.isai_applies:s->ilu.direct_applies;
        if(!hit && lis_opencl_adaptive_fault("result",mode))res[mode]=NAN;
        if(s->disabled || its[mode]<=0 || !isfinite(res[mode]) || res[mode]>solver->tol ||
           applies!=(size_t)its[mode])goto done;
        if(!hit && mode==0){
            baseline_ok=1;
            if(lis_opencl_adaptive_fault("corrupt",0)){outputs[0]=NAN;goto done;}
        }
        if(!isfinite(started) || started<0. || !isfinite(end) || end<=started)goto done;
        elapsed[mode]=end-started;
        if(!hit && lis_opencl_verbose())fprintf(stderr,
            "LIS OpenCL: adaptive multi candidate=%s total_s=%.9g iterations=%d applications=%zu residual=%.17g\n",
            names[mode],elapsed[mode],its[mode],applies,res[mode]);
        lis_opencl_ilu_destroy(s);
        if(s->disabled)goto done;
    }
    if(!hit){
        best=.9*fmin(elapsed[0],elapsed[4]);
        for(mode=1;mode<=3;++mode)if(elapsed[mode]<best){best=elapsed[mode];chosen=mode;}
    }
    memcpy(solver->x->value,outputs+(size_t)chosen*n,bytes);
    *iterations=its[chosen];*residual=res[chosen];ok=1;
    if(hit){
        ++p->age;p->certified=1;p->iterations=*iterations;
        if(lis_opencl_verbose())fprintf(stderr,
            "LIS OpenCL: adaptive multi cache hit selected=%s age=%d iterations=%d total_s=%.9g\n",
            chosen==4?"exact":names[chosen],p->age,*iterations,elapsed[chosen]);
    }else{
        if(key){
            p->key=key;key=NULL;p->bytes=keybytes;p->selected=chosen;
            p->ready=p->certified=1;p->iterations=*iterations;
        }
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive multi selected=%s selected_iter=%d\n",
            chosen==4?"exact":names[chosen],*iterations);
    }
done:
    if(!ok && baseline_ok){
        ok=lis_opencl_adaptive_recover_baseline(s,solver,outputs,its[0],residual);
        if(ok)*iterations=its[0];
    }
    if(!ok)lis_opencl_precon_snapshot_free(p);
    free(key);free(outputs);
    return ok;
}
