/* Copyright (C) 2005 The Scalable Software Infrastructure Project. All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
   3. Neither the name of the project nor the names of its contributors 
      may be used to endorse or promote products derived from this software 
      without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE SCALABLE SOFTWARE INFRASTRUCTURE
   PROJECT BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
   OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
*/

#ifdef HAVE_CONFIG_H
	#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
	#include "lis_config_win.h"
#endif
#endif

#include <stdio.h>
#include <stdlib.h>
#ifdef HAVE_MALLOC_H
        #include <malloc.h>
#endif
#include <string.h>
#include <math.h>
#include <stdint.h> /* SIZE_MAX */
#include <limits.h> /* INT_MAX, LLONG_MAX */
#ifdef USE_SSE2
	#include <emmintrin.h>
#endif
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

#if defined(LIS_ENABLE_OPENCL) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_OPENCL_CSR_ENABLED
#include "lis_matvec_opencl.h"
#include "lis_opencl_fp32_bridge.h"
#ifndef USE_MPI
#include "lis_opencl_multigpu.h"
#include "lis_opencl_partition.h"
#endif

/* A solve owns one thread-local scope; nested solves restore their parent.
 * Optional idle context cache has exclusive ownership; no public ABI change.
 */
typedef struct lis_opencl_scope {
    lis_opencl_state state;
#ifndef USE_MPI
    lis_opencl_multi multi;
#endif
    int cpu_only_spmv, precision;
    struct lis_opencl_scope *previous;
} lis_opencl_scope;

static _Thread_local lis_opencl_scope *lis_opencl_current_scope;

/* Called by lis_finalize after the application has stopped its solves. */
/* Accepted solves of this thread that took over the MFAMG hierarchy of an
 * earlier one, unchanged and with new values. For tests. */
static _Thread_local int lis_opencl_mfamg_kept_solves[2];
void lis_opencl_mfamg_kept(int *unchanged,int *written)
{ *unchanged=lis_opencl_mfamg_kept_solves[0];*written=lis_opencl_mfamg_kept_solves[1]; }
void lis_opencl_mfamg_sa_forget(unsigned long long id)
{
#ifdef LIS_CL_CONTEXT_CACHE
    lis_opencl_idle_forget_sa(id);
#else
    (void)id;
#endif
}
void lis_opencl_finalize_cache(void) { lis_opencl_cache_clear(); lis_opencl_fp32_finalize_cache(); }
#ifndef USE_MPI
/* Private per-thread witness for the strict integration test. Increment
 * only after a resident candidate has actually passed certification. */
static _Thread_local unsigned long lis_opencl_certifications,lis_opencl_recycle_hits;
unsigned long lis_opencl_recycle_cache_hit_count(void) { return lis_opencl_recycle_hits; }
unsigned long lis_opencl_certified_count(void)
{
    return lis_opencl_certifications;
}
#endif
/* A failed nested allocation must never borrow the parent's resources.
 * Suspension tokens require no heap allocation and nest in LIFO order. */
static _Thread_local size_t lis_opencl_suspended;
static _Thread_local char lis_opencl_suspended_token;

/* Paired with lis_opencl_solve_end on the same thread. */
void *lis_opencl_cpu_begin_internal(void)
{
    if(lis_opencl_suspended==SIZE_MAX)return NULL;
    ++lis_opencl_suspended;
    return &lis_opencl_suspended_token;
}

static int lis_opencl_requested(void)
{
    const char *enabled = getenv("LIS_OPENCL");
    return lis_omp_block_size==0 && !lis_opencl_suspended && ((enabled && strcmp(enabled, "1") == 0) || lis_opencl_performance_auto());
}

void *lis_opencl_solve_begin(void)
{
    lis_opencl_scope *scope;
    if (!lis_opencl_requested()) {
        if (!lis_opencl_current_scope && !lis_opencl_suspended) return NULL;
        ++lis_opencl_suspended;
        return &lis_opencl_suspended_token;
    }
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    {
        const char *fail=getenv("LIS_OPENCL_TEST_SCOPE_FAIL");
        scope=fail && !strcmp(fail,"1")?NULL:calloc(1,sizeof(*scope));
    }
#else
    scope=calloc(1,sizeof(*scope));
#endif
    if (!scope) {
        ++lis_opencl_suspended;
        return &lis_opencl_suspended_token;
    }
    scope->precision=lis_opencl_requested_precision(getenv("LIS_OPENCL_PRECISION"));
    if(lis_opencl_performance_auto()) {
        scope->cpu_only_spmv=1;
        if(!getenv("LIS_OPENCL_PRECISION"))scope->precision=3;
    }
    if(scope->precision==3 && !lis_opencl_performance_auto()) {
        lis_cl_api probe={0};
        scope->precision=-1;
        if(lis_cl_load(&probe)) {
            scope->precision=lis_opencl_auto_precision(&probe,getenv("LIS_OPENCL_DEVICES")!=NULL);
            lis_cl_unload(&probe);
        }
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: auto precision=%s\n",
                    scope->precision==0?"fp64":scope->precision==2?"mixed":"cpu");
    }
    scope->previous = lis_opencl_current_scope;
    lis_opencl_current_scope = scope;
    return scope;
}

static void lis_opencl_report_spmv(const lis_opencl_state *state)
{
    if(lis_opencl_verbose() && (state->spmv_scalar_calls || state->spmv_group_calls))
        fprintf(stderr,"LIS OpenCL: SpMV launches scalar=%zu group=%zu local=%zu, CSR uploads=%zu\n",
            state->spmv_scalar_calls,state->spmv_group_calls,
            state->spmv_local,state->matrix_uploads);
    if(lis_opencl_verbose() && state->spmv_vector_calls)
        fprintf(stderr,"LIS OpenCL: SpMV vector launches=%zu local=%zu lanes=%zu\n",
            state->spmv_vector_calls,state->spmv_vector_local,state->spmv_vector_lanes);
    if(lis_opencl_verbose() && (state->sell_calls || state->sell_fallbacks))
        fprintf(stderr,"LIS OpenCL: SELL launches=%zu builds=%zu refreshes=%zu fallback=%zu C=%d sigma=%d slots=%d cache_hits=%zu\n",
            state->sell_calls,state->sell_builds,state->sell_refreshes,state->sell_fallbacks,
            state->sell_c,state->sell_sigma,state->sell_slots,state->sell_cache_hits);
    if(lis_opencl_verbose() && state->amg.sa_outer_calls)
        fprintf(stderr,"LIS OpenCL: resident SpMV from the finest MFAMG level launches=%zu\n",
            state->amg.sa_outer_calls);
    if(lis_opencl_verbose() && (state->amg.coarse_gpu_calls || state->amg.coarse_cpu_calls))
        fprintf(stderr,"LIS OpenCL: MFAMG coarse launches gpu=%zu cpu=%zu\n",
            state->amg.coarse_gpu_calls,state->amg.coarse_cpu_calls);
    if(lis_opencl_verbose() && state->amg.ready)
        fprintf(stderr,"LIS OpenCL: MFAMG direct restriction calls=%zu fused SpMV/restrict=%zu\n",
            state->amg.restrict_direct_calls,state->amg.restrict_fused_calls);
    if(lis_opencl_verbose() && state->amg.ready)
        fprintf(stderr,"LIS OpenCL: MFAMG fused SpMV/smooth launches=%zu\n",
            state->amg.smooth_fused_calls);
    if(lis_opencl_verbose() && state->subgroup_policy)
        fprintf(stderr,"LIS OpenCL: subgroup reductions dot=%zu pair=%zu fallback=%zu\n",
            state->subgroup_dot_calls,state->subgroup_pair_calls,state->subgroup_fallbacks);
    if(lis_opencl_verbose() && state->ilu.ready) {
        const char *fmt=state->ilu.tri[0].mode==2?"fp16":state->ilu.tri[0].mode==1?"fp32":"fp64";
        int k,l,max_width[2]={0,0};
        for(k=0;k<2;++k) {
            const lis_opencl_tri *t=&state->ilu.tri[k];
            for(l=0;l<t->levels;++l) {
                int width=t->offset[l+1]-t->offset[l];
                if(width>max_width[k]) max_width[k]=width;
            }
        }
        fprintf(stderr,"LIS OpenCL: ILU schedule levels_L=%d levels_U=%d max_width_L=%d max_width_U=%d direct_applies=%zu direct_level_launches=%zu\n",
            state->ilu.tri[0].levels,state->ilu.tri[1].levels,max_width[0],max_width[1],
            state->ilu.direct_applies,state->ilu.direct_level_launches);
        if(state->ilu.direct_batch_launches)
            fprintf(stderr,"LIS OpenCL: ILU batched levels local_L=%zu local_U=%zu batch_launches=%zu batched_levels=%zu\n",
                state->ilu.tri[0].batch_local,state->ilu.tri[1].batch_local,
                state->ilu.direct_batch_launches,state->ilu.direct_batched_levels);
        fprintf(stderr,"LIS OpenCL: ILU storage %s L=%zu U=%zu bytes (values only)\n",fmt,
            state->ilu.tri[0].coeff_bytes,state->ilu.tri[1].coeff_bytes);
    }
    if(lis_opencl_verbose() && state->ilu.parilut_enabled)
        fprintf(stderr,"LIS OpenCL: native ParILUT applications=%zu level_launches=%zu fill=%d nnz=%d\n",
            state->ilu.direct_applies,state->ilu.direct_level_launches,state->ilu.parilut_fill,state->ilu.parilut_nnz);
    if(lis_opencl_verbose() && state->ilu.cmd_policy)
        fprintf(stderr,"LIS OpenCL: ILU command buffer records=%zu replays=%zu kernels=%zu fallback=%zu busy=%zu\n",
            state->ilu.cmd_records,state->ilu.cmd_replays,state->ilu.cmd_kernels,
            state->ilu.cmd_fallbacks,state->ilu.cmd_busy);
    if(lis_opencl_verbose() && state->ilu.cooperative_launches)
        fprintf(stderr,"LIS OpenCL: ILU cooperative batch launches=%zu\n",state->ilu.cooperative_launches);
    if(lis_opencl_verbose() && state->amg.cmd_policy)
        fprintf(stderr,"LIS OpenCL: MFAMG command buffer records=%zu replays=%zu kernels=%zu fallback=%zu busy=%zu\n",
            state->amg.cmd_records,state->amg.cmd_replays,state->amg.cmd_kernels,
            state->amg.cmd_fallbacks,state->amg.cmd_busy);
    if(lis_opencl_verbose() && (state->amg.star_calls || state->amg.sparse_calls))
        fprintf(stderr,"LIS OpenCL: MFAMG terminal star=%zu sparse=%zu\n",
            state->amg.star_calls,state->amg.sparse_calls);
}

void lis_opencl_solve_end(void *token)
{
    lis_opencl_scope *scope;
    if(token==&lis_opencl_suspended_token) {
        if(lis_opencl_suspended) --lis_opencl_suspended;
        return;
    }
    scope=token;
    if (lis_opencl_suspended || !scope || scope != lis_opencl_current_scope) return;
    lis_opencl_current_scope = scope->previous;
    lis_opencl_report_spmv(&scope->state);
    if(scope->state.profile.accepted && scope->state.amg.sa_kept)
        ++lis_opencl_mfamg_kept_solves[scope->state.amg.sa_kept-1];
    lis_opencl_state_destroy(&scope->state);
#ifndef USE_MPI
    lis_opencl_multi_destroy(&scope->multi);
#endif
    free(scope);
}

static int lis_opencl_recycle_precon_selector_active(void)
{
    const char *v=getenv("LIS_OPENCL_PRECON_AUTO");
    return v && strcmp(v,"0");
}

#ifndef USE_MPI /* Fully resident Krylov is serial only. */
extern int lis_opencl_mfamg_export(LIS_SOLVER,lis_opencl_mfamg_view *);
extern int lis_opencl_mfamg_ilutp_children(LIS_SOLVER,LIS_SOLVER *,LIS_SOLVER *);
extern int lis_opencl_half_ilu_export(LIS_PRECON,uint16_t ***,uint16_t ***,
                                      const int16_t **,const int16_t **);
/* With LIS_OPENCL=1 CG and FGMRES with smoothed-aggregation MFAMG run on the
 * device without further switches. LIS_OPENCL=auto keeps its own rules. */
static int lis_opencl_sa_default(LIS_SOLVER solver,int method)
{
    return solver && (method==0 || method==3) && solver->mfamg_smoothed_aggregation &&
        solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG && !lis_opencl_performance_auto();
}
static int lis_opencl_krylov_requested(LIS_SOLVER solver,int method)
{
    const char *enabled = getenv(method == 0 ? "LIS_OPENCL_CG" :
        method == 1 ? "LIS_OPENCL_BICGSTAB" : "LIS_OPENCL_GMRES");
    /* FP64 multi-device remains generic SpMV. FP32/mixed has its own
     * resident multi-device adapter and must pass independent certification. */
    return lis_opencl_requested() && (enabled?!strcmp(enabled,"1"):
        lis_opencl_performance_auto() || lis_opencl_sa_default(solver,method)) &&
        (!getenv("LIS_OPENCL_DEVICES") ||
         (lis_opencl_current_scope && lis_opencl_current_scope->precision>0));
}

/* Keep native initial/final certification and rejected trials on CPU. */
static void lis_opencl_krylov_prepare(LIS_SOLVER solver,int method)
{
    if (lis_opencl_current_scope && lis_opencl_krylov_requested(solver,method))
        lis_opencl_current_scope->cpu_only_spmv = 1;
}

void lis_opencl_cg_prepare(LIS_SOLVER solver) { lis_opencl_krylov_prepare(solver,0); }
void lis_opencl_bicgstab_prepare(void) { lis_opencl_krylov_prepare(NULL,1); }
void lis_opencl_gmres_prepare(LIS_SOLVER solver)
{ lis_opencl_krylov_prepare(solver,solver->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_FGMRES?3:2); }

/* Opt-in measured rejection for serial, unpermuted FP64 ILU/ILUT.
 * Measure comparable triangular apply + SpMV + norm on both devices.
 * This is a per-step proxy, not a prediction of iteration count or
 * total solve time. No LIS vectors/factors are modified by the pilot. */
static int lis_opencl_ilu_cpu_preferred(lis_opencl_state *s,LIS_MATRIX A,
                                        LIS_PRECON pc,const double *r)
{
    int n=A->n,i,j,k,rep,decision=0;
    double *x=NULL,cpu[3],gpu[3],cpu_time,gpu_time;
    size_t bytes,sizes[3],applies,levels,batches,batched,coop,scalar,group,vector;
    cl_mem in=NULL,out=NULL,ax=NULL;
    cl_int err;
    if(!lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) || pc->half || pc->ilut_perm || pc->ilutp_colperm ||
       pc->ilutp_fp32_l || pc->ilutp_fp32_u || pc->ilut_row_scale || pc->ilut_col_scale ||
       s->ilu.cmd_policy || !r || n<=0 || !A->ptr || !A->index || !A->value ||
       A->nnz<=0 || A->ptr[0]!=0 || A->ptr[n]!=A->nnz ||
       sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
       !lis_opencl_size_mul((uintmax_t)n,sizeof(double),&bytes) ||
       !lis_opencl_size_mul((uintmax_t)n+1,sizeof(cl_int),&sizes[0]) ||
       !lis_opencl_size_mul((uintmax_t)A->nnz,sizeof(cl_int),&sizes[1]) ||
       !lis_opencl_size_mul((uintmax_t)A->nnz,sizeof(cl_double),&sizes[2])) return 0;
    for(i=0;i<n;++i) if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] || !isfinite(r[i])) return 0;
    for(j=0;j<A->nnz;++j) if(A->index[j]<0 || A->index[j]>=n || !isfinite(A->value[j])) return 0;
    x=malloc(bytes);
    if(!x) return 0;
    for(rep=-1;rep<3;++rep) {
        double start=lis_opencl_spmv_tune_now(),end,scale=0,ssq=1,norm;
        memcpy(x,r,bytes);
        for(i=0;i<n;++i)
            for(j=0;j<pc->L->nnz[i];++j) x[i]-=pc->L->value[i][j]*x[pc->L->index[i][j]];
        for(i=n-1;i>=0;--i) {
            for(j=0;j<pc->U->nnz[i];++j) x[i]-=pc->U->value[i][j]*x[pc->U->index[i][j]];
            x[i]*=pc->D->value[i];
        }
        for(i=0;i<n;++i) {
            double a=0;
            for(k=A->ptr[i];k<A->ptr[i+1];++k) a+=A->value[k]*x[A->index[k]];
            a=fabs(a);
            if(!isfinite(a)) goto done;
            if(a>scale) { double q=scale/a;ssq=1+ssq*q*q;scale=a; }
            else if(a>0) { double q=a/scale;ssq+=q*q; }
        }
        norm=scale*sqrt(ssq);
        end=lis_opencl_spmv_tune_now();
        if(!isfinite(norm) || start<0 || end<=start) goto done;
        if(rep>=0) cpu[rep]=end-start;
    }
    /* The uploaded CSR can be reused by the resident trial. Never cache
     * or reuse the pilot output as the actual solution. */
    for(i=0;i<3;++i) if(!lis_opencl_reserve(s,i,sizes[i])) { decision=-1;goto done; }
    if(!lis_opencl_upload_matrix(s,0,A->ptr) || !lis_opencl_upload_matrix(s,1,A->index) ||
       !lis_opencl_upload_matrix(s,2,A->value)) { decision=-1;goto done; }
    in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)r,&err);
    if(err!=CL_SUCCESS || !in) { decision=-1;goto done; }
    out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !out) { decision=-1;goto done; }
    ax=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !ax) { decision=-1;goto done; }
    applies=s->ilu.direct_applies;levels=s->ilu.direct_level_launches;batches=s->ilu.direct_batch_launches;
    batched=s->ilu.direct_batched_levels;coop=s->ilu.cooperative_launches;
    scalar=s->spmv_scalar_calls;group=s->spmv_group_calls;vector=s->spmv_vector_calls;
    for(rep=-1;rep<3;++rep) {
        double start=lis_opencl_spmv_tune_now(),end,norm;
        if(!lis_opencl_ilu_apply(s,n,in,out) || !lis_opencl_spmv_device(s,n,out,ax) ||
           !lis_opencl_vec_nrm2(s,n,ax,&norm) || !isfinite(norm) || s->cl.clFinish(s->queue)!=CL_SUCCESS) {
            decision=-1;break;
        }
        end=lis_opencl_spmv_tune_now();
        if(rep>=0) gpu[rep]=start>=0 && end>start?end-start:-1;
    }
    s->ilu.direct_applies=applies;s->ilu.direct_level_launches=levels;s->ilu.direct_batch_launches=batches;
    s->ilu.direct_batched_levels=batched;s->ilu.cooperative_launches=coop;
    s->spmv_scalar_calls=scalar;s->spmv_group_calls=group;s->spmv_vector_calls=vector;
    if(decision<0) goto done;
    cpu_time=lis_opencl_spmv_tune_median(cpu[0],cpu[1],cpu[2]);
    gpu_time=lis_opencl_spmv_tune_median(gpu[0],gpu[1],gpu[2]);
    decision=lis_opencl_ilu_cpu_choice(cpu_time,gpu_time);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: adaptive ILU pilot cpu_proxy_s=%.9g gpu_proxy_s=%.9g selected=%s\n",
        cpu_time,gpu_time,decision?"cpu":"gpu");
done:
    if(in) s->cl.clReleaseMemObject(in);
    if(out) s->cl.clReleaseMemObject(out);
    if(ax) s->cl.clReleaseMemObject(ax);
    free(x);
    return decision;
}

/* Same identity/Jacobi + SpMV + norm proxy in the selected FP64 context.
 * Timing is a warm per-step proxy, not a whole-solve prediction. */
static int lis_opencl_fp64_proxy(lis_opencl_state *s,LIS_MATRIX A,const double *r,const double *diag)
{
    int n=A->n,i,rep,ok=0;size_t bytes,sizes[3];cl_int err;
    cl_mem in=NULL,z=NULL,q=NULL,d=NULL;double cpu,gpu=-1,times[3],norm;
    cpu=lis_opencl_cpu_proxy(n,A->nnz,A->ptr,A->index,A->value,r,diag,1);
    if(cpu<=0 || !lis_opencl_size_mul(n,sizeof(double),&bytes) ||
       !lis_opencl_size_mul((uintmax_t)n+1,sizeof(int),&sizes[0]) ||
       !lis_opencl_size_mul(A->nnz,sizeof(int),&sizes[1]) ||
       !lis_opencl_size_mul(A->nnz,sizeof(double),&sizes[2]) || !lis_opencl_state_init(s))goto done;
    for(i=0;i<3;++i)if(!lis_opencl_reserve(s,i,sizes[i]))goto done;
    if(!lis_opencl_upload_matrix(s,0,A->ptr) || !lis_opencl_upload_matrix(s,1,A->index) ||
       !lis_opencl_upload_matrix(s,2,A->value))goto done;
    in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)r,&err);
    if(err!=CL_SUCCESS || !in)goto done;
    z=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !z)goto done;
    q=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !q)goto done;
    if(diag){d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)diag,&err);if(err!=CL_SUCCESS || !d)goto done;}
    for(rep=-1;rep<3;++rep){
        double start=lis_opencl_proxy_now(),end;
        if(!lis_opencl_apply_diag(s,n,d,in,z) || !lis_opencl_spmv_device(s,n,z,q) ||
           !lis_opencl_vec_nrm2(s,n,q,&norm) || !isfinite(norm) || s->cl.clFinish(s->queue)!=CL_SUCCESS)goto done;
        end=lis_opencl_proxy_now();if(start<0 || end<=start)goto done;
        if(rep>=0)times[rep]=end-start;
    }
    gpu=lis_opencl_proxy_median(times[0],times[1],times[2]);ok=lis_opencl_proxy_gpu(cpu,gpu);
done:
    if(in)s->cl.clReleaseMemObject(in);if(z)s->cl.clReleaseMemObject(z);
    if(q)s->cl.clReleaseMemObject(q);if(d)s->cl.clReleaseMemObject(d);
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: adaptive FP64 pilot cpu_proxy_s=%.9g gpu_proxy_s=%.9g selected=%s\n",cpu,gpu,ok?"gpu":"cpu");
    return ok;
}

/* Conservative sufficient SPD screen, not a general SPD test. */
static const char *lis_opencl_block_spd_rejection(LIS_MATRIX A,const double *d)
{
    int i,j,n=A->n;
    if(n<=0 || n>8192 || A->nnz<n || A->nnz>262144)return "size limit (8192 rows, 262144 nnz)";
    if(!d || !A->ptr || !A->index || !A->value || A->ptr[0]!=0 || A->ptr[n]!=A->nnz)return "invalid CSR or diagonal";
    for(i=0;i<n;++i){
        double diag=0.,off=0.;
        if(A->ptr[i]<0 || A->ptr[i+1]<=A->ptr[i] || A->ptr[i+1]>A->nnz ||
           !isfinite(d[i]) || d[i]<=0.)return "invalid row or inverse diagonal";
        for(j=A->ptr[i];j<A->ptr[i+1];++j){
            int k=A->index[j];double v=A->value[j];
            if(k<0 || k>=n || (j>A->ptr[i] && k<=A->index[j-1]) || !isfinite(v))return "noncanonical or nonfinite CSR";
            if(k==i)diag=v;else off+=fabs(v);
        }
        if(!isfinite(off) || !(diag>off))return "strict diagonal dominance required";
    }
    for(i=0;i<n;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
        if(A->value[j]!=lis_opencl_fsai_entry(A->ptr,A->index,A->value,A->index[j],i))return "exact symmetry required";
    return NULL;
}

#include "lis_opencl_adaptive.inc"

/* Called only after the native initial-residual helper succeeded. */
/* MFAMG consumes the near-nullspace as its interpolation basis and no outer
 * two-level correction is built for it, so the exported hierarchy is the whole
 * preconditioner.  The device V-cycle is opt-in, except with smoothed
 * aggregation, because on a small GPU it is several times slower than the CPU one.  Any other owner of a near-nullspace
 * stays on the CPU. */
static int lis_opencl_near_nullspace_requested(LIS_SOLVER solver)
{
    const char *e=getenv("LIS_OPENCL_MFAMG_NEAR_NULLSPACE");
    return e?!strcmp(e,"1"):lis_opencl_sa_default(solver,0);
}

static int lis_opencl_near_nullspace_blocks(LIS_SOLVER solver)
{
    return solver->near_nullspace_dim &&
        (solver->near_nullspace_balanced ||
         solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
         !lis_opencl_near_nullspace_requested(solver));
}

/* Why a requested resident Krylov trial cannot take this solve, or NULL. */
static const char *lis_opencl_krylov_blocker(LIS_SOLVER solver,LIS_VECTOR r,int method,int basis_output)
{
    LIS_MATRIX A=solver->A;
    int conv=solver->options[LIS_OPTIONS_CONV_COND];
    if(!A || !r || !solver->x || !solver->b || !solver->precon) return "incomplete solver state";
    if(solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE) return "matrix scaling (-scale)";
    if(solver->options[LIS_OPTIONS_OUTPUT]!=LIS_PRINT_NONE && !basis_output) return "residual printing (-print)";
    if(solver->options[LIS_OPTIONS_MAXITER_NO_IMP]!=0) return "-maxiter_no_imp";
    if(conv!=LIS_CONV_COND_NRM2_R && conv!=LIS_CONV_COND_NRM2_B) return "convergence condition (-conv_cond)";
    if(method==1 && solver->options[LIS_OPTIONS_INIT_SHADOW_RESID]==LIS_RANDOM) return "random shadow residual";
    if(solver->monitor || solver->convergence) return "monitor or convergence callback";
    if(solver->nullspace_dim || solver->left_nullspace_dim) return "nullspace projection";
    if(lis_opencl_near_nullspace_blocks(solver))
        return "near-nullspace (offload needs -p mfamg and LIS_OPENCL_MFAMG_NEAR_NULLSPACE=1)";
    if(solver->precision!=LIS_PRECISION_DOUBLE) return "extended precision (-f)";
    if(A->matrix_type!=LIS_MATRIX_CSR) return "non-CSR matrix";
    if(A->is_splited || A->np!=A->n) return "split or distributed matrix";
    if(solver->x->n!=A->n || solver->b->n!=A->n || r->n!=A->n) return "vector size mismatch";
    return NULL;
}

static int lis_opencl_try_krylov(LIS_SOLVER solver, LIS_VECTOR r, int method)
{
    LIS_MATRIX A = solver->A;
    lis_opencl_state *state;
    const double *diagonal = NULL;
    const char *name = method == 0 ? "CG" : method == 1 ? "BiCGSTAB" :
        method == 2 ? "GMRES" : "FGMRES";
    LIS_SOLVER amg_solver=solver,ilu_solver=solver;
    int composite=0,partitioned=0;
    int iter, precon, accepted, ilu, amg, budget,tns_degree=-1,fsai_cap=0,parilut_fill=0,auto_fsai=0,auto_multi=0,block_size=0,block_local=0,block_lu=0,block_ilu0=0;
    const char *parilut=getenv("LIS_OPENCL_PARILUT_FILL");
    const char *auto_precon=getenv("LIS_OPENCL_PRECON_AUTO");
    const char *fsai=getenv("LIS_OPENCL_FSAI_CAP");
    const char *tns=getenv("LIS_OPENCL_ILU_TNS_DEGREE");
    double resid,profile_started;
    int output=solver->options[LIS_OPTIONS_OUTPUT];
    int basis_explicit=method>=2 && (solver->krylov_lazy>=0 || solver->opencl_krylov_lazy_cap_configured);
    lis_opencl_gmres_options basis_options;
    const lis_opencl_gmres_options *basis=NULL;
    /* Legacy output eligibility is unchanged. For explicit FP64 policy,
     * the ordinary trial can publish its accepted residual history. */
    int basis_output=basis_explicit && solver->rhistory && (output==LIS_PRINT_OUT || output==LIS_PRINT_ALL);
    if(auto_precon && !strcmp(auto_precon,"0"))auto_precon=NULL;
    if (!lis_opencl_krylov_requested(solver,method) || !lis_opencl_current_scope) return 0;
    {
        const char *why=lis_opencl_krylov_blocker(solver,r,method,basis_output);
        if(why) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: not offloaded: %s\n",why);
            return 0;
        }
    }
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    if(!budget) {
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid trial budget; using CPU\n");
        return 0;
    }
    precon = solver->options[LIS_OPTIONS_PRECON];
    ilu = precon == LIS_PRECON_TYPE_ILU || precon == LIS_PRECON_TYPE_ILUT;
    amg = precon == LIS_PRECON_TYPE_MFAMG;
    if(precon==LIS_PRECON_TYPE_MFAMG_ILUTP) {
        const char *opt=getenv("LIS_OPENCL_MFAMG_COMPOSITE_ISAI");
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
        const char *adaptive=getenv("LIS_OPENCL_ADAPTIVE");
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        const char *recycle=getenv("LIS_OPENCL_RECYCLE");
        const char *storage=getenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE");
        const char *ls=getenv("LIS_OPENCL_ISAI_LS");
        const char *correction=getenv("LIS_OPENCL_ISAI_RESIDUAL_CORRECTION");
        const char *partition=getenv("LIS_OPENCL_MFAMG_PARTITION_ISAI");
        /* Disjoint partitioned factors have their own explicit gate.
         * No overlap, Schur, adaptive weight, recycling or cached LS. */
        if(partition && strcmp(partition,"0")) {
            if(strcmp(partition,"1") || !ls ||
               (strcmp(ls,"1") && strcmp(ls,"2")) ||
               (correction && strcmp(correction,"0")) ||
               solver->ilut_ras_overlap!=0 || solver->ilut_schur ||
               solver->ilut_ras_domains<2 || solver->ilut_ras_domains>16)
                return 0;
            partitioned=1;
        }
        /* First mixed-storage composite qualification: fresh LS, fixed
         * weight, FP64 vectors and reductions. Weighted mode stays FP64. */
        int ls_fp32=storage && !strcmp(storage,"fp32") &&
            ls && (!strcmp(ls,"1") || !strcmp(ls,"2")) &&
            (!correction || !strcmp(correction,"0"));
        if(!opt || strcmp(opt,"1") || method!=3 ||
           !isai || strcmp(isai,"1") || !adaptive || strcmp(adaptive,"0") ||
           (cmd && strcmp(cmd,"0")) || (recycle && strcmp(recycle,"0")) ||
           (storage && strcmp(storage,"fp64") && !ls_fp32) ||
           lis_opencl_current_scope->precision!=0 || lis_opencl_performance_auto() ||
           A->is_scaled || getenv("LIS_OPENCL_DEVICES") ||
           auto_precon || parilut || fsai || tns ||
           !(partitioned ?
             lis_opencl_mfamg_ilutp_partition_children(solver,&amg_solver,&ilu_solver):
             lis_opencl_mfamg_ilutp_children(solver,&amg_solver,&ilu_solver))) return 0;
        composite=ilu=amg=1;
    }
    {
        const char *why=NULL;
        if(precon!=solver->precon->precon_type) why="preconditioner options changed after setup";
        else if(precon!=LIS_PRECON_TYPE_NONE && precon!=LIS_PRECON_TYPE_JACOBI && !ilu && !amg)
            why="preconditioner has no device implementation";
        else if(precon!=LIS_PRECON_TYPE_NONE && solver->options[LIS_OPTIONS_ADDS]) why="additive Schwarz (-adds)";
        else if(ilu && method==0) why="ILU with CG";
        /* The V-cycle is symmetric (equal pre- and post-smoothing), so CG may
         * use it; the ILUTP composite and the binary32 solvers may not. */
        else if(amg && method!=3 && (method!=0 || composite || lis_opencl_current_scope->precision))
            why="MFAMG needs -i fgmres, or -i cg with FP64";
        if(why) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: not offloaded: %s\n",why);
            return 0;
        }
    }
    if (precon == LIS_PRECON_TYPE_JACOBI) {
        if (!solver->precon->D || solver->precon->D->n != A->n ||
            !solver->precon->D->value) return 0;
        diagonal = solver->precon->D->value;
    }
    state = &lis_opencl_current_scope->state;
    if(lis_opencl_performance_auto()){
        if(!lis_opencl_auto_matrix(A->n,A->nnz)){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: auto size gate selected=cpu rows=%d nnz=%d\n",(int)A->n,(int)A->nnz);
            return 0;
        }
        if(lis_opencl_current_scope->precision==3){
            lis_cl_api probe={0};int mode=-1,multi=getenv("LIS_OPENCL_DEVICES")!=NULL;
            if(lis_cl_load(&probe)){
                mode=lis_opencl_auto_precision(&probe,multi);
                if(!multi && !ilu && !amg && isfinite(solver->tol) && solver->tol>=1e-8 &&
                   lis_opencl_select_gpu_precision(&probe,-2,1).device)mode=2;
                lis_cl_unload(&probe);
            }
            lis_opencl_current_scope->precision=mode;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: performance auto precision=%s\n",mode==0?"fp64":mode==2?"mixed":"cpu");
        }
    }
    if (state->disabled || lis_opencl_current_scope->precision<0 ||
       (!lis_opencl_current_scope->precision && getenv("LIS_OPENCL_DEVICES"))) return 0;
    if(tns) {
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        const char *batch=getenv("LIS_OPENCL_ILU_BATCH_LEVELS");
        char *end;long degree;
        errno=0;degree=strtol(tns,&end,10);
        if(errno || end==tns || *end || degree<0 || degree>16) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: invalid TNS degree (expected 0..16); using CPU\n");
            return 0;
        }
        tns_degree=(int)degree;
        if(method!=3 || precon!=LIS_PRECON_TYPE_ILUT ||
           lis_opencl_current_scope->precision!=0 || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) ||
           (cmd && strcmp(cmd,"0")) || (batch && strcmp(batch,"0")))return 0;
    }
    {
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
        if(isai && strcmp(isai,"0") &&
           (strcmp(isai,"1") || tns || method!=3 || (precon!=LIS_PRECON_TYPE_ILUT && !composite) ||
            lis_opencl_current_scope->precision!=0 || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1))) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native ISAI unsupported configuration; using CPU\n");
            return 0;
        }
    }
    {
        const char *correction=getenv("LIS_OPENCL_ISAI_RESIDUAL_CORRECTION");
        if(correction && strcmp(correction,"0")) {
            const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
            const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
            const char *recycle=getenv("LIS_OPENCL_RECYCLE");
            if((strcmp(correction,"1") && strcmp(correction,"2")) || method!=3 ||
               (precon!=LIS_PRECON_TYPE_ILUT && !composite) ||
               !isai || strcmp(isai,"1") || lis_opencl_current_scope->precision!=0 ||
               lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) ||
               lis_opencl_performance_auto() || auto_precon || parilut || fsai || tns ||
               (cmd && strcmp(cmd,"0")) || (recycle && strcmp(recycle,"0"))) {
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: ISAI residual correction unsupported configuration; using CPU\n");
                return 0;
            }
        }
    }
    auto_fsai=auto_precon && (!strcmp(auto_precon,"fsai") || !strcmp(auto_precon,"fsai-cache"));
    auto_multi=auto_precon && (!strcmp(auto_precon,"multi") || !strcmp(auto_precon,"multi-cache"));
    /* Full-solve timing oracles do not publish per-candidate histories.
     * Keep their existing print eligibility; with output or a positive
     * explicit cap use CPU. Both adaptive flags are resolved above. */
    if((basis_output || solver->opencl_krylov_lazy_max_bytes) && (auto_fsai || auto_multi))return 0;
    if(auto_precon){
        if(!strcmp(auto_precon,"block3"))block_size=3;
        else if(!strcmp(auto_precon,"block6"))block_size=6;
        else if(!strcmp(auto_precon,"block3-local")){block_size=3;block_local=1;}
        else if(!strcmp(auto_precon,"block6-local")){block_size=6;block_local=1;}
        else if(!strcmp(auto_precon,"block3-lu")){block_size=3;block_local=block_lu=1;}
        else if(!strcmp(auto_precon,"block6-lu")){block_size=6;block_local=block_lu=1;}
        else if(!strcmp(auto_precon,"block3-ilu0")){block_size=3;block_local=block_ilu0=1;}
        else if(!strcmp(auto_precon,"block6-ilu0")){block_size=6;block_local=block_ilu0=1;}
    }
    if(auto_fsai || block_size){
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
        const char *names[]={"LIS_OPENCL_FSAI_CACHE","LIS_OPENCL_FSAI_REFRESH",
            "LIS_OPENCL_FSAI_REFRESH_DRIFT_PCT","LIS_OPENCL_FSAI_REFRESH_MAX_AGE",
            "LIS_OPENCL_FSAI_BUILD_THREADS","LIS_OPENCL_DEVICES"};
        const char *switches[]={"LIS_OPENCL_COMMAND_BUFFER","LIS_OPENCL_ILU_BATCH_LEVELS","LIS_OPENCL_RECYCLE"};
        size_t q;
        if(method!=3 || precon!=LIS_PRECON_TYPE_JACOBI || parilut || fsai || tns ||
           A->is_scaled || lis_opencl_current_scope->precision!=0 ||
           lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) || (isai && strcmp(isai,"0"))){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: block preconditioner incompatible solver or policy; using CPU\n");
            return 0;
        }
        for(q=0;q<sizeof(names)/sizeof(names[0]);++q)if(getenv(names[q])){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: block preconditioner incompatible option %s; using CPU\n",names[q]);
            return 0;
        }
        for(q=0;q<sizeof(switches)/sizeof(switches[0]);++q){
            const char *v=getenv(switches[q]);
            if(v && strcmp(v,"0")){
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: block preconditioner incompatible option %s; using CPU\n",switches[q]);
                return 0;
            }
        }
    }
    if(block_size){
        const char *reason=NULL;
#ifdef _OPENMP
        if(omp_get_max_threads()!=1)reason="requires one OpenMP thread";
#endif
        if(!reason && A->n%block_size)reason="row count not divisible by block width";
        if(!reason && !block_local)reason=lis_opencl_block_spd_rejection(A,diagonal);
        if(reason){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: block preconditioner rejected: %s; using CPU\n",reason);
            return 0;
        }
    }
    if(auto_precon && !auto_fsai && !block_size){
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI"),*cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        const char *batch=getenv("LIS_OPENCL_ILU_BATCH_LEVELS");
        if((strcmp(auto_precon,"tns") && strcmp(auto_precon,"tns-guarded") && strcmp(auto_precon,"tns-cache") &&
            strcmp(auto_precon,"tns-revalidate") && strcmp(auto_precon,"isai") && strcmp(auto_precon,"parilut") &&
            strcmp(auto_precon,"isai-cache") && strcmp(auto_precon,"parilut-cache") && !auto_multi) || parilut || fsai || tns || method!=3 ||
           precon!=LIS_PRECON_TYPE_ILUT || A->is_scaled || lis_opencl_current_scope->precision!=0 ||
           getenv("LIS_OPENCL_DEVICES") || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) ||
           (isai && strcmp(isai,"0")) || (cmd && strcmp(cmd,"0")) || (batch && strcmp(batch,"0"))){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: unsupported or incompatible PRECON_AUTO policy; using CPU\n");
            return 0;
        }
        const char *recycle=getenv("LIS_OPENCL_RECYCLE"),*coop=getenv("LIS_OPENCL_ILU_COOPERATIVE");
        if(auto_multi && ((recycle && strcmp(recycle,"0")) || (coop && strcmp(coop,"0")) ||
            getenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT") || getenv("LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT") ||
            getenv("LIS_OPENCL_ISAI_REFRESH_MAX_AGE")))return 0;
        if(auto_multi || !strcmp(auto_precon,"isai") || !strcmp(auto_precon,"isai-cache")){
            /* Initial ISAI pilot uses only the existing default FP64
             * builder; no refresh/cache or packed policy interaction. */
            const char *names[]={"LIS_OPENCL_ISAI_CACHE","LIS_OPENCL_ISAI_REFRESH","LIS_OPENCL_ISAI_REFRESH_AUTO",
                "LIS_OPENCL_ISAI_REFRESH_DEVICE","LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","LIS_OPENCL_ILU_NATIVE_ISAI_LANES",
                "LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP","LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP","LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT",
                "LIS_OPENCL_ISAI_BUILD_THREADS","LIS_OPENCL_ISAI_LS","LIS_OPENCL_ISAI_LS_BUDGET_PCT"};
            size_t q;
            for(q=0;q<sizeof(names)/sizeof(names[0]);++q)if(getenv(names[q]))return 0;
        }
    }
    if(parilut){
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI"),*cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        const char *batch=getenv("LIS_OPENCL_ILU_BATCH_LEVELS");
        parilut_fill=lis_native_isai_option(parilut,-1,1,4);
        if(parilut_fill<1 || fsai || tns || method!=3 || precon!=LIS_PRECON_TYPE_ILUT ||
           A->is_scaled || lis_opencl_current_scope->precision!=0 || getenv("LIS_OPENCL_DEVICES") ||
           lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) || (isai && strcmp(isai,"0")) ||
           (cmd && strcmp(cmd,"0")) || (batch && strcmp(batch,"0")))return 0;
    }
    if(fsai) {
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        char *end;long cap;
        errno=0;cap=strtol(fsai,&end,10);
        if(errno || end==fsai || *end || cap<1 || cap>LIS_NATIVE_FSAI_CAP ||
           tns || method!=3 || precon!=LIS_PRECON_TYPE_JACOBI ||
           lis_opencl_current_scope->precision!=0 || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) ||
           (cmd && strcmp(cmd,"0")))return 0;
        fsai_cap=(int)cap;
    }
    if(lis_opencl_current_scope->precision>0) {
        int mode=lis_opencl_current_scope->precision;
        if(basis_output || solver->opencl_krylov_lazy_max_bytes)return 0;
        accepted=lis_opencl_fp32_serial_dispatch(solver,method,mode,diagonal,budget,&iter,&resid);
        if(!accepted) {
            state->disabled=1;
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: %s %s trial rejected; retrying on CPU\n",mode==1?"FP32":"mixed",name);
            return 0;
        }
        solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0;
        ++lis_opencl_certifications;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: resident %s certified in %d iterations (%s)\n",name,iter,mode==1?"FP32":"mixed");
        return 1;
    }
    state->cache_allowed=!composite;
    if(!ilu && !amg && !getenv("LIS_OPENCL_DEVICES") && lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1) &&
       !lis_opencl_fp64_proxy(state,A,r->value,diagonal)){
        lis_opencl_state_destroy(state);state->disabled=1;return 0;
    }
    if(fsai_cap || block_size) {
        lis_opencl_profile_begin(&state->profile);
        profile_started=lis_opencl_profile_now(&state->profile);
        accepted=block_ilu0?lis_opencl_block_ilu0_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,block_size):
            block_lu?lis_opencl_block_lu_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,block_size):
            block_local?lis_opencl_block_jacobi_local_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,block_size):
            block_size?lis_opencl_block_jacobi_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,block_size):
            lis_opencl_fsai_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,fsai_cap);
        lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_PRECON,profile_started);
        if(!accepted){
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native %s setup rejected; using CPU for this solve\n",
                block_ilu0?"block ILU0":block_lu?"block LU":block_size?"block Jacobi":"FSAI");
            lis_opencl_state_destroy(state);state->disabled=1;return 0;
        }
        diagonal=NULL;
    }
    if (ilu && partitioned) {
        LIS_ILUT_RAS_EXPORT packed={0};
        lis_opencl_profile_begin(&state->profile);
        profile_started=lis_opencl_profile_now(&state->profile);
        accepted=lis_mfamg_ilutp_ras_export(solver,&packed) &&
            packed.n==A->n && lis_opencl_partition_setup(state,&packed) &&
            state->ilu.isai_enabled && state->ilu.isai_storage<=1;
        if(accepted && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: native partition ISAI domains=%d rows=%d L=%d U=%d swaps=%d\n",
                    packed.domains,packed.n,packed.nnz[0],packed.nnz[1],packed.swaps);
        lis_ilut_ras_export_destroy(&packed);
        lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_PRECON,profile_started);
        if(!accepted) {lis_opencl_state_destroy(state);state->disabled=1;return 0;}
    } else if (ilu) {
        LIS_PRECON pc=ilu_solver->precon;

        uint16_t **hl=NULL,**hu=NULL;
        const int16_t *sl=NULL,*su=NULL;
        int fp32=!!(pc->ilutp_fp32_l || pc->ilutp_fp32_u);
        if(pc->ilut_ras) {
            LIS_ILUTP_DISJOINT_EXPORT v={0};
            const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
            /* Explicit direct RAS only. Neither overlap nor Schur can
             * be represented by this block-diagonal triangular layout. */
            if(composite || auto_precon || parilut_fill || !solver->ilut_ras_view || tns_degree>=0 ||
               (isai && strcmp(isai,"0")) ||
               lis_ilutp_ras_export_disjoint(solver,&v))return 0;
            lis_opencl_profile_begin(&state->profile);
            profile_started=lis_opencl_profile_now(&state->profile);
            accepted=lis_opencl_ilu_setup(state,v.n,
                v.L->nnz,v.L->index,v.L->value,v.U->nnz,v.U->index,v.U->value,
                v.diag,v.perm,v.colperm,v.row_scale,v.col_scale);
            if(accepted && lis_opencl_verbose())
                fprintf(stderr,"LIS OpenCL: direct RAS factor upload domains=%d epoch=%llu\n",
                    (int)v.domains,(unsigned long long)v.factor_epoch);
            lis_ilutp_ras_export_disjoint_destroy(&v);
            lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_PRECON,profile_started);
        } else {
#ifdef _OPENMP
        /* Preserve the native serial triangular semantics. */
        if (omp_get_max_threads()!=1) return 0;
#endif
        if (!pc->L || !pc->U || !pc->D || pc->L->n!=A->n ||
            pc->U->n!=A->n || pc->D->n!=A->n ||
            pc->L->bs!=1 || pc->U->bs!=1 ||
            pc->ilut_ras || (pc->bptr && pc->L->factor_blocks!=1) ||
            (fp32 && (!pc->ilutp_fp32_l || !pc->ilutp_fp32_u || !pc->ilut_perm || pc->half)) ||
            (pc->half && pc->ilutp_colperm && pc->ilutp_symbolic_factor) ||
            pc->ilut_apply_active || ilu_solver->ilut_schur ||
            (composite && (pc->half || fp32 || pc->ilutp_symbolic_factor)) ||
            (pc->ilutp_symbolic_factor && !pc->ilutp_symbolic_valid))
            return 0;
        if((tns_degree>=0 || parilut_fill || auto_precon) && (pc->half || fp32 || pc->ilut_perm || pc->ilutp_colperm ||
           pc->ilut_row_scale || pc->ilut_col_scale || pc->ilutp_symbolic_factor))return 0;
        if (pc->half && !lis_opencl_half_ilu_export(pc,&hl,&hu,&sl,&su)) return 0;
        lis_opencl_profile_begin(&state->profile);
        profile_started=lis_opencl_profile_now(&state->profile);
        if(auto_multi)accepted=1; /* All setup belongs to the measured private trials. */
        else if(parilut_fill)accepted=lis_opencl_parilut_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,parilut_fill);
        else accepted=lis_opencl_ilu_setup_packed(state,A->n,
            pc->L->nnz,pc->L->index,pc->L->value,
            pc->U->nnz,pc->U->index,pc->U->value,pc->D->value,
            pc->ilut_perm,pc->ilutp_colperm,pc->ilut_row_scale,pc->ilut_col_scale,
            pc->ilutp_fp32_l,pc->ilutp_fp32_u,hl,hu,sl,su);
        if(accepted && tns_degree>=0)accepted=lis_opencl_tns_prepare(state,tns_degree);
        if(accepted && auto_precon && !auto_multi)accepted=lis_opencl_precon_auto_cached(state,solver,r->value,budget,auto_precon);
        if(accepted && !composite && !auto_multi && lis_opencl_ilu_cpu_preferred(state,A,pc,r->value)!=0) accepted=0;
        lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_PRECON,profile_started);
        }
        if (!accepted) {
            lis_opencl_state_destroy(state);
            state->disabled=1;
            return 0;
        }
    }
    if (amg) {
        lis_opencl_mfamg_view view;
        if (!lis_opencl_mfamg_export(amg_solver,&view) || (composite && (view.star_core || view.sa))) {
            if(composite) {lis_opencl_state_destroy(state);state->disabled=1;}
            if(lis_opencl_verbose())
                fprintf(stderr,"LIS OpenCL: not offloaded: MFAMG hierarchy has no device form "
                        "(grouped smoothing, dense coarse level above 64 rows, or unsupported storage)\n");
            return 0;
        }
        lis_opencl_profile_begin(&state->profile);
        profile_started=lis_opencl_profile_now(&state->profile);
        accepted=lis_opencl_amg_setup(state,&view);
        if(accepted && composite) {
            /* No host coarse solve, and no silently substituted factors. */
            accepted=state->ilu.isai_enabled &&
                (state->amg.sparse_passes || state->amg.coarse_kernel);
            if(accepted) {
                state->composite_isai=1;
                if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native MFAMG+ISAI selected levels=%d smooth_steps=%d\n",state->amg.nlevels,state->amg.smooth_steps);
            }
        }
        lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_PRECON,profile_started);
        if (!accepted) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: MFAMG device setup failed; using CPU\n");
            lis_opencl_state_destroy(state);
            state->disabled=1;
            return 0;
        }
    }
    lis_opencl_profile_begin(&state->profile);
    profile_started=lis_opencl_profile_now(&state->profile);
    if(basis_explicit) {
        basis_options.lazy=solver->krylov_lazy;
        basis_options.cap_configured=solver->opencl_krylov_lazy_cap_configured;
        basis_options.max_bytes=solver->opencl_krylov_lazy_max_bytes;
        basis_options.print=!!(output&LIS_PRINT_OUT);
        basis_options.history_out=basis_output?solver->rhistory:NULL;
        basis=&basis_options;
    }
    if(auto_fsai)
        accepted=lis_opencl_adaptive_fsai_trial(state,solver,r->value,diagonal,budget,!strcmp(auto_precon,"fsai-cache"),&iter,&resid,basis);
    else if(auto_multi)
        accepted=lis_opencl_adaptive_multi_trial(state,solver,r->value,budget,!strcmp(auto_precon,"multi-cache"),&iter,&resid,basis);
    else if (method >= 2) {
        accepted = lis_opencl_gmres_trial_with_policy(state,A->n,A->nnz,A->ptr,A->index,A->value,
            solver->b->value,r->value,diagonal,solver->x->value,solver->bnrm,
            solver->tol,budget,
            solver->options[LIS_OPTIONS_RESTART],&iter,&resid,basis);
        if(accepted && basis_output && solver->rhistory) {
            int k;
            for(k=1;k<=iter;++k)lis_print_rhistory(A->comm,k,solver->rhistory[k]);
        }
    }
    else {
        state->slow_limit=method==0?(int)(solver->projected_maxiter>=0?solver->projected_maxiter:
            amg && solver->mfamg_smoothed_aggregation?300:0):0;
        accepted = lis_opencl_krylov_trial(state,method,A->n,A->nnz,A->ptr,A->index,A->value,
            solver->b->value,r->value,diagonal,solver->x->value,solver->bnrm,
            solver->tol,budget,&iter,&resid);
    }
    lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_TRIAL,profile_started);
    if(!accepted && method==0 && state->slow_iter) {
        /* Not a device failure: the CPU would converge just as slowly. */
        if(lis_opencl_verbose())fprintf(stderr,
            "LIS OpenCL: CG given up after %d iterations, projected count exceeds %d\n",iter,state->slow_limit);
        solver->retcode=LIS_MAXITER;solver->iter=iter;solver->resid=resid;solver->ptime=0.;
        return 1;
    }
    if(accepted==LIS_OPENCL_ADAPTIVE_RECOVERED){
        /* A correct resident baseline is not a successful comparison.
         * Do not publish profile/tuning/decision cache or the ordinary
         * resident performance marker. Destroy the failed device state. */
        state->profile.accepted=0;
        lis_opencl_state_destroy(state);state->disabled=1;
        solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0.;
        ++lis_opencl_certifications;
        if(lis_opencl_verbose())fprintf(stderr,
            "LIS OpenCL: adaptive baseline recovered policy=%s baseline=%s iterations=%d residual=%.17g comparison=incomplete\n",
            auto_multi?"multi":"FSAI",auto_multi?"exact":"jacobi",iter,resid);
        return 1;
    }
    state->profile.accepted=accepted;
    if (!accepted) {
        lis_opencl_state_destroy(state);
        state->disabled = 1;
        if (lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: %s trial rejected; retrying on CPU (GPU budget=%d)\n",name,budget);
        return 0;
    }
    solver->retcode = LIS_SUCCESS;
    solver->iter = iter;
    solver->resid = resid;
    solver->ptime = 0.0;
    if(auto_precon && state->precon_choice.ready && iter>0 &&
       (!strcmp(auto_precon,"tns-cache") || !strcmp(auto_precon,"tns-revalidate") ||
        !strcmp(auto_precon,"isai-cache") || !strcmp(auto_precon,"parilut-cache"))){
        int selected=state->ilu.tns_enabled || state->ilu.isai_enabled || state->ilu.parilut_enabled;
        size_t applications=state->ilu.isai_enabled?state->ilu.isai_applies:
            state->ilu.tns_enabled?state->ilu.tns_applies:state->ilu.direct_applies;
        if(state->precon_choice.selected==selected && applications>0){
            state->precon_choice.certified=1;state->precon_choice.iterations=iter;
        }
    }
    if(block_ilu0 && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native block ILU0 certified dof=%d iterations=%d applications=%zu level_launches=%zu\n",block_size,iter,state->block_ilu0.applies,state->block_ilu0.launches);
    else if(block_lu && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native block LU certified dof=%d iterations=%d applications=%zu spmv_launches=%zu\n",block_size,iter,state->fsai.applies,state->fsai.launches);
    else if(block_size && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: native block Jacobi certified dof=%d iterations=%d applications=%zu\n",block_size,iter,state->fsai.applies);
    else if(auto_multi && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive multi certified iterations=%d\n",iter);
    else if(auto_fsai && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive FSAI certified iterations=%d\n",iter);
    else if(auto_precon && (!strcmp(auto_precon,"parilut") || !strcmp(auto_precon,"parilut-cache")) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive ParILUT certified selected=%s applications=%zu\n",
            state->ilu.parilut_enabled?"parilut":"exact",state->ilu.direct_applies);
    else if(auto_precon && (!strcmp(auto_precon,"isai") || !strcmp(auto_precon,"isai-cache")) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive ISAI certified selected=%s applications=%zu\n",
            state->ilu.isai_enabled?"isai":"exact",state->ilu.isai_enabled?state->ilu.isai_applies:state->ilu.direct_applies);
    else if(auto_precon && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: adaptive precon certified selected=%s applications=%zu\n",
            state->ilu.tns_enabled?"tns":"exact",state->ilu.tns_enabled?state->ilu.tns_applies:state->ilu.direct_applies);
    ++lis_opencl_certifications;
    if (lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: resident %s certified in %d iterations\n",name,iter);
    return 1;
}

int lis_opencl_try_cg(LIS_SOLVER solver,LIS_VECTOR r)
{ return lis_opencl_try_krylov(solver,r,0); }

int lis_opencl_try_bicgstab(LIS_SOLVER solver,LIS_VECTOR r)
{ return lis_opencl_try_krylov(solver,r,1); }

int lis_opencl_try_gmres(LIS_SOLVER solver,LIS_VECTOR r,int flexible)
{ return lis_opencl_try_krylov(solver,r,flexible ? 3 : 2); }

/* Experimental serial GCRO-DR: identity or fixed Jacobi.
 * The snapshot preserves U and ZU=M^-1 U as distinct native vectors.
 * Other preconditioners remain on the existing CPU path.
 */
extern int lis_opencl_harmonic_select(int,int,const double *,const double *,int,double *);

static int lis_opencl_recycle_composite_requested(LIS_SOLVER solver)
{
    const char *combine=getenv("LIS_OPENCL_RECYCLE_MFAMG_ISAI");
    const char *partition=getenv("LIS_OPENCL_MFAMG_PARTITION_ISAI");
    const char *recycle=getenv("LIS_OPENCL_RECYCLE");
    const char *composite=getenv("LIS_OPENCL_MFAMG_COMPOSITE_ISAI");
    const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
    const char *ls=getenv("LIS_OPENCL_ISAI_LS");
    const char *storage=getenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE");
    const char *correction=getenv("LIS_OPENCL_ISAI_RESIDUAL_CORRECTION");
    const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
    const char *adaptive=getenv("LIS_OPENCL_ADAPTIVE");
    return solver && solver->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_FGCRODR &&
        solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG_ILUTP &&
        (!partition || !strcmp(partition,"0")) &&
        combine && !strcmp(combine,"1") && recycle && !strcmp(recycle,"1") &&
        composite && !strcmp(composite,"1") && isai && !strcmp(isai,"1") &&
        ls && (!strcmp(ls,"1") || !strcmp(ls,"2")) &&
        (!storage || !strcmp(storage,"fp64") || !strcmp(storage,"fp32")) &&
        (!correction || !strcmp(correction,"0")) &&
        (!cmd || !strcmp(cmd,"0")) && adaptive && !strcmp(adaptive,"0") &&
        !getenv("LIS_OPENCL_DEVICES") && !lis_opencl_recycle_precon_selector_active() &&
        !getenv("LIS_OPENCL_PARILUT_FILL") && !getenv("LIS_OPENCL_FSAI_CAP") &&
        !getenv("LIS_OPENCL_ILU_TNS_DEGREE") &&
        lis_opencl_current_scope && lis_opencl_current_scope->precision==0 &&
        !lis_opencl_performance_auto() && lis_opencl_requested();
}

static int lis_opencl_gcrodr_requested(LIS_SOLVER solver)
{
    const char *enabled=getenv("LIS_OPENCL_RECYCLE");
    const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
    const char *tns=getenv("LIS_OPENCL_ILU_TNS_DEGREE");
    const char *fsai=getenv("LIS_OPENCL_FSAI_CAP");
    if(solver && solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG_ILUTP) {
        int ok=lis_opencl_recycle_composite_requested(solver);
        if(!ok && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: MFAMG+ISAI with recycling unsupported; using CPU\n");
        return ok;
    }
    if(getenv("LIS_OPENCL_PARILUT_FILL") || lis_opencl_recycle_precon_selector_active())return 0;
    if(fsai) {
        const char *combine=getenv("LIS_OPENCL_RECYCLE_FSAI"),*cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        if(!combine || strcmp(combine,"1") || lis_native_isai_option(fsai,-1,1,LIS_NATIVE_FSAI_CAP)<0 ||
           tns || (isai && strcmp(isai,"0")) || (cmd && strcmp(cmd,"0")) ||
           !solver || solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR ||
           solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_JACOBI ||
           !lis_opencl_current_scope || lis_opencl_current_scope->precision!=0 ||
           getenv("LIS_OPENCL_DEVICES") || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1)) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native FSAI with recycling unsupported; using CPU\n");
            return 0;
        }
    }
    if(tns) {
        const char *combine=getenv("LIS_OPENCL_RECYCLE_TNS");
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER"),*batch=getenv("LIS_OPENCL_ILU_BATCH_LEVELS");
        if(!combine || strcmp(combine,"1") || lis_native_isai_option(tns,-1,0,16)<0 ||
           (isai && strcmp(isai,"0")) || (cmd && strcmp(cmd,"0")) || (batch && strcmp(batch,"0")) ||
           !solver || solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR ||
           solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_ILUT ||
           !lis_opencl_current_scope || lis_opencl_current_scope->precision!=0 ||
           getenv("LIS_OPENCL_DEVICES") || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1)) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native TNS with recycling unsupported; using CPU\n");
            return 0;
        }
    }
    /* A flexible physical Z basis can carry historically applied ISAI
     * directions. Fixed GCRO-DR must never substitute an approximate
     * operator for the native CPU preconditioner. Explicit combined
     * opt-in; initial scope is plain serial FP64 FGCRO-DR + ILUT only. */
    if(isai && strcmp(isai,"0")) {
        const char *combine=getenv("LIS_OPENCL_RECYCLE_ISAI");
        if(strcmp(isai,"1") || !combine || strcmp(combine,"1") || !solver ||
           solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR ||
           solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_ILUT ||
           !lis_opencl_current_scope || lis_opencl_current_scope->precision!=0 ||
           getenv("LIS_OPENCL_DEVICES") || lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1)) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: native ISAI with recycling unsupported; using CPU\n");
            return 0;
        }
    }
    return enabled && !strcmp(enabled,"1") && lis_opencl_requested() &&
        lis_opencl_current_scope && lis_opencl_current_scope->precision>=0 &&
        lis_opencl_current_scope->precision<=2 && solver &&
        ((!getenv("LIS_OPENCL_DEVICES") && lis_opencl_current_scope->precision==0) ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_NONE ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_JACOBI) &&
        (solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_NONE ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_JACOBI ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILU ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG);
}

/* Check the same device-payload policy before detached host candidate
 * vectors are allocated by the flexible solver. */
int lis_opencl_recycle_candidate_allowed(LIS_SOLVER solver,int target)
{
    LIS_MATRIX A;
    if(!lis_opencl_gcrodr_requested(solver) || lis_opencl_current_scope->state.disabled)return 0;
    A=solver->A;
    if(!A || A->matrix_type!=LIS_MATRIX_CSR || A->is_splited || A->np!=A->n ||
       target<=0 || !lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],
                                           getenv("LIS_OPENCL_TRIAL_MAXITER")))return 0;
    if(!lis_opencl_recycle_workspace_ok(A->n,A->nnz,solver->options[LIS_OPTIONS_RESTART],target)) {
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: recycle workspace budget exceeded; using CPU\n");
        return 0;
    }
    return 1;
}

void lis_opencl_gcrodr_prepare(LIS_SOLVER solver)
{
    if(lis_opencl_gcrodr_requested(solver)) lis_opencl_current_scope->cpu_only_spmv=1;
}

/* Reuse the qualified triangular kernels, restricting the first
 * recycling integration to plain scalar factors and native serial
 * triangular semantics. No pilot or automatic precision substitution. */
static int lis_opencl_recycle_setup_ilu(lis_opencl_state *state,LIS_SOLVER solver)
{
    LIS_PRECON pc=solver->precon;
    int n=solver->A->n;
#ifdef _OPENMP
    if(omp_get_max_threads()!=1) return 0;
#endif
    if(!pc || !pc->L || !pc->U || !pc->D || !pc->D->value ||
       pc->L->n!=n || pc->U->n!=n || pc->D->n!=n ||
       pc->L->bs!=1 || pc->U->bs!=1 || pc->half || pc->ilut_ras ||
       pc->ilut_perm || pc->ilutp_colperm || pc->ilut_row_scale || pc->ilut_col_scale ||
       pc->ilutp_fp32_l || pc->ilutp_fp32_u || pc->ilut_apply_active ||
       solver->ilut_schur || pc->ilutp_symbolic_factor) return 0;
    if(!lis_opencl_ilu_setup_packed(state,n,
        pc->L->nnz,pc->L->index,pc->L->value,
        pc->U->nnz,pc->U->index,pc->U->value,pc->D->value,
        NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL))return 0;
    {
        const char *tns=getenv("LIS_OPENCL_ILU_TNS_DEGREE");
        if(tns) {
            /* The dispatch guard permits only flexible physical recycling.
             * Keep a backstop here to avoid substituting M for fixed GCRO. */
            if(solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR ||
               !lis_opencl_tns_prepare(state,lis_native_isai_option(tns,-1,0,16)))return 0;
        }
    }
    return 1;
}

/* Use the established exporter; grouped/unsupported hierarchies stay
 * native. The callback remains valid only during the enclosing solve. */
static int lis_opencl_recycle_setup_mfamg(lis_opencl_state *state,LIS_SOLVER solver)
{
    lis_opencl_mfamg_view view;
    if(!lis_opencl_mfamg_export(solver,&view)) return 0;
    return lis_opencl_amg_setup(state,&view);
}

static int lis_opencl_recycle_setup_composite(lis_opencl_state *state,LIS_SOLVER solver)
{
    LIS_SOLVER amg=NULL,ilu=NULL;
    LIS_PRECON pc;
    lis_opencl_mfamg_view view;
    int n=solver->A->n,ok;
    double started;
#ifdef _OPENMP
    if(omp_get_max_threads()!=1)return 0;
#endif
    if(!lis_opencl_recycle_composite_requested(solver) || solver->A->is_scaled ||
       !lis_opencl_mfamg_ilutp_children(solver,&amg,&ilu) ||
       !lis_opencl_mfamg_export(amg,&view) || view.star_core || view.sa)return 0;
    pc=ilu->precon;
    if(!pc || !pc->L || !pc->U || !pc->D || !pc->D->value ||
       pc->L->n!=n || pc->U->n!=n || pc->D->n!=n ||
       pc->L->bs!=1 || pc->U->bs!=1 || pc->half || pc->ilut_ras ||
       pc->ilutp_fp32_l || pc->ilutp_fp32_u || pc->ilut_apply_active ||
       ilu->ilut_schur || pc->ilutp_symbolic_factor)return 0;
    state->cache_allowed=0;
    lis_opencl_profile_begin(&state->profile);
    started=lis_opencl_profile_now(&state->profile);
    ok=lis_opencl_ilu_setup_packed(state,n,
        pc->L->nnz,pc->L->index,pc->L->value,
        pc->U->nnz,pc->U->index,pc->U->value,pc->D->value,
        pc->ilut_perm,pc->ilutp_colperm,pc->ilut_row_scale,pc->ilut_col_scale,
        NULL,NULL,NULL,NULL,NULL,NULL) &&
        state->ilu.isai_enabled && state->ilu.isai_storage<=1 &&
        lis_opencl_amg_setup(state,&view) &&
        (state->amg.sparse_passes || state->amg.coarse_kernel);
    lis_opencl_profile_stop(&state->profile,LIS_CL_PROF_PRECON,started);
    if(!ok)return 0;
    state->composite_isai=1;
    if(lis_opencl_verbose())fprintf(stderr,
        "LIS OpenCL: native MFAMG+ISAI selected levels=%d smooth_steps=%d\n",
        state->amg.nlevels,state->amg.smooth_steps);
    return 1;
}

/* Multi-device recycling is deliberately limited to identity/Jacobi.
 * The partitioned operator is attached only for the lifetime of a trial. */
static int lis_opencl_recycle_multi_setup(lis_opencl_recycle_export *snap,
    lis_opencl_multi_adapter *a,LIS_MATRIX A)
{
    const char *devices=getenv("LIS_OPENCL_DEVICES");
    long ord[LIS_OPENCL_MULTI_LIMIT];
    if(!devices || lis_opencl_current_scope->precision!=0)return 1;
    if(!lis_opencl_multi_parse(devices,ord))return 0;
    a->multi=&lis_opencl_current_scope->multi;
    a->n=A->n;a->nnz=A->nnz;a->ptr=A->ptr;a->idx=A->index;a->val=A->value;a->selection=devices;
    snap->op.ctx=a;snap->op.multiply=lis_opencl_multi_multiply;
    return 1;
}

int lis_opencl_try_gcrodr(LIS_SOLVER solver,LIS_VECTOR r,int target,double bnrm)
{
    LIS_MATRIX A;
    lis_opencl_state *state;
    lis_opencl_recycle_export snap={0};
    lis_opencl_multi_adapter multi={0};
    const double *seed[LIS_OPENCL_GMRES_LIMIT],*seedw[LIS_OPENCL_GMRES_LIMIT];
    double *zc[LIS_OPENCL_GMRES_LIMIT],*cc[LIS_OPENCL_GMRES_LIMIT],*uc[LIS_OPENCL_GMRES_LIMIT];
    const double *diagonal=NULL;
    double resid;
    int i,old,iter,budget,accepted,ilu,amg;
    /* Both precision paths must use the caller's fixed residual scale. */
    if(!lis_opencl_gcrodr_requested(solver) || !isfinite(bnrm) ||
       bnrm<=0. || bnrm!=solver->bnrm) return 0;
    A=solver->A;
    if(!A || !r || !solver->x || !solver->b || !solver->precon ||
       solver->precon->precon_type!=solver->options[LIS_OPTIONS_PRECON] ||
       solver->options[LIS_OPTIONS_ADDS] ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_OUTPUT]!=LIS_PRINT_NONE ||
       solver->options[LIS_OPTIONS_MAXITER_NO_IMP]!=0 ||
       (solver->options[LIS_OPTIONS_CONV_COND]!=LIS_CONV_COND_NRM2_R &&
        solver->options[LIS_OPTIONS_CONV_COND]!=LIS_CONV_COND_NRM2_B) ||
       solver->monitor || solver->convergence || solver->nullspace_dim ||
       solver->left_nullspace_dim || lis_opencl_near_nullspace_blocks(solver) ||
       solver->precision!=LIS_PRECISION_DOUBLE ||
       A->matrix_type!=LIS_MATRIX_CSR || A->is_splited || A->np!=A->n ||
       r->n!=A->n || solver->x->n!=A->n || solver->b->n!=A->n ||
       target<=0 || target>=A->n || target>=solver->options[LIS_OPTIONS_RESTART] ||
       solver->options[LIS_OPTIONS_RESTART]>LIS_OPENCL_GMRES_LIMIT ||
       solver->recycle_alloc!=target || !solver->recycle_u ||
       !solver->recycle_zu || !solver->recycle_c) return 0;
    if(solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_JACOBI) {
        if(!solver->precon->D || solver->precon->D->n!=A->n || !solver->precon->D->value) return 0;
        diagonal=solver->precon->D->value;
    }
    ilu=solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILU ||
        solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT;
    amg=solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG;
    old=solver->recycle_valid?solver->recycle_dim:0;
    if(old<0 || old>target) return 0;
    for(i=0;i<target;++i) {
        if(!solver->recycle_u[i] || !solver->recycle_zu[i] || !solver->recycle_c[i] ||
           !solver->recycle_u[i]->value || !solver->recycle_zu[i]->value ||
           !solver->recycle_c[i]->value) return 0;
        /* Native quality/refresh has already remapped U under the current preconditioner. */
        seed[i]=solver->recycle_zu[i]->value;
        seedw[i]=solver->recycle_u[i]->value;
        uc[i]=solver->recycle_u[i]->value;
        zc[i]=solver->recycle_zu[i]->value;cc[i]=solver->recycle_c[i]->value;
    }
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    if(!budget) return 0;
    state=&lis_opencl_current_scope->state;
    if(state->disabled) return 0;
    state->cache_allowed=1;
    if(!lis_opencl_recycle_candidate_allowed(solver,target))return 0;
    if((ilu && !lis_opencl_recycle_setup_ilu(state,solver)) ||
       (amg && !lis_opencl_recycle_setup_mfamg(state,solver))) {
        lis_opencl_state_destroy(state);state->disabled=1;return 0;
    }
    snap.capacity=target;snap.zu=zc;snap.c=cc;
    if(ilu || amg) {snap.w=uc;snap.seedw=seedw;snap.domain_pencil=1;}
    else snap.u=uc;
    if(!lis_opencl_recycle_multi_setup(&snap,&multi,A))return 0;
    if(lis_opencl_current_scope->precision>0)
        accepted=lis_opencl_fp32_serial_recycle_dispatch(solver,lis_opencl_current_scope->precision,1,diagonal,
            budget,target,old,seed,seedw,uc,zc,cc,&snap.count,&snap.updates,&snap.rejects,&iter,&resid);
    else accepted=lis_opencl_gmres_trial_recycle_export(state,A->n,A->nnz,A->ptr,A->index,A->value,
        solver->b->value,r->value,diagonal,solver->x->value,bnrm,solver->tol,budget,
        solver->options[LIS_OPTIONS_RESTART],&iter,&resid,old,seed,
        target,lis_opencl_harmonic_select,NULL,&snap);
    lis_opencl_multi_adapter_drop(&multi);
    if(!accepted) {
        lis_opencl_state_destroy(state);state->disabled=1;
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: GCRO-DR trial rejected; retrying on CPU\n");
        return 0;
    }
    state->profile.accepted=1;lis_opencl_recycle_hits+=state->recycle_cache_hits;
    /* No operation capable of failing follows the committed U/ZU/C snapshot. */
    solver->recycle_dim=snap.count;solver->recycle_valid=snap.count>0?LIS_TRUE:LIS_FALSE;
    if(snap.updates>0) {
        if(!old) {
            ++solver->recycle_builds;
            if(solver->recycle_builds==1 && solver->recycle_last_action==LIS_GCRODR_RECYCLE_NONE)
                solver->recycle_last_action=LIS_GCRODR_RECYCLE_BUILD;
        }
        solver->recycle_updates+=snap.updates-(old?0:1);
        solver->recycle_uses+=snap.updates;
    }
    solver->recycle_rejects+=snap.rejects;
    solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0;
    ++lis_opencl_certifications;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: resident GCRO-DR certified in %d iterations recycle=%d updates=%d\n",
        iter,snap.count,snap.updates);
    return 1;
}

/* FGCRO-DR uses physical harmonic Ritz directions and a separately
 * transported Arnoldi companion. The solver owns all output arrays. */
int lis_opencl_try_fgcrodr(LIS_SOLVER solver,LIS_VECTOR r,int target,int old,
    const double *const *seed,const double *const *seedw,
    double **w,double **z,double **c,int *count,int *updates,int *rejects)
{
    LIS_MATRIX A;
    lis_opencl_state *state;
    lis_opencl_recycle_export snap={0};
    lis_opencl_multi_adapter multi={0};
    const double *diagonal=NULL;
    double resid;
    int iter,budget,accepted;
    if(!lis_opencl_gcrodr_requested(solver)) return 0;
    A=solver->A;
    if(!A || !r || !solver->x || !solver->b || !solver->precon ||
       solver->precon->precon_type!=solver->options[LIS_OPTIONS_PRECON] ||
       solver->options[LIS_OPTIONS_ADDS] || solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_OUTPUT]!=LIS_PRINT_NONE ||
       solver->options[LIS_OPTIONS_MAXITER_NO_IMP]!=0 ||
       (solver->options[LIS_OPTIONS_CONV_COND]!=LIS_CONV_COND_NRM2_R &&
        solver->options[LIS_OPTIONS_CONV_COND]!=LIS_CONV_COND_NRM2_B) ||
       solver->monitor || solver->convergence || solver->nullspace_dim ||
       solver->left_nullspace_dim || lis_opencl_near_nullspace_blocks(solver) ||
       solver->precision!=LIS_PRECISION_DOUBLE || A->matrix_type!=LIS_MATRIX_CSR ||
       A->is_splited || A->np!=A->n || r->n!=A->n ||
       solver->x->n!=A->n || solver->b->n!=A->n ||
       target<=0 || target>=A->n || target>=solver->options[LIS_OPTIONS_RESTART] ||
       solver->options[LIS_OPTIONS_RESTART]>LIS_OPENCL_GMRES_LIMIT ||
       old<0 || old>target || !w || !z || !c || !count || !updates || !rejects) return 0;
    if(solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_JACOBI) {
        if(!solver->precon->D || solver->precon->D->n!=A->n || !solver->precon->D->value) return 0;
        diagonal=solver->precon->D->value;
    }
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    if(!budget) return 0;
    state=&lis_opencl_current_scope->state;
    if(state->disabled) return 0;
    state->cache_allowed=solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG_ILUTP;
    if(!lis_opencl_recycle_candidate_allowed(solver,target))return 0;
    if(solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG_ILUTP &&
       !lis_opencl_recycle_setup_composite(state,solver)) {
        lis_opencl_state_destroy(state);state->disabled=1;return 0;
    }
    if((solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILU ||
        solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT) &&
       !lis_opencl_recycle_setup_ilu(state,solver)) {
        lis_opencl_state_destroy(state);state->disabled=1;return 0;
    }
    if(solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG &&
       !lis_opencl_recycle_setup_mfamg(state,solver)) {
        lis_opencl_state_destroy(state);state->disabled=1;return 0;
    }
    {
        const char *fsai=getenv("LIS_OPENCL_FSAI_CAP");
        if(fsai) {
            if(!lis_opencl_fsai_setup(state,A->n,A->nnz,A->ptr,A->index,A->value,
                lis_native_isai_option(fsai,-1,1,LIS_NATIVE_FSAI_CAP))) {
                lis_opencl_state_destroy(state);state->disabled=1;return 0;
            }
            diagonal=NULL; /* actual M^-1 is G^T G, not native Jacobi */
        }
    }
    snap.capacity=target;snap.w=w;snap.zu=z;snap.c=c;snap.seedw=seedw;
    if(!lis_opencl_recycle_multi_setup(&snap,&multi,A))return 0;
    if(lis_opencl_current_scope->precision>0)
        accepted=lis_opencl_fp32_serial_recycle_dispatch(solver,lis_opencl_current_scope->precision,0,diagonal,
            budget,target,old,seed,seedw,w,z,c,&snap.count,&snap.updates,&snap.rejects,&iter,&resid);
    else accepted=lis_opencl_gmres_trial_recycle_export(state,A->n,A->nnz,A->ptr,A->index,A->value,
        solver->b->value,r->value,diagonal,solver->x->value,solver->bnrm,solver->tol,budget,
        solver->options[LIS_OPTIONS_RESTART],&iter,&resid,old,seed,
        target,lis_opencl_harmonic_select,NULL,&snap);
    lis_opencl_multi_adapter_drop(&multi);
    if(!accepted) {
        lis_opencl_state_destroy(state);state->disabled=1;
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: FGCRO-DR trial rejected; retrying on CPU\n");
        return 0;
    }
    state->profile.accepted=1;lis_opencl_recycle_hits+=state->recycle_cache_hits;
    *count=snap.count;*updates=snap.updates;*rejects=snap.rejects;
    solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0;
    ++lis_opencl_certifications;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: resident FGCRO-DR certified in %d iterations recycle=%d updates=%d\n",
        iter,snap.count,snap.updates);
    return 1;
}

#else /* USE_MPI: collective resident Krylov */
#include "lis_opencl_mpi.h"

static int lis_opencl_mpi_requested(int method)
{
    const char *enabled=getenv(method==0?"LIS_OPENCL_MPI_CG":method==1?"LIS_OPENCL_MPI_BICGSTAB":"LIS_OPENCL_MPI_GMRES");
    return lis_opencl_requested() && enabled && !strcmp(enabled,"1");
}

static void lis_opencl_mpi_prepare(int method)
{
    if(lis_opencl_current_scope && lis_opencl_mpi_requested(method))
        lis_opencl_current_scope->cpu_only_spmv=1;
}

static int lis_opencl_try_mpi_krylov(LIS_SOLVER solver,LIS_VECTOR r,int method)
{
    LIS_MATRIX A=solver->A;
    lis_opencl_state *state=lis_opencl_current_scope?&lis_opencl_current_scope->state:NULL;
    const double *diagonal=NULL;
    int precon=solver->options[LIS_OPTIONS_PRECON],iter,ok,votes[9],all[9],budget;
    int mode=lis_opencl_current_scope?lis_opencl_current_scope->precision:-1;
    double resid;
    const char *name=method==0?"CG":method==1?"BiCGSTAB":method==2?"GMRES":"FGMRES";
    /* All ranks enter the eligibility vote even when their environment
     * differs or a local scope allocation failed. */
    ok=lis_opencl_mpi_requested(method) && !getenv("LIS_OPENCL_FSAI_CAP") && !getenv("LIS_OPENCL_ILU_TNS_DEGREE") && (!getenv("LIS_OPENCL_ILU_NATIVE_ISAI") ||
        !strcmp(getenv("LIS_OPENCL_ILU_NATIVE_ISAI"),"0")) && state && !state->disabled && mode>=0 &&
        r && solver->x && solver->b && solver->precon &&
        solver->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
        solver->options[LIS_OPTIONS_OUTPUT]==LIS_PRINT_NONE &&
        !solver->options[LIS_OPTIONS_MAXITER_NO_IMP] &&
        (solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R ||
         solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B) &&
        (method!=1 || solver->options[LIS_OPTIONS_INIT_SHADOW_RESID]!=LIS_RANDOM) &&
        !solver->monitor && !solver->convergence && !solver->nullspace_dim &&
        !solver->left_nullspace_dim && !solver->near_nullspace_dim &&
        solver->precision==LIS_PRECISION_DOUBLE &&
        A->matrix_type==LIS_MATRIX_CSR && !A->is_splited &&
        A->np>=A->n && solver->x->n==A->n && solver->b->n==A->n && r->n==A->n &&
        solver->precon->precon_type==precon &&
        (precon==LIS_PRECON_TYPE_NONE ||
         (precon==LIS_PRECON_TYPE_JACOBI && !solver->options[LIS_OPTIONS_ADDS]));
    if(ok && precon==LIS_PRECON_TYPE_JACOBI) {
        ok=solver->precon->D && solver->precon->D->n==A->n && solver->precon->D->value;
        if(ok) diagonal=solver->precon->D->value;
    }
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    ok=ok && budget>0;
    votes[0]=!!ok;votes[1]=!lis_opencl_mpi_requested(method);
    votes[2]=method;votes[3]=-method;
    votes[4]=ok?precon:0;votes[5]=ok?-precon:0;
    votes[6]=budget;votes[7]=mode;votes[8]=-mode;
    if(MPI_Allreduce(votes,all,9,MPI_INT,MPI_MIN,A->comm)!=MPI_SUCCESS) return 0;
    budget=all[6];
    if(!all[1] && !lis_opencl_suspended && lis_opencl_current_scope)
        lis_opencl_current_scope->cpu_only_spmv=1;
    if(!all[0] || all[2]!=-all[3] || all[4]!=-all[5] || all[7]!=-all[8]) return 0;
    if(!(mode>0?lis_opencl_fp32_mpi_dispatch(solver,method,mode,diagonal,budget,&iter,&resid):
        method>=2?lis_opencl_mpi_gmres_trial(state,solver,r,method,diagonal,budget,&iter,&resid):
        lis_opencl_mpi_krylov_trial(state,solver,r,method,diagonal,budget,&iter,&resid))) {
        lis_opencl_state_destroy(state);state->disabled=1;
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: MPI resident %s rejected; collective CPU fallback rank=%d (GPU budget=%d)\n",name,(int)A->my_rank,budget);
        return 0;
    }
    solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0;
    return 1;
}
void lis_opencl_cg_prepare(LIS_SOLVER solver) { (void)solver;lis_opencl_mpi_prepare(0); }
void lis_opencl_bicgstab_prepare(void) { lis_opencl_mpi_prepare(1); }
void lis_opencl_gmres_prepare(LIS_SOLVER solver) { (void)solver;lis_opencl_mpi_prepare(2); }
int lis_opencl_try_cg(LIS_SOLVER s,LIS_VECTOR r) { return lis_opencl_try_mpi_krylov(s,r,0); }
int lis_opencl_try_bicgstab(LIS_SOLVER s,LIS_VECTOR r) { return lis_opencl_try_mpi_krylov(s,r,1); }
int lis_opencl_try_gmres(LIS_SOLVER s,LIS_VECTOR r,int flexible) { return lis_opencl_try_mpi_krylov(s,r,flexible?3:2); }

static int lis_opencl_mpi_recycle_requested(void)
{
    const char *recycle=getenv("LIS_OPENCL_RECYCLE"),*mpi=getenv("LIS_OPENCL_MPI_RECYCLE");
    const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
    if(getenv("LIS_OPENCL_ILU_TNS_DEGREE") || getenv("LIS_OPENCL_FSAI_CAP") || getenv("LIS_OPENCL_PARILUT_FILL") || lis_opencl_recycle_precon_selector_active())return 0;
    /* The existing collective eligibility vote rejects any incompatible rank. */
    if(isai && strcmp(isai,"0"))return 0;
    return lis_opencl_requested() && recycle && !strcmp(recycle,"1") &&
        mpi && !strcmp(mpi,"1");
}
/* Local predicate only: the caller votes before allocating detached vectors. */
int lis_opencl_recycle_candidate_allowed(LIS_SOLVER solver,int target)
{
    LIS_MATRIX A=solver->A;
    return A && lis_opencl_mpi_recycle_workspace_ok(A->n,A->np,A->nnz,
        solver->options[LIS_OPTIONS_RESTART],target);
}
void lis_opencl_gcrodr_prepare(LIS_SOLVER solver)
{
    int local=lis_opencl_mpi_recycle_requested(),any=0;
    if(MPI_Allreduce(&local,&any,1,MPI_INT,MPI_MAX,solver->A->comm)==MPI_SUCCESS &&
       any && lis_opencl_current_scope)lis_opencl_current_scope->cpu_only_spmv=1;
}
static int lis_opencl_try_mpi_recycle(LIS_SOLVER solver,LIS_VECTOR r,lis_opencl_mpi_recycle *recycle,int local_ok)
{
    LIS_MATRIX A=solver->A;lis_opencl_state *state=lis_opencl_current_scope?&lis_opencl_current_scope->state:NULL;
    const double *diagonal=NULL;
    int precon=solver->options[LIS_OPTIONS_PRECON],budget,iter,ok,i;
    int config[6],root[6],minbudget,precision=lis_opencl_current_scope?lis_opencl_current_scope->precision:-1;
    int accepted;
    double resid;
    ok=local_ok && lis_opencl_mpi_recycle_requested() && state && !state->disabled &&
       precision>=0 && precision<=2 && (precision>0 || !getenv("LIS_OPENCL_DEVICES")) &&
       r && solver->x && solver->b && solver->precon &&
       precon==solver->precon->precon_type && (precon==LIS_PRECON_TYPE_NONE || precon==LIS_PRECON_TYPE_JACOBI) &&
       !solver->options[LIS_OPTIONS_ADDS] && solver->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
       solver->options[LIS_OPTIONS_OUTPUT]==LIS_PRINT_NONE && !solver->options[LIS_OPTIONS_MAXITER_NO_IMP] &&
       (solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R ||
        solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B) &&
       !solver->monitor && !solver->convergence && !solver->nullspace_dim &&
       !solver->left_nullspace_dim && !solver->near_nullspace_dim && solver->precision==LIS_PRECISION_DOUBLE &&
       A->matrix_type==LIS_MATRIX_CSR && !A->is_splited && A->np>=A->n &&
       solver->x->n==A->n && solver->b->n==A->n && r->n==A->n &&
       recycle->target>0 && recycle->target<A->gn &&
       lis_opencl_recycle_candidate_allowed(solver,recycle->target) &&
       solver->options[LIS_OPTIONS_RESTART]<=LIS_MPI_RECYCLE_LIMIT &&
       recycle->old>=0 && recycle->old<=recycle->target && recycle->w && recycle->z && recycle->c;
    if(ok && precon==LIS_PRECON_TYPE_JACOBI) {
        ok=solver->precon->D && solver->precon->D->n==A->n && solver->precon->D->value;
        if(ok)diagonal=solver->precon->D->value;
    }
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    if(!lis_opencl_mpi_vote(A->comm,ok && budget>0))return 0;
    config[0]=recycle->target;config[1]=recycle->old;config[2]=recycle->fixed;
    config[3]=precon;config[4]=solver->options[LIS_OPTIONS_RESTART];config[5]=precision;memcpy(root,config,sizeof(root));
    if(MPI_Bcast(root,6,MPI_INT,0,A->comm)!=MPI_SUCCESS)return 0;
    ok=1;for(i=0;i<6;++i)if(config[i]!=root[i])ok=0;
    if(!lis_opencl_mpi_vote(A->comm,ok) ||
       MPI_Allreduce(&budget,&minbudget,1,MPI_INT,MPI_MIN,A->comm)!=MPI_SUCCESS)return 0;
    if(precision>0)accepted=lis_opencl_fp32_mpi_recycle_dispatch(solver,precision,recycle->fixed,diagonal,minbudget,
        recycle->target,recycle->old,recycle->seed,recycle->seedw,recycle->w,recycle->z,recycle->c,
        &recycle->count,&recycle->updates,&recycle->rejects,&iter,&resid);
    else accepted=lis_opencl_mpi_gmres_trial_recycle(state,solver,r,recycle->fixed?2:3,diagonal,minbudget,&iter,&resid,recycle);
    if(!accepted) {
        lis_opencl_state_destroy(state);state->disabled=1;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: MPI resident %s rejected; collective CPU fallback rank=%d (GPU budget=%d)\n",
            recycle->fixed?"GCRO-DR":"FGCRO-DR",(int)A->my_rank,minbudget);
        return 0;
    }
    solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0;
    return 1;
}
int lis_opencl_try_gcrodr(LIS_SOLVER solver,LIS_VECTOR r,int target,double bnrm)
{
    lis_opencl_mpi_recycle snap={0};
    const double *seed[LIS_MPI_RECYCLE_LIMIT],*seedw[LIS_MPI_RECYCLE_LIMIT];
    double *w[LIS_MPI_RECYCLE_LIMIT],*z[LIS_MPI_RECYCLE_LIMIT],*c[LIS_MPI_RECYCLE_LIMIT];
    int i,old=solver->recycle_valid?solver->recycle_dim:0;
    int ok=target>0 && target<=LIS_MPI_RECYCLE_LIMIT && solver->recycle_alloc==target &&
       old>=0 && old<=target && solver->recycle_u && solver->recycle_zu && solver->recycle_c;
    for(i=0;ok && i<target;++i) {
        ok=solver->recycle_u[i] && solver->recycle_zu[i] && solver->recycle_c[i];
        if(ok){w[i]=solver->recycle_u[i]->value;z[i]=solver->recycle_zu[i]->value;c[i]=solver->recycle_c[i]->value;
            seed[i]=z[i];seedw[i]=w[i];ok=w[i] && z[i] && c[i];}
    }
    snap.target=target;snap.old=old;snap.fixed=1;snap.seed=seed;snap.seedw=seedw;snap.w=w;snap.z=z;snap.c=c;
    /* Fold local scale mismatch into the existing collective eligibility vote.
     * Never return early on just one rank. */
    ok=ok && isfinite(bnrm) && bnrm>0. && bnrm==solver->bnrm;
    if(!lis_opencl_try_mpi_recycle(solver,r,&snap,ok))return 0;
    solver->recycle_dim=snap.count;solver->recycle_valid=snap.count>0?LIS_TRUE:LIS_FALSE;
    if(snap.updates) {
        if(!old) {
            ++solver->recycle_builds;
            if(solver->recycle_builds==1 && solver->recycle_last_action==LIS_GCRODR_RECYCLE_NONE)
                solver->recycle_last_action=LIS_GCRODR_RECYCLE_BUILD;
        }
        solver->recycle_updates+=snap.updates-(old?0:1);solver->recycle_uses+=snap.updates;
    }
    solver->recycle_rejects+=snap.rejects;
    return 1;
}
int lis_opencl_try_fgcrodr(LIS_SOLVER solver,LIS_VECTOR r,int target,int old,
    const double *const *seed,const double *const *seedw,double **w,double **z,double **c,
    int *count,int *updates,int *rejects)
{
    lis_opencl_mpi_recycle snap={0};
    snap.target=target;snap.old=old;snap.seed=seed;snap.seedw=seedw;snap.w=w;snap.z=z;snap.c=c;
    if(!lis_opencl_try_mpi_recycle(solver,r,&snap,count && updates && rejects))return 0;
    *count=snap.count;*updates=snap.updates;*rejects=snap.rejects;return 1;
}

#endif /* USE_MPI */

static int lis_opencl_dispatch_csr(LIS_MATRIX A, const LIS_SCALAR *x,
                                   LIS_SCALAR *y)
{
    lis_opencl_scope *scope=lis_opencl_current_scope;
#ifndef USE_MPI
    const char *devices=getenv("LIS_OPENCL_DEVICES");
    const int multi=devices!=NULL;
#else
    const int multi=0;
#endif
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    const int software_test=1;
#else
    const int software_test=0;
#endif
    if (!lis_opencl_requested() || (scope?scope->precision:lis_opencl_requested_precision(getenv("LIS_OPENCL_PRECISION")))!=0 ||
        A->is_splited || A->np < A->n ||
        !lis_opencl_generic_allowed(scope!=NULL,scope && scope->cpu_only_spmv,
            getenv("LIS_OPENCL_GENERIC_SPMV"),multi,software_test)) return 0;
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    /* The existing software-device MPI probe deliberately calls matvec
     * outside a solve. Production builds never allocate this state. */
    if(!scope) {
        lis_opencl_state temporary={0};
        int ok;
#ifdef USE_MPI
        if(lis_opencl_mpi_requested(0) || lis_opencl_mpi_requested(1) ||
           lis_opencl_mpi_requested(2)) return 0;
#else
        if(multi) return 0;
#endif
        ok=lis_opencl_csr_spmv_local(&temporary,A->n,A->np,A->nnz,A->ptr,
                                    A->index,A->value,x,y);
        if(ok && lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: local CSR SpMV completed\n");
        lis_opencl_report_spmv(&temporary);
        lis_opencl_state_destroy(&temporary);
        return ok;
    }
#endif
    if(!scope) return 0;
#ifndef USE_MPI
    if(multi) {
        if(A->np!=A->n) return 0;
        return lis_opencl_multi_spmv(&scope->multi,A->n,A->nnz,A->ptr,A->index,
                                     A->value,x,y,devices);
    }
#endif
    return lis_opencl_csr_spmv_local(&scope->state,A->n,A->np,A->nnz,A->ptr,
                                     A->index,A->value,x,y);
}
#ifndef USE_MPI
/* Explicit experimental block API only. Never borrow a solver scope or
 * bypass its CPU certification/fallback policy. Preserve the existing
 * sequential semantics for aliased vector storage. */
static int lis_opencl_block_overlap(const double *a,const double *b,size_t bytes)
{
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;
    return x<=y?y-x<bytes:x-y<bytes;
}
static int lis_opencl_block_policy(void)
{
    const char *on=getenv("LIS_OPENCL_BLOCK_SPMM"),*opencl=getenv("LIS_OPENCL");
    return on && !strcmp(on,"1") && opencl && !strcmp(opencl,"1") &&
       lis_opencl_requested() && !lis_opencl_current_scope && !getenv("LIS_OPENCL_DEVICES") &&
       lis_opencl_requested_precision(getenv("LIS_OPENCL_PRECISION"))==0;
}
static int lis_opencl_try_block_csr_state(lis_opencl_state *s,LIS_MATRIX A,LIS_INT nrhs,LIS_VECTOR X[],LIS_VECTOR Y[])
{
    double *x=NULL,*y=NULL;size_t bytes,count;
    uint64_t estimate,extra=0;
    int n,i,j,k,ok=0;
    size_t sizes[5];
    if(!s || s->disabled || !lis_opencl_block_policy() ||
       !A || A->label!=LIS_LABEL_MATRIX || A->status<=LIS_MATRIX_ASSEMBLING ||
       A->matrix_type!=LIS_MATRIX_CSR || A->is_splited || A->nprocs!=1 ||
       A->n<=0 || A->np!=A->n || A->nnz<=0 || A->n==INT_MAX ||
       nrhs<2 || nrhs>32 || !X || !Y)return 0;
    n=A->n;
    estimate=2*((uint64_t)(n+1)*sizeof(int)+(uint64_t)A->nnz*(sizeof(int)+sizeof(double)))+
       5*(uint64_t)n*nrhs*sizeof(double);
    if(estimate>UINT64_C(256)*1024*1024)return 0;
    bytes=(size_t)n*sizeof(double);count=(size_t)n*nrhs;
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)A->nnz*sizeof(int);
    sizes[2]=(size_t)A->nnz*sizeof(double);sizes[3]=sizes[4]=count*sizeof(double);
    /* Account for old allocations that survive while reserve replaces a
     * changed-size slot. Conservative even when only one is live at once. */
    for(i=0;i<5;++i)if(s->sizes[i]!=sizes[i])extra+=2*(uint64_t)s->sizes[i];
    if(extra>UINT64_C(256)*1024*1024-estimate)return 0;
    for(j=0;j<nrhs;++j)
        if(!X[j] || !Y[j] || !X[j]->value || !Y[j]->value ||
           X[j]->label!=LIS_LABEL_VECTOR || Y[j]->label!=LIS_LABEL_VECTOR ||
           X[j]->comm!=A->comm || Y[j]->comm!=A->comm ||
           X[j]->nprocs!=1 || Y[j]->nprocs!=1 ||
           X[j]->precision!=LIS_PRECISION_DEFAULT || Y[j]->precision!=LIS_PRECISION_DEFAULT ||
           X[j]->n!=n || Y[j]->n!=n || X[j]->np!=n || Y[j]->np!=n)return 0;
    for(j=0;j<nrhs;++j) {
        for(k=0;k<nrhs;++k)if(lis_opencl_block_overlap(Y[j]->value,X[k]->value,bytes))return 0;
        for(k=0;k<j;++k)if(lis_opencl_block_overlap(Y[j]->value,Y[k]->value,bytes))return 0;
    }
    x=malloc(count*sizeof(double));y=malloc(count*sizeof(double));
    if(!x || !y)goto done;
    for(i=0;i<n;++i)for(j=0;j<nrhs;++j)x[(size_t)i*nrhs+j]=X[j]->value[i];
    if(!lis_opencl_csr_spmm_staged(s,n,A->nnz,nrhs,A->ptr,A->index,A->value,x,y))goto done;
    for(i=0;i<n;++i)for(j=0;j<nrhs;++j)Y[j]->value[i]=y[(size_t)i*nrhs+j];
    ++s->block_spmm_calls;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: block SpMM completed rows=%d rhs=%d tile=4\n",n,(int)nrhs);
    if(lis_opencl_verbose() && (s->block_sell_calls || s->block_sell_fallbacks))
        fprintf(stderr,"LIS OpenCL: block SELL staged launches=%zu fallback=%zu builds=%zu refreshes=%zu\n",
            s->block_sell_calls,s->block_sell_fallbacks,s->sell_builds,s->sell_refreshes);
    ok=1;
done:
    free(x);free(y);return ok;
}

/* Explicit workspace ownership, not TLS reuse: nested solves/callbacks
 * cannot borrow block buffers. Only products in the block recurrence
 * can offload. Every physical residual is independently CPU evaluated. */
void *lis_opencl_block_solve_begin(void)
{
    return lis_opencl_block_policy()?calloc(1,sizeof(lis_opencl_state)):NULL;
}
void lis_opencl_block_solve_end(void *token)
{
    lis_opencl_state *s=token;
    if(!s)return;
    if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: block workspace launches=%zu CSR uploads=%zu\n",
        s->block_spmm_calls,s->matrix_uploads);
    if(lis_opencl_verbose() && (s->block_sell_calls || s->block_sell_fallbacks))
        fprintf(stderr,"LIS OpenCL: block SELL launches=%zu fallback=%zu builds=%zu refreshes=%zu\n",
            s->block_sell_calls,s->block_sell_fallbacks,s->sell_builds,s->sell_refreshes);
    lis_opencl_state_destroy(s);free(s);
}
/* v38b: opt-in resident CG/positive diagonal PCG trial. Reuse the
 * native small Cholesky solve and symmetrization via internal callbacks.
 * No recurrence vector crosses the bus until a final candidate is read.
 * Publish only if every RHS independently passes original CSR residual;
 * otherwise the existing CPU segment and rank recovery start unchanged. */
static int lis_opencl_block_event_done(lis_opencl_state *s,cl_event *event)
{
    cl_int status;
    int ok=*event && s->cl.clGetEventInfo(*event,CL_EVENT_COMMAND_EXECUTION_STATUS,
        sizeof(status),&status,NULL)==CL_SUCCESS && status==CL_COMPLETE;
    if(*event && s->cl.clReleaseEvent(*event)!=CL_SUCCESS)ok=0;
    *event=NULL;return ok;
}
static int lis_opencl_block_diag_apply(lis_opencl_state *s,cl_kernel kernel,int n,int k,
    cl_mem d,cl_mem r,cl_mem z,cl_event *event)
{
    size_t global=(size_t)n*k;
    return s->cl.clSetKernelArg(kernel,0,sizeof(cl_int),&n)==CL_SUCCESS &&
           s->cl.clSetKernelArg(kernel,1,sizeof(cl_int),&k)==CL_SUCCESS &&
           s->cl.clSetKernelArg(kernel,2,sizeof(cl_mem),&d)==CL_SUCCESS &&
           s->cl.clSetKernelArg(kernel,3,sizeof(cl_mem),&r)==CL_SUCCESS &&
           s->cl.clSetKernelArg(kernel,4,sizeof(cl_mem),&z)==CL_SUCCESS &&
           s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,NULL,0,NULL,event)==CL_SUCCESS && *event;
}
int lis_opencl_block_cg_trial(void *token,LIS_MATRIX a,int k,LIS_VECTOR b[],LIS_VECTOR x[],
    LIS_VECTOR r[],LIS_VECTOR invdiag,const double *bn,int budget,double tol,int *steps,
    LIS_INT (*small)(LIS_INT,const LIS_SCALAR *,const LIS_SCALAR *,LIS_SCALAR *),
    LIS_INT (*sym)(LIS_INT,LIS_SCALAR *))
{
    enum { X,R,P,Q,Z,D,C,NBUF };
    lis_opencl_state *s=token;
    cl_mem v[NBUF]={0},tmp;
    cl_kernel diag=NULL;
    cl_event event[2]={NULL,NULL};
    cl_int err;
    double g[32*32],h[32*32],next[32*32],coeff[32*32];
    double *host=NULL,*d=NULL,rel,norm,ax;
    const char *on=getenv("LIS_OPENCL_BLOCK_CG");
    int n,i,j,p,t,ok=0,checkpoint,iterations=0,started=0,retrying=0,certified;
    size_t sizes[3],bytes,cbytes,dbytes;
    uint64_t estimate;
    if(!on || strcmp(on,"1") || !s || s->disabled || !lis_opencl_block_policy() ||
       !a || a->n<=0 || a->n==INT_MAX || a->np!=a->n || a->nnz<=0 ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited ||
       a->nprocs!=1 || !lis_opencl_block_shape(a->n,k) || budget<=0 ||
       !small || !sym || !isfinite(tol) || tol<=0)return 0;
    n=a->n;
    bytes=(size_t)n*k*sizeof(double);cbytes=(size_t)k*k*sizeof(double);
    dbytes=(size_t)n*sizeof(double);
    estimate=2*((uint64_t)(n+1)*sizeof(int)+(uint64_t)a->nnz*(sizeof(int)+sizeof(double)))+
       6*(uint64_t)bytes+2*(uint64_t)dbytes+3*(uint64_t)cbytes;
    for(i=0;i<5;++i)estimate+=2*(uint64_t)s->sizes[i];
    estimate+=2*(uint64_t)s->reduction_bytes;
    if(estimate>UINT64_C(256)*1024*1024 || !a->ptr || !a->index || !a->value ||
       a->ptr[0]!=0 || a->ptr[n]!=a->nnz)return 0;
    for(i=0;i<n;++i)if(a->ptr[i]<0 || a->ptr[i]>a->ptr[i+1] || a->ptr[i+1]>a->nnz)return 0;
    for(i=0;i<a->nnz;++i)if(a->index[i]<0 || a->index[i]>=n || !isfinite(a->value[i]))return 0;
    /* A converged column is handled by the existing rank/scalar recovery. */
    for(j=0;j<k;++j){
        norm=0.;
        for(i=0;i<n;++i){
            if(!isfinite(x[j]->value[i]) || !isfinite(r[j]->value[i]))return 0;
            norm=hypot(norm,r[j]->value[i]);
        }
        rel=bn[j]>0.?norm/bn[j]:norm;
        if(!isfinite(rel) || rel<=tol)return 0;
    }
    lis_opencl_block_sell_budget(s,estimate);
    host=malloc(bytes);d=malloc(dbytes);
    if(!host || !d)goto done;
    if(!lis_opencl_state_init(s))goto done;
    started=1;
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)a->nnz*sizeof(int);
    sizes[2]=(size_t)a->nnz*sizeof(double);
    s->staged_structure_valid=0;
    for(i=0;i<3;++i)if(!lis_opencl_reserve(s,i,sizes[i]))goto done;
    if(!lis_opencl_upload_matrix(s,0,a->ptr) || !lis_opencl_upload_matrix(s,1,a->index) ||
       !lis_opencl_upload_matrix(s,2,a->value))goto done;
    for(i=0;i<NBUF;++i){
        size_t size=i==D?dbytes:i==C?cbytes:bytes;
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,size,NULL,&err);
        if(!v[i] || err!=CL_SUCCESS)goto done;
    }
    diag=lis_opencl_optional_kernel(s,"lis_block_diag",&err);
    if(!diag || err!=CL_SUCCESS)goto done;
    for(i=0;i<n;++i){
        d[i]=invdiag?invdiag->value[i]:1.;
        for(j=0;j<k;++j)host[(size_t)i*k+j]=x[j]->value[i];
    }
    if(s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,host,0,NULL,NULL)!=CL_SUCCESS ||
       s->cl.clEnqueueWriteBuffer(s->queue,v[D],CL_TRUE,0,dbytes,d,0,NULL,NULL)!=CL_SUCCESS)goto done;
    for(i=0;i<n;++i)for(j=0;j<k;++j)host[(size_t)i*k+j]=r[j]->value[i];
    if(s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,host,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_block_diag_apply(s,diag,n,k,v[D],v[R],v[P],&event[0]) ||
       !lis_opencl_block_gram(s,n,k,v[R],v[P],g) ||
       !lis_opencl_block_event_done(s,&event[0]))goto done;
    if((invdiag && sym(k,g)) || small(k,g,g,coeff))goto done;
    for(t=0;t<budget;++t){
        if(!lis_opencl_spmm4_device(s,n,k,v[P],v[Q],&event[0]) ||
           !lis_opencl_block_gram(s,n,k,v[P],v[Q],h) ||
           !lis_opencl_block_event_done(s,&event[0]) || small(k,h,g,coeff))goto done;
        if(s->cl.clEnqueueWriteBuffer(s->queue,v[C],CL_TRUE,0,cbytes,coeff,0,NULL,NULL)!=CL_SUCCESS ||
           !lis_opencl_block_axpy(s,n,k,1.,v[X],v[P],v[C],v[X],&event[0]) ||
           !lis_opencl_block_axpy(s,n,k,-1.,v[R],v[Q],v[C],v[R],&event[1]) ||
           !lis_opencl_block_gram(s,n,k,v[R],v[R],h) ||
           !lis_opencl_block_event_done(s,&event[0]) ||
           !lis_opencl_block_event_done(s,&event[1]))goto done;
        ++iterations;
        checkpoint=lis_opencl_block_cg_checkpoint(k,h,bn,tol,retrying,t+1==budget);
        if(checkpoint<0)goto done;
        if(checkpoint){
            if(s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,host,0,NULL,NULL)!=CL_SUCCESS ||
               s->cl.clFinish(s->queue)!=CL_SUCCESS)goto done;
            /* Independent physical certificate, before publication. A finite
             * miss may continue within the remaining original trial budget. */
            certified=1;
            for(j=0;j<k;++j){
                norm=0.;
                for(i=0;i<n;++i){
                    if(!isfinite(host[(size_t)i*k+j]))goto done;
                    ax=0.;
                    for(p=a->ptr[i];p<a->ptr[i+1];++p)
                        ax+=a->value[p]*host[(size_t)a->index[p]*k+j];
                    norm=hypot(norm,b[j]->value[i]-ax);
                }
                rel=bn[j]>0.?norm/bn[j]:norm;
                if(!isfinite(rel))goto done;
                if(rel>tol)certified=0;
            }
            if(certified){ok=1;break;}
            retrying=1;
        }
        /* Stop before numerical rank loss or budget exhaustion. */
        if(t+1==budget)goto done;
        if(!lis_opencl_block_diag_apply(s,diag,n,k,v[D],v[R],v[Z],&event[0]) ||
           !lis_opencl_block_gram(s,n,k,v[R],v[Z],next) ||
           !lis_opencl_block_event_done(s,&event[0]) ||
           (invdiag && sym(k,next)) || small(k,g,next,coeff))goto done;
        if(s->cl.clEnqueueWriteBuffer(s->queue,v[C],CL_TRUE,0,cbytes,coeff,0,NULL,NULL)!=CL_SUCCESS ||
           !lis_opencl_block_axpy(s,n,k,1.,v[Z],v[P],v[C],v[Z],&event[0]) ||
           s->cl.clFinish(s->queue)!=CL_SUCCESS || !lis_opencl_block_event_done(s,&event[0]))goto done;
        tmp=v[P];v[P]=v[Z];v[Z]=tmp;
        memcpy(g,next,cbytes);
        if(small(k,g,g,coeff))goto done;
    }
done:
    if(started && s->cl.clFinish(s->queue)!=CL_SUCCESS)ok=0;
    for(i=0;i<2;++i)if(event[i] && s->cl.clReleaseEvent(event[i])!=CL_SUCCESS)ok=0;
    if(diag && s->cl.clReleaseKernel(diag)!=CL_SUCCESS)ok=0;
    for(i=0;i<NBUF;++i)if(v[i] && s->cl.clReleaseMemObject(v[i])!=CL_SUCCESS)ok=0;
    if(ok){
        for(i=0;i<n;++i)for(j=0;j<k;++j)x[j]->value[i]=host[(size_t)i*k+j];
        *steps=iterations;
        s->block_spmm_calls+=(size_t)iterations;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: resident block %s certified rows=%d rhs=%d steps=%d\n",
            invdiag?"PCG":"CG",n,k,iterations);
    }else{
        /* Discard candidate; next native segment starts from unchanged X/R. */
        s->disabled=1;
        if(started && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: resident block trial rejected; unchanged CPU recovery\n");
    }
    free(host);free(d);return ok;
}

/* v38c identity or named fixed-diagonal resident Block FGMRES trial.
 * Full rank fixed-width blocks only. CPU handles arbitrary callbacks,
 * deflation and rejected restart sequences.
 * Reuse the native projected pivoted Givens QR; all large basis vectors
 * stay on device. Cholesky QR2 is guarded by explicit orthogonality. */
#define CL_BFG_K LIS_BLOCK_FGMRES_MAX_RHS
#define CL_BFG_M LIS_BLOCK_FGMRES_MAX_RESTART
#define CL_BFG_N (CL_BFG_K+CL_BFG_M)
typedef LIS_INT (*lis_cl_bfg_ls)(LIS_INT,LIS_INT,LIS_INT,
    LIS_SCALAR [CL_BFG_N][CL_BFG_M],LIS_SCALAR [CL_BFG_N][CL_BFG_K],
    LIS_SCALAR [CL_BFG_M][CL_BFG_K],LIS_INT *,LIS_INT *);
static _Thread_local unsigned long lis_cl_bfg_certifications;
unsigned long lis_opencl_block_fgmres_certified_count(void)
{ return lis_cl_bfg_certifications; }

/* Upper triangular Cholesky and inverse. Reject ill-conditioned Gram
 * rather than accepting an unreliable full-rank block. */
static int lis_cl_bfg_chol(int k,const double *g,double *r,double *inv)
{
    double scale=0.,v;int i,j,p;
    memset(r,0,(size_t)k*k*sizeof(double));
    memset(inv,0,(size_t)k*k*sizeof(double));
    for(i=0;i<k;++i)if(g[i*k+i]>scale)scale=g[i*k+i];
    if(!isfinite(scale) || scale<=0.)return 0;
    for(i=0;i<k;++i)for(j=i;j<k;++j){
        v=.5*g[i*k+j]+.5*g[j*k+i];
        for(p=0;p<i;++p)v-=r[p*k+i]*r[p*k+j];
        if(!isfinite(v))return 0;
        if(i==j){
            if(v/scale<=1e-12)return 0;
            r[i*k+i]=sqrt(v);
        }else r[i*k+j]=v/r[i*k+i];
        if(!isfinite(r[i*k+j]))return 0;
    }
    for(j=0;j<k;++j)for(i=j;i>=0;--i){
        v=i==j?1.:0.;
        for(p=i+1;p<=j;++p)v-=r[i*k+p]*inv[p*k+j];
        inv[i*k+j]=v/r[i*k+i];
        if(!isfinite(inv[i*k+j]))return 0;
    }
    return 1;
}
static int lis_cl_bfg_update(lis_opencl_state *s,int n,int k,double alpha,
    cl_mem base,cl_mem u,cl_mem c,const double *coef,cl_mem out)
{
    cl_event event=NULL;int ok;
    ok=s->cl.clEnqueueWriteBuffer(s->queue,c,CL_TRUE,0,(size_t)k*k*sizeof(double),
           coef,0,NULL,NULL)==CL_SUCCESS &&
       lis_opencl_block_axpy(s,n,k,alpha,base,u,c,out,&event) &&
       s->cl.clFinish(s->queue)==CL_SUCCESS && lis_opencl_block_event_done(s,&event);
    if(event){s->cl.clReleaseEvent(event);ok=0;}
    return ok;
}
static int lis_cl_bfg_qr(lis_opencl_state *s,int n,int k,cl_mem *w,cl_mem *q,
    cl_mem zero,cl_mem c,double *r)
{
    double g[CL_BFG_K*CL_BFG_K],r1[CL_BFG_K*CL_BFG_K],r2[CL_BFG_K*CL_BFG_K];
    double inv[CL_BFG_K*CL_BFG_K],v;cl_mem tmp;int i,j,p;
    if(!lis_opencl_block_gram(s,n,k,*w,*w,g) || !lis_cl_bfg_chol(k,g,r1,inv) ||
       !lis_cl_bfg_update(s,n,k,1.,zero,*w,c,inv,*q) ||
       !lis_opencl_block_gram(s,n,k,*q,*q,g) || !lis_cl_bfg_chol(k,g,r2,inv) ||
       !lis_cl_bfg_update(s,n,k,1.,zero,*q,c,inv,*w))return 0;
    tmp=*q;*q=*w;*w=tmp;
    if(!lis_opencl_block_gram(s,n,k,*q,*q,g))return 0;
    for(i=0;i<k;++i)for(j=0;j<k;++j){
        if(fabs(g[i*k+j]-(i==j?1.:0.))>1e-10)return 0;
        v=0.;for(p=0;p<k;++p)v+=r2[i*k+p]*r1[p*k+j];
        if(!isfinite(v))return 0;
        r[i*k+j]=v;
    }
    return 1;
}
int lis_opencl_block_fgmres_trial(void *token,LIS_MATRIX a,int k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_VECTOR r[],LIS_VECTOR invdiag,const double *bn,int budget,int restart,double tol,
    LIS_INT *directions,LIS_INT *batches,double *relative,lis_cl_bfg_ls least)
{
    lis_opencl_state *s=token;
    cl_mem v[CL_BFG_M/2+1]={0},z[CL_BFG_M/2]={0},w=NULL,zero=NULL,dx=NULL,dc=NULL,dd=NULL;
    cl_kernel diag_kernel=NULL;
    size_t diag_applies=0;
    cl_event event=NULL;cl_int err;
    double h[CL_BFG_N][CL_BFG_M]={{0}},f[CL_BFG_N][CL_BFG_K]={{0}};
    double hc[CL_BFG_N][CL_BFG_M],fc[CL_BFG_N][CL_BFG_K],y[CL_BFG_M][CL_BFG_K];
    double gram[CL_BFG_K*CL_BFG_K],coef[CL_BFG_K*CL_BFG_K],rel[CL_BFG_K];
    double *host=NULL,*res=NULL,norm,ax,previous[CL_BFG_K];
    LIS_INT perm[CL_BFG_M],rank;
    const char *on=getenv("LIS_OPENCL_BLOCK_FGMRES");
    int n,nb,t,i,j,p,l,pass,used=0,nv,converged,ok=0,started=0;
    int total=0,cycles=0,cap;
    size_t sizes[3],bytes,cbytes;uint64_t estimate;
    if(!on || strcmp(on,"1") || !s || s->disabled || !lis_opencl_block_policy() ||
       !a || a->n<=0 || a->n==INT_MAX || a->np!=a->n || a->nnz<=0 ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited ||
       a->nprocs!=1 || k<2 || k>CL_BFG_K || !lis_opencl_block_shape(a->n,k) ||
       budget<k || restart<k || restart>CL_BFG_M || !least ||
       !isfinite(tol) || tol<=0.)return 0;
    n=a->n;nb=(budget<restart?budget:restart)/k;
    if(nb>CL_BFG_M/k || (uint64_t)(nb+1)*k>(uint64_t)n)return 0;
    bytes=(size_t)n*k*sizeof(double);cbytes=(size_t)k*k*sizeof(double);
    estimate=2*((uint64_t)(n+1)*sizeof(int)+(uint64_t)a->nnz*(sizeof(int)+sizeof(double)))+
       (uint64_t)(nb+6)*bytes+3*(uint64_t)cbytes;
    if(invdiag)estimate+=(uint64_t)nb*bytes+(uint64_t)n*sizeof(double);
    for(i=0;i<5;++i)estimate+=2*(uint64_t)s->sizes[i];
    estimate+=2*(uint64_t)s->reduction_bytes;
    if(estimate>UINT64_C(256)*1024*1024 || !a->ptr || !a->index || !a->value ||
       a->ptr[0]!=0 || a->ptr[n]!=a->nnz)return 0;
    for(i=0;i<n;++i)if(a->ptr[i]<0 || a->ptr[i]>a->ptr[i+1] || a->ptr[i+1]>a->nnz)return 0;
    for(i=0;i<a->nnz;++i)if(a->index[i]<0 || a->index[i]>=n || !isfinite(a->value[i]))return 0;
    for(j=0;j<k;++j){
        norm=0.;
        for(i=0;i<n;++i){
            if(!isfinite(x[j]->value[i]) || !isfinite(r[j]->value[i]))return 0;
            norm=hypot(norm,r[j]->value[i]);
        }
        ax=bn[j]>0.?norm/bn[j]:norm;
        if(!isfinite(ax) || ax<=tol)return 0;
        previous[j]=ax;
    }
    lis_opencl_block_sell_budget(s,estimate);
    host=calloc((size_t)n*k,sizeof(double));res=malloc(bytes);
    if(!host || !res)goto done;
    if(!lis_opencl_state_init(s))goto done;
    started=1;
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)a->nnz*sizeof(int);
    sizes[2]=(size_t)a->nnz*sizeof(double);
    s->staged_structure_valid=0;
    for(i=0;i<3;++i)if(!lis_opencl_reserve(s,i,sizes[i]))goto done;
    if(!lis_opencl_upload_matrix(s,0,a->ptr) || !lis_opencl_upload_matrix(s,1,a->index) ||
       !lis_opencl_upload_matrix(s,2,a->value))goto done;
    zero=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,host,&err);
    if(!zero || err!=CL_SUCCESS)goto done;
    w=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(!w || err!=CL_SUCCESS)goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(!dx || err!=CL_SUCCESS)goto done;
    dc=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY,cbytes,NULL,&err);
    if(!dc || err!=CL_SUCCESS)goto done;
    for(t=0;t<=nb;++t){
        v[t]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(!v[t] || err!=CL_SUCCESS)goto done;
    }
    if(invdiag){
        dd=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
            (size_t)n*sizeof(double),invdiag->value,&err);
        if(!dd || err!=CL_SUCCESS)goto done;
        diag_kernel=lis_opencl_optional_kernel(s,"lis_block_diag",&err);
        if(!diag_kernel || err!=CL_SUCCESS)goto done;
        for(t=0;t<nb;++t){
            z[t]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(!z[t] || err!=CL_SUCCESS)goto done;
        }
    }
    for(i=0;i<n;++i)for(j=0;j<k;++j)host[(size_t)i*k+j]=x[j]->value[i];
    if(s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,bytes,host,0,NULL,NULL)!=CL_SUCCESS)goto done;
    for(i=0;i<n;++i)for(j=0;j<k;++j)res[(size_t)i*k+j]=r[j]->value[i];
    /* Each restart reuses the device basis allocations and current X.
     * Original CSR residual is recomputed on CPU at cycle boundaries.
     * The public iterate remains unchanged until every RHS certifies. */
    while(budget-total>=k){
    cap=(budget-total)/k;if(cap>nb)cap=nb;
    memset(h,0,sizeof(h));memset(f,0,sizeof(f));
    ++cycles;
    if(s->cl.clEnqueueWriteBuffer(s->queue,w,CL_TRUE,0,bytes,res,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_cl_bfg_qr(s,n,k,&w,&v[0],zero,dc,gram))goto done;
    for(i=0;i<k;++i)for(j=0;j<k;++j)f[i][j]=gram[i*k+j];
    for(t=0;t<cap;++t){
        if(invdiag){
            if(!lis_opencl_block_diag_apply(s,diag_kernel,n,k,dd,v[t],z[t],&event) ||
               s->cl.clFinish(s->queue)!=CL_SUCCESS || !lis_opencl_block_event_done(s,&event))goto done;
            ++diag_applies;
        }
        if(!lis_opencl_spmm4_device(s,n,k,invdiag?z[t]:v[t],w,&event) ||
           s->cl.clFinish(s->queue)!=CL_SUCCESS || !lis_opencl_block_event_done(s,&event))goto done;
        for(pass=0;pass<2;++pass)for(l=0;l<=t;++l){
            if(!lis_opencl_block_gram(s,n,k,v[l],w,gram))goto done;
            for(i=0;i<k;++i)for(j=0;j<k;++j){
                h[l*k+i][t*k+j]+=gram[i*k+j];
                if(!isfinite(h[l*k+i][t*k+j]))goto done;
            }
            if(!lis_cl_bfg_update(s,n,k,-1.,w,v[l],dc,gram,w))goto done;
        }
        if(!lis_cl_bfg_qr(s,n,k,&w,&v[t+1],zero,dc,gram))goto done;
        /* Certify orthogonality to earlier blocks, not just within Q. */
        for(l=0;l<=t;++l){
            if(!lis_opencl_block_gram(s,n,k,v[l],v[t+1],coef))goto done;
            for(i=0;i<k*k;++i)if(fabs(coef[i])>1e-9)goto done;
        }
        for(i=0;i<k;++i)for(j=0;j<k;++j)h[(t+1)*k+i][t*k+j]=gram[i*k+j];
        used=(t+1)*k;nv=used+k;
        memcpy(hc,h,sizeof(h));memcpy(fc,f,sizeof(f));
        if(least(nv,used,k,hc,fc,y,perm,&rank) || rank!=used)goto done;
        converged=1;
        for(j=0;j<k;++j){
            norm=0.;for(i=rank;i<nv;++i)norm=hypot(norm,fc[i][j]);
            ax=bn[j]>0.?norm/bn[j]:norm;
            if(!isfinite(ax))goto done;
            if(ax>tol*.5)converged=0;
        }
        if(!converged && t+1<cap)continue;
        /* Undo projected column pivoting into block coefficients.
         * Use physical Z for the fixed diagonal; identity aliases V. */
        for(l=0;l<=t;++l){
            memset(coef,0,cbytes);
            for(p=0;p<rank;++p)if(perm[p]/k==l)
                for(j=0;j<k;++j)coef[(perm[p]%k)*k+j]=y[p][j];
            if(!lis_cl_bfg_update(s,n,k,1.,dx,invdiag?z[l]:v[l],dc,coef,dx))goto done;
        }
        if(s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,host,0,NULL,NULL)!=CL_SUCCESS)goto done;
        converged=1;
        for(j=0;j<k;++j){
            norm=0.;
            for(i=0;i<n;++i){
                if(!isfinite(host[(size_t)i*k+j]))goto done;
                ax=0.;for(p=a->ptr[i];p<a->ptr[i+1];++p)
                    ax+=a->value[p]*host[(size_t)a->index[p]*k+j];
                res[(size_t)i*k+j]=b[j]->value[i]-ax;
                norm=hypot(norm,res[(size_t)i*k+j]);
            }
            rel[j]=bn[j]>0.?norm/bn[j]:norm;
            if(!isfinite(rel[j]))goto done;
            if(rel[j]>tol)converged=0;
        }
        total+=used;
        if(converged){ok=1;break;}
        /* Mixed convergence or stagnation needs native variable-rank
         * recovery. Reject without publishing speculative directions. */
        for(j=0;j<k;++j){
            if(rel[j]<=tol || rel[j]>=.99*previous[j])goto done;
            previous[j]=rel[j];
        }
        break;
    }
    if(ok)break;
    }
done:
    if(started && s->cl.clFinish(s->queue)!=CL_SUCCESS)ok=0;
    if(event && s->cl.clReleaseEvent(event)!=CL_SUCCESS)ok=0;
    for(t=0;t<=nb;++t)if(v[t] && s->cl.clReleaseMemObject(v[t])!=CL_SUCCESS)ok=0;
    for(t=0;t<nb;++t)if(z[t] && s->cl.clReleaseMemObject(z[t])!=CL_SUCCESS)ok=0;
    if(dd && s->cl.clReleaseMemObject(dd)!=CL_SUCCESS)ok=0;
    if(diag_kernel && s->cl.clReleaseKernel(diag_kernel)!=CL_SUCCESS)ok=0;
    if(w && s->cl.clReleaseMemObject(w)!=CL_SUCCESS)ok=0;
    if(zero && s->cl.clReleaseMemObject(zero)!=CL_SUCCESS)ok=0;
    if(dx && s->cl.clReleaseMemObject(dx)!=CL_SUCCESS)ok=0;
    if(dc && s->cl.clReleaseMemObject(dc)!=CL_SUCCESS)ok=0;
    if(ok){
        for(i=0;i<n;++i)for(j=0;j<k;++j)x[j]->value[i]=host[(size_t)i*k+j];
        memcpy(relative,rel,(size_t)k*sizeof(double));
        *directions=total;*batches=total/k;s->block_spmm_calls+=(size_t)(total/k);
        ++lis_cl_bfg_certifications;
        if(invdiag && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: resident block FGMRES diagonal applications=%zu batches=%d\n",diag_applies,total/k);
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: resident block FGMRES certified rows=%d rhs=%d directions=%d batches=%d cycles=%d\n",n,k,total,total/k,cycles);
    }else{
        s->disabled=1;
        if(started && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: resident block FGMRES rejected; unchanged CPU recovery\n");
    }
    free(res);free(host);return ok;
}
#undef CL_BFG_N
#undef CL_BFG_M
#undef CL_BFG_K

LIS_INT lis_opencl_block_solve_product(void *token,LIS_MATRIX A,LIS_INT nvec,
    LIS_VECTOR X[],LIS_VECTOR Y[],int physical)
{
    LIS_INT i,err=LIS_SUCCESS;
    const char *on=getenv("LIS_OPENCL_BLOCK_SPMM");
    if(!token && (!on || strcmp(on,"1")))return lis_matvec_block(A,nvec,X,Y);
    if(!physical && token && lis_opencl_try_block_csr_state(token,A,nvec,X,Y))return LIS_SUCCESS;
    /* CPU fallback and physical residual use the original scalar API,
     * but must not accidentally enter its generic OpenCL dispatcher. */
    ++lis_opencl_suspended;
    for(i=0;i<nvec;++i) {
        err=lis_matvec(A,X[i],Y[i]);
        if(err)break;
    }
    --lis_opencl_suspended;
    return err;
}
int lis_opencl_try_block_csr(LIS_MATRIX A,LIS_INT nrhs,LIS_VECTOR X[],LIS_VECTOR Y[])
{
    lis_opencl_state s={0};
    int ok=lis_opencl_try_block_csr_state(&s,A,nrhs,X,Y);
    lis_opencl_state_destroy(&s);return ok;
}

#endif
#endif

void lis_matvec_csr(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT	i,j;
	LIS_INT	n;
	LIS_INT	is,ie;
	LIS_INT	j0;
	LIS_INT	*jj0;
	LIS_SCALAR *vv0;
	LIS_SCALAR t0;

	n     = A->n;
#ifdef LIS_OPENCL_CSR_ENABLED
	/* A failed offload leaves y untouched for the CPU path. */
	if (lis_opencl_dispatch_csr(A, x, y)) return;
#endif
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j,is,ie,j0,t0)
		#endif
		for(i=0;i<n;i++)
		{
			t0  = A->D->value[i]*x[i];

			is = A->L->ptr[i];
			ie = A->L->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0  = A->L->index[j+0];
				t0 += A->L->value[j+ 0]*x[j0];
			}
			is = A->U->ptr[i];
			ie = A->U->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0  = A->U->index[j+0];
				t0 += A->U->value[j+ 0]*x[j0];
			}
			y[i] = t0;
		}
	}
	else
	{
		jj0 = A->index;
		vv0 = A->value;
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j,is,ie,j0,t0)
		#endif
		for(i=0;i<n;i++)
		{
			t0  = 0;

			is = A->ptr[i];
			ie = A->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0 = jj0[j+0];
				t0 += vv0[j+ 0]*x[j0];
			}
			y[i] = t0;
		}
	}
}

#ifdef _OPENMP
/* Allocation-free serial fallback for transpose SpMV, used when the
 * OpenMP thread-private reduction buffer cannot safely be allocated. */
static void
lis_matvech_csr_serial_fallback(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
    LIS_INT i,j,js,je,jj;
    LIS_INT n=A->n,np=A->np;
    LIS_SCALAR t;
    if(A->is_splited)
    {
        for(i=0;i<n;i++) y[i]=conj(A->D->value[i])*x[i];
        for(i=n;i<np;i++) y[i]=0.0;
        for(i=0;i<n;i++)
        {
            t=x[i];
            js=A->L->ptr[i]; je=A->L->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->L->index[j];
                y[jj]+=conj(A->L->value[j])*t;
            }
            js=A->U->ptr[i]; je=A->U->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->U->index[j];
                y[jj]+=conj(A->U->value[j])*t;
            }
        }
    }
    else
    {
        for(i=0;i<np;i++) y[i]=(LIS_SCALAR)0.0;
        for(i=0;i<n;i++)
        {
            t=x[i];
            js=A->ptr[i]; je=A->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->index[j];
                y[jj]+=conj(A->value[j])*t;
            }
        }
    }
}

static LIS_SCALAR *
lis_matvech_csr_thread_scratch(LIS_INT nthreads,LIS_INT np)
{
    size_t threads,rows;
    if(nthreads<=0 || np<=0) return NULL;
    threads=(size_t)nthreads;
    rows=(size_t)np;
    /* The allocation and the legacy k*np/j*np index arithmetic need
     * separate bounds: size_t may be wider than LIS_INT. */
    if(threads>SIZE_MAX/rows ||
       threads*rows>SIZE_MAX/sizeof(LIS_SCALAR) ||
       threads>(sizeof(LIS_INT)<=sizeof(int) ?
                (size_t)INT_MAX/rows : (size_t)LLONG_MAX/rows))
        return NULL;
    return (LIS_SCALAR *)lis_malloc(
        threads*rows*sizeof(LIS_SCALAR),"lis_matvech_csr::w");
}

#endif /* _OPENMP */

void lis_matvech_csr(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT i,j,js,je,jj;
	LIS_INT n,np;
	LIS_SCALAR t;
	#ifdef _OPENMP
		LIS_INT k,nprocs;
		LIS_SCALAR *w;
	#endif

	n    = A->n;
	np   = A->np;
#ifdef _OPENMP
	/* Fixed-block mode uses the serial scatter order for both storage
	 * forms: the helper reads D/L/U for split CSR and ptr/index/value
	 * otherwise. In legacy mode only unsplit one-worker CSR uses this
	 * fast path; split CSR retains its established OpenMP path. */
	if(lis_omp_block_size>0 || (!A->is_splited && omp_get_max_threads()==1))
	{
		lis_matvech_csr_serial_fallback(A,x,y);
		return;
	}
#endif
	if( A->is_splited )
	{
		#ifdef _OPENMP
			nprocs = omp_get_max_threads();
			w = lis_matvech_csr_thread_scratch(nprocs,np);
			if(w==NULL)
			{
				fprintf(stderr,"LIS CSR transpose SpMV: OpenMP scratch unavailable; using serial fallback\n");
				lis_matvech_csr_serial_fallback(A,x,y);
				return;
			}
			#pragma omp parallel private(i,j,js,je,t,jj,k)
			{
				k = omp_get_thread_num();
				#pragma omp for
				for(j=0;j<nprocs;j++)
				{
					memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
				}
				#pragma omp for 
				for(i=0; i<n; i++)
				{
					js = A->L->ptr[i];
					je = A->L->ptr[i+1];
					t = x[i];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->L->index[j];
						w[jj] += conj(A->L->value[j]) * t;
					}
					js = A->U->ptr[i];
					je = A->U->ptr[i+1];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->U->index[j];
						w[jj] += conj(A->U->value[j]) * t;
					}
				}
				#pragma omp for 
				for(i=0;i<np;i++)
				{
					t = 0.0;
					for(j=0;j<nprocs;j++)
					{
						t += w[j*np+i];
					}
					y[i] = i<n ? conj(A->D->value[i]) * x[i] + t : t;
				}
			}
			lis_free(w);
		#else
			for(i=0; i<n; i++)
			{
				y[i] = conj(A->D->value[i]) * x[i];
			}
			for(i=n; i<np; i++)
			{
				y[i] = 0.0;
			}
			for(i=0; i<n; i++)
			{
				js = A->L->ptr[i];
				je = A->L->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->L->index[j];
					y[jj] += conj(A->L->value[j]) * t;
				}
			}
			for(i=0; i<n; i++)
			{
				js = A->U->ptr[i];
				je = A->U->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->U->index[j];
					y[jj] += conj(A->U->value[j]) * t;
				}
			}
		#endif
	}
	else
	{
		#ifdef _OPENMP
			nprocs = omp_get_max_threads();
			w = lis_matvech_csr_thread_scratch(nprocs,np);
			if(w==NULL)
			{
				fprintf(stderr,"LIS CSR transpose SpMV: OpenMP scratch unavailable; using serial fallback\n");
				lis_matvech_csr_serial_fallback(A,x,y);
				return;
			}
			#pragma omp parallel private(i,j,js,je,t,jj,k)
			{
				k = omp_get_thread_num();
				#pragma omp for
				for(j=0;j<nprocs;j++)
				{
					memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
				}
				#pragma omp for 
				for(i=0; i<n; i++)
				{
					js = A->ptr[i];
					je = A->ptr[i+1];
					t = x[i];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->index[j];
						w[jj] += conj(A->value[j]) * t;
					}
				}
				#pragma omp for 
				for(i=0;i<np;i++)
				{
					t = 0.0;
					for(j=0;j<nprocs;j++)
					{
						t += w[j*np+i];
					}
					y[i] = t;
				}
			}
			lis_free(w);
		#else
			for(i=0; i<np; i++)
			{
				y[i] = 0.0;
			}
			for(i=0; i<n; i++)
			{
				js = A->ptr[i];
				je = A->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->index[j];
					y[jj] += conj(A->value[j]) * t;
				}
			}
		#endif
	}
}


