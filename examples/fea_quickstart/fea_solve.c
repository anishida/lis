/* Structural tangents by several methods in turn. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fea_solve.h"
#include "lis_bounded_ilutp.h"
#include "lis_condense_lis.h"
#include "lis_nullspace_candidates.h"
#include "lis_omp_capacity.h"
#include "lis_solver_options.h"

struct FEA_SESSION_STRUCT
{
    LIS_INT n;                       /* of the geometry; 0: none */
    int64_t node_count;
    double *xyz;
    int64_t *node;
    int32_t *dof;

    LIS_SOLVER mfamg;                /* hierarchy of a matrix with this pattern */
    uint64_t mfamg_pattern;
    LIS_INT mfamg_n,mfamg_spd,mfamg_maxiter;

    lis_sc_solver_session *condensed;
    lis_sc_elastic_info info;
    uint64_t condensed_pattern;
    LIS_INT condensed_n;
    uint64_t plain_pattern;          /* known to have nothing to eliminate */
    LIS_INT plain_n;
};

LIS_INT fea_solve_defaults(LIS_INT spd,FEA_SOLVE_CONTROL *control)
{
    if(!control || (spd!=0 && spd!=1))
    {
        return LIS_ERR_ILL_ARG;
    }
    memset(control,0,sizeof(*control));
    control->struct_size=sizeof(*control);
    control->spd=spd;
    control->tolerance=(LIS_REAL)(spd?1e-10:1e-8);
    control->maxiter[FEA_STEP_CONDENSED_MFAMG]=spd?1000:200;
    control->maxiter[FEA_STEP_MFAMG]=spd?300:200;
    control->maxiter[FEA_STEP_CONDENSED_CG]=spd?30000:0;
    control->maxiter[FEA_STEP_CG]=spd?50000:0;
    control->maxiter[FEA_STEP_ILUTP]=!spd && lis_bounded_ilutp_supported()?1000:0;
    control->setup_threads=2;
    return LIS_SUCCESS;
}

LIS_INT fea_session_create(FEA_SESSION *session)
{
    if(!session)
    {
        return LIS_ERR_ILL_ARG;
    }
    *session=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    *session=(FEA_SESSION)lis_malloc(sizeof(**session),"fea_session_create::session");
    if(!*session)return LIS_OUT_OF_MEMORY;
    memset(*session,0,sizeof(**session));
    return LIS_SUCCESS;
#endif
}

static void fs_drop_mfamg(FEA_SESSION s)
{
    if(s->mfamg)lis_solver_destroy(s->mfamg);
    s->mfamg=NULL;
}
static void fs_drop_condensed(FEA_SESSION s)
{
    lis_sc_solver_session_destroy(s->condensed);
    s->condensed=NULL;
}
void fea_session_reset(FEA_SESSION s)
{
    if(s)fs_drop_mfamg(s);
}
void fea_session_destroy(FEA_SESSION s)
{
    if(!s)return;
    fs_drop_mfamg(s);
    fs_drop_condensed(s);
    lis_free(s->xyz);lis_free(s->node);lis_free(s->dof);
    lis_free(s);
}

LIS_INT fea_session_set_geometry(FEA_SESSION s,LIS_INT n,int64_t node_count,
    const double *xyz,const int64_t *equation_node,const int32_t *dof_class)
{
    double *x;
    int64_t *node;
    int32_t *dof;
    LIS_INT i;
    if(!s || n<1 || node_count<1 || (uint64_t)node_count>SIZE_MAX/(3*sizeof(double)) ||
       !xyz || !equation_node || !dof_class)goto invalid;
    for(i=0;i<n;i++)
        if(dof_class[i]!=LIS_AMG_DOF_EXCLUDED && (dof_class[i]<LIS_AMG_DOF_TX || dof_class[i]>LIS_AMG_DOF_TZ ||
           equation_node[i]<0 || equation_node[i]>=node_count))goto invalid;
    x=(double *)lis_malloc(3*(size_t)node_count*sizeof(*x),"fea_session_set_geometry::xyz");
    node=(int64_t *)lis_malloc((size_t)n*sizeof(*node),"fea_session_set_geometry::node");
    dof=(int32_t *)lis_malloc((size_t)n*sizeof(*dof),"fea_session_set_geometry::dof");
    if(!x || !node || !dof)
    {
        lis_free(x);lis_free(node);lis_free(dof);
        return LIS_OUT_OF_MEMORY;
    }
    memcpy(x,xyz,3*(size_t)node_count*sizeof(*x));
    memcpy(node,equation_node,(size_t)n*sizeof(*node));
    memcpy(dof,dof_class,(size_t)n*sizeof(*dof));
    /* The interpolation basis and the condensed node map use this geometry. */
    fs_drop_mfamg(s);
    fs_drop_condensed(s);
    s->plain_n=0;
    lis_free(s->xyz);lis_free(s->node);lis_free(s->dof);
    s->xyz=x;s->node=node;s->dof=dof;s->n=n;s->node_count=node_count;
    return LIS_SUCCESS;
invalid:
    return LIS_ERR_ILL_ARG;
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
/* CG on thin walls: restarts from the true residual, and round-off can keep that above
 * the tolerance. */
#define FS_BACKWARD_ERROR 1e-14
#define FS_BACKWARD_RESIDUAL 1e-4
#define FS_ACCURACY " -sequence_residual_restarts 50 -sequence_backward_error 1e-14"

static uint64_t fs_pattern(LIS_MATRIX A)
{
    uint64_t h=UINT64_C(1469598103934665603);
    LIS_INT i;
    for(i=0;i<=A->n;i++)h=(h^(uint64_t)(uint32_t)A->ptr[i])*UINT64_C(1099511628211);
    for(i=0;i<A->nnz;i++)h=(h^(uint64_t)(uint32_t)A->index[i])*UINT64_C(1099511628211);
    return h;
}

static LIS_INT fs_threads(LIS_SOLVER solver,const FEA_SOLVE_CONTROL *c)
{
    return c->num_threads?lis_solver_set_num_threads_elastic(solver,c->num_threads):lis_solver_set_num_threads(solver,0);
}

/* One sequence solve from zero. */
static LIS_INT fs_run(LIS_SOLVER solver,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR y,FEA_SOLVE_ATTEMPT *t)
{
    LIS_SEQUENCE_DIAGNOSTICS d;
    LIS_INT err=lis_vector_set_all((LIS_SCALAR)0,y);
    if(!err)err=lis_solve_sequence(A,b,y,solver);
    (void)lis_solver_get_iter(solver,&t->iterations);
    if(err==LIS_MAXITER || err==LIS_BREAKDOWN){t->status=err;err=LIS_SUCCESS;}
    else if(!err)err=lis_solver_get_status(solver,&t->status);
    if(!err && !lis_solver_get_sequence_diagnostics(solver,&d) && d.true_residual_valid)
        t->relative_residual=d.true_relative_residual;
    return err;
}

static LIS_INT fs_mfamg(FEA_SESSION s,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR y,uint64_t pattern,
    const FEA_SOLVE_CONTROL *c,FEA_SOLVE_ATTEMPT *t)
{
    const LIS_INT maxiter=c->maxiter[FEA_STEP_MFAMG];
    LIS_INT err=LIS_SUCCESS;
    t->reused=s->mfamg && s->mfamg_n==A->n && s->mfamg_pattern==pattern && s->mfamg_spd==c->spd &&
              s->mfamg_maxiter==maxiter;
    if(!t->reused)
    {
        LIS_FEA_PROFILE_INPUT in;
        LIS_FEA_PROFILE_DECISION d;
        LIS_AMG_BASIS_DIAGNOSTICS basis;
        double center[3]={0,0,0};
        char text[640];
        LIS_INT i,count=0;
        int k;
        fs_drop_mfamg(s);
        memset(&in,0,sizeof(in));
        in.struct_size=sizeof(in);
        in.requested=LIS_FEA_PROFILE_AUTO_V6;
        in.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
        in.contact=c->spd?LIS_FEA_CONTACT_NONE:LIS_FEA_CONTACT_FRICTION;
        in.symmetric_psd=c->spd;in.cpu_serial_fp64_csr=1;
        in.n=A->n;in.basis_count=6;
        err=lis_fea_select_profile(&in,&d);
        if(err)return err;
        if(!d.options)return LIS_ERR_NOT_IMPLEMENTED;
        /* projected_maxiter: maxiter decides, not the limit that LIS would use */
        if(c->spd)snprintf(text,sizeof(text),"%s -initx_zeros false -maxiter %d -projected_maxiter %d" FS_ACCURACY,
                           d.options,(int)maxiter,(int)maxiter);
        else snprintf(text,sizeof(text),"%s -initx_zeros false -maxiter %d",d.options,(int)maxiter);
        for(i=0;i<A->n;i++)if(s->dof[i]!=LIS_AMG_DOF_EXCLUDED)
        {
            for(k=0;k<3;k++)center[k]+=s->xyz[3*(size_t)s->node[i]+k];
            count++;
        }
        for(k=0;k<3 && count;k++)center[k]/=(double)count;
        memset(&basis,0,sizeof(basis));
        err=lis_solver_create(&s->mfamg);
        if(!err)err=lis_solver_set_option(text,s->mfamg);
        if(!err)err=lis_solver_set_sequence_policy(s->mfamg,LIS_SEQUENCE_POLICY_AUTO);
        if(!err)err=lis_solver_set_sequence_precon_max_age(s->mfamg,0);
        if(!err)err=lis_solver_prepare_amg_rigid_body_basis(A,s->mfamg,s->node_count,s->xyz,s->node,s->dof,
                                                            center,(LIS_REAL)1e-10,&basis);
        s->mfamg_n=A->n;s->mfamg_pattern=pattern;s->mfamg_spd=c->spd;s->mfamg_maxiter=maxiter;
    }
    if(!err)err=lis_solver_set_tolerance(s->mfamg,c->tolerance);
    if(!err)err=fs_threads(s->mfamg,c);
    return err?err:fs_run(s->mfamg,A,b,y,t);
}

static LIS_INT fs_cg(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR y,const FEA_SOLVE_CONTROL *c,FEA_SOLVE_ATTEMPT *t)
{
    LIS_SOLVER solver=NULL;
    char text[320];
    LIS_INT err;
    int n=snprintf(text,sizeof(text),"-i cg -p jacobi -conv_cond nrm2_b -initx_zeros false -maxiter %d" FS_ACCURACY,
                   (int)c->maxiter[FEA_STEP_CG]);
    if(c->stagnation)snprintf(text+n,sizeof(text)-(size_t)n," -maxiter_noimp %d",(int)c->stagnation);
    err=lis_solver_create(&solver);
    if(!err)err=lis_solver_set_option(text,solver);
    if(!err)err=lis_solver_set_tolerance(solver,c->tolerance);
    if(!err)err=fs_threads(solver,c);
    if(!err)err=fs_run(solver,A,b,y,t);
    if(solver)lis_solver_destroy(solver);
    return err;
}

static LIS_INT fs_sc_error(lis_sc_status st)
{
    return st==LIS_SC_OUT_OF_MEMORY?LIS_OUT_OF_MEMORY:st==LIS_SC_UNSUPPORTED?LIS_ERR_NOT_IMPLEMENTED:LIS_ERR_ILL_ARG;
}

/* 1: session ready. 0: nothing to eliminate. -1: failed, *err set. */
static int fs_condense(FEA_SESSION s,LIS_MATRIX A,uint64_t pattern,FEA_SOLVE_ATTEMPT *t,LIS_INT *err)
{
    lis_sc_status st;
    *err=LIS_SUCCESS;
    if(s->plain_n==A->n && s->plain_pattern==pattern)return 0;
    if(s->condensed && s->condensed_n==A->n && s->condensed_pattern==pattern)
    {
        st=lis_sc_solver_session_refresh(s->condensed,A);
        if(st==LIS_SC_OK){t->reused=LIS_TRUE;return 1;}
    }
    fs_drop_condensed(s);
    st=lis_sc_solver_session_create_elastic(A,s->node_count,s->xyz,s->node,s->dof,NULL,&s->condensed,&s->info);
    if(st!=LIS_SC_OK){*err=fs_sc_error(st);return -1;}
    /* a few blocks, as at the corners of a mesh, are not worth it */
    if(!s->condensed || s->info.eliminated<A->n/10)
    {
        fs_drop_condensed(s);
        s->plain_n=A->n;s->plain_pattern=pattern;
        return 0;
    }
    s->condensed_n=A->n;s->condensed_pattern=pattern;
    return 1;
}

static LIS_INT fs_condensed(FEA_SESSION s,LIS_VECTOR b,LIS_VECTOR y,LIS_INT step,
    const FEA_SOLVE_CONTROL *c,FEA_SOLVE_ATTEMPT *t)
{
    LIS_SOLVER solver=lis_sc_solver_session_get_solver(s->condensed);
    const int maxiter=(int)c->maxiter[step];
    lis_sc_solver_report r;
    lis_sc_status st;
    char text[320];
    LIS_INT err;
    if(step==FEA_STEP_CONDENSED_CG)
        snprintf(text,sizeof(text),"-i cg -p jacobi -maxiter %d -projected_maxiter 0" FS_ACCURACY,maxiter);
    else if(c->spd)snprintf(text,sizeof(text),"-i cg -p mfamg -maxiter %d -projected_maxiter %d" FS_ACCURACY,maxiter,maxiter);
    else snprintf(text,sizeof(text),"-i fgmres -restart 60 -p mfamg -maxiter %d" FS_ACCURACY,maxiter);
    err=lis_solver_set_option(text,solver);
    /* relative to the reduced right-hand side, which can be larger than b */
    if(!err)err=lis_solver_set_tolerance(solver,(LIS_REAL)0.5*c->tolerance);
    if(!err)err=fs_threads(solver,c);
    if(err)return err;
    st=lis_sc_solver_session_solve(s->condensed,b,y,fmax(c->tolerance,FS_BACKWARD_RESIDUAL));
    memset(&r,0,sizeof(r));
    if(lis_sc_solver_session_get_report_ex(s->condensed,&r,sizeof(r))!=LIS_SC_OK)return LIS_BREAKDOWN;
    t->iterations=r.iterations;
    t->status=r.solver_status;
    if(r.solution_committed && r.full_residual_valid)t->relative_residual=(LIS_REAL)r.full_relative_residual;
    if(st==LIS_SC_OK)return LIS_SUCCESS;
    if(r.solver_called && (!r.api_return || r.api_return==LIS_MAXITER || r.api_return==LIS_BREAKDOWN))
    {
        if(t->status==LIS_SUCCESS)t->status=LIS_BREAKDOWN;
        return LIS_SUCCESS;
    }
    return r.api_return?r.api_return:fs_sc_error(st);
}

/* Recheck the full system after solving a reduced problem. */
static LIS_REAL fs_backward_error(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
{
    LIS_VECTOR r=NULL;
    LIS_REAL rn=0,an=0,xn=0,bn=0,eta=-1;
    LIS_INT err=lis_vector_duplicate(A,&r);
    if(!err)err=lis_matvec(A,x,r);
    if(!err)err=lis_vector_xpay(b,-1.0,r);
    if(!err)err=lis_vector_nrmi(r,&rn);
    if(!err)err=lis_vector_nrmi(x,&xn);
    if(!err)err=lis_vector_nrmi(b,&bn);
    if(!err)err=lis_matrix_get_inf_norm(A,&an);
    if(!err && isfinite(rn) && isfinite(an) && isfinite(xn) && isfinite(bn))
    {
        /* Scale before multiplying. The larger factor cancels, leaving
         * a denominator >= 1 even when the product would overflow. */
        if(rn==0)eta=0;
        else if(an>=1 && xn>=1)
        {
            LIS_REAL scale=fmax(an,xn);
            eta=(rn/scale)/(fmin(an,xn)+bn/scale);
        }
        else if(bn>=1)
            eta=(rn*0.5)/((an*xn)*0.5+bn*0.5);
        else if(an*xn+bn>0)
            eta=rn/(an*xn+bn);
    }
    if(r)lis_vector_destroy(r);
    return isfinite((double)eta) ? eta : -1;
}

/* The final word on a solution: residual, limit at the last iteration, backward error. */
static LIS_INT fs_accept(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR y,const FEA_SOLVE_CONTROL *c,FEA_SOLVE_ATTEMPT *t)
{
    const LIS_REAL res=t->relative_residual,late=fmax(c->accept_tolerance,c->tolerance);
    LIS_REAL eta;
    if(!isfinite((double)res) || res<0){if(!t->status)t->status=LIS_BREAKDOWN;return LIS_SUCCESS;}
    if(res<=c->tolerance || (t->status==LIS_MAXITER && res<=late)){t->status=LIS_SUCCESS;return LIS_SUCCESS;}
    if(t->status)return LIS_SUCCESS;
    /* a solver of LIS accepted it by its backward error; check that for A */
    t->status=LIS_BREAKDOWN;
    if(res>FS_BACKWARD_RESIDUAL)return LIS_SUCCESS;
    eta=fs_backward_error(A,b,y);
    if(eta>=0 && eta<=FS_BACKWARD_ERROR)t->status=LIS_SUCCESS;
    return LIS_SUCCESS;
}

/* External vectors may refer to a part of another input buffer. */
static int fs_overlap(const LIS_SCALAR *x,size_t nx,const LIS_SCALAR *a,size_t na)
{
    uintptr_t u=(uintptr_t)x,v=(uintptr_t)a;
    return nx && na && (u<=v ? (v-u)/sizeof(*x)<nx : (u-v)/sizeof(*a)<na);
}
#endif

LIS_INT fea_session_solve(FEA_SESSION s,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    const FEA_SOLVE_CONTROL *c,FEA_SOLVE_REPORT *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    (void)s;(void)A;(void)b;(void)x;(void)c;(void)report;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    FEA_SOLVE_REPORT r;
    LIS_VECTOR y=NULL;
    LIS_INT err,last=LIS_SUCCESS,step,ran=LIS_FALSE;
    int again=0,condensed=0,geometry;
    uint64_t pattern;

    if(report){memset(report,0,sizeof(*report));report->step=FEA_STEP_NONE;report->status=LIS_BREAKDOWN;report->relative_residual=NAN;}
    if(!s || !A || !b || !x || b==x || !c || !report || c->struct_size!=sizeof(*c) || (c->spd!=0 && c->spd!=1) ||
       !isfinite((double)c->tolerance) || !(c->tolerance>0) || !isfinite((double)c->accept_tolerance) || c->accept_tolerance<0 ||
       c->stagnation<0 || c->num_threads<0)goto invalid;
    for(step=0;step<FEA_STEPS;step++)if(c->maxiter[step]<0)goto invalid;
    if(A->matrix_type!=LIS_MATRIX_CSR || A->status<=LIS_MATRIX_ASSEMBLING || A->nprocs!=1 || A->is_scaled || A->is_splited)
    {
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(b->n!=A->n || x->n!=A->n || !x->value || !b->value ||
       fs_overlap(x->value,A->n,b->value,A->n) || fs_overlap(x->value,A->n,A->value,A->nnz))goto invalid;
    r=*report;
    geometry=s->n==A->n;
    pattern=fs_pattern(A);
    err=lis_vector_duplicate(A,&y);
    if(err)return err;

    for(step=0;step<FEA_STEPS;step++)
    {
        FEA_SOLVE_ATTEMPT t;
        const int reduced=step==FEA_STEP_CONDENSED_MFAMG || step==FEA_STEP_CONDENSED_CG;
        double start;
        if(!c->maxiter[step])continue;
        if(!c->spd && (step==FEA_STEP_CONDENSED_CG || step==FEA_STEP_CG))continue;
        if(step<=FEA_STEP_CONDENSED_CG && !geometry)continue;
        if(step==FEA_STEP_MFAMG && condensed>0)continue;
        memset(&t,0,sizeof(t));
        t.step=step;t.status=LIS_BREAKDOWN;t.relative_residual=NAN;
        start=lis_wtime();
        err=LIS_SUCCESS;
        if(reduced)
        {
            if(condensed<=0 || !s->condensed)condensed=fs_condense(s,A,pattern,&t,&err);
            if(!condensed)continue;
            if(condensed>0)
            {
                r.eliminated=s->info.eliminated;r.reduced=s->info.reduced;
                r.node_size=s->info.node_size;r.modes=s->info.modes;
                err=fs_condensed(s,b,y,step,c,&t);
            }
        }
        else if(step==FEA_STEP_MFAMG)err=fs_mfamg(s,A,b,y,pattern,c,&t);
        else if(step==FEA_STEP_CG)err=fs_cg(A,b,y,c,&t);
        else
        {
            LIS_BOUNDED_ILUTP_REPORT q;
            memset(&q,0,sizeof(q));
            q.status=LIS_BREAKDOWN;q.relative_residual=NAN;
            err=lis_solve_bounded_ilutp(A,b,y,c->max_entries,c->setup_threads,c->maxiter[step],
                                        c->tolerance,&q);
            /* The public solver leaves y untouched on nonconvergence. A relaxed
             * retry must actually return a solution before we can commit it. */
            if(!err && q.status==LIS_MAXITER && c->accept_tolerance>c->tolerance &&
               q.relative_residual<=c->accept_tolerance)
            {
                LIS_INT first=q.iterations;
                err=lis_solve_bounded_ilutp(A,b,y,c->max_entries,c->setup_threads,c->maxiter[step],
                                            c->accept_tolerance,&q);
                if(q.iterations<=INT_MAX-first)q.iterations+=first;
            }
            t.status=q.status;t.iterations=q.iterations;t.relative_residual=q.relative_residual;
        }
        if(!err && step!=FEA_STEP_ILUTP)err=fs_accept(A,b,y,c,&t);
        if(err && !t.status)t.status=LIS_BREAKDOWN;
        if(!err)ran=LIS_TRUE;else last=err;
        t.error=err;
        t.seconds=lis_wtime()-start;
        if(t.iterations>0 && t.iterations<=INT_MAX-r.iterations)r.iterations+=t.iterations;
        r.attempt[r.attempt_count++]=t;
        r.status=t.status;r.relative_residual=t.relative_residual;
        if(!err && !t.status)
        {
            r.step=step;
            break;
        }
        /* Jacobi replaced MFAMG in the solver of the condensed system. */
        if(step==FEA_STEP_CONDENSED_CG)fs_drop_condensed(s);
        if(step==FEA_STEP_MFAMG || step==FEA_STEP_CONDENSED_MFAMG)
        {
            /* The refreshed hierarchy may be at fault: build a new one once. */
            if(step==FEA_STEP_MFAMG)fs_drop_mfamg(s);
            if(step==FEA_STEP_MFAMG && t.reused && !again){again=1;step--;}
        }
    }
    if(r.step==FEA_STEP_CONDENSED_CG)fs_drop_condensed(s);
    err=LIS_SUCCESS;
    if(r.step!=FEA_STEP_NONE)err=lis_vector_copy(y,x);
    else if(!ran)err=last?last:LIS_ERR_NOT_IMPLEMENTED;
    lis_vector_destroy(y);
    *report=r;
    return err;
invalid:
    return LIS_ERR_ILL_ARG;
#endif
}
