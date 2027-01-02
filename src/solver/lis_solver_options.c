/* Generic solver option-profile helpers. */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "lislib.h"
#include "lis_solver_options.h"

/* The primal options of AUTO_V4/V5 extend those of the older candidates. */
#define LIS_FEA_SA_OPTIONS "-i cg " LIS_FEA_SA_CYCLE
#define LIS_FEA_SA_CYCLE \
    "-p mfamg -mfamg_contact_aware 0 -mfamg_block_size 3 " \
    "-mfamg_smoothed_aggregation 2 -scale none"
#define LIS_FEA_STRUCTURE(analysis) ((analysis)==LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE || \
    (analysis)==LIS_FEA_ANALYSIS_LINEAR_STRUCTURE)
#define LIS_FEA_OPTIONS(text) (v4?text " -conv_cond nrm2_b":text)

/* Conservative experimental policy; selection alone never mutates a solver. */
LIS_INT
lis_fea_select_profile(const LIS_FEA_PROFILE_INPUT *input,
                       LIS_FEA_PROFILE_DECISION *decision)
{
    LIS_FEA_PROFILE_DECISION result;
    const char *no_contact;
    int v4,friction;
    if(input==NULL || decision==NULL ||
       input->struct_size!=sizeof(*input) ||
       input->requested<LIS_FEA_PROFILE_OFF ||
       input->requested>LIS_FEA_PROFILE_AUTO_V6 ||
       input->analysis<LIS_FEA_ANALYSIS_UNKNOWN ||
       input->analysis>LIS_FEA_ANALYSIS_LINEAR_STRUCTURE ||
       input->contact<LIS_FEA_CONTACT_UNKNOWN ||
       input->contact>LIS_FEA_CONTACT_FRICTION ||
       input->n<0 || input->basis_count<0 || input->partition_count<0 ||
       input->basis_count>input->n || input->partition_count>input->n ||
       (input->explicit_options!=0 && input->explicit_options!=1) ||
       (input->symmetric_psd!=0 && input->symmetric_psd!=1) ||
       (input->cpu_serial_fp64_csr!=0 && input->cpu_serial_fp64_csr!=1))
        return LIS_ERR_ILL_ARG;

    result.profile=LIS_FEA_PROFILE_KEEP;
    result.options=NULL;
    v4=input->requested>=LIS_FEA_PROFILE_AUTO_V4;
    no_contact=input->analysis==LIS_FEA_ANALYSIS_LINEAR_STRUCTURE?
        LIS_FEA_REASON_LINEAR_NO_CONTACT:LIS_FEA_REASON_NONLINEAR_NO_CONTACT;
    friction=input->requested>=LIS_FEA_PROFILE_AUTO_V6 && input->contact==LIS_FEA_CONTACT_FRICTION;
    (void)v4;(void)no_contact;
    if(input->requested==LIS_FEA_PROFILE_OFF)
        result.reason=LIS_FEA_REASON_OFF;
    else if(input->explicit_options)
        result.reason=LIS_FEA_REASON_EXPLICIT_OPTIONS;
    else if(!LIS_FEA_STRUCTURE(input->analysis))
        result.reason=LIS_FEA_REASON_ANALYSIS;
    else if(input->contact!=LIS_FEA_CONTACT_NONE &&
            input->contact!=LIS_FEA_CONTACT_FRICTIONLESS && !friction)
        result.reason=LIS_FEA_REASON_CONTACT_CLASS;
    else if(!input->symmetric_psd && !friction)
        result.reason=LIS_FEA_REASON_OPERATOR_CLASS;
    else if(!input->cpu_serial_fp64_csr)
        result.reason=LIS_FEA_REASON_BACKEND_OR_LAYOUT;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    else
        result.reason=LIS_FEA_REASON_BUILD;
#else
    else if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)
        result.reason=LIS_FEA_REASON_BUILD;
    else if(input->n<48)
        result.reason=LIS_FEA_REASON_DIMENSION;
    else if(input->basis_count==0 || input->basis_count>=input->n)
        result.reason=LIS_FEA_REASON_AMG_BASIS;
    else if(input->requested>=LIS_FEA_PROFILE_AUTO_V3 && (input->basis_count==6 ||
            (v4 && input->basis_count>6 && input->basis_count<=16)))
    {
        result.profile=LIS_FEA_PROFILE_MFAMG_SA;
        result.reason=friction?LIS_FEA_REASON_FRICTION_CONTACT:input->contact==LIS_FEA_CONTACT_FRICTIONLESS?
            LIS_FEA_REASON_FRICTIONLESS_CONTACT:no_contact;
        result.options=
            /* With contact a full refresh follows the springs better. */
            v4 && input->contact==LIS_FEA_CONTACT_NONE?
            LIS_FEA_SA_OPTIONS " -mfamg_sa_refresh 2 -conv_cond nrm2_b":
            LIS_FEA_OPTIONS(LIS_FEA_SA_OPTIONS);
        if(friction && !input->symmetric_psd)
        {
            result.profile=LIS_FEA_PROFILE_MFAMG_SA_FGMRES;
            result.options="-i fgmres -restart 60 " LIS_FEA_SA_CYCLE " -conv_cond nrm2_b";
        }
    }
    else if(friction)
        result.reason=LIS_FEA_REASON_AMG_BASIS;
    else if(input->contact==LIS_FEA_CONTACT_FRICTIONLESS &&
            input->partition_count!=input->n)
        result.reason=LIS_FEA_REASON_CONTACT_PARTITION;
    else if(input->contact==LIS_FEA_CONTACT_FRICTIONLESS)
    {
        result.profile=LIS_FEA_PROFILE_CA_MFAMG;
        result.reason=LIS_FEA_REASON_FRICTIONLESS_CONTACT;
        result.options=LIS_FEA_OPTIONS(
            "-i fgcrodr -restart 48 -fgcrodr_k 8 -fgcrodr_intra 1 "
            "-fgcrodr_projected_relative 1 -p ca-mfamg "
            "-mfamg_contact_aware 1 -mfamg_block_size 1 "
            "-mfamg_fine_agg_factor 3 -mfamg_vcycle_smooth_steps 1 -scale none");
    }
    else
    {
        result.profile=LIS_FEA_PROFILE_MFAMG;
        result.reason=no_contact;
        result.options=LIS_FEA_OPTIONS(
            "-i fgcrodr -restart 48 -fgcrodr_k 8 -fgcrodr_intra 1 "
            "-fgcrodr_projected_relative 1 -p mfamg "
            "-mfamg_contact_aware 0 -mfamg_block_size 1 "
            "-mfamg_fine_agg_factor 4 -mfamg_vcycle_smooth_steps 1 -scale none");
    }
#endif
    *decision=result;
    return LIS_SUCCESS;
}


/* Separate versioned entry point so existing callers retain their ABI.
 * Do not pass an indefinite whole KKT operator through the primal PSD gate. */
LIS_INT lis_fea_select_profile_v5(const LIS_FEA_PROFILE_INPUT_V5 *input,
                                LIS_FEA_PROFILE_DECISION_V5 *decision)
{
    LIS_FEA_PROFILE_DECISION legacy;
    LIS_FEA_PROFILE_DECISION_V5 result;
    const LIS_FEA_PROFILE_INPUT *c;
    LIS_INT err;
    int written;
    if(!input || !decision || input->struct_size!=sizeof(*input))
        return LIS_ERR_ILL_ARG;
    c=&input->common;
    err=lis_fea_select_profile(c,&legacy);
    if(err)return err;
    if(input->kkt_primal<0 || (input->kkt_primal>0 && input->kkt_primal>=c->n) ||
       (input->kkt_compatible!=0 && input->kkt_compatible!=1) ||
       input->kkt_block_size<0 || input->kkt_block_size>16 || input->kkt_max_nnz<0)
        return LIS_ERR_ILL_ARG;
    memset(&result,0,sizeof(result));
    result.profile=LIS_FEA_PROFILE_KEEP;
    if(!input->kkt_primal){
        result.profile=legacy.profile;result.reason=legacy.reason;
        if(legacy.options){
            written=snprintf(result.options,sizeof(result.options),"%s",legacy.options);
            if(written<0 || (size_t)written>=sizeof(result.options))return LIS_ERR_ILL_ARG;
        }
    }
    else if(c->requested==LIS_FEA_PROFILE_OFF)result.reason=LIS_FEA_REASON_OFF;
    else if(c->explicit_options)result.reason=LIS_FEA_REASON_EXPLICIT_OPTIONS;
    else if(c->requested<LIS_FEA_PROFILE_AUTO_V5)result.reason=LIS_FEA_REASON_KKT_PROFILE;
    else if(!LIS_FEA_STRUCTURE(c->analysis))result.reason=LIS_FEA_REASON_ANALYSIS;
    else if(c->contact!=LIS_FEA_CONTACT_NONE && c->contact!=LIS_FEA_CONTACT_FRICTIONLESS)
        result.reason=LIS_FEA_REASON_CONTACT_CLASS;
    else if(!input->kkt_compatible)result.reason=LIS_FEA_REASON_KKT_OPERATOR;
    else if(!c->cpu_serial_fp64_csr)result.reason=LIS_FEA_REASON_BACKEND_OR_LAYOUT;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    else result.reason=LIS_FEA_REASON_BUILD;
#else
    else if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)result.reason=LIS_FEA_REASON_BUILD;
    else if(c->basis_count<1 || c->basis_count>16 || c->basis_count>input->kkt_primal)
        result.reason=LIS_FEA_REASON_AMG_BASIS;
    else{
        result.profile=LIS_FEA_PROFILE_KKT_AMG;
        result.reason=LIS_FEA_REASON_KKT_AMG;
        written=snprintf(result.options,sizeof(result.options),
            "-i fgmres -restart 80 -p kkt -kkt_triangular 3 -kkt_primal %lld "
            "-mfamg_block_size %lld -mfamg_smoothed_aggregation 2 "
            "-mfamg_sa_refresh %d -kkt_max_nnz %lld -scale none -conv_cond nrm2_b",
            (long long)input->kkt_primal,
            (long long)(input->kkt_block_size?input->kkt_block_size:1),
            c->contact==LIS_FEA_CONTACT_NONE?2:1, (long long)input->kkt_max_nnz);
        if(written<0 || (size_t)written>=sizeof(result.options))return LIS_ERR_ILL_ARG;
    }
#endif
    *decision=result;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_replace"
LIS_INT
lis_solver_set_option_replace(
    const char *text,
    LIS_SOLVER solver)
{
    LIS_SOLVER fresh;
    LIS_INT err;
    LIS_INT i;
    char *copy;
    size_t len;

    LIS_DEBUG_FUNC_IN;

    if(solver==NULL || text==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"solver or option text is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    fresh = NULL;
    copy = NULL;

    err = lis_solver_create(&fresh);
    if(err) return err;

    len = strlen(text);
    copy = (char *)lis_malloc(len+1,"lis_solver_set_option_replace::copy");
    if(copy==NULL)
    {
        lis_solver_destroy(fresh);
        LIS_SETERR_MEM(len+1);
        return LIS_ERR_OUT_OF_MEMORY;
    }
    memcpy(copy,text,len+1);

    /* Parse first so invalid input leaves the active solver unchanged. */
    err = lis_solver_set_option(copy,fresh);
    lis_free(copy);
    if(err)
    {
        lis_solver_destroy(fresh);
        return err;
    }

    /* Allocate FGCRO-DR's private configuration state before any profile
     * reset or mutation, so allocation failure leaves the profile intact. */
    err = lis_fgcrodr_profile_prepare(solver,fresh);
    if(err)
    {
        lis_solver_destroy(fresh);
        return err;
    }

    /*
     * A complete option-profile change invalidates solve-dependent sequence
     * state.  lis_solver_reset_sequence() intentionally preserves application
     * callbacks, nullspace configuration, sequence policy and thread override.
     */
    err = lis_solver_reset_sequence(solver);
    if(err)
    {
        lis_solver_destroy(fresh);
        return err;
    }

    /*
     * Copy only the public solver profile arrays.  Do not bulk-copy solver
     * internals: application-owned callbacks, nullspace objects and persistent
     * sequence policy belong to the existing solver object.
     */
    for(i=0;i<LIS_OPTIONS_LEN;i++)
        solver->options[i] = fresh->options[i];

    for(i=0;i<LIS_PARAMS_LEN;i++)
        solver->params[i] = fresh->params[i];

    /* This parsed option is stored outside the public options[] array. */
    solver->kkt_primal = fresh->kkt_primal;
    solver->kkt_triangular = fresh->kkt_triangular;
    solver->kkt_max_nnz = fresh->kkt_max_nnz;
    solver->mfamg_block_size = fresh->mfamg_block_size;
    solver->mfamg_fine_agg_factor = fresh->mfamg_fine_agg_factor;
    solver->mfamg_vcycle_smooth_steps = fresh->mfamg_vcycle_smooth_steps;
    solver->mfamg_smoothed_aggregation = fresh->mfamg_smoothed_aggregation;
    solver->projected_maxiter = fresh->projected_maxiter;
    solver->sequence_residual_restarts = fresh->sequence_residual_restarts;
    solver->sequence_backward_error = fresh->sequence_backward_error;
    solver->mfamg_sa_refresh = fresh->mfamg_sa_refresh;
    solver->mfamg_sa_fp32 = fresh->mfamg_sa_fp32;
    solver->mfamg_deep_sibling_merge = fresh->mfamg_deep_sibling_merge;
    solver->mfamg_contact_aware = fresh->mfamg_contact_aware;
    solver->ilut_rcm = fresh->ilut_rcm;
    solver->ilut_row_scale = fresh->ilut_row_scale;
    solver->ilut_ras_overlap = fresh->ilut_ras_overlap;
    solver->ilut_ras_domains = fresh->ilut_ras_domains;
    solver->ilut_ras_view = fresh->ilut_ras_view;
    solver->mfamg_galerkin_cache_mib = fresh->mfamg_galerkin_cache_mib;
    solver->ilut_schur = fresh->ilut_schur;
    solver->ilutp_memory = fresh->ilutp_memory;
    solver->krylov_lazy = fresh->krylov_lazy;
    solver->opencl_krylov_lazy_max_bytes=fresh->opencl_krylov_lazy_max_bytes;
    solver->opencl_krylov_lazy_cap_configured=fresh->opencl_krylov_lazy_cap_configured;
    solver->ilutp_enabled = fresh->ilutp_enabled;
    solver->ilutp_threshold = fresh->ilutp_threshold;
    solver->ilutp_full = fresh->ilutp_full;
    solver->ilutp_full_limit = fresh->ilutp_full_limit;
    solver->ilutp_symbolic = fresh->ilutp_symbolic;
    solver->ilutp_md = fresh->ilutp_md;
    solver->ilutp_reuse = fresh->ilutp_reuse;
    solver->mfamg_terminal_spai = fresh->mfamg_terminal_spai;
    solver->ilut_equil = fresh->ilut_equil;

    /* GCRO-DR configuration is stored outside options[] / params[]. */
    solver->recycle_target_dim = fresh->recycle_target_dim;
    solver->recycle_keep_threshold = fresh->recycle_keep_threshold;
    solver->recycle_reject_threshold = fresh->recycle_reject_threshold;

    /* Preflight already completed: copy cannot fail or allocate here. */
    lis_fgcrodr_profile_copy(solver,fresh);

    solver->precision = solver->options[LIS_OPTIONS_PRECISION];
    solver->setup = LIS_FALSE;
    solver->retcode = LIS_SUCCESS;
    solver->iter = 0;
    solver->iter2 = 0;
    solver->resid = (LIS_REAL)0.0;

    lis_solver_destroy(fresh);

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_replace_if_changed"
LIS_INT
lis_solver_set_option_replace_if_changed(
    const char *text,
    LIS_SOLVER solver,
    LIS_INT *changed)
{
    LIS_SOLVER fresh;
    LIS_INT err;
    LIS_INT i;
    LIS_INT different;
    char *copy;
    size_t len;

    LIS_DEBUG_FUNC_IN;

    if(changed)
        *changed = LIS_FALSE;

    if(solver==NULL || text==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"solver or option text is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    fresh = NULL;
    copy = NULL;
    different = LIS_FALSE;

    err = lis_solver_create(&fresh);
    if(err)
        return err;

    len = strlen(text);
    copy = (char *)lis_malloc(
        len+1,
        "lis_solver_set_option_replace_if_changed::copy");
    if(copy==NULL)
    {
        lis_solver_destroy(fresh);
        LIS_SETERR_MEM(len+1);
        return LIS_ERR_OUT_OF_MEMORY;
    }

    memcpy(copy,text,len+1);

    err = lis_solver_set_option(copy,fresh);
    lis_free(copy);
    if(err)
    {
        lis_solver_destroy(fresh);
        return err;
    }

    for(i=0;i<LIS_OPTIONS_LEN;i++)
    {
        if(solver->options[i]!=fresh->options[i])
        {
            different = LIS_TRUE;
            break;
        }
    }

    if(!different)
    {
        for(i=0;i<LIS_PARAMS_LEN;i++)
        {
            if(solver->params[i]!=fresh->params[i])
            {
                different = LIS_TRUE;
                break;
            }
        }
    }

    if(!different && (solver->kkt_primal!=fresh->kkt_primal ||
                      solver->kkt_triangular!=fresh->kkt_triangular ||
                      solver->kkt_max_nnz!=fresh->kkt_max_nnz))
        different = LIS_TRUE;
    if(!different && solver->mfamg_block_size!=fresh->mfamg_block_size)
        different = LIS_TRUE;
    if(!different && solver->mfamg_fine_agg_factor!=fresh->mfamg_fine_agg_factor)
        different = LIS_TRUE;
    if(!different && solver->mfamg_vcycle_smooth_steps!=fresh->mfamg_vcycle_smooth_steps)
        different = LIS_TRUE;
    if(!different && solver->mfamg_smoothed_aggregation!=fresh->mfamg_smoothed_aggregation)
        different = LIS_TRUE;
    if(!different && (solver->mfamg_sa_refresh!=fresh->mfamg_sa_refresh ||
                      solver->mfamg_sa_fp32!=fresh->mfamg_sa_fp32 ||
                      solver->mfamg_terminal_spai!=fresh->mfamg_terminal_spai ||
                      solver->projected_maxiter!=fresh->projected_maxiter ||
                      solver->sequence_residual_restarts!=fresh->sequence_residual_restarts ||
                      solver->sequence_backward_error!=fresh->sequence_backward_error))
        different = LIS_TRUE;
    if(!different && solver->mfamg_deep_sibling_merge!=fresh->mfamg_deep_sibling_merge)
        different = LIS_TRUE;
    if(!different && solver->mfamg_galerkin_cache_mib!=fresh->mfamg_galerkin_cache_mib)
        different = LIS_TRUE;
    if(!different && solver->mfamg_contact_aware!=fresh->mfamg_contact_aware)
        different = LIS_TRUE;
    if(!different && (solver->ilut_rcm!=fresh->ilut_rcm ||
                      solver->ilut_row_scale!=fresh->ilut_row_scale ||
                      solver->ilut_ras_overlap!=fresh->ilut_ras_overlap ||
                      solver->ilut_ras_domains!=fresh->ilut_ras_domains ||
                      solver->ilut_ras_view!=fresh->ilut_ras_view ||
                      solver->ilut_schur!=fresh->ilut_schur ||
                      solver->ilutp_enabled!=fresh->ilutp_enabled ||
                      solver->ilutp_threshold!=fresh->ilutp_threshold ||
                      solver->ilutp_full!=fresh->ilutp_full ||
                      solver->ilutp_full_limit!=fresh->ilutp_full_limit ||
                      solver->ilutp_symbolic!=fresh->ilutp_symbolic ||
                      solver->ilutp_md!=fresh->ilutp_md ||
                      solver->ilutp_reuse!=fresh->ilutp_reuse ||
                      solver->ilut_equil!=fresh->ilut_equil))
        different = LIS_TRUE;

    if(!different && (!lis_solver_ilutp_memory_equal(&solver->ilutp_memory,
                                                     &fresh->ilutp_memory) ||
                      solver->krylov_lazy!=fresh->krylov_lazy ||
                      solver->opencl_krylov_lazy_max_bytes!=fresh->opencl_krylov_lazy_max_bytes ||
                      solver->opencl_krylov_lazy_cap_configured!=fresh->opencl_krylov_lazy_cap_configured))
        different = LIS_TRUE;

    /* Include solver-specific GCRO-DR profile fields in comparisons. */
    if(!different &&
       (solver->recycle_target_dim!=fresh->recycle_target_dim ||
        solver->recycle_keep_threshold!=fresh->recycle_keep_threshold ||
        solver->recycle_reject_threshold!=fresh->recycle_reject_threshold))
        different = LIS_TRUE;

    if(!different && !lis_fgcrodr_profile_equal(solver,fresh))
        different = LIS_TRUE;

    lis_solver_destroy(fresh);

    if(!different)
    {
        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
    }

    err = lis_solver_set_option_replace(text,solver);
    if(err)
        return err;

    if(changed)
        *changed = LIS_TRUE;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_tolerance"
LIS_INT
lis_solver_set_tolerance(
    LIS_SOLVER solver,
    LIS_REAL tolerance)
{
    LIS_DEBUG_FUNC_IN;

    if(solver==NULL || !isfinite((double)tolerance) || tolerance<0.0)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "solver is NULL or tolerance is invalid\n");
        return LIS_ERR_ILL_ARG;
    }

    solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN] =
        (LIS_SCALAR)tolerance;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_tolerance"
LIS_INT
lis_solver_get_tolerance(
    LIS_SOLVER solver,
    LIS_REAL *tolerance)
{
    LIS_DEBUG_FUNC_IN;

    if(solver==NULL || tolerance==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "solver or tolerance output is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    *tolerance = (LIS_REAL)
        solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_maxiter"
LIS_INT
lis_solver_set_maxiter(
    LIS_SOLVER solver,
    LIS_INT maxiter)
{
    LIS_DEBUG_FUNC_IN;

    if(solver==NULL || maxiter<0)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "solver is NULL or maximum iteration count is negative\n");
        return LIS_ERR_ILL_ARG;
    }

    solver->options[LIS_OPTIONS_MAXITER] = maxiter;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_maxiter"
LIS_INT
lis_solver_get_maxiter(
    LIS_SOLVER solver,
    LIS_INT *maxiter)
{
    LIS_DEBUG_FUNC_IN;

    if(solver==NULL || maxiter==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "solver or maximum-iteration output is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    *maxiter = solver->options[LIS_OPTIONS_MAXITER];

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_report"
LIS_INT
lis_solver_get_report(
    LIS_SOLVER solver,
    LIS_SOLVE_REPORT *report)
{
    LIS_SOLVE_REPORT tmp;
    LIS_INT err;

    LIS_DEBUG_FUNC_IN;

    if(solver==NULL || report==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "solver or report output is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    memset(&tmp,0,sizeof(tmp));

    err = lis_solver_get_status(solver,&tmp.status);
    if(err) return err;

    err = lis_solver_get_iterex(
        solver,
        &tmp.iterations,
        &tmp.iterations_double,
        &tmp.iterations_quad);
    if(err) return err;

    err = lis_solver_get_residualnorm(solver,&tmp.residual_norm);
    if(err) return err;

    err = lis_solver_get_timeex(
        solver,
        &tmp.time,
        &tmp.iteration_time,
        &tmp.preconditioner_time,
        &tmp.preconditioner_create_time,
        &tmp.preconditioner_iteration_time);
    if(err) return err;

    *report = tmp;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}
