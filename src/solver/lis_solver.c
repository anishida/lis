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
#include <stdarg.h>
/*NEH deleted reference to "math.h" from lis.h, and placed here,*/
/*NEH for consistency . . .*/
#include <math.h>
#include <ctype.h>
#include <errno.h>
#include <stdint.h>
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"
#include "lis_solver_capabilities.h"
#include "lis_matrix_materialize.h"
#include "../matrix/lis_condense_internal.h"

/************************************************
 * lis_solver_init
 * lis_solver_create
 * lis_solver_destroy
 * lis_solver_work_destroy
 * lis_solver_set_option
 * lis_solver_get_option
 * lis_solve
 ************************************************/

#define LIS_SOLVERS_LEN                 27


LIS_SOLVER_CHECK_PARAMS lis_solver_check_params[] = {
	NULL,
	lis_cg_check_params       , lis_bicg_check_params      , lis_cgs_check_params, 
	lis_bicgstab_check_params , lis_bicgstabl_check_params , lis_gpbicg_check_params, 
	lis_tfqmr_check_params    , lis_orthomin_check_params  , lis_gmres_check_params,
	lis_jacobi_check_params   , lis_gs_check_params        , lis_sor_check_params,
	lis_bicgsafe_check_params , lis_cr_check_params        , lis_bicr_check_params,
	lis_crs_check_params      , lis_bicrstab_check_params  , lis_gpbicr_check_params,
	lis_bicrsafe_check_params , lis_fgmres_check_params    , lis_idrs_check_params,
	lis_idr1_check_params     , lis_minres_check_params    , lis_cocg_check_params,
	lis_cocr_check_params, lis_gcrodr_check_params, lis_fgcrodr_check_params
};

LIS_SOLVER_MALLOC_WORK lis_solver_malloc_work[] = {
	NULL,
	lis_cg_malloc_work       , lis_bicg_malloc_work      , lis_cgs_malloc_work, 
	lis_bicgstab_malloc_work , lis_bicgstabl_malloc_work , lis_gpbicg_malloc_work, 
	lis_tfqmr_malloc_work    , lis_orthomin_malloc_work  , lis_gmres_malloc_work,
	lis_jacobi_malloc_work   , lis_gs_malloc_work        , lis_sor_malloc_work,
	lis_bicgsafe_malloc_work , lis_cr_malloc_work        , lis_bicr_malloc_work,
	lis_crs_malloc_work      , lis_bicrstab_malloc_work  , lis_gpbicr_malloc_work,
	lis_bicrsafe_malloc_work , lis_fgmres_malloc_work    , lis_idrs_malloc_work,
	lis_idr1_malloc_work     , lis_minres_malloc_work    , lis_cocg_malloc_work,
        lis_cocr_malloc_work, lis_gcrodr_malloc_work, lis_fgcrodr_malloc_work
};

LIS_SOLVER_EXECUTE lis_solver_execute[] = {
	NULL,
	lis_cg       , lis_bicg      , lis_cgs, 
	lis_bicgstab , lis_bicgstabl , lis_gpbicg, 
	lis_tfqmr    , lis_orthomin  , lis_gmres,
	lis_jacobi   , lis_gs        , lis_sor,
	lis_bicgsafe , lis_cr        , lis_bicr,
	lis_crs      , lis_bicrstab  , lis_gpbicr,
	lis_bicrsafe , lis_fgmres    , lis_idrs, 
	lis_idr1     , lis_minres    , lis_cocg,
	lis_cocr, lis_gcrodr, lis_fgcrodr
};

LIS_SOLVER_EXECUTE lis_solver_execute_conv_cond[] = {
	NULL,
	lis_cg       , lis_bicg      , lis_cgs, 
	lis_bicgstab , lis_bicgstabl , lis_gpbicg, 
	NULL         , lis_orthomin  , lis_gmres,
	NULL         , NULL          , NULL,
	lis_bicgsafe , lis_cr        , lis_bicr,
	lis_crs      , lis_bicrstab  , lis_gpbicr,
	lis_bicrsafe , lis_fgmres    , lis_idrs, 
	lis_idr1     , NULL          , lis_cocg,
	lis_cocr, lis_gcrodr, lis_fgcrodr
};

#ifdef USE_QUAD_PRECISION
	LIS_SOLVER_EXECUTE lis_solver_execute_quad[] = {
		NULL,
		lis_cg_quad       , lis_bicg_quad      , lis_cgs_quad, 
		lis_bicgstab_quad , lis_bicgstabl_quad , lis_gpbicg_quad,
		lis_tfqmr_quad    , lis_orthomin_quad  , lis_gmres_quad,
		NULL              , NULL               , NULL,
		lis_bicgsafe_quad , lis_cr_quad        , lis_bicr_quad,
		lis_crs_quad      , lis_bicrstab_quad  , lis_gpbicr_quad,
		lis_bicrsafe_quad , lis_fgmres_quad    , NULL,
		NULL              , NULL               , NULL,
		NULL, NULL, lis_fgcrodr_quad
	};
	LIS_SOLVER_EXECUTE lis_solver_execute_switch[] = {
		NULL,
		lis_cg_switch       , lis_bicg_switch , lis_cgs_switch, 
		lis_bicgstab_switch , NULL            , lis_gpbicg_switch,
		NULL                , NULL            , lis_gmres_switch,
		NULL                , NULL            , NULL,
		NULL                , NULL            , NULL,
		NULL                , NULL            , NULL,
		NULL                , NULL            , NULL,
		NULL                , NULL            , NULL,
		NULL, NULL, NULL
	};
	/*
	LIS_SOLVER_EXECUTE lis_solver_execute_periodic[] = {
		NULL,
		lis_cg_periodic       , lis_bicg_periodic , lis_cgs_periodic, 
		lis_bicgstab_periodic , NULL              , lis_gpbicg_periodic,
		NULL                  , NULL              , NULL,
		NULL                  , NULL              , NULL,
		NULL
	};
	*/
#endif

LIS_SOLVER_GET_RESIDUAL lis_solver_get_residual[] = {
	lis_solver_get_residual_nrm2_r, 
	lis_solver_get_residual_nrm2_r, 
	lis_solver_get_residual_nrm1_b
};

LIS_INT LIS_USE_AT_TYPE[] = {
	0,
	LIS_MATRIX_CSC,LIS_MATRIX_CSR
	};
#define LIS_SOLVER_OPTION_LEN		49
#define LIS_PRINT_LEN			4
#define LIS_SCALE_LEN			3
#define LIS_TRUEFALSE_LEN		2
#define LIS_PRECISION_LEN		3
#define LIS_STORAGE_LEN			11
#define LIS_CONV_COND_LEN		3

char *LIS_SOLVER_OPTNAME[] = {
	"-maxiter",           "-tol",           "-print",          "-scale",         "-ssor_omega",
	"-ilu_fill",          "-ilu_relax",     "-is_alpha",       "-is_level",      "-is_m",
	"-hybrid_maxiter",    "-hybrid_ell",    "-hybrid_restart", "-hybrid_tol",    "-hybrid_omega",
	"-hybrid_i",          "-sainv_drop",    "-ric2s_tau",      "-ric2s_sigma",   "-ric2s_gamma",
	"-restart",           "-ell",           "-omega",          "-i",             "-p",
	"-f",                 "-h",             "-ver",            "-hybrid_p",      "-initx_zeros",
	"-adds",              "-adds_iter",     "-f",              "-use_at",        "-switch_tol",
	"-switch_maxiter",    "-saamg_unsym",   "-iluc_drop",      "-iluc_gamma",    "-iluc_rate",
	"-storage",           "-storage_block", "-conv_cond",      "-tol_w",         "-saamg_theta",	"-irestart",
	"-maxiter_noimp",      "-ilu_pivot_tol",
	"-ilutras_budget"
};

LIS_INT LIS_SOLVER_OPTACT[] = {
	LIS_OPTIONS_MAXITER          , LIS_PARAMS_RESID          , LIS_OPTIONS_OUTPUT        , LIS_OPTIONS_SCALE        , LIS_PARAMS_SSOR_OMEGA ,
	LIS_OPTIONS_FILL             , LIS_PARAMS_RELAX          , LIS_PARAMS_ALPHA          , LIS_OPTIONS_ISLEVEL      , LIS_OPTIONS_M     ,
	LIS_OPTIONS_PMAXITER         , LIS_OPTIONS_PELL          , LIS_OPTIONS_PRESTART      , LIS_PARAMS_PRESID        , LIS_PARAMS_POMEGA     ,
	LIS_OPTIONS_PSOLVER          , LIS_PARAMS_DROP           , LIS_PARAMS_TAU            , LIS_PARAMS_SIGMA         , LIS_PARAMS_GAMMA  ,
	LIS_OPTIONS_RESTART          , LIS_OPTIONS_ELL           , LIS_PARAMS_OMEGA          , LIS_OPTIONS_SOLVER       , LIS_OPTIONS_PRECON,
	LIS_OPTIONS_FILE             , LIS_OPTIONS_HELP          , LIS_OPTIONS_VER           , LIS_OPTIONS_PPRECON      , LIS_OPTIONS_INITGUESS_ZEROS,
	LIS_OPTIONS_ADDS             , LIS_OPTIONS_ADDS_ITER     , LIS_OPTIONS_PRECISION     , LIS_OPTIONS_USE_AT       , LIS_PARAMS_SWITCH_RESID,
	LIS_OPTIONS_SWITCH_MAXITER   , LIS_OPTIONS_SAAMG_UNSYM   , LIS_PARAMS_DROP           , LIS_PARAMS_GAMMA         , LIS_PARAMS_RATE, 
	LIS_OPTIONS_STORAGE          , LIS_OPTIONS_STORAGE_BLOCK , LIS_OPTIONS_CONV_COND     , LIS_PARAMS_RESID_WEIGHT  , LIS_PARAMS_SAAMG_THETA, LIS_OPTIONS_IDRS_RESTART,
	LIS_OPTIONS_MAXITER_NO_IMP       , LIS_PARAMS_ILU_PIVOT_TOL,
	LIS_PARAMS_ILUTRAS_BUDGET
};

char *lis_solver_atoi[]    = {"cg", "bicg", "cgs", "bicgstab", "bicgstabl", "gpbicg", "tfqmr","orthomin", "gmres", "jacobi", "gs", "sor", "bicgsafe", "cr", "bicr", "crs", "bicrstab", "gpbicr", "bicrsafe", "fgmres", "idrs", "idr1", "minres", "cocg", "cocr", "gcrodr", "fgcrodr"};
char *lis_precon_atoi[]    = {"none", "jacobi", "ilu", "ssor", "hybrid", "is", "sainv", "saamg", "iluc", "ilut", "bjacobi", "", "mfamg", "mfamg_ilutp", "kkt", "ilut-ras"};
char *lis_storage_atoi[]   = {"csr", "csc", "msr", "dia", "ell", "jad", "bsr", "bsc", "vbr", "coo", "dns"};
char *lis_print_atoi[]     = {"none", "mem", "out", "all"};
char *lis_scale_atoi[]     = {"none", "jacobi", "symm_diag"};
char *lis_truefalse_atoi[] = {"false", "true"};
char *lis_precision_atoi[] = {"double", "quad", "switch"};
char *lis_conv_cond_atoi[] = {"nrm2_r", "nrm2_b", "nrm1_b"};

char *lis_solvername[] = {"", "CG", "BiCG", "CGS", "BiCGSTAB", "BiCGSTAB(l)", "GPBiCG", "TFQMR", "Orthomin", "GMRES", "Jacobi",	"Gauss-Seidel", "SOR", "BiCGSafe", "CR", "BiCR", "CRS", "BiCRSTAB", "GPBiCR", "BiCRSafe", "FGMRES", "IDR(s)", "IDR(1)", "MINRES", "COCG", "COCR", "GCRO-DR", "FGCRO-DR"};
char *lis_preconname[] = {"none", "Jacobi", "ILU", "SSOR", "Hybrid", "I+S", "SAINV", "SAAMG", "Crout ILU", "ILUT", "Block Jacobi", "", "MFAMG", "MFAMG+P", "KKT Schur", "ILUT-RAS"};

char *lis_returncode[] = {"LIS_SUCCESS", "LIS_ILL_OPTION", "LIS_BREAKDOWN", "LIS_OUT_OF_MEMORY", "LIS_MAXITER", "LIS_NOT_IMPLEMENTED", "LIS_ERR_FILE_IO", "LIS_ERR_ILUTP_BUDGET"};
char *lis_precisionname[] = {"double", "quad", "switch"};
char *lis_storagename[]   = {"CSR", "CSC", "MSR", "DIA", "ELL", "JAD", "BSR", "BSC", "VBR", "COO", "DNS"};

LIS_VECTOR lis_solver_residual_history = NULL;

#undef __FUNC__
#define __FUNC__ "lis_solver_init"
LIS_INT lis_solver_init(LIS_SOLVER solver)
{

	LIS_DEBUG_FUNC_IN;

	solver->A        = NULL;
	solver->Ah       = NULL;
	solver->b        = NULL;
	solver->x        = NULL;
	solver->d        = NULL;
	solver->work     = NULL;
	solver->rhistory = NULL;
	solver->monitor = NULL;
	solver->monitor_data = NULL;
	solver->convergence = NULL;
	solver->convergence_data = NULL;
	solver->precon   = NULL;
	solver->num_threads = 0;
        solver->fgcrodr_state = NULL;
	solver->sequence_policy = LIS_SEQUENCE_POLICY_MANUAL;
	solver->sequence_precon_refresh_policy =
		LIS_SEQUENCE_PRECON_REFRESH_SAFE;
	solver->sequence_precon = NULL;
	solver->sequence_precon_matrix = NULL;
	solver->sequence_precon_structure_generation = 0;
	solver->sequence_precon_value_generation = 0;
	solver->sequence_precon_matrix_type = LIS_MATRIX_NULL;
	solver->sequence_precon_is_scaled = LIS_FALSE;
	solver->sequence_precon_type = LIS_PRECON_TYPE_NONE;
	solver->sequence_precon_max_age = 0;
	solver->sequence_mfamg_max_age = 0;
	solver->sequence_mfamg_iteration_budget = 0;
	solver->sequence_precon_age = 0;
	solver->precon_half_mode = LIS_PRECON_HALF_OFF;
	solver->ilut_rcm = 0;
	solver->ilut_row_scale = 0;
	solver->sequence_precon_ilut_rcm = 0;
	solver->sequence_precon_ilut_row_scale = 0;
	solver->ilut_ras_overlap = -1;
	solver->ilut_ras_domains = 2;
	solver->ilut_ras_view = 0;
	solver->mfamg_galerkin_cache_mib = 0;
	solver->sequence_precon_ilut_ras_view = 0;
	solver->sequence_precon_mfamg_galerkin_cache_mib = 0;
	solver->mfamg_terminal_spai = 0;
	solver->sequence_precon_mfamg_terminal_spai = 0;
	solver->ilut_schur = 0;
	solver->sequence_precon_ilut_ras_overlap = -1;
	solver->sequence_precon_ilut_ras_domains = 2;
	solver->sequence_precon_ilut_schur = 0;
    memset(&solver->ilutp_memory,0,sizeof(solver->ilutp_memory));
    solver->ilutp_memory.threads=1;
    solver->ilutp_memory.arena_target=4096;
    solver->ilutp_memory.drop_l=solver->ilutp_memory.drop_u=solver->ilutp_memory.store_l=-1.0;
    solver->sequence_precon_ilutp_memory=solver->ilutp_memory;
    solver->krylov_lazy=-1;
    solver->opencl_krylov_lazy_max_bytes=0;
    solver->opencl_krylov_lazy_cap_configured=0;
	solver->ilutp_enabled = 0;
	solver->ilutp_threshold = 0.5;
	solver->sequence_precon_ilutp_enabled = 0;
	solver->sequence_precon_ilutp_threshold = 0.5;
	solver->ilutp_full = 0;
	solver->ilutp_full_limit = 0;
	solver->sequence_precon_ilutp_full = 0;
	solver->sequence_precon_ilutp_full_limit = 0;
	solver->ilutp_symbolic = solver->ilutp_md = solver->ilutp_reuse = 0;
	solver->sequence_precon_ilutp_symbolic = solver->sequence_precon_ilutp_md = solver->sequence_precon_ilutp_reuse = 0;
	solver->ilut_equil = 0;
	solver->sequence_precon_ilut_equil = 0;
	solver->sequence_precon_half_mode = LIS_PRECON_HALF_OFF;
	solver->sequence_initial_residual = 0.0;
	solver->sequence_rhs_norm = 0.0;
	solver->sequence_true_residual = 0.0;
	solver->sequence_true_relative_residual = 0.0;
	solver->sequence_warm_start_kept = LIS_FALSE;
	solver->sequence_initial_residual_valid = LIS_FALSE;
	solver->sequence_true_residual_valid = LIS_FALSE;

	solver->sequence_diag_attempts = 0;
	solver->sequence_diag_retries = 0;
	solver->sequence_diag_recycle_resets = 0;
	solver->sequence_diag_precon_rebuilds = 0;
	solver->sequence_diag_first_retcode = LIS_SUCCESS;
	solver->sequence_diag_final_retcode = LIS_SUCCESS;
	solver->sequence_diag_initial_warm_start_kept = LIS_FALSE;
	solver->sequence_diag_initial_residual_valid = LIS_FALSE;
	solver->sequence_diag_initial_residual = 0.0;
	solver->sequence_diag_rhs_norm = 0.0;

	solver->sequence_diag_total_solves = 0;
	solver->sequence_diag_total_attempts = 0;
	solver->sequence_diag_total_retries = 0;
	solver->sequence_diag_total_recycle_resets = 0;
	solver->sequence_diag_total_precon_rebuilds = 0;
	solver->near_nullspace = NULL;
	solver->nullspace = NULL;
	solver->left_nullspace = NULL;
	solver->nullspace_dim = 0;
	solver->left_nullspace_dim = 0;
	solver->rhs_compatibility_policy =
	    LIS_RHS_POLICY_ASSUME_COMPATIBLE;
	solver->rhs_compatibility_tol = (LIS_REAL)1.0e-12;
	solver->near_nullspace_dim = 0;
	solver->amg_coarse_basis = NULL;
	solver->amg_coarse_basis_dim = 0;
	solver->mfamg_block_size = 1;
	solver->mfamg_fine_agg_factor = 0;
	solver->mfamg_vcycle_smooth_steps = 1;
	solver->mfamg_smoothed_aggregation = 0;
	solver->mfamg_node_map = NULL;
	solver->mfamg_node_map_n = 0;
	solver->mfamg_node_map_block = 1;
	solver->projected_maxiter = -1;
	solver->sequence_residual_restarts = 0;
	solver->sequence_backward_error = 0.0;
	solver->mfamg_sa_refresh = 1;
	solver->mfamg_sa_fp32 = -1;
	solver->sequence_precon_mfamg_sa_fp32 = 0;
	solver->sequence_precon_mfamg_smoothed_aggregation = 0;
	solver->mfamg_deep_sibling_merge = 0;
	solver->mfamg_contact_aware = 0;
	solver->mfamg_contact_partition = NULL;
	solver->mfamg_contact_partition_n = 0;
	solver->sequence_precon_mfamg_contact_aware = 0;
	solver->kkt_primal = solver->kkt_triangular = 0;
    solver->kkt_max_nnz = solver->sequence_precon_kkt_max_nnz = 0;
	solver->sequence_precon_kkt_primal = solver->sequence_precon_kkt_triangular = 0;
	solver->sequence_precon_mfamg_block_size = 1;
	solver->sequence_precon_mfamg_fine_agg_factor = 0;
	solver->sequence_precon_mfamg_vcycle_smooth_steps = 1;
	solver->sequence_precon_mfamg_deep_sibling_merge = 0;
	solver->near_nullspace_coarse = NULL;
	solver->near_nullspace_balanced = LIS_FALSE;
	solver->recycle_u = NULL;
	solver->recycle_zu = NULL;
	solver->recycle_c = NULL;
	solver->recycle_dim = 0;
	solver->recycle_alloc = 0;
	solver->recycle_valid = LIS_FALSE;
	solver->recycle_builds = 0;
	solver->recycle_updates = 0;
	solver->recycle_uses = 0;
	solver->recycle_rejects = 0;
	solver->recycle_target_dim = 8;
	solver->recycle_keep_threshold = 0.90;
	solver->recycle_reject_threshold = 0.35;
	solver->recycle_quality = 0.0;
	solver->recycle_quality_min = 0.0;
	solver->recycle_last_action = LIS_GCRODR_RECYCLE_NONE;
	solver->recycle_cross_uses = 0;
	solver->recycle_policy_keeps = 0;
	solver->recycle_policy_refreshes = 0;
	solver->recycle_policy_rejects = 0;

	solver->worklen   = 0;
	solver->iter      = 0;
	solver->iter2     = 0;
	solver->resid     = 0;
	solver->time      = 0;
	solver->itime     = 0;
	solver->ptime     = 0;
	/* Initialize every diagnostic exposed by lis_solver_get_report(). */
	solver->p_c_time  = 0;
	solver->p_i_time  = 0;
	solver->retcode   = LIS_SUCCESS;
	solver->precision = LIS_PRECISION_DOUBLE;

	solver->options[LIS_OPTIONS_SOLVER]               = LIS_SOLVER_BICG;
	solver->options[LIS_OPTIONS_PRECON]               = LIS_PRECON_TYPE_NONE;
	solver->options[LIS_OPTIONS_OUTPUT]               = LIS_FALSE;
	solver->options[LIS_OPTIONS_MAXITER]              = 1000;
	solver->options[LIS_OPTIONS_RESTART]              = 40;
	solver->options[LIS_OPTIONS_ELL]                  = 2;
	solver->options[LIS_OPTIONS_SCALE]                = LIS_SCALE_NONE;
	solver->options[LIS_OPTIONS_FILL]                 = 0;
	solver->options[LIS_OPTIONS_M]                    = 3;
	solver->options[LIS_OPTIONS_PSOLVER]              = LIS_SOLVER_SOR;
	solver->options[LIS_OPTIONS_PMAXITER]             = 25;
	solver->options[LIS_OPTIONS_PRESTART]             = 40;
	solver->options[LIS_OPTIONS_PELL]                 = 2;
	solver->options[LIS_OPTIONS_PPRECON]              = LIS_PRECON_TYPE_NONE;
	solver->options[LIS_OPTIONS_ISLEVEL]              = 1;
	solver->options[LIS_OPTIONS_INITGUESS_ZEROS]      = LIS_TRUE;
	solver->options[LIS_OPTIONS_ADDS]                 = LIS_FALSE;
	solver->options[LIS_OPTIONS_ADDS_ITER]            = 1;
	solver->options[LIS_OPTIONS_PRECISION]            = LIS_PRECISION_DOUBLE;
	solver->options[LIS_OPTIONS_USE_AT]               = LIS_FALSE;
	solver->options[LIS_OPTIONS_SWITCH_MAXITER]       = -1;
	solver->options[LIS_OPTIONS_SAAMG_UNSYM]          = LIS_FALSE;
	solver->options[LIS_OPTIONS_STORAGE]              = 0;
	solver->options[LIS_OPTIONS_STORAGE_BLOCK]        = 2;
	solver->options[LIS_OPTIONS_CONV_COND]            = 0;
	solver->options[LIS_OPTIONS_INIT_SHADOW_RESID]    = LIS_RESID;
	solver->options[LIS_OPTIONS_IDRS_RESTART]         = 2;
	solver->options[LIS_OPTIONS_MAXITER_NO_IMP]       = 0;

	solver->params[LIS_PARAMS_RESID        -LIS_OPTIONS_LEN] = 1.0e-12;
	solver->params[LIS_PARAMS_RESID_WEIGHT -LIS_OPTIONS_LEN] = 1.0;
	solver->params[LIS_PARAMS_OMEGA        -LIS_OPTIONS_LEN] = 1.9;
	solver->params[LIS_PARAMS_SSOR_OMEGA   -LIS_OPTIONS_LEN] = 1.0;
	solver->params[LIS_PARAMS_RELAX        -LIS_OPTIONS_LEN] = 1.0;
	solver->params[LIS_PARAMS_DROP         -LIS_OPTIONS_LEN] = 0.05;
	solver->params[LIS_PARAMS_ALPHA        -LIS_OPTIONS_LEN] = 1.0;
	solver->params[LIS_PARAMS_TAU          -LIS_OPTIONS_LEN] = 0.05;
	solver->params[LIS_PARAMS_SIGMA        -LIS_OPTIONS_LEN] = 2.0;
	solver->params[LIS_PARAMS_GAMMA        -LIS_OPTIONS_LEN] = 1.0;
	solver->params[LIS_PARAMS_PRESID       -LIS_OPTIONS_LEN] = 1.0e-3;
	solver->params[LIS_PARAMS_POMEGA       -LIS_OPTIONS_LEN] = 1.5;
	solver->params[LIS_PARAMS_SWITCH_RESID -LIS_OPTIONS_LEN] = 1.0e-12;
	solver->params[LIS_PARAMS_RATE         -LIS_OPTIONS_LEN] = 5.0;
	solver->params[LIS_PARAMS_SAAMG_THETA  -LIS_OPTIONS_LEN] = 0.05;
        solver->params[LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN] = 0.0;
	solver->params[LIS_PARAMS_ILUTRAS_BUDGET -LIS_OPTIONS_LEN] = 0.5;

	/* reset solver->setup */
	solver->setup = LIS_FALSE;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_create"
LIS_INT lis_solver_create(LIS_SOLVER *solver)
{
	LIS_DEBUG_FUNC_IN;

	*solver = NULL;

	*solver = (LIS_SOLVER)lis_malloc( sizeof(struct LIS_SOLVER_STRUCT),"lis_solver_create::solver" );
	if( NULL==*solver )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_SOLVER_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	lis_solver_init(*solver);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_monitor"
LIS_INT lis_solver_set_monitor(
	LIS_SOLVER solver,
	LIS_SOLVER_MONITOR_CALLBACK monitor,
	void *user_data)
{
	LIS_DEBUG_FUNC_IN;

	if( solver==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"solver is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	solver->monitor = monitor;
	solver->monitor_data = monitor ? user_data : NULL;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
#undef __FUNC__
#define __FUNC__ "lis_solver_set_convergence"
LIS_INT lis_solver_set_convergence(
	LIS_SOLVER solver,
	LIS_SOLVER_CONVERGENCE_CALLBACK convergence,
	void *user_data)
{
	LIS_DEBUG_FUNC_IN;

	if( solver==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"solver is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	solver->convergence = convergence;
	solver->convergence_data =
		convergence ? user_data : NULL;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

void lis_solver_monitor_residual(
	LIS_SOLVER solver,
	LIS_INT iter,
	LIS_REAL residual,
	LIS_REAL tolerance,
	LIS_INT residual_kind)
{
	if( solver==NULL || solver->monitor==NULL )
	{
		return;
	}

	solver->monitor(
		solver,
		iter,
		residual,
		tolerance,
		residual_kind,
		solver->monitor_data);
}

LIS_INT lis_solver_test_convergence(
	LIS_SOLVER solver,
	LIS_INT iter,
	LIS_REAL residual,
	LIS_REAL tolerance,
	LIS_INT residual_kind,
	LIS_INT default_converged)
{
	if( solver!=NULL && solver->convergence!=NULL )
	{
		return solver->convergence(
			solver,
			iter,
			residual,
			tolerance,
			residual_kind,
			solver->convergence_data)
			? LIS_TRUE : LIS_FALSE;
	}

	return default_converged ? LIS_TRUE : LIS_FALSE;
}
#undef __FUNC__
#define __FUNC__ "lis_solver_work_vector_compatible"
LIS_INT lis_solver_work_vector_compatible(
	LIS_VECTOR v,
	LIS_MATRIX A,
	LIS_INT precision)
{
	LIS_INT i;
#ifdef USE_MPI
	int mpi_err,comm_result;
#endif

	LIS_DEBUG_FUNC_IN;

	if( v==NULL || A==NULL )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}

	if( v->label!=LIS_LABEL_VECTOR || A->label!=LIS_LABEL_MATRIX )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}

	if( v->precision!=precision ||
		v->gn!=A->gn ||
		v->n!=A->n ||
		v->np!=A->np ||
		v->pad!=A->pad ||
		v->origin!=A->origin ||
		v->my_rank!=A->my_rank ||
		v->nprocs!=A->nprocs ||
		v->is!=A->is ||
		v->ie!=A->ie )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}

#ifdef USE_MPI
	mpi_err = MPI_Comm_compare(v->comm,A->comm,&comm_result);
	if( mpi_err!=MPI_SUCCESS ||
		(comm_result!=MPI_IDENT && comm_result!=MPI_CONGRUENT) )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}

	if( v->ranges==NULL || A->ranges==NULL )
	{
		if( v->ranges!=A->ranges )
		{
			LIS_DEBUG_FUNC_OUT;
			return LIS_FALSE;
		}
	}
	else
	{
		for(i=0;i<=A->nprocs;i++)
		{
			if( v->ranges[i]!=A->ranges[i] )
			{
				LIS_DEBUG_FUNC_OUT;
				return LIS_FALSE;
			}
		}
	}
#else
	(void)i;
	if( v->comm!=A->comm )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}
#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_TRUE;
}

static LIS_INT
lis_solver_work_expected_length(LIS_SOLVER solver)
{
	LIS_INT nsolver;
	LIS_INT restart;
	LIS_INT l;
	LIS_INT s;

	if( solver==NULL ) return -1;

	nsolver = solver->options[LIS_OPTIONS_SOLVER];

	switch( nsolver )
	{
	case LIS_SOLVER_CG:
		return 4;

	case LIS_SOLVER_BICG:
		return 6;

	case LIS_SOLVER_CGS:
		return 7;

	case LIS_SOLVER_BICGSTAB:
		return 7;

	case LIS_SOLVER_BICGSTABL:
		l = solver->options[LIS_OPTIONS_ELL];
		if( l<0 ) return -1;
		return 4 + 2*(l+1);

	case LIS_SOLVER_GPBICG:
		return 14;

	case LIS_SOLVER_TFQMR:
		return 9;

	case LIS_SOLVER_ORTHOMIN:
		restart = solver->options[LIS_OPTIONS_RESTART];
		if( restart<0 ) return -1;
		return 3 + 3*(restart+1);

	case LIS_SOLVER_GMRES:
		restart = solver->options[LIS_OPTIONS_RESTART];
		if( restart<0 ) return -1;
		return 4 + (restart+1);

	case LIS_SOLVER_JACOBI:
		return 4;

	case LIS_SOLVER_GS:
		return 3;

	case LIS_SOLVER_SOR:
		return 3;

	case LIS_SOLVER_BICGSAFE:
		return 12;

	case LIS_SOLVER_CR:
		return 6;

	case LIS_SOLVER_BICR:
		return 10;

	case LIS_SOLVER_CRS:
		return 6;

	case LIS_SOLVER_BICRSTAB:
		return 9;

	case LIS_SOLVER_GPBICR:
		return 14;

	case LIS_SOLVER_BICRSAFE:
		return 13;

	case LIS_SOLVER_FGMRES:
		restart = solver->options[LIS_OPTIONS_RESTART];
		if( restart<0 ) return -1;
		return 4 + (2*restart+1);

	case LIS_SOLVER_GCRODR:
        case LIS_SOLVER_FGCRODR:
		restart = solver->options[LIS_OPTIONS_RESTART];
		if( restart<0 ) return -1;
		return 4 + (2*restart+1);

	case LIS_SOLVER_IDRS:
	case LIS_SOLVER_IDR1:
		s = solver->options[LIS_OPTIONS_IDRS_RESTART];
		if( s<0 ) return -1;
		return 4 + 3*s;

	case LIS_SOLVER_MINRES:
		return 7;

	case LIS_SOLVER_COCG:
		return 4;

	case LIS_SOLVER_COCR:
		return 6;

	default:
		return -1;
	}
}


static LIS_INT
lis_solver_work_small_vector_compatible(
	LIS_VECTOR v,
	LIS_MATRIX A,
	LIS_INT precision,
	LIS_INT local_n)
{
	LIS_INT i;
#ifdef USE_MPI
	int mpi_err,comm_result;
#endif

	if( v==NULL || A==NULL || local_n<0 )
	{
		return LIS_FALSE;
	}

	if( v->label!=LIS_LABEL_VECTOR ||
		v->precision!=precision ||
		v->n!=local_n ||
		v->np!=local_n ||
		v->pad!=0 ||
		v->my_rank!=A->my_rank ||
		v->nprocs!=A->nprocs )
	{
		return LIS_FALSE;
	}

#ifdef USE_MPI
	mpi_err = MPI_Comm_compare(v->comm,A->comm,&comm_result);
	if( mpi_err!=MPI_SUCCESS ||
		(comm_result!=MPI_IDENT && comm_result!=MPI_CONGRUENT) )
	{
		return LIS_FALSE;
	}

	if( v->ranges==NULL )
	{
		return LIS_FALSE;
	}

	for(i=0;i<=v->nprocs;i++)
	{
		if( v->ranges[i]!=i*local_n )
		{
			return LIS_FALSE;
		}
	}

	if( v->gn!=local_n*v->nprocs ||
		v->is!=v->my_rank*local_n ||
		v->ie!=(v->my_rank+1)*local_n )
	{
		return LIS_FALSE;
	}
#else
	(void)i;

	if( v->comm!=A->comm ||
		v->gn!=local_n ||
		v->is!=0 ||
		v->ie!=local_n )
	{
		return LIS_FALSE;
	}
#endif

	return LIS_TRUE;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_work_compatible"
LIS_INT lis_solver_work_compatible(LIS_SOLVER solver)
{
	LIS_INT i;
	LIS_INT worklen;
	LIS_INT precision;
	LIS_INT nsolver;
	LIS_INT restart;
	LIS_INT first;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL ||
		solver->A==NULL ||
		solver->work==NULL )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}

	worklen = lis_solver_work_expected_length(solver);

	if( worklen<0 || solver->worklen!=worklen )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_FALSE;
	}

	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		precision = LIS_PRECISION_DEFAULT;
	}
	else
	{
		precision = LIS_PRECISION_QUAD;
	}

	nsolver = solver->options[LIS_OPTIONS_SOLVER];
	first   = 0;

	if( nsolver==LIS_SOLVER_GMRES ||
		nsolver==LIS_SOLVER_FGMRES ||
		nsolver==LIS_SOLVER_GCRODR ||
                nsolver==LIS_SOLVER_FGCRODR )
	{
		restart = solver->options[LIS_OPTIONS_RESTART];

		if( restart<0 ||
			!lis_solver_work_small_vector_compatible(
				solver->work[0],
				solver->A,
				precision,
				restart+1) )
		{
			LIS_DEBUG_FUNC_OUT;
			return LIS_FALSE;
		}

		first = 1;
	}

	for(i=first;i<worklen;i++)
	{
		if( !lis_solver_work_vector_compatible(
				solver->work[i],
				solver->A,
				precision) )
		{
			LIS_DEBUG_FUNC_OUT;
			return LIS_FALSE;
		}
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_TRUE;
}

static LIS_INT lis_solver_work_reset(LIS_SOLVER solver)
{
    LIS_INT i,err;

    if( solver==NULL || solver->work==NULL )
    {
        return LIS_SUCCESS;
    }

    for(i=0;i<solver->worklen;i++)
    {
        if( solver->work[i]==NULL )
        {
            continue;
        }

#ifdef USE_QUAD_PRECISION
        if( solver->work[i]->precision==LIS_PRECISION_DEFAULT )
        {
            err = lis_vector_set_all(0.0,solver->work[i]);
        }
        else
        {
            err = lis_vector_set_allex_nm(0.0,solver->work[i]);
        }
#else
        err = lis_vector_set_all(0.0,solver->work[i]);
#endif

        if( err )
        {
            return err;
        }
    }

    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_work_destroy"
LIS_INT lis_solver_work_destroy(LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( solver && solver->work )
	{
		for(i=0;i<solver->worklen;i++) lis_vector_destroy(solver->work[i]);
		lis_free(solver->work);
		solver->work    = NULL;
		solver->worklen = 0;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

static LIS_INT
lis_solver_vector_compatible(
	LIS_VECTOR a,
	LIS_VECTOR b)
{
	LIS_INT i;
#ifdef USE_MPI
	int mpi_err,comm_result;
#endif

	if( a==NULL || b==NULL )
	{
		return LIS_FALSE;
	}
	if( a->label!=LIS_LABEL_VECTOR ||
		b->label!=LIS_LABEL_VECTOR )
	{
		return LIS_FALSE;
	}
	if( a->precision!=b->precision ||
		a->gn!=b->gn ||
		a->n!=b->n ||
		a->np!=b->np ||
		a->pad!=b->pad ||
		a->origin!=b->origin ||
		a->my_rank!=b->my_rank ||
		a->nprocs!=b->nprocs ||
		a->is!=b->is ||
		a->ie!=b->ie )
	{
		return LIS_FALSE;
	}

#ifdef USE_MPI
	mpi_err = MPI_Comm_compare(
		a->comm,b->comm,&comm_result);

	if( mpi_err!=MPI_SUCCESS ||
		(comm_result!=MPI_IDENT &&
		 comm_result!=MPI_CONGRUENT) )
	{
		return LIS_FALSE;
	}

	if( a->ranges==NULL || b->ranges==NULL )
	{
		if( a->ranges!=b->ranges )
		{
			return LIS_FALSE;
		}
	}
	else
	{
		for(i=0;i<=a->nprocs;i++)
		{
			if( a->ranges[i]!=b->ranges[i] )
			{
				return LIS_FALSE;
			}
		}
	}
#else
	(void)i;
	if( a->comm!=b->comm )
	{
		return LIS_FALSE;
	}
#endif

	return LIS_TRUE;
}



#undef __FUNC__
#define __FUNC__ "lis_solver_orthonormalize_basis"
static LIS_INT
lis_solver_orthonormalize_basis(
    LIS_SOLVER solver,
    LIS_VECTOR basis[],
    LIS_INT basis_dim)
{
    LIS_INT i,j,pass,err;
    LIS_REAL nrm0,nrm;
    const LIS_REAL dependence_tol = (LIS_REAL)1.0e-12;
    LIS_SCALAR alpha;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "solver is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    if(
        basis_dim<=0
        ||
        basis==NULL)
    {
        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
    }

    for(i=0;i<basis_dim;i++)
    {
        err =
            lis_vector_nrm2(
                basis[i],
                &nrm0);

        if(err)
        {
            return err;
        }

        if(
            !isfinite((double)nrm0)
            ||
            nrm0<=0.0)
        {
            LIS_SETERR(
                LIS_ERR_ILL_ARG,
                "nullspace basis contains a zero or non-finite vector\n");
            return LIS_ERR_ILL_ARG;
        }

        /*
         * Two-pass modified Gram-Schmidt improves loss of
         * orthogonality for nearly dependent basis vectors.
     * The current solve path is restricted to default precision.
         */
        for(pass=0;pass<2;pass++)
        {
            for(j=0;j<i;j++)
            {
                err =
                    lis_vector_dot(
                        basis[j],
                        basis[i],
                        &alpha);

                if(err)
                {
                    return err;
                }

                err =
                    lis_vector_axpy(
                        -alpha,
                        basis[j],
                        basis[i]);

                if(err)
                {
                    return err;
                }
            }
        }

        err =
            lis_vector_nrm2(
                basis[i],
                &nrm);

        if(err)
        {
            return err;
        }

        if(
            !isfinite((double)nrm)
            ||
            nrm<=dependence_tol*nrm0)
        {
            LIS_SETERR(
                LIS_ERR_ILL_ARG,
                "nullspace basis is linearly dependent\n");
            return LIS_ERR_ILL_ARG;
        }

        err =
            lis_vector_scale(
                (LIS_SCALAR)(1.0/nrm),
                basis[i]);

        if(err)
        {
            return err;
        }
    }

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_clear_nullspace"
LIS_INT lis_solver_clear_nullspace(LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"solver is NULL\n");

		return LIS_ERR_ILL_ARG;
	}


	if( solver->nullspace )
	{
		for(i=0;i<solver->nullspace_dim;i++)
		{
			if( solver->nullspace[i] )
			{
				lis_vector_destroy(
					solver->nullspace[i]);
			}
		}

		lis_free(solver->nullspace);
	}

	solver->nullspace = NULL;
	solver->nullspace_dim = 0;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_clear_left_nullspace"
LIS_INT lis_solver_clear_left_nullspace(LIS_SOLVER solver)
{
    LIS_INT i;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL )
    {
            LIS_SETERR(
                    LIS_ERR_ILL_ARG,
                    "solver is NULL\n");

            return LIS_ERR_ILL_ARG;
    }


    if( solver->left_nullspace )
    {
            for(i=0;i<solver->left_nullspace_dim;i++)
            {
                    if( solver->left_nullspace[i] )
                    {
                            lis_vector_destroy(
                                    solver->left_nullspace[i]);
                    }
            }

            lis_free(solver->left_nullspace);
    }

    solver->left_nullspace = NULL;
    solver->left_nullspace_dim = 0;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_left_nullspace"
LIS_INT lis_solver_set_left_nullspace(
    LIS_SOLVER solver,
    LIS_INT nvec,
    LIS_VECTOR vectors[])
{
    LIS_VECTOR *owned;
    LIS_INT i,j,err;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || nvec<0 )
    {
            LIS_SETERR(
                    LIS_ERR_ILL_ARG,
                    "invalid left-nullspace arguments\n");

            return LIS_ERR_ILL_ARG;
    }

    if( nvec==0 )
    {
            return lis_solver_clear_left_nullspace(solver);
    }

    if( vectors==NULL )
    {
            LIS_SETERR(
                    LIS_ERR_ILL_ARG,
                    "left-nullspace vector array is NULL\n");

            return LIS_ERR_ILL_ARG;
    }

    for(i=0;i<nvec;i++)
    {
            if( vectors[i]==NULL ||
                    vectors[i]->label!=LIS_LABEL_VECTOR )
            {
                    LIS_SETERR(
                            LIS_ERR_ILL_ARG,
                            "invalid left-nullspace vector\n");

                    return LIS_ERR_ILL_ARG;
            }

            if( i>0 &&
                    !lis_solver_vector_compatible(
                            vectors[0],vectors[i]) )
            {
                    LIS_SETERR(
                            LIS_ERR_ILL_ARG,
                            "left-nullspace vectors must have compatible layouts\n");

                    return LIS_ERR_ILL_ARG;
            }
    }

    owned = (LIS_VECTOR *)lis_malloc(
            nvec*sizeof(LIS_VECTOR),
            "lis_solver_set_left_nullspace::owned");

    if( owned==NULL )
    {
            LIS_SETERR_MEM(nvec*sizeof(LIS_VECTOR));
            return LIS_OUT_OF_MEMORY;
    }

    for(i=0;i<nvec;i++)
    {
            owned[i] = NULL;
    }

    for(i=0;i<nvec;i++)
    {
            err = lis_vector_duplicate(
                    vectors[i],
                    &owned[i]);

            if( err )
            {
                    for(j=0;j<nvec;j++)
                    {
                            if( owned[j] )
                            {
                                    lis_vector_destroy(
                                            owned[j]);
                            }
                    }

                    lis_free(owned);
                    return err;
            }

            err = lis_vector_copy(
                    vectors[i],
                    owned[i]);

            if( err )
            {
                    for(j=0;j<nvec;j++)
                    {
                            if( owned[j] )
                            {
                                    lis_vector_destroy(
                                            owned[j]);
                            }
                    }

                    lis_free(owned);
                    return err;
            }
    }

    err = lis_solver_clear_left_nullspace(solver);
    if( err )
    {
            for(i=0;i<nvec;i++)
            {
                    lis_vector_destroy(owned[i]);
            }

            lis_free(owned);
            return err;
    }

    solver->left_nullspace = owned;
    solver->left_nullspace_dim = nvec;

    err =
        lis_solver_orthonormalize_basis(
            solver,
            solver->left_nullspace,
            solver->left_nullspace_dim);

    if( err )
    {
        lis_solver_clear_left_nullspace(solver);
        return err;
    }

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_check_rhs_compatibility"
LIS_INT lis_solver_check_rhs_compatibility(
    LIS_SOLVER solver,
    LIS_VECTOR rhs,
    LIS_REAL *defect,
    LIS_REAL *relative_defect)
{
    LIS_INT i,err;
    LIS_SCALAR *coefficients;
    LIS_REAL rhs_norm;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "solver is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    if( rhs==NULL ||
        defect==NULL ||
        relative_defect==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid RHS compatibility arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    if( solver->left_nullspace==NULL ||
        solver->left_nullspace_dim<=0 )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "left nullspace is not configured\n");
        return LIS_ERR_ILL_ARG;
    }

    if( !lis_solver_vector_compatible(
            solver->left_nullspace[0],
            rhs) )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "RHS layout is incompatible with left nullspace\n");
        return LIS_ERR_ILL_ARG;
    }

    coefficients =
        (LIS_SCALAR *)lis_malloc(
            solver->left_nullspace_dim
                *sizeof(LIS_SCALAR),
            "lis_solver_check_rhs_compatibility::coefficients");

    if( coefficients==NULL )
    {
        LIS_SETERR_MEM(
            solver->left_nullspace_dim
                *sizeof(LIS_SCALAR));
        return LIS_OUT_OF_MEMORY;
    }

    for(i=0;i<solver->left_nullspace_dim;i++)
    {
        err =
            lis_vector_dot(
                solver->left_nullspace[i],
                rhs,
                &coefficients[i]);

        if( err )
        {
            lis_free(coefficients);
            return err;
        }
    }

    err =
        lis_array_nrm2(
            solver->left_nullspace_dim,
            coefficients,
            defect);

    lis_free(coefficients);

    if( err )
    {
        return err;
    }

    err = lis_vector_nrm2(rhs,&rhs_norm);

    if( err )
    {
        return err;
    }

    *relative_defect =
        rhs_norm==0.0
        ? 0.0
        : *defect/rhs_norm;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_project_rhs_compatible"
LIS_INT lis_solver_project_rhs_compatible(
    LIS_SOLVER solver,
    LIS_VECTOR rhs,
    LIS_VECTOR projected_rhs)
{
    LIS_INT i,err;
    LIS_SCALAR coefficient;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "solver is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    if( rhs==NULL ||
        projected_rhs==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid RHS projection arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    if( solver->left_nullspace==NULL ||
        solver->left_nullspace_dim<=0 )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "left nullspace is not configured\n");
        return LIS_ERR_ILL_ARG;
    }

    if( !lis_solver_vector_compatible(
            solver->left_nullspace[0],
            rhs) )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "RHS layout is incompatible with left nullspace\n");
        return LIS_ERR_ILL_ARG;
    }

    if( !lis_solver_vector_compatible(
            rhs,
            projected_rhs) )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "projected RHS layout is incompatible with input RHS\n");
        return LIS_ERR_ILL_ARG;
    }

    if( rhs==projected_rhs ||
        (rhs->value!=NULL &&
         rhs->value==projected_rhs->value) )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "RHS projection requires distinct input and output storage\n");
        return LIS_ERR_ILL_ARG;
    }

    for(i=0;i<solver->left_nullspace_dim;i++)
    {
        if(
            projected_rhs==solver->left_nullspace[i]
            ||
            (projected_rhs->value!=NULL &&
             projected_rhs->value==
                solver->left_nullspace[i]->value))
        {
            LIS_SETERR(
                LIS_ERR_ILL_ARG,
                "projected RHS must not alias left-nullspace storage\n");
            return LIS_ERR_ILL_ARG;
        }
    }

    err =
        lis_vector_copy(
            rhs,
            projected_rhs);

    if( err )
    {
        return err;
    }

    for(i=0;i<solver->left_nullspace_dim;i++)
    {
        err =
            lis_vector_dot(
                solver->left_nullspace[i],
                rhs,
                &coefficient);

        if( err )
        {
            return err;
        }

        err =
            lis_vector_axpy(
                -coefficient,
                solver->left_nullspace[i],
                projected_rhs);

        if( err )
        {
            return err;
        }
    }

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__

#undef __FUNC__
#define __FUNC__ "lis_solver_set_rhs_compatibility_policy"
LIS_INT lis_solver_set_rhs_compatibility_policy(
    LIS_SOLVER solver,
    LIS_INT policy)
{
    if( solver==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "solver is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    if(
        policy!=LIS_RHS_POLICY_ASSUME_COMPATIBLE
        &&
        policy!=LIS_RHS_POLICY_REJECT
        &&
        policy!=LIS_RHS_POLICY_PROJECT)
    {
        LIS_SETERR1(
            LIS_ERR_ILL_ARG,
            "invalid RHS compatibility policy (%D)\n",
            policy);
        return LIS_ERR_ILL_ARG;
    }

    solver->rhs_compatibility_policy = policy;

    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_rhs_compatibility_policy"
LIS_INT lis_solver_get_rhs_compatibility_policy(
    LIS_SOLVER solver,
    LIS_INT *policy)
{
    if( solver==NULL || policy==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid RHS compatibility policy query\n");
        return LIS_ERR_ILL_ARG;
    }

    *policy = solver->rhs_compatibility_policy;

    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_rhs_compatibility_tolerance"
LIS_INT lis_solver_set_rhs_compatibility_tolerance(
    LIS_SOLVER solver,
    LIS_REAL tolerance)
{
    if(
        solver==NULL
        ||
        tolerance!=tolerance
        ||
        !isfinite((double)tolerance)
        ||
        tolerance<0.0)
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid RHS compatibility tolerance\n");
        return LIS_ERR_ILL_ARG;
    }

    solver->rhs_compatibility_tol = tolerance;

    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_rhs_compatibility_tolerance"
LIS_INT lis_solver_get_rhs_compatibility_tolerance(
    LIS_SOLVER solver,
    LIS_REAL *tolerance)
{
    if( solver==NULL || tolerance==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid RHS compatibility tolerance query\n");
        return LIS_ERR_ILL_ARG;
    }

    *tolerance = solver->rhs_compatibility_tol;

    return LIS_SUCCESS;
}



static LIS_INT
lis_solver_prepare_rhs_for_solve(
    LIS_MATRIX A,
    LIS_VECTOR rhs,
    LIS_SOLVER solver,
    LIS_VECTOR *effective_rhs,
    LIS_VECTOR *owned_rhs)
{
    LIS_INT err;
    LIS_REAL defect;
    LIS_REAL relative_defect;
    LIS_VECTOR projected_rhs = NULL;

    *effective_rhs = rhs;
    *owned_rhs = NULL;

    /*
     * lis_solve_setup() uses a temporary RHS only to prepare the
     * solver/preconditioner.  It is not a physical solve RHS.
     */
    if( solver->setup )
    {
        return LIS_SUCCESS;
    }

    /*
     * Preserve legacy behaviour by default.  A configured policy
     * has an effect only when a left nullspace is available.
     */
    if(
        solver->rhs_compatibility_policy==
            LIS_RHS_POLICY_ASSUME_COMPATIBLE
        ||
        solver->left_nullspace==NULL
        ||
        solver->left_nullspace_dim<=0)
    {
        return LIS_SUCCESS;
    }

    if(
        solver->rhs_compatibility_policy==
            LIS_RHS_POLICY_REJECT)
    {
        err =
            lis_solver_check_rhs_compatibility(
                solver,
                rhs,
                &defect,
                &relative_defect);

        if( err )
        {
            return err;
        }

        if(
            relative_defect!=relative_defect
            ||
            relative_defect>
                solver->rhs_compatibility_tol)
        {
            LIS_SETERR(
                LIS_ERR_ILL_ARG,
                "RHS is incompatible with the configured left nullspace\n");

            return LIS_ERR_ILL_ARG;
        }

        return LIS_SUCCESS;
    }

    if(
        solver->rhs_compatibility_policy==
            LIS_RHS_POLICY_PROJECT)
    {
        #ifndef USE_QUAD_PRECISION
            err =
                lis_vector_duplicate(
                    A,
                    &projected_rhs);
        #else
            if(
                solver->options[LIS_OPTIONS_PRECISION]==
                    LIS_PRECISION_DOUBLE)
            {
                err =
                    lis_vector_duplicate(
                        A,
                        &projected_rhs);
            }
            else
            {
                err =
                    lis_vector_duplicateex(
                        LIS_PRECISION_QUAD,
                        A,
                        &projected_rhs);
            }
        #endif

        if( err )
        {
            return err;
        }

        err =
            lis_solver_project_rhs_compatible(
                solver,
                rhs,
                projected_rhs);

        if( err )
        {
            lis_vector_destroy(
                projected_rhs);

            return err;
        }

        *effective_rhs = projected_rhs;
        *owned_rhs = projected_rhs;

        return LIS_SUCCESS;
    }

    LIS_SETERR(
        LIS_ERR_ILL_ARG,
        "invalid RHS compatibility policy\n");

    return LIS_ERR_ILL_ARG;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_nullspace"
LIS_INT lis_solver_set_nullspace(
	LIS_SOLVER solver,
	LIS_INT nvec,
	LIS_VECTOR vectors[])
{
	LIS_VECTOR *owned;
	LIS_INT i,j,err;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL || nvec<0 )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid near-nullspace arguments\n");

		return LIS_ERR_ILL_ARG;
	}

	if( nvec==0 )
	{
		return lis_solver_clear_nullspace(solver);
	}

	if( vectors==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"near-nullspace vector array is NULL\n");

		return LIS_ERR_ILL_ARG;
	}

	for(i=0;i<nvec;i++)
	{
		if( vectors[i]==NULL ||
			vectors[i]->label!=LIS_LABEL_VECTOR )
		{
			LIS_SETERR(
				LIS_ERR_ILL_ARG,
				"invalid near-nullspace vector\n");

			return LIS_ERR_ILL_ARG;
		}

		if( i>0 &&
			!lis_solver_vector_compatible(
				vectors[0],vectors[i]) )
		{
			LIS_SETERR(
				LIS_ERR_ILL_ARG,
				"near-nullspace vectors must have compatible layouts\n");

			return LIS_ERR_ILL_ARG;
		}
	}

	owned = (LIS_VECTOR *)lis_malloc(
		nvec*sizeof(LIS_VECTOR),
		"lis_solver_set_nullspace::owned");

	if( owned==NULL )
	{
		LIS_SETERR_MEM(nvec*sizeof(LIS_VECTOR));
		return LIS_OUT_OF_MEMORY;
	}

	for(i=0;i<nvec;i++)
	{
		owned[i] = NULL;
	}

	for(i=0;i<nvec;i++)
	{
		err = lis_vector_duplicate(
			vectors[i],
			&owned[i]);

		if( err )
		{
			for(j=0;j<nvec;j++)
			{
				if( owned[j] )
				{
					lis_vector_destroy(owned[j]);
				}
			}

			lis_free(owned);
			return err;
		}

		err = lis_vector_copy(
			vectors[i],
			owned[i]);

		if( err )
		{
			for(j=0;j<nvec;j++)
			{
				if( owned[j] )
				{
					lis_vector_destroy(owned[j]);
				}
			}

			lis_free(owned);
			return err;
		}
	}

	err = lis_solver_clear_nullspace(solver);
	if( err )
	{
		for(i=0;i<nvec;i++)
		{
			lis_vector_destroy(owned[i]);
		}

		lis_free(owned);
		return err;
	}

	solver->nullspace = owned;
	solver->nullspace_dim = nvec;
	err =
	    lis_solver_orthonormalize_basis(
	        solver,
	        solver->nullspace,
	        solver->nullspace_dim);

	if(err)
	{
	    lis_solver_clear_nullspace(solver);
	    return err;
	}


	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}



#undef __FUNC__
#define __FUNC__ "lis_solver_project_nullspace"
LIS_INT
lis_solver_project_nullspace(
    LIS_SOLVER solver,
    LIS_VECTOR vector)
{
    LIS_INT i,pass,err;
    LIS_SCALAR alpha;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || vector==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "solver or vector is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    if(
        solver->nullspace_dim<=0
        ||
        solver->nullspace==NULL)
    {
        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
    }

    /*
     * The stored basis is orthonormal.  A second pass keeps the
     * projected vector orthogonal to the basis to working accuracy.
     */
    for(pass=0;pass<2;pass++)
    {
        for(i=0;i<solver->nullspace_dim;i++)
        {
            err =
                lis_vector_dot(
                    solver->nullspace[i],
                    vector,
                    &alpha);

            if(err)
            {
                return err;
            }

            err =
                lis_vector_axpy(
                    -alpha,
                    solver->nullspace[i],
                    vector);

            if(err)
            {
                return err;
            }
        }
    }

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_clear_near_nullspace"
LIS_INT lis_solver_clear_near_nullspace(LIS_SOLVER solver)
{
	LIS_INT i,err;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"solver is NULL\n");

		return LIS_ERR_ILL_ARG;
	}

	/* A sequence-owned MFAMG hierarchy may still contain interpolation
	 * derived from the old legacy basis. Retire reusable state before
	 * releasing a nonempty basis. Empty-to-empty clear is a no-op.
	 * Do not destroy caller-owned preconditioners. */
	if(solver->near_nullspace_dim>0 && solver->sequence_precon!=NULL)
	{
		err=lis_solver_reset_sequence(solver);
		if(err) return err;
	}
	lis_solver_near_nullspace_coarse_destroy(solver);

	if( solver->near_nullspace )
	{
		for(i=0;i<solver->near_nullspace_dim;i++)
		{
			if( solver->near_nullspace[i] )
			{
				lis_vector_destroy(
					solver->near_nullspace[i]);
			}
		}

		lis_free(solver->near_nullspace);
	}

	solver->near_nullspace = NULL;
	solver->near_nullspace_dim = 0;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_near_nullspace"
LIS_INT lis_solver_set_near_nullspace(
	LIS_SOLVER solver,
	LIS_INT nvec,
	LIS_VECTOR vectors[])
{
	LIS_VECTOR *owned;
	LIS_INT i,j,err;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL || nvec<0 )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid near-nullspace arguments\n");

		return LIS_ERR_ILL_ARG;
	}

	if( nvec==0 )
	{
		return lis_solver_clear_near_nullspace(solver);
	}

	if( vectors==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"near-nullspace vector array is NULL\n");

		return LIS_ERR_ILL_ARG;
	}

	for(i=0;i<nvec;i++)
	{
		if( vectors[i]==NULL ||
			vectors[i]->label!=LIS_LABEL_VECTOR )
		{
			LIS_SETERR(
				LIS_ERR_ILL_ARG,
				"invalid near-nullspace vector\n");

			return LIS_ERR_ILL_ARG;
		}

		if( i>0 &&
			!lis_solver_vector_compatible(
				vectors[0],vectors[i]) )
		{
			LIS_SETERR(
				LIS_ERR_ILL_ARG,
				"near-nullspace vectors must have compatible layouts\n");

			return LIS_ERR_ILL_ARG;
		}
	}

	owned = (LIS_VECTOR *)lis_malloc(
		nvec*sizeof(LIS_VECTOR),
		"lis_solver_set_near_nullspace::owned");

	if( owned==NULL )
	{
		LIS_SETERR_MEM(nvec*sizeof(LIS_VECTOR));
		return LIS_OUT_OF_MEMORY;
	}

	for(i=0;i<nvec;i++)
	{
		owned[i] = NULL;
	}

	for(i=0;i<nvec;i++)
	{
		err = lis_vector_duplicate(
			vectors[i],
			&owned[i]);

		if( err )
		{
			for(j=0;j<nvec;j++)
			{
				if( owned[j] )
				{
					lis_vector_destroy(owned[j]);
				}
			}

			lis_free(owned);
			return err;
		}

		err = lis_vector_copy(
			vectors[i],
			owned[i]);

		if( err )
		{
			for(j=0;j<nvec;j++)
			{
				if( owned[j] )
				{
					lis_vector_destroy(owned[j]);
				}
			}

			lis_free(owned);
			return err;
		}
	}

	/* Adding a previously absent legacy basis also invalidates the
	 * hierarchy; clear(empty) deliberately does not. */
	if(solver->near_nullspace_dim==0 && solver->sequence_precon!=NULL)
		err=lis_solver_reset_sequence(solver);
	else
		err=LIS_SUCCESS;
	if(!err)err=lis_solver_clear_near_nullspace(solver);
	if( err )
	{
		for(i=0;i<nvec;i++)
		{
			lis_vector_destroy(owned[i]);
		}

		lis_free(owned);
		return err;
	}

	solver->near_nullspace = owned;
	solver->near_nullspace_dim = nvec;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_near_nullspace_balanced"
LIS_INT lis_solver_set_near_nullspace_balanced(LIS_SOLVER solver,LIS_INT enabled)
{
    LIS_INT err;
    if(!solver || (enabled!=LIS_FALSE && enabled!=LIS_TRUE))
        return LIS_ERR_ILL_ARG;
    if(solver->near_nullspace_balanced==enabled)return LIS_SUCCESS;
    err=lis_solver_near_nullspace_coarse_destroy(solver);
    if(err)return err;
    solver->near_nullspace_balanced=enabled;
    return LIS_SUCCESS;
}

/* The explicit basis is independent of the near-nullspace coarse state. */
static void lis_solver_free_amg_basis(LIS_VECTOR *basis,LIS_INT n)
{
    LIS_INT i;
    if(basis==NULL) return;
    for(i=0;i<n;i++)
        if(basis[i]) lis_vector_destroy(basis[i]);
    lis_free(basis);
}

LIS_INT lis_solver_amg_basis_dim(LIS_SOLVER solver)
{
    return solver->amg_coarse_basis_dim>0 ?
        solver->amg_coarse_basis_dim : solver->near_nullspace_dim;
}

LIS_VECTOR *lis_solver_amg_basis_vectors(LIS_SOLVER solver)
{
    return solver->amg_coarse_basis_dim>0 ?
        solver->amg_coarse_basis : solver->near_nullspace;
}

LIS_INT lis_solver_get_amg_coarse_basis_dim(LIS_SOLVER solver,LIS_INT *dim)
{
    if(solver==NULL || dim==NULL) return LIS_ERR_ILL_ARG;
    *dim=solver->amg_coarse_basis_dim;
    return LIS_SUCCESS;
}

LIS_INT lis_solver_copy_amg_coarse_basis_vector(
    LIS_SOLVER solver,LIS_INT index,LIS_VECTOR out)
{
    LIS_VECTOR src;
    if(!solver || index<0 || index>=solver->amg_coarse_basis_dim ||
       !solver->amg_coarse_basis || !out)
        return LIS_ERR_ILL_ARG;
    src=solver->amg_coarse_basis[index];
    if(!lis_solver_vector_compatible(src,out) || !src->value || !out->value)
        return LIS_ERR_ILL_ARG;
    return lis_vector_copy(src,out);
}

/* Exact representation equality is intentional: no tolerance-based
 * numerical decision may retain a changed hierarchy. Distributed modes
 * conservatively take the normal setter path on every rank. */
static LIS_INT lis_solver_amg_basis_unchanged(
    LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR vectors[])
{
    LIS_INT i;
    size_t bytes;
    if(solver->amg_coarse_basis_dim!=nvec || !solver->amg_coarse_basis ||
       vectors[0]->nprocs!=1 || vectors[0]->precision!=LIS_PRECISION_DEFAULT ||
       vectors[0]->n<=0 ||
       (uintmax_t)vectors[0]->n>SIZE_MAX/sizeof(LIS_SCALAR))
        return LIS_FALSE;
    bytes=(size_t)vectors[0]->n*sizeof(LIS_SCALAR);
    for(i=0;i<nvec;i++)
        if(!lis_solver_vector_compatible(solver->amg_coarse_basis[i],vectors[i]) ||
           !solver->amg_coarse_basis[i]->value || !vectors[i]->value ||
           memcmp(solver->amg_coarse_basis[i]->value,vectors[i]->value,bytes))
            return LIS_FALSE;
    return LIS_TRUE;
}

LIS_INT lis_solver_clear_amg_coarse_basis(LIS_SOLVER solver)
{
    LIS_INT err;
    if(solver==NULL) return LIS_ERR_ILL_ARG;
    if(solver->amg_coarse_basis==NULL) return LIS_SUCCESS;
    err=lis_solver_reset_sequence(solver);
    if(err) return err;
    lis_solver_free_amg_basis(solver->amg_coarse_basis,solver->amg_coarse_basis_dim);
    solver->amg_coarse_basis=NULL;
    solver->amg_coarse_basis_dim=0;
    return LIS_SUCCESS;
}

LIS_INT lis_solver_set_amg_coarse_basis(
    LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR vectors[])
{
    LIS_VECTOR *owned;
    LIS_INT i,err;
    size_t bytes;
    if(solver==NULL || nvec<0 || (nvec>0 && vectors==NULL))
        return LIS_ERR_ILL_ARG;
    if(nvec==0) return lis_solver_clear_amg_coarse_basis(solver);
    if((size_t)nvec>((size_t)-1)/sizeof(*owned))
        return LIS_OUT_OF_MEMORY;
    for(i=0;i<nvec;i++)
        if(vectors[i]==NULL || vectors[i]->label!=LIS_LABEL_VECTOR ||
           !lis_solver_vector_compatible(vectors[0],vectors[i]))
            return LIS_ERR_ILL_ARG;
    if(nvec>vectors[0]->gn) return LIS_ERR_ILL_ARG;
    if(lis_solver_amg_basis_unchanged(solver,nvec,vectors)) return LIS_SUCCESS;
    bytes=(size_t)nvec*sizeof(*owned);
    owned=(LIS_VECTOR *)lis_malloc(bytes,"lis_solver_set_amg_coarse_basis::owned");
    if(owned==NULL) return LIS_OUT_OF_MEMORY;
    memset(owned,0,bytes);
    for(i=0;i<nvec;i++)
    {
        err=lis_vector_duplicate(vectors[i],&owned[i]);
        if(err) goto fail;
        err=lis_vector_copy(vectors[i],owned[i]);
        if(err) goto fail;
    }
    /* Stage all allocations before invalidating retained hierarchy state. */
    err=lis_solver_reset_sequence(solver);
    if(err) goto fail;
    lis_solver_free_amg_basis(solver->amg_coarse_basis,solver->amg_coarse_basis_dim);
    solver->amg_coarse_basis=owned;
    solver->amg_coarse_basis_dim=nvec;
    return LIS_SUCCESS;
fail:
    lis_solver_free_amg_basis(owned,nvec);
    return err;
}

/* Store partition labels by value, not by caller reference. Replacing labels
 * invalidates a retained hierarchy even when the matrix is unchanged. */
#undef __FUNC__
#define __FUNC__ "lis_solver_set_mfamg_contact_partition"
LIS_INT lis_solver_set_mfamg_contact_partition(
	LIS_SOLVER solver, LIS_INT nlocal, const LIS_INT *partition)
{
	LIS_INT *copy = NULL;
	LIS_INT err;
	size_t bytes;

	if(solver==NULL || nlocal<0 ||
	   (nlocal>0 && partition==NULL) ||
	   (nlocal==0 && partition!=NULL))
		return LIS_ERR_ILL_ARG;
	if((size_t)nlocal > ((size_t)-1)/sizeof(LIS_INT))
		return LIS_OUT_OF_MEMORY;
	bytes = (size_t)nlocal*sizeof(LIS_INT);
	if(nlocal>0)
	{
		copy = (LIS_INT *)lis_malloc(bytes,
			"lis_solver_set_mfamg_contact_partition::copy");
		if(copy==NULL)
		{
			LIS_SETERR_MEM(bytes);
			return LIS_OUT_OF_MEMORY;
		}
		memcpy(copy,partition,bytes);
	}
	err = lis_solver_reset_sequence(solver);
	if(err)
	{
		if(copy!=NULL) lis_free(copy);
		return err;
	}
	if(solver->mfamg_contact_partition!=NULL)
		lis_free(solver->mfamg_contact_partition);
	solver->mfamg_contact_partition = copy;
	solver->mfamg_contact_partition_n = nlocal;
	return LIS_SUCCESS;
}

static int lis_solver_node_label_compare(const void *a,const void *b)
{
	LIS_INT x=*(const LIS_INT *)a, y=*(const LIS_INT *)b;
	return (x>y)-(x<y);
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_mfamg_node_map"
LIS_INT lis_solver_set_mfamg_node_map(
	LIS_SOLVER solver, LIS_INT nlocal, const LIS_INT *node)
{
	LIS_INT *copy = NULL;
	LIS_INT err, i, run = 0, block = 1;
	size_t bytes;

	if(solver==NULL || nlocal<0 || (nlocal>0 && node==NULL) ||
	   (nlocal==0 && node!=NULL))
		return LIS_ERR_ILL_ARG;
	if((size_t)nlocal > ((size_t)-1)/sizeof(LIS_INT))
		return LIS_OUT_OF_MEMORY;
	bytes = (size_t)nlocal*sizeof(LIS_INT);
	if(nlocal>0)
	{
		copy = (LIS_INT *)lis_malloc(bytes,"lis_solver_set_mfamg_node_map::copy");
		if(copy==NULL)
		{
			LIS_SETERR_MEM(bytes);
			return LIS_OUT_OF_MEMORY;
		}
		/* Default block: the largest node, at most three unknowns. */
		memcpy(copy,node,bytes);
		qsort(copy,(size_t)nlocal,sizeof(LIS_INT),lis_solver_node_label_compare);
		for(i=0;i<nlocal;i++)
		{
			run = i>0 && copy[i]>=0 && copy[i]==copy[i-1] ? run+1 : 1;
			if(run>block) block = run;
		}
		if(block>3) block = 3;
		memcpy(copy,node,bytes);
	}
	err = lis_solver_reset_sequence(solver);
	if(err)
	{
		if(copy!=NULL) lis_free(copy);
		return err;
	}
	if(solver->mfamg_node_map!=NULL)
		lis_free(solver->mfamg_node_map);
	solver->mfamg_node_map = copy;
	solver->mfamg_node_map_n = nlocal;
	solver->mfamg_node_map_block = block;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_destroy"
LIS_INT lis_solver_destroy(LIS_SOLVER solver)
{
	LIS_DEBUG_FUNC_IN;

	if( solver )
	{
		lis_solver_sequence_precon_destroy(solver);
		lis_solver_work_destroy(solver);
		lis_gcrodr_clear_recycle(solver);
                lis_fgcrodr_state_destroy(solver);
		lis_solver_clear_nullspace(solver);
		lis_solver_clear_left_nullspace(solver);
	lis_solver_clear_near_nullspace(solver);
		lis_solver_free_amg_basis(solver->amg_coarse_basis,solver->amg_coarse_basis_dim);
		if(solver->mfamg_contact_partition)
			lis_free(solver->mfamg_contact_partition);
		if(solver->mfamg_node_map)
			lis_free(solver->mfamg_node_map);
		lis_vector_destroy(solver->d);
		if( solver->Ah ) lis_matrix_destroy(solver->Ah);
		if( solver->rhistory ) lis_free(solver->rhistory);
		lis_free(solver);
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_solver_set_matrix"
LIS_INT lis_solver_set_matrix(LIS_MATRIX A, LIS_SOLVER solver)
{
	LIS_DEBUG_FUNC_IN;

	solver->A = A;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


static LIS_INT
lis_solver_check_user_hybrid_inner_solver(
	LIS_MATRIX A,
	LIS_INT nsolver)
{
	LIS_INT capabilities;
	LIS_INT err;

	if( nsolver<1 || nsolver>LIS_SOLVER_LEN )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid Hybrid inner solver\n");

		return LIS_ERR_ILL_ARG;
	}

	/*
	 * Stationary solver implementations require explicit matrix
	 * storage and cannot operate on the USER shell directly.
	 */
	if( nsolver==LIS_SOLVER_JACOBI ||
		nsolver==LIS_SOLVER_GS ||
		nsolver==LIS_SOLVER_SOR )
	{
		LIS_SETERR(
			LIS_ERR_NOT_IMPLEMENTED,
			"Hybrid inner Jacobi/GS/SOR solver requires explicit matrix storage\n");

		return LIS_ERR_NOT_IMPLEMENTED;
	}

	/*
	 * Krylov methods using A^H require the USER adjoint callback.
	 */
	if( nsolver==LIS_SOLVER_BICG ||
		nsolver==LIS_SOLVER_BICR ||
		nsolver==LIS_SOLVER_CRS ||
		nsolver==LIS_SOLVER_BICRSTAB ||
		nsolver==LIS_SOLVER_GPBICR ||
		nsolver==LIS_SOLVER_BICRSAFE )
	{
		capabilities = 0;

		err = lis_matrix_get_capabilities(
			A,
			&capabilities);

		if( err ) return err;

		if( !(capabilities & LIS_MATRIX_CAP_MATVECH) )
		{
			LIS_SETERR(
				LIS_ERR_NOT_IMPLEMENTED,
				"Hybrid inner solver requires transpose/Hermitian matvec capability\n");

			return LIS_ERR_NOT_IMPLEMENTED;
		}
	}

	return LIS_SUCCESS;
}

static LIS_INT
lis_solver_check_user_hybrid_inner_precon(
	LIS_INT nsolver,
	LIS_INT precon_type,
	LIS_INT capabilities)
{
	LIS_PRECON_REGISTER *reg;

	switch( precon_type )
	{
	case LIS_PRECON_TYPE_NONE:
	case LIS_PRECON_TYPE_MFAMG:
		return LIS_SUCCESS;

	case LIS_PRECON_TYPE_JACOBI:
		if( !(capabilities & LIS_MATRIX_CAP_DIAGONAL) )
		{
			LIS_SETERR(
				LIS_ERR_NOT_IMPLEMENTED,
				"Hybrid inner Jacobi preconditioner requires matrix diagonal access\n");

			return LIS_ERR_NOT_IMPLEMENTED;
		}

		return LIS_SUCCESS;

	case LIS_PRECON_TYPE_ILU:
	case LIS_PRECON_TYPE_IS:
	case LIS_PRECON_TYPE_SAI:
	case LIS_PRECON_TYPE_SAAMG:
	case LIS_PRECON_TYPE_ILUC:
	case LIS_PRECON_TYPE_ILUT:
		if( !(capabilities & LIS_MATRIX_CAP_ROW_ACCESS) )
		{
			LIS_SETERR(
				LIS_ERR_NOT_IMPLEMENTED,
				"Hybrid inner preconditioner requires matrix row access\n");

			return LIS_ERR_NOT_IMPLEMENTED;
		}

		return LIS_SUCCESS;

	case LIS_PRECON_TYPE_HYBRID:
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"recursive Hybrid preconditioner is not supported\n");

		return LIS_ERR_ILL_ARG;

	default:
		break;
	}

	if( precon_type<LIS_PRECON_TYPE_USERDEF )
	{
		LIS_SETERR(
			LIS_ERR_NOT_IMPLEMENTED,
			"selected Hybrid inner preconditioner is unavailable for LIS_MATRIX_USER\n");

		return LIS_ERR_NOT_IMPLEMENTED;
	}

	if( precon_register_top==NULL ||
		precon_type>=precon_register_type )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid registered Hybrid inner preconditioner type\n");

		return LIS_ERR_ILL_ARG;
	}

	reg = &precon_register_top[
		precon_type-LIS_PRECON_TYPE_USERDEF];

	if( reg->pcreate==NULL ||
		reg->psolve==NULL )
	{
		LIS_SETERR(
			LIS_ERR_NOT_IMPLEMENTED,
			"registered Hybrid inner preconditioner requires pcreate and psolve callbacks\n");

		return LIS_ERR_NOT_IMPLEMENTED;
	}

	if( (nsolver==LIS_SOLVER_BICG ||
		 nsolver==LIS_SOLVER_BICR) &&
		reg->psolveh==NULL )
	{
		LIS_SETERR(
			LIS_ERR_NOT_IMPLEMENTED,
			"Hybrid inner solver requires the registered psolveh callback\n");

		return LIS_ERR_NOT_IMPLEMENTED;
	}

	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_check_fixed_blocks"
/* Check before setup as well as before execution, including the managed
 * sequence path. Unsupported modes must not construct a different factor. */
static LIS_INT lis_solver_check_fixed_blocks(LIS_MATRIX A, LIS_SOLVER solver)
{
	LIS_INT nsolver=solver->options[LIS_OPTIONS_SOLVER];
	LIS_INT precon_type=solver->options[LIS_OPTIONS_PRECON];
	LIS_INT storage=solver->options[LIS_OPTIONS_STORAGE];
	LIS_INT precision=solver->options[LIS_OPTIONS_PRECISION];
	/* The initial fixed-block contract covers the native real-double CSR
	 * Krylov paths. Reject unsupported modes rather than silently promise
	 * reproducibility for a different backend or preconditioner. */
	if(lis_omp_block_size>0 &&
	   (A->matrix_type!=LIS_MATRIX_CSR || (storage!=0 && storage!=LIS_MATRIX_CSR) ||
	    precision!=LIS_PRECISION_DOUBLE ||
	    solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
	    (nsolver!=LIS_SOLVER_CG && nsolver!=LIS_SOLVER_GMRES &&
	     nsolver!=LIS_SOLVER_FGMRES && nsolver!=LIS_SOLVER_BICG &&
	     nsolver!=LIS_SOLVER_BICGSTAB) ||
	    (precon_type!=LIS_PRECON_TYPE_NONE && precon_type!=LIS_PRECON_TYPE_JACOBI &&
	     precon_type!=LIS_PRECON_TYPE_SSOR && precon_type!=LIS_PRECON_TYPE_ILU &&
	     precon_type!=LIS_PRECON_TYPE_ILUC && precon_type!=LIS_PRECON_TYPE_ILUT &&
	     precon_type!=LIS_PRECON_TYPE_ILUTRAS) ||
	    solver->options[LIS_OPTIONS_ADDS] ||
	    solver->options[LIS_OPTIONS_INIT_SHADOW_RESID]==LIS_RANDOM ||
	    solver->precon_half_mode!=LIS_PRECON_HALF_OFF || solver->ilutp_enabled ||
	    solver->ilut_rcm || solver->ilut_row_scale || solver->ilut_equil ||
	    solver->ilut_ras_overlap>=0 || solver->ilut_schur))
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			"-omp_block_size: unsupported solver, storage, precision, scaling or preconditioner");
		solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
		return LIS_ERR_NOT_IMPLEMENTED;
	}
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_check_opencl_krylov_cap"
/* Only a positive explicit cap imposes this restriction. Device/runtime
 * availability is still speculative: CPU fallback remains legal. */
static LIS_INT lis_solver_check_opencl_krylov_cap(LIS_MATRIX A,LIS_SOLVER solver)
{
    if(!solver->opencl_krylov_lazy_max_bytes)return LIS_SUCCESS;
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
    {
        const char *precision=getenv("LIS_OPENCL_PRECISION");
        const char *lazy=solver->krylov_lazy<0 ? getenv("LIS_OPENCL_GMRES_LAZY") : NULL;
        const LIS_INT method=solver->options[LIS_OPTIONS_SOLVER];
        const LIS_INT pc=solver->options[LIS_OPTIONS_PRECON];
        if(sizeof(LIS_INT)==4 && sizeof(LIS_SCALAR)==8 &&
           (method==LIS_SOLVER_GMRES || method==LIS_SOLVER_FGMRES) &&
           (pc==LIS_PRECON_TYPE_NONE || pc==LIS_PRECON_TYPE_JACOBI ||
            pc==LIS_PRECON_TYPE_ILU || pc==LIS_PRECON_TYPE_ILUT ||
            (method==LIS_SOLVER_FGMRES && (pc==LIS_PRECON_TYPE_MFAMG ||
             pc==LIS_PRECON_TYPE_MFAMG_ILUTP))) &&
           !solver->options[LIS_OPTIONS_ADDS] &&
           solver->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DOUBLE &&
           A && A->matrix_type==LIS_MATRIX_CSR &&
           solver->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
           !getenv("LIS_OPENCL_DEVICES") &&
           (!precision || !strcmp(precision,"fp64") || !strcmp(precision,"auto")) &&
           (solver->krylov_lazy==1 || (lazy && !strcmp(lazy,"1"))))
            return LIS_SUCCESS;
    }
#else
    (void)A;
#endif
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
        "positive -opencl_krylov_lazy_max_bytes requires lazy single-device FP64 CSR GMRES/FGMRES in a compatible OpenCL build\n");
    solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
    return LIS_ERR_NOT_IMPLEMENTED;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_check_user_matrix"
static LIS_INT lis_solver_check_user_matrix(LIS_MATRIX A, LIS_SOLVER solver,
                                            LIS_PRECON precon)
{
	LIS_INT nsolver, precon_type, capabilities, err;

	err=lis_solver_check_fixed_blocks(A,solver);
	if(err) return err;
    err=lis_solver_check_opencl_krylov_cap(A,solver);
    if(err)return err;

	if( A->matrix_type!=LIS_MATRIX_USER &&
	    A->matrix_type!=LIS_MATRIX_OPERATOR ) return LIS_SUCCESS;

	capabilities = 0;

	err = lis_matrix_get_capabilities(
		A,
		&capabilities);

	if( err ) return err;

	if( !(capabilities & LIS_MATRIX_CAP_MATVEC) )
	{
		LIS_SETERR(
			LIS_ERR_NOT_IMPLEMENTED,
			"matrix-free matrix has no matvec capability\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}
	if( solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT )
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
		           "matrix-free matrices currently support default precision only\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}
	if( solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE )
	{
	        if( solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_SYMM_DIAG )
	        {
	                LIS_SETERR(
	                        LIS_ERR_NOT_IMPLEMENTED,
	                        "matrix-free matrices currently support symmetric diagonal scaling only\n");
	                return LIS_ERR_NOT_IMPLEMENTED;
	        }

	        if( solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_NONE )
	        {
	                LIS_SETERR(
	                        LIS_ERR_NOT_IMPLEMENTED,
	                        "matrix-free symmetric scaling currently requires preconditioner none\n");
	                return LIS_ERR_NOT_IMPLEMENTED;
	        }

	        if( !(capabilities & LIS_MATRIX_CAP_DIAGONAL) )
	        {
	                LIS_SETERR(
	                        LIS_ERR_NOT_IMPLEMENTED,
	                        "symmetric diagonal scaling requires matrix diagonal capability\n");
	                return LIS_ERR_NOT_IMPLEMENTED;
	        }
	}
	if( solver->options[LIS_OPTIONS_STORAGE]!=0 )
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
		           "storage conversion is unavailable for matrix-free matrices\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}
	if( solver->options[LIS_OPTIONS_ADDS] )
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
		           "Additive Schwarz requires explicit storage for matrix-free matrices\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}
	if( solver->options[LIS_OPTIONS_USE_AT] )
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
		           "-use_at cannot materialize a shell matrix; provide matvech instead\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}

	nsolver = solver->options[LIS_OPTIONS_SOLVER];
	if( nsolver==LIS_SOLVER_JACOBI ||
	    nsolver==LIS_SOLVER_GS ||
	    nsolver==LIS_SOLVER_SOR )
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
		           "Jacobi/GS/SOR solvers require explicit matrix storage\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}

	if( (nsolver==LIS_SOLVER_BICG ||
	     nsolver==LIS_SOLVER_BICR ||
	     nsolver==LIS_SOLVER_CRS ||
	     nsolver==LIS_SOLVER_BICRSTAB ||
	     nsolver==LIS_SOLVER_GPBICR ||
	     nsolver==LIS_SOLVER_BICRSAFE) &&
	    !(capabilities & LIS_MATRIX_CAP_MATVECH) )
	{
		LIS_SETERR(
			LIS_ERR_NOT_IMPLEMENTED,
			"selected solver requires transpose/Hermitian matvec capability\n");
		return LIS_ERR_NOT_IMPLEMENTED;
	}

	precon_type = solver->options[LIS_OPTIONS_PRECON];

	/*
	 * lis_solve() has no prebuilt preconditioner at validation time, so
	 * built-in explicit-storage preconditioners remain unsupported there.
	 *
	 * lis_solve_kernel() borrows a caller-owned preconditioner. If the
	 * caller already built it from compatible explicit storage, the
	 * Krylov operator itself may remain USER/OPERATOR.
	 */
	if( precon!=NULL && precon->precon_type!=precon_type )
	{
	        LIS_SETERR2(LIS_ERR_ILL_ARG,
	                    "prebuilt preconditioner type %D does not match solver option %D\n",
	                    precon->precon_type,precon_type);
	        return LIS_ERR_ILL_ARG;
	}

	if( precon_type!=LIS_PRECON_TYPE_NONE &&
	    precon_type<LIS_PRECON_TYPE_USERDEF &&
	    precon_type!=LIS_PRECON_TYPE_MFAMG &&
	    precon_type!=LIS_PRECON_TYPE_MFAMG_ILUTP &&
	    precon==NULL )
	{
		if( A->matrix_type==LIS_MATRIX_USER )
		{
			capabilities = 0;
			err = lis_matrix_get_capabilities(A,&capabilities);
			if( err ) return err;

			switch( precon_type )
			{
			case LIS_PRECON_TYPE_JACOBI:
				if( !(capabilities & LIS_MATRIX_CAP_DIAGONAL) )
				{
					LIS_SETERR(
						LIS_ERR_NOT_IMPLEMENTED,
						"Jacobi preconditioner requires matrix diagonal access\n");
					return LIS_ERR_NOT_IMPLEMENTED;
				}
				break;

			case LIS_PRECON_TYPE_ILU:
			case LIS_PRECON_TYPE_IS:
			case LIS_PRECON_TYPE_SAI:
			case LIS_PRECON_TYPE_SAAMG:
			case LIS_PRECON_TYPE_ILUC:
			case LIS_PRECON_TYPE_ILUT:
				if( !(capabilities & LIS_MATRIX_CAP_ROW_ACCESS) )
				{
					LIS_SETERR(
						LIS_ERR_NOT_IMPLEMENTED,
						"selected built-in preconditioner requires matrix row access\n");
					return LIS_ERR_NOT_IMPLEMENTED;
				}
				break;

			case LIS_PRECON_TYPE_HYBRID:
				err =
					lis_solver_check_user_hybrid_inner_solver(
						A,
						solver->options[
							LIS_OPTIONS_PSOLVER]);

				if( err ) return err;

				err =
					lis_solver_check_user_hybrid_inner_precon(
						solver->options[
							LIS_OPTIONS_PSOLVER],
						solver->options[
							LIS_OPTIONS_PPRECON],
						capabilities);

				if( err ) return err;

				break;

			default:
				LIS_SETERR(
					LIS_ERR_NOT_IMPLEMENTED,
					"selected built-in preconditioner is unavailable for LIS_MATRIX_USER\n");
				return LIS_ERR_NOT_IMPLEMENTED;
			}
		}
		else if( A->matrix_type==LIS_MATRIX_OPERATOR &&
		         (precon_type==LIS_PRECON_TYPE_ILU ||
		          precon_type==LIS_PRECON_TYPE_ILUC ||
		          precon_type==LIS_PRECON_TYPE_ILUT) )
		{
			/*
			 * These factorizing preconditioners consume the generic row-source
			 * interface.  LIS_MATRIX_OPERATOR row-source initialization
			 * recursively validates both operands when the preconditioner is
			 * created, so no explicit materialization is required here.
			 */
		}
		else
		{
			LIS_SETERR(
				LIS_ERR_NOT_IMPLEMENTED,
				"built-in preconditioners require explicit storage unless a compatible direct row source or prebuilt preconditioner is supplied\n");
			return LIS_ERR_NOT_IMPLEMENTED;
		}
	}
	if( precon_type>=LIS_PRECON_TYPE_USERDEF )
	{
		LIS_PRECON_REGISTER *reg;
		if( precon_register_top==NULL || precon_type>=precon_register_type )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"invalid registered preconditioner type\n");
			return LIS_ERR_ILL_ARG;
		}
		reg = &precon_register_top[precon_type-LIS_PRECON_TYPE_USERDEF];
		if( reg->pcreate==NULL || reg->psolve==NULL )
		{
			LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			           "registered preconditioner requires pcreate and psolve callbacks\n");
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		if( (nsolver==LIS_SOLVER_BICG || nsolver==LIS_SOLVER_BICR) &&
		    reg->psolveh==NULL )
		{
			LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			           "selected solver requires the registered psolveh callback\n");
			return LIS_ERR_NOT_IMPLEMENTED;
		}
	}

	return LIS_SUCCESS;
}

int lis_solver_ilutp_memory_equal(const LIS_ILUTP_MEMORY_OPTIONS *a,
                                  const LIS_ILUTP_MEMORY_OPTIONS *b)
{
    return a->configured==b->configured && a->budget==b->budget &&
        a->consistent_drop==b->consistent_drop && a->fast==b->fast &&
        a->threads==b->threads && a->direct_csr==b->direct_csr &&
        a->arena_target==b->arena_target && a->drop_l==b->drop_l &&
        a->drop_u==b->drop_u && a->store_l==b->store_l;
}

/* Eisenstat-Walker choice 2, gamma=0.9, alpha=2. History belongs to the
 * nonlinear driver so a rejected trial cannot advance it. */
LIS_INT lis_solver_set_eisenstat_walker(
    LIS_SOLVER solver, double fnorm, double previous_norm, double previous_eta,
    double eta_min, double eta_max, double *eta)
{
    double next, guard, ratio;
    LIS_INT nsolver, conv = LIS_CONV_COND_NRM2_B;
    if (!solver || !eta || !isfinite(fnorm) || fnorm <= 0 ||
        !isfinite(previous_norm) || previous_norm < 0 ||
        !isfinite(previous_eta) || previous_eta < 0 || previous_eta >= 1 ||
        ((previous_norm == 0) != (previous_eta == 0)) ||
        !(eta_min > 0 && eta_min <= eta_max && eta_max < 1))
        return LIS_ERR_ILL_ARG;

    /* Custom tests and scaled systems need their own residual contract. */
    if (solver->convergence || solver->options[LIS_OPTIONS_SCALE] != LIS_SCALE_NONE)
        return LIS_ERR_NOT_IMPLEMENTED;

    /* TFQMR, MINRES and stationary methods implement only NRM2_R, and so do
     * GMRES-type methods in extended precision. With a zero initial guess
     * r0 = b, so it is the same test. lis_solve_sequence keeps x only if
     * ||r0|| < ||b||, which makes the test stricter, not looser. */
    nsolver = solver->options[LIS_OPTIONS_SOLVER];
    if (nsolver < 1 || nsolver > LIS_SOLVERS_LEN)
        return LIS_ERR_ILL_ARG;
    if (lis_solver_execute_conv_cond[nsolver] == NULL ||
        (solver->options[LIS_OPTIONS_PRECISION] != LIS_PRECISION_DEFAULT &&
         (nsolver == LIS_SOLVER_GMRES || nsolver == LIS_SOLVER_FGMRES ||
          nsolver == LIS_SOLVER_GCRODR || nsolver == LIS_SOLVER_FGCRODR))) {
        if (!solver->options[LIS_OPTIONS_INITGUESS_ZEROS])
            return LIS_ERR_NOT_IMPLEMENTED;
        conv = LIS_CONV_COND_NRM2_R;
    }

    next = eta_max;
    if (previous_norm > 0 && fnorm * 0.5 < previous_norm) {
        ratio = fnorm / previous_norm;
        next = 0.9 * ratio * ratio;
        guard = 0.9 * previous_eta * previous_eta;
        if (guard > 0.1 && next < guard) next = guard;
        if (next < eta_min) next = eta_min;
        if (next > eta_max) next = eta_max;
    }
    solver->options[LIS_OPTIONS_CONV_COND] = conv;
    solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN] = next;
    *eta = next;
    return LIS_SUCCESS;
}

static LIS_INT lis_solver_sequence_precon_config_matches(
	LIS_SOLVER solver)
{
	if( memcmp(
		solver->sequence_precon_options,
		solver->options,
		sizeof(solver->options))!=0 )
	{
		return LIS_FALSE;
	}

	/* Setup of the built-in PCs is independent of the outer stopping tolerance.
	 * Keep the complete key for Hybrid, whose inner solver is configured from
	 * the parent, and for user-defined PCs, which may read it. */
	{
		size_t i;
		LIS_INT pc = solver->options[LIS_OPTIONS_PRECON];
		LIS_INT ignore_tol = pc!=LIS_PRECON_TYPE_HYBRID &&
			pc<LIS_PRECON_TYPE_USERDEF;
		for(i=0;i<LIS_PARAMS_LEN;i++)
		{
			if(i==LIS_PARAMS_RESID-LIS_OPTIONS_LEN && ignore_tol)
				continue;
			if(memcmp(&solver->sequence_precon_params[i],&solver->params[i],
			          sizeof(solver->params[i]))!=0)
				return LIS_FALSE;
		}
	}

	if(solver->sequence_precon_kkt_primal!=solver->kkt_primal ||
	   solver->sequence_precon_kkt_triangular!=solver->kkt_triangular ||
       solver->sequence_precon_kkt_max_nnz!=solver->kkt_max_nnz)
		return LIS_FALSE;

    if(!lis_solver_ilutp_memory_equal(&solver->ilutp_memory,
                                      &solver->sequence_precon_ilutp_memory))
        return LIS_FALSE;

	if(solver->sequence_precon_ilut_rcm!=solver->ilut_rcm ||
	   solver->sequence_precon_ilut_row_scale!=solver->ilut_row_scale ||
	   solver->sequence_precon_ilutp_enabled!=solver->ilutp_enabled ||
	   solver->sequence_precon_ilutp_threshold!=solver->ilutp_threshold ||
	   solver->sequence_precon_ilutp_full!=solver->ilutp_full ||
	   solver->sequence_precon_ilutp_full_limit!=solver->ilutp_full_limit ||
	   solver->sequence_precon_ilutp_symbolic!=solver->ilutp_symbolic ||
	   solver->sequence_precon_ilutp_md!=solver->ilutp_md ||
	   solver->sequence_precon_ilutp_reuse!=solver->ilutp_reuse ||
	   solver->sequence_precon_ilut_equil!=solver->ilut_equil)
	{
		return LIS_FALSE;
	}

	if(solver->sequence_precon_ilut_ras_overlap!=solver->ilut_ras_overlap ||
	   solver->sequence_precon_ilut_ras_domains!=solver->ilut_ras_domains ||
	   solver->sequence_precon_ilut_ras_view!=solver->ilut_ras_view ||
	   solver->sequence_precon_ilut_schur!=solver->ilut_schur)
		return LIS_FALSE;

	if(solver->sequence_precon_mfamg_contact_aware!=
	   solver->mfamg_contact_aware ||
	   solver->sequence_precon_mfamg_block_size!=solver->mfamg_block_size ||
	   solver->sequence_precon_mfamg_fine_agg_factor!=solver->mfamg_fine_agg_factor ||
	   solver->sequence_precon_mfamg_vcycle_smooth_steps!=solver->mfamg_vcycle_smooth_steps ||
	   solver->sequence_precon_mfamg_smoothed_aggregation!=solver->mfamg_smoothed_aggregation ||
	   solver->sequence_precon_mfamg_sa_fp32!=solver->mfamg_sa_fp32 ||
	   solver->sequence_precon_mfamg_deep_sibling_merge!=solver->mfamg_deep_sibling_merge ||
	   solver->sequence_precon_mfamg_galerkin_cache_mib!=solver->mfamg_galerkin_cache_mib ||
	   solver->sequence_precon_mfamg_terminal_spai!=solver->mfamg_terminal_spai)
		return LIS_FALSE;

	if( solver->sequence_precon_half_mode!=
		solver->precon_half_mode )
	{
		return LIS_FALSE;
	}

	return LIS_TRUE;
}

static void lis_solver_sequence_precon_snapshot(
	LIS_SOLVER solver)
{
	memcpy(
		solver->sequence_precon_options,
		solver->options,
		sizeof(solver->options));

	memcpy(
		solver->sequence_precon_params,
		solver->params,
		sizeof(solver->params));

	solver->sequence_precon_mfamg_contact_aware =
		solver->mfamg_contact_aware;
	solver->sequence_precon_kkt_primal=solver->kkt_primal;
	solver->sequence_precon_kkt_triangular=solver->kkt_triangular;
    solver->sequence_precon_kkt_max_nnz=solver->kkt_max_nnz;
	solver->sequence_precon_mfamg_block_size=solver->mfamg_block_size;
	solver->sequence_precon_mfamg_fine_agg_factor=solver->mfamg_fine_agg_factor;
	solver->sequence_precon_mfamg_vcycle_smooth_steps=solver->mfamg_vcycle_smooth_steps;
	solver->sequence_precon_mfamg_smoothed_aggregation=solver->mfamg_smoothed_aggregation;
	solver->sequence_precon_mfamg_sa_fp32=solver->mfamg_sa_fp32;
	solver->sequence_precon_mfamg_deep_sibling_merge=solver->mfamg_deep_sibling_merge;
	solver->sequence_precon_half_mode =
		solver->precon_half_mode;
	solver->sequence_precon_ilut_rcm = solver->ilut_rcm;
	solver->sequence_precon_ilut_row_scale = solver->ilut_row_scale;
	solver->sequence_precon_ilut_ras_overlap = solver->ilut_ras_overlap;
	solver->sequence_precon_ilut_ras_domains = solver->ilut_ras_domains;
	solver->sequence_precon_ilut_ras_view = solver->ilut_ras_view;
	solver->sequence_precon_mfamg_galerkin_cache_mib = solver->mfamg_galerkin_cache_mib;
	solver->sequence_precon_mfamg_terminal_spai = solver->mfamg_terminal_spai;
	solver->sequence_precon_ilut_schur = solver->ilut_schur;
    solver->sequence_precon_ilutp_memory=solver->ilutp_memory;
	solver->sequence_precon_ilutp_enabled = solver->ilutp_enabled;
	solver->sequence_precon_ilutp_threshold = solver->ilutp_threshold;
	solver->sequence_precon_ilutp_full = solver->ilutp_full;
	solver->sequence_precon_ilutp_full_limit = solver->ilutp_full_limit;
	solver->sequence_precon_ilutp_symbolic = solver->ilutp_symbolic;
	solver->sequence_precon_ilutp_md = solver->ilutp_md;
	solver->sequence_precon_ilutp_reuse = solver->ilutp_reuse;
	solver->sequence_precon_ilut_equil = solver->ilut_equil;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_sequence_precon_destroy"
LIS_INT lis_solver_sequence_precon_destroy(LIS_SOLVER solver)
{
	LIS_INT err = LIS_SUCCESS;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"solver is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	if( solver->sequence_precon!=NULL )
	{
		if( solver->precon==solver->sequence_precon )
		{
			solver->precon = NULL;
		}

		err = lis_precon_destroy(
			solver->sequence_precon);
	}

	solver->sequence_precon = NULL;
	solver->sequence_precon_matrix = NULL;
	solver->sequence_precon_structure_generation = 0;
	solver->sequence_precon_value_generation = 0;
	solver->sequence_precon_matrix_type = LIS_MATRIX_NULL;
	solver->sequence_precon_is_scaled = LIS_FALSE;
	solver->sequence_precon_type = LIS_PRECON_TYPE_NONE;
	solver->sequence_precon_kkt_primal = solver->sequence_precon_kkt_triangular = 0;
    solver->sequence_precon_kkt_max_nnz = 0;
	solver->sequence_precon_age = 0;
	solver->sequence_precon_half_mode =
		LIS_PRECON_HALF_OFF;

	LIS_DEBUG_FUNC_OUT;
	return err;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_sequence_prepare_precon"
LIS_INT lis_solver_sequence_prepare_precon(
	LIS_MATRIX A,
	LIS_SOLVER solver,
	LIS_PRECON *precon)
{
	LIS_INT err;
	LIS_INT precon_type;
	LIS_INT frozen_update;
	LIS_INT jacobi_update;
	LIS_UNSIGNED_INT structure_generation;
	LIS_UNSIGNED_INT value_generation;

	LIS_DEBUG_FUNC_IN;

	if( A==NULL || solver==NULL || precon==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid sequence preconditioner arguments\n");
		return LIS_ERR_ILL_ARG;
	}

	*precon = NULL;
	precon_type = solver->options[LIS_OPTIONS_PRECON];

	if( precon_type < 0 ||
            precon_type == LIS_PRECON_TYPE_ADDS ||
            precon_type >= precon_register_type )
	{
		LIS_SETERR1(
			LIS_ERR_ILL_ARG,
			"Invalid LIS_OPTIONS_PRECON value %D\n",
			precon_type);
		return LIS_ERR_ILL_ARG;
	}

	err = lis_matrix_get_generation(
		A,
		&structure_generation,
		&value_generation);
	if( err ) return err;

   /*
    * Reuse persistent preconditioner state when matrix structure and
    * solver/preconditioner configuration are unchanged.
    *
    * If only matrix values changed, prefer a PSD numeric update so
    * symbolic preconditioner state can survive across related systems.
    */
   if( solver->sequence_precon!=NULL &&
       solver->sequence_precon_matrix==A &&
       solver->sequence_precon_structure_generation==
           structure_generation &&
       solver->sequence_precon_matrix_type==A->matrix_type &&
       solver->sequence_precon_is_scaled==A->is_scaled &&
       solver->sequence_precon_type==precon_type &&
       lis_solver_sequence_precon_config_matches(solver) )
   {
           solver->A = A;

           if( solver->sequence_precon_value_generation==
               value_generation )
           {
                   solver->precon = solver->sequence_precon;
                   *precon = solver->sequence_precon;

                   LIS_DEBUG_FUNC_OUT;
                   return LIS_SUCCESS;
           }

           /*
            * The matrix values changed while structure and solver
            * configuration remain compatible. Under manual sequence
            * policy, optionally permit a bounded number of solves with
            * the existing numerical preconditioner before refreshing it.
            *
            * Automatic policy owns the refresh decision and therefore
            * bypasses application-configured stale-age reuse, taking the
            * existing numeric-update or rebuild path immediately.
            *
            * max_age == 0 preserves eager update behaviour in manual mode.
            */
           if( solver->sequence_policy==LIS_SEQUENCE_POLICY_MANUAL &&
               solver->sequence_precon_max_age>0 &&
               solver->sequence_precon_age<
                   solver->sequence_precon_max_age )
           {
                   solver->sequence_precon_age++;

                   solver->precon = solver->sequence_precon;
                   *precon = solver->sequence_precon;

                   LIS_DEBUG_FUNC_OUT;
                   return LIS_SUCCESS;
           }

           /* Opt-in AUTO symbolic ILUTP: retain numerical factors for
            * bounded-age probes, then take the frozen refresh path. */
           if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP &&
              solver->sequence_policy==LIS_SEQUENCE_POLICY_AUTO &&
              precon_type==LIS_PRECON_TYPE_ILUT &&
              solver->sequence_precon->ilutp_reuse &&
              solver->sequence_precon->ilutp_symbolic_valid &&
              solver->sequence_precon_age<solver->sequence_precon_max_age)
           {
               solver->sequence_precon_age++;
               solver->precon=solver->sequence_precon;
               *precon=solver->sequence_precon;
               return LIS_SUCCESS;
           }

           /* Adaptive AUTO is restricted to native standalone MFAMG.
            * The finest operator is borrowed, while coarse levels and
            * transfer data may remain stale for a bounded number of solves. */
           if(solver->sequence_mfamg_max_age>0 &&
              solver->sequence_policy==LIS_SEQUENCE_POLICY_AUTO &&
              precon_type==LIS_PRECON_TYPE_MFAMG)
           {
               LIS_MFAMG_FEEDBACK *feedback=NULL;
               if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)
                   feedback=lis_precon_mfamg_feedback(solver->sequence_precon);
               if(solver->sequence_precon_age>=solver->sequence_mfamg_max_age ||
                  (feedback && feedback->next==LIS_MFAMG_REBUILD))
                   goto rebuild_precon;
               if(!feedback || feedback->next==LIS_MFAMG_KEEP)
               {
                   solver->sequence_precon_age++;
                   solver->precon=solver->sequence_precon;
                   *precon=solver->sequence_precon;
                   return LIS_SUCCESS;
               }
               /* Slow but certified: use the existing PSD refresh path below.
                * The updater may replace the hierarchy or destroy it on error. */
           }

           /*
            * Refresh only numerical preconditioner state.
            */
           frozen_update =
               (solver->sequence_precon_refresh_policy==
                   LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN ||
                solver->sequence_precon_refresh_policy==
                   LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP) &&
               precon_type==LIS_PRECON_TYPE_ILUT;
           jacobi_update =
               solver->sequence_precon_refresh_policy==
                   LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC &&
               precon_type==LIS_PRECON_TYPE_JACOBI;
           if( frozen_update )
           {
                   err = lis_precon_update_ilut_frozen(
                           solver,solver->sequence_precon);
           }
           else if( jacobi_update )
           {
                   err = lis_precon_update_jacobi(
                           solver,solver->sequence_precon);
           }
           else
           {
                   err = lis_precon_psd_update(
                           solver,solver->sequence_precon);
           }

           if( err==LIS_SUCCESS )
           {
                   if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)
                   {
                       LIS_MFAMG_FEEDBACK *f=lis_precon_mfamg_feedback(solver->sequence_precon);
                       if(f){
                           f->next=LIS_MFAMG_KEEP;
                           f->refreshed=(f->iterations_per_decade>0);
                       }
                   }
                   solver->sequence_precon_matrix = A;
                   solver->sequence_precon_structure_generation =
                           structure_generation;
                   solver->sequence_precon_value_generation =
                           value_generation;
                   solver->sequence_precon_matrix_type =
                           A->matrix_type;
                   solver->sequence_precon_is_scaled =
                           A->is_scaled;
                   solver->sequence_precon_type =
                           precon_type;
                   solver->sequence_precon_age = 0;

                   lis_solver_sequence_precon_snapshot(solver);

                   solver->precon = solver->sequence_precon;
                   *precon = solver->sequence_precon;

                   LIS_DEBUG_FUNC_OUT;
                   return LIS_SUCCESS;
           }

           /*
            * The PSD updater destroys its object on failure. In contrast,
            * a failed frozen numerical refresh leaves the old object alive.
            * Release that object exactly once before recreating factors.
            */
           if( frozen_update || jacobi_update )
           {
                   LIS_INT destroy_err =
                       lis_solver_sequence_precon_destroy(solver);
                   if( destroy_err ) return destroy_err;
           }
           solver->sequence_precon = NULL;
           solver->precon = NULL;
           solver->sequence_precon_matrix = NULL;
           solver->sequence_precon_structure_generation = 0;
           solver->sequence_precon_value_generation = 0;
           solver->sequence_precon_matrix_type =
                   LIS_MATRIX_NULL;
           solver->sequence_precon_is_scaled =
                   LIS_FALSE;
           solver->sequence_precon_type =
                   LIS_PRECON_TYPE_NONE;
   }

rebuild_precon:
   if( solver->sequence_precon!=NULL )
   {
           err = lis_solver_sequence_precon_destroy(solver);
           if( err ) return err;
   }

   solver->A = A;

	err = lis_solver_check_user_matrix(A,solver,NULL);
	if( err ) return err;

	err = lis_precon_create(
		solver,
		&solver->sequence_precon);
	if( err )
	{
		solver->sequence_precon = NULL;
		solver->retcode = err;
		return err;
	}

	solver->sequence_precon_matrix = A;
	solver->sequence_precon_structure_generation =
		structure_generation;
	solver->sequence_precon_value_generation =
		value_generation;
	solver->sequence_precon_matrix_type = A->matrix_type;
	solver->sequence_precon_is_scaled = A->is_scaled;
	solver->sequence_precon_type = precon_type;
	solver->sequence_precon_age = 0;
	lis_solver_sequence_precon_snapshot(solver);

	solver->precon = solver->sequence_precon;
	*precon = solver->sequence_precon;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_num_threads"
LIS_INT lis_solver_set_num_threads(
    LIS_SOLVER solver,
    LIS_INT num_threads)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || num_threads<0 )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid solver thread count\n");
        return LIS_ERR_ILL_ARG;
    }

#ifdef _OPENMP
    if( num_threads>lis_omp_thread_capacity )
    {
        LIS_SETERR2(
            LIS_ERR_ILL_ARG,
            "solver thread count %D exceeds initialized capacity %D\n",
            num_threads,
            lis_omp_thread_capacity);
        return LIS_ERR_ILL_ARG;
    }
#else
    if( num_threads>1 )
    {
        LIS_SETERR(
            LIS_ERR_NOT_IMPLEMENTED,
            "multiple solver threads require OpenMP\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
#endif

    solver->num_threads = num_threads;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_num_threads"
LIS_INT lis_solver_get_num_threads(
    LIS_SOLVER solver,
    LIS_INT *num_threads)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || num_threads==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid solver thread query\n");
        return LIS_ERR_ILL_ARG;
    }

    *num_threads = solver->num_threads;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}



#undef __FUNC__
#define __FUNC__ "lis_solver_set_sequence_policy"
LIS_INT lis_solver_set_sequence_policy(
    LIS_SOLVER solver,
    LIS_INT policy)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL ||
        (policy!=LIS_SEQUENCE_POLICY_MANUAL &&
         policy!=LIS_SEQUENCE_POLICY_AUTO) )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence policy\n");
        return LIS_ERR_ILL_ARG;
    }

    /* Do not transfer a factor cache across the adaptive AUTO boundary. */
    if(solver->sequence_policy!=policy &&
       (solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP ||
        solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)) {
        LIS_INT err=lis_solver_sequence_precon_destroy(solver);
        if(err)return err;
    }
    solver->sequence_policy = policy;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_sequence_policy"
LIS_INT lis_solver_get_sequence_policy(
    LIS_SOLVER solver,
    LIS_INT *policy)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || policy==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence policy query\n");
        return LIS_ERR_ILL_ARG;
    }

    *policy = solver->sequence_policy;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}



#undef __FUNC__
#define __FUNC__ "lis_solver_set_precon_half"
LIS_INT lis_solver_set_precon_half(
	LIS_SOLVER solver,
	LIS_INT mode)
{
	LIS_DEBUG_FUNC_IN;

	/*
	 * This setter stores policy only.
	 *
	 * Runtime/build capability is evaluated when the
	 * preconditioner attempts to create half storage.
	 * Unsupported configurations safely retain their
	 * normal numerical factors.
	 */
	if( solver==NULL ||
		mode<LIS_PRECON_HALF_OFF ||
		mode>LIS_PRECON_HALF_NOPROBE )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid half precision preconditioner storage mode\n");

		return LIS_ERR_ILL_ARG;
	}

	solver->precon_half_mode = mode;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_precon_half"
LIS_INT lis_solver_get_precon_half(
	LIS_SOLVER solver,
	LIS_INT *mode)
{
	LIS_DEBUG_FUNC_IN;

	if( solver==NULL || mode==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid half precision preconditioner storage query\n");

		return LIS_ERR_ILL_ARG;
	}

	*mode = solver->precon_half_mode;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_sequence_precon_refresh_policy"
LIS_INT lis_solver_set_sequence_precon_refresh_policy(
    LIS_SOLVER solver,
    LIS_INT policy)
{
    if( solver==NULL ||
        (policy!=LIS_SEQUENCE_PRECON_REFRESH_SAFE &&
         policy!=LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN &&
         policy!=LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC &&
         policy!=LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP &&
         policy!=LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK) )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence preconditioner refresh policy\n");
        return LIS_ERR_ILL_ARG;
    }

    /* The shared age belongs to the old policy. Retire the cache rather
     * than resetting age on potentially stale numerical factors. */
    if(solver->sequence_precon_refresh_policy!=policy &&
       (solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP ||
        policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP ||
        solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK ||
        policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)) {
        LIS_INT err=lis_solver_sequence_precon_destroy(solver);
        if(err)return err;
    }
    solver->sequence_precon_refresh_policy = policy;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_sequence_precon_refresh_policy"
LIS_INT lis_solver_get_sequence_precon_refresh_policy(
    LIS_SOLVER solver,
    LIS_INT *policy)
{
    if( solver==NULL || policy==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence preconditioner refresh policy query\n");
        return LIS_ERR_ILL_ARG;
    }

    *policy = solver->sequence_precon_refresh_policy;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_set_sequence_mfamg_adaptive"
LIS_INT lis_solver_set_sequence_mfamg_adaptive(
    LIS_SOLVER solver,LIS_INT max_age,LIS_INT iteration_budget)
{
    LIS_INT err;
    if(!solver || max_age<0 || iteration_budget<0 ||
       ((max_age==0)!=(iteration_budget==0)))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "adaptive MFAMG requires (0,0) or positive age and iteration budget");
        return LIS_ERR_ILL_ARG;
    }
    if(solver->sequence_mfamg_max_age==max_age &&
       solver->sequence_mfamg_iteration_budget==iteration_budget &&
       (max_age || solver->sequence_precon_refresh_policy!=LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK))
        return LIS_SUCCESS;
    err=lis_solver_sequence_precon_destroy(solver);
    if(err)return err;
    if(!max_age && solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)
        solver->sequence_precon_refresh_policy=LIS_SEQUENCE_PRECON_REFRESH_SAFE;
    solver->sequence_mfamg_max_age=max_age;
    solver->sequence_mfamg_iteration_budget=iteration_budget;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_sequence_precon_max_age"
LIS_INT lis_solver_set_sequence_precon_max_age(
    LIS_SOLVER solver,
    LIS_INT max_age)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || max_age<0 )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence preconditioner max age\n");
        return LIS_ERR_ILL_ARG;
    }

    solver->sequence_precon_max_age = max_age;
    if(!solver->sequence_mfamg_max_age &&
       solver->sequence_precon_refresh_policy!=LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP)
        solver->sequence_precon_age = 0;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_sequence_precon_max_age"
LIS_INT lis_solver_get_sequence_precon_max_age(
    LIS_SOLVER solver,
    LIS_INT *max_age)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || max_age==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence preconditioner max-age arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    *max_age = solver->sequence_precon_max_age;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_get_sequence_precon_age"
LIS_INT lis_solver_get_sequence_precon_age(
    LIS_SOLVER solver,
    LIS_INT *age)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || age==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence preconditioner age arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    *age = solver->sequence_precon_age;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_thread_scope_begin"
static LIS_INT lis_solver_thread_scope_begin(
    LIS_SOLVER solver,
    LIS_INT *saved_num_threads,
    LIS_INT *changed)
{
    if( solver==NULL ||
        saved_num_threads==NULL ||
        changed==NULL )
    {
        return LIS_ERR_ILL_ARG;
    }

    *saved_num_threads = 1;
    *changed = LIS_FALSE;

#ifdef _OPENMP
    if( solver->num_threads<0 ||
        solver->num_threads>lis_omp_thread_capacity )
    {
        return LIS_ERR_ILL_ARG;
    }

    *saved_num_threads = omp_get_max_threads();

    /*
     * A zero solver override inherits the current OpenMP setting,
     * but that setting must not exceed the scratch capacity
     * established by lis_initialize().
     */
    if( solver->num_threads==0 &&
        *saved_num_threads>lis_omp_thread_capacity )
    {
        LIS_SETERR2(
            LIS_ERR_ILL_ARG,
            "current OpenMP thread count %D exceeds initialized capacity %D\n",
            *saved_num_threads,
            lis_omp_thread_capacity);
        return LIS_ERR_ILL_ARG;
    }

    if( solver->num_threads>0 &&
        solver->num_threads!=*saved_num_threads )
    {
        omp_set_num_threads(solver->num_threads);
        *changed = LIS_TRUE;
    }
#else
    if( solver->num_threads>1 )
    {
        return LIS_ERR_NOT_IMPLEMENTED;
    }
#endif

    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_thread_scope_end"
static void lis_solver_thread_scope_end(
    LIS_INT saved_num_threads,
    LIS_INT changed)
{
#ifdef _OPENMP
    if( changed )
    {
        omp_set_num_threads(saved_num_threads);
    }
#else
    (void)saved_num_threads;
    (void)changed;
#endif
}



/* Internal A/P snapshot transfer. This is intentionally outside ordinary
 * sequence policy: the managed session owns the old and new matrices.
 * Check the same configuration/generation guards as native sequence
 * preparation before entering the non-transactional numeric updater.
 * On error retire all factors before the session may free either CSR.
 */
LIS_INT lis_solver_sequence_refresh_mfamg_snapshot(LIS_SOLVER solver,
    LIS_MATRIX old,LIS_MATRIX next,LIS_INT *decision)
{
    LIS_UNSIGNED_INT os,ov,ns,nv;
    LIS_INT err,threads,changed;
    LIS_MATRIX saved;
    if(!decision)return LIS_ERR_ILL_ARG;
    *decision=LIS_FEA_MFAMG_REFRESH_ERROR;
    if(!solver || !old || !next || old==next)return LIS_ERR_ILL_ARG;
    /* Layer 2 of 3: wrapper owns drift/budgets, here check the native
     * sequence identity/configuration; precon owns hierarchy eligibility. */
    if(!solver->sequence_precon || solver->sequence_precon_matrix!=old ||
       solver->sequence_precon_type!=LIS_PRECON_TYPE_MFAMG)
    {
        *decision=LIS_FEA_MFAMG_REFRESH_SEQUENCE_STATE;
        return LIS_SUCCESS;
    }
    if(solver->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO ||
       solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
       solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES ||
       solver->sequence_mfamg_max_age || solver->sequence_precon_age ||
       solver->amg_coarse_basis_dim!=1 ||
       !lis_solver_sequence_precon_config_matches(solver))
    {
        *decision=LIS_FEA_MFAMG_REFRESH_CONFIGURATION;
        return LIS_SUCCESS;
    }
    err=lis_matrix_get_generation(old,&os,&ov);if(err)return err;
    if(os!=solver->sequence_precon_structure_generation ||
       ov!=solver->sequence_precon_value_generation ||
       old->matrix_type!=solver->sequence_precon_matrix_type ||
       old->is_scaled!=solver->sequence_precon_is_scaled)
    {
        *decision=LIS_FEA_MFAMG_REFRESH_GENERATION;
        return LIS_SUCCESS;
    }
    err=lis_matrix_get_generation(next,&ns,&nv);if(err)return err;
    err=lis_solver_thread_scope_begin(solver,&threads,&changed);if(err)return err;
    saved=solver->A;
    solver->A=next;
    /* From this point there is exactly one exit: restore the borrowed A
     * reference and thread scope even on partial refresh failure. */
    err=lis_precon_mfamg_refresh_snapshot(solver,solver->sequence_precon,old,decision);
    if(err)
    {
        /* Direct numeric refresh does not destroy on failure, unlike the
         * generic PSD dispatcher. Dispose exactly once, with both matrices
         * still alive. The caller must invalidate its session afterward. */
        (void)lis_solver_sequence_precon_destroy(solver);
        *decision=LIS_FEA_MFAMG_REFRESH_ERROR;
    }
    else if(*decision==LIS_FEA_MFAMG_REFRESH_ACCEPTED)
    {
        solver->sequence_precon_matrix=next;
        solver->sequence_precon_structure_generation=ns;
        solver->sequence_precon_value_generation=nv;
        solver->sequence_precon_matrix_type=next->matrix_type;
        solver->sequence_precon_is_scaled=next->is_scaled;
        solver->sequence_precon_age=0;
        lis_solver_sequence_precon_snapshot(solver);
        solver->precon=solver->sequence_precon;
    }
    solver->A=(*decision==LIS_FEA_MFAMG_REFRESH_ACCEPTED && saved==old)?next:saved;
    lis_solver_thread_scope_end(threads,changed);
    return err;
}

#undef __FUNC__
#define __FUNC__ "lis_solve"
LIS_INT lis_solve(LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x, LIS_SOLVER solver)
{
    LIS_INT	err;
    LIS_INT saved_num_threads;
    LIS_INT thread_scope_changed;
	LIS_PRECON precon;
	LIS_VECTOR effective_b = b;
	LIS_VECTOR projected_b = NULL;

	LIS_DEBUG_FUNC_IN;


	err = lis_solver_thread_scope_begin(
	    solver,&saved_num_threads,&thread_scope_changed);
	if( err ) return err;
	solver->A = A;	/* create preconditioner */
	if( solver->options[LIS_OPTIONS_PRECON] < 0 ||
	    solver->options[LIS_OPTIONS_PRECON] == LIS_PRECON_TYPE_ADDS ||
	    solver->options[LIS_OPTIONS_PRECON] >= precon_register_type )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Invalid LIS_OPTIONS_PRECON value %D\n",solver->options[LIS_OPTIONS_PRECON]);
		if( projected_b )
		{
		        lis_vector_destroy(projected_b);
		        projected_b = NULL;
		}
		lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
		return LIS_ERR_ILL_ARG;
	}
	err = lis_solver_check_user_matrix(A,solver,NULL);
	if( err )
	{
		if( projected_b )
		{
		        lis_vector_destroy(projected_b);
		        projected_b = NULL;
		}
		lis_solver_thread_scope_end(
			saved_num_threads,thread_scope_changed);
		return err;
	}

	err = lis_solver_prepare_rhs_for_solve(
                A,
                b,
                solver,
                &effective_b,
                &projected_b);

        if( err )
        {
                solver->retcode = err;
                if( projected_b )
                {
                        lis_vector_destroy(projected_b);
                        projected_b = NULL;
                }
                if( projected_b )
                {
                        lis_vector_destroy(projected_b);
                        projected_b = NULL;
                }
                lis_solver_thread_scope_end(
                        saved_num_threads,
                        thread_scope_changed);
                return err;
        }

        err = lis_precon_create(solver, &precon);
	if( err )
	{
		lis_solver_work_destroy(solver);
		solver->retcode = err;
		if( projected_b )
		{
		        lis_vector_destroy(projected_b);
		        projected_b = NULL;
		}
		lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
		return err;
	}

	/* core kernel of lis_solve() */
	err = lis_solve_kernel(A, effective_b, x, solver, precon);
	if( err )
	{
		lis_solver_work_destroy(solver);	  
		if( solver->precon==precon ) solver->precon = NULL;
		lis_precon_destroy(precon);
		solver->retcode = err;
		if( projected_b )
		{
		        lis_vector_destroy(projected_b);
		        projected_b = NULL;
		}
		lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
		return err;
	}

	if( solver->precon==precon ) solver->precon = NULL;
	lis_precon_destroy(precon);

	LIS_DEBUG_FUNC_OUT;
	if( projected_b )
	{
	        lis_vector_destroy(projected_b);
	        projected_b = NULL;
	}
	lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_compute_true_residual"
LIS_INT lis_solver_compute_true_residual(
	LIS_MATRIX A,
	LIS_VECTOR b,
	LIS_VECTOR x,
	LIS_REAL *residual_norm,
	LIS_REAL *rhs_norm)
{
	LIS_INT err;
	LIS_VECTOR r = NULL;

	LIS_DEBUG_FUNC_IN;

	if( A==NULL || b==NULL || x==NULL ||
	    residual_norm==NULL || rhs_norm==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid true residual arguments\n");
		return LIS_ERR_ILL_ARG;
	}

	*residual_norm = 0.0;
	*rhs_norm = 0.0;

	err = lis_vector_duplicate(A,&r);
	if( err ) return err;

	err = lis_matvec(A,x,r);
	if( err )
	{
		lis_vector_destroy(r);
		return err;
	}

	err = lis_vector_xpay(b,-1.0,r);
	if( err )
	{
		lis_vector_destroy(r);
		return err;
	}

	err = lis_vector_nrm2(r,residual_norm);
	if( err )
	{
		lis_vector_destroy(r);
		return err;
	}

	err = lis_vector_nrm2(b,rhs_norm);
	lis_vector_destroy(r);
	if( err ) return err;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/* Diagnostic only: a mixed-unit global norm can hide a large residual in
 * either block. Return absolute norms (also meaningful for a zero block RHS).
 * The caller chooses physical tolerances; never change Krylov convergence. */
#undef __FUNC__
#define __FUNC__ "lis_solver_compute_kkt_residuals"
LIS_INT lis_solver_compute_kkt_residuals(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_INT np,LIS_REAL residual[2],LIS_REAL rhs[2])
{
#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX) || defined(_LONG__DOUBLE)
    (void)A;(void)b;(void)x;(void)np;(void)residual;(void)rhs;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR r=NULL;
    LIS_INT i,err;
    double rn[2]={0,0},bn[2]={0,0};
    if(!A || !b || !x || !residual || !rhs || residual==rhs ||
       np<=0 || np>=A->n || A->status<=LIS_MATRIX_ASSEMBLING ||
       A->gn!=A->n || A->nprocs!=1 || A->matrix_type!=LIS_MATRIX_CSR ||
       A->is_scaled || A->is_splited || b->is_scaled || x->is_scaled ||
       b->n!=A->n || x->n!=A->n || !b->value || !x->value ||
       b->precision!=LIS_PRECISION_DEFAULT || x->precision!=LIS_PRECISION_DEFAULT)
        return LIS_ERR_ILL_ARG;
    err=lis_vector_duplicate(A,&r);
    if(err)return err;
    err=lis_matvec(A,x,r);
    if(!err)
        for(i=0;i<A->n;i++) {
            int block=i>=np;
            double f=b->value[i],v=f-r->value[i];
            if(!isfinite(f) || !isfinite(v)) {err=LIS_BREAKDOWN;break;}
            rn[block]=hypot(rn[block],v);
            bn[block]=hypot(bn[block],f);
        }
    lis_vector_destroy(r);
    if(err)return err;
    if(!isfinite(rn[0]) || !isfinite(rn[1]) || !isfinite(bn[0]) || !isfinite(bn[1]))
        return LIS_BREAKDOWN;
    residual[0]=rn[0];residual[1]=rn[1];rhs[0]=bn[0];rhs[1]=bn[1];
    return LIS_SUCCESS;
#endif
}

/*
 * Residual norms and certified residual metrics are LIS_REAL even when
 * LIS_SCALAR is complex.  Do not use the scalar fabs macro for these
 * real-valued quantities because it maps to cabs in complex builds.
 */
static LIS_REAL lis_solver_real_abs(LIS_REAL value)
{
        return value < 0.0 ? -value : value;
}

static LIS_INT lis_solver_sequence_warm_start_keep(
	LIS_REAL residual_norm,
	LIS_REAL rhs_norm)
{
	if( residual_norm!=residual_norm ||
	    rhs_norm!=rhs_norm ||
	    lis_solver_real_abs(residual_norm)>LIS_SCALAR_MAX ||
	    lis_solver_real_abs(rhs_norm)>LIS_SCALAR_MAX )
	{
		return LIS_FALSE;
	}

	if( residual_norm==0.0 )
	{
		return LIS_TRUE;
	}

	if( rhs_norm>0.0 && residual_norm<rhs_norm )
	{
		return LIS_TRUE;
	}

	return LIS_FALSE;
}

typedef struct { LIS_REAL r4; } LIS_ILUTP_SEQUENCE_PILOT;
static LIS_INT lis_sequence_ilutp_pilot_stop(LIS_INT it,LIS_REAL res,void *arg)
{
    LIS_ILUTP_SEQUENCE_PILOT *p=arg;
    if(it==4)p->r4=res;
    return it==8 && (!isfinite((double)res)||!isfinite((double)p->r4)||
                     p->r4<=0||res>0.25*p->r4);
}

/* Decades the solve has to gain. A good initial guess leaves fewer with NRM2_B. */
static double lis_mfamg_feedback_decades(LIS_SOLVER solver,double tol)
{
    double decades=-log10(tol);
    double begin=(double)solver->sequence_initial_residual;
    double rhs=(double)solver->sequence_rhs_norm;
    if(solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B &&
       solver->sequence_warm_start_kept && begin>0 && rhs>begin)
        decades+=log10(begin/rhs);
    return fmax(1.0,decades);
}
/* Iterations above which a reused hierarchy counts as slow. */
static double lis_mfamg_feedback_slow(const LIS_MFAMG_FEEDBACK *f,double decades)
{
    return 1.5*f->iterations_per_decade*decades+3;
}

/* Keep the original NRM2_R target across native CSR recovery attempts.
 * Do not reinterpret custom convergence, scaled systems, adaptive policies
 * or solver-specific residual norms. */
static LIS_INT lis_sequence_retry_target(LIS_SOLVER s,LIS_MATRIX A,LIS_MATRIX P)
{
    LIS_INT method=s->options[LIS_OPTIONS_SOLVER],conv=s->options[LIS_OPTIONS_CONV_COND];
    return sizeof(LIS_SCALAR)==sizeof(double) && sizeof(LIS_REAL)==sizeof(double) &&
        A && A==P && A->matrix_type==LIS_MATRIX_CSR && !A->is_scaled &&
        !s->setup && !s->convergence && !s->monitor && !s->nullspace_dim &&
        !s->options[LIS_OPTIONS_ADDS] && s->precon_half_mode==LIS_PRECON_HALF_OFF &&
        s->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_SAFE &&
        s->options[LIS_OPTIONS_PRECON]>=LIS_PRECON_TYPE_NONE &&
        s->options[LIS_OPTIONS_PRECON]<LIS_PRECON_TYPE_USERDEF &&
        s->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_HYBRID &&
        s->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_IS &&
        s->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
        s->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DOUBLE &&
        (conv==LIS_CONV_COND_NRM2_R || conv==LIS_CONV_COND_NRM2_B) &&
        (method==LIS_SOLVER_CG || method==LIS_SOLVER_BICGSTAB ||
         method==LIS_SOLVER_FGMRES || method==LIS_SOLVER_GMRES ||
         method==LIS_SOLVER_GCRODR || method==LIS_SOLVER_FGCRODR);
}

/* With Jacobi a solve that missed the target is also repeated if the solver
 * reported success. Elsewhere that could rebuild a costly preconditioner because
 * of rounding in the last digits. */
static LIS_INT lis_sequence_native_retry_target(LIS_SOLVER s,LIS_MATRIX A,LIS_MATRIX P)
{
    return s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_JACOBI &&
        !s->near_nullspace_dim && lis_sequence_retry_target(s,A,P) && !A->is_splited;
}

static LIS_REAL lis_sequence_original_norm(LIS_SOLVER s)
{
    if(s->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R &&
       s->sequence_diag_initial_warm_start_kept)
        return s->sequence_diag_initial_residual;
    return s->sequence_diag_rhs_norm;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_sequence_attempt"
static LIS_INT lis_solver_sequence_attempt(
	LIS_MATRIX A,
    LIS_MATRIX precon_A,
	LIS_VECTOR b,
	LIS_VECTOR x,
	LIS_SOLVER solver, LIS_INT *remaining)
{
	LIS_INT err, saved_maxiter, run_cap;
	LIS_INT saved_initguess_zeros;
	LIS_INT keep_warm_start;
	LIS_PRECON precon;
	LIS_REAL initial_residual;
	LIS_REAL rhs_norm;
	LIS_REAL final_residual;
	LIS_REAL final_rhs_norm;
    LIS_SCALAR saved_tol;

	LIS_DEBUG_FUNC_IN;


	solver->sequence_initial_residual_valid = LIS_FALSE;
	solver->sequence_true_residual_valid = LIS_FALSE;
	if( A==NULL || b==NULL || x==NULL || solver==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"invalid sequence solve arguments\n");
		return LIS_ERR_ILL_ARG;
	}

    if(remaining && *remaining<=0) {
        solver->retcode=LIS_MAXITER;
        return LIS_MAXITER;
    }

	/*
	 * Evaluate the caller-provided x against the physical
	 * unscaled system before preparing reusable solver state.
	 */
	err = lis_solver_compute_true_residual(
		A,b,x,&initial_residual,&rhs_norm);
	if( err )
	{
		solver->retcode = err;
		return err;
	}

	keep_warm_start = lis_solver_sequence_warm_start_keep(
		initial_residual,rhs_norm);

	solver->sequence_initial_residual = initial_residual;
	solver->sequence_rhs_norm = rhs_norm;
	solver->sequence_warm_start_kept = keep_warm_start;

	solver->sequence_initial_residual_valid = LIS_TRUE;
	err = lis_solver_sequence_prepare_precon(
	    precon_A,solver,&precon);
	solver->A = A;
	if( err )
	{
		solver->retcode = err;
		return err;
	}

	/*
	 * AUTO warm start is local to this sequence solve.
	 * Restore the user option after the kernel so it does not
	 * become part of the next sequence-preconditioner decision.
	 */
	saved_initguess_zeros =
		solver->options[LIS_OPTIONS_INITGUESS_ZEROS];

	solver->options[LIS_OPTIONS_INITGUESS_ZEROS] =
		keep_warm_start ? LIS_FALSE : LIS_TRUE;

    saved_tol=solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
    if(solver->sequence_diag_attempts>1 && solver->sequence_diag_initial_residual_valid &&
       lis_sequence_retry_target(solver,A,precon_A) &&
       solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R)
    {
        LIS_REAL orig=lis_sequence_original_norm(solver);
        LIS_REAL now=keep_warm_start?initial_residual:rhs_norm;
        double target=(double)lis_solver_real_abs(orig)*(double)fabs(saved_tol);
        if(now>0 && isfinite((double)now) && target>0 && isfinite(target))
            solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]=(LIS_SCALAR)fmin(0.5,0.999*target/now);
    }
    saved_maxiter=solver->options[LIS_OPTIONS_MAXITER];
    run_cap=saved_maxiter;
    if(remaining) {
        if(run_cap>*remaining)run_cap=*remaining;
        solver->options[LIS_OPTIONS_MAXITER]=run_cap;
        solver->iter=0;
    }
    if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP &&
       solver->sequence_precon_age>0) {
        LIS_ILUTP_SEQUENCE_PILOT pilot={0.0};
        err=lis_solve_kernel_fgmres_stop(A,b,x,solver,precon,
                                       lis_sequence_ilutp_pilot_stop,&pilot);
    } else if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK) {
        /* Give up a stale hierarchy at twice the slow mark. Lowering the
         * iteration limit, unlike a stop function, keeps OpenCL available. */
        LIS_MFAMG_FEEDBACK *f=lis_precon_mfamg_feedback(precon);
        LIS_INT maxiter=solver->options[LIS_OPTIONS_MAXITER];
        if(f)
        {
            f->limited=LIS_FALSE;
            if(solver->sequence_precon_age>0 && f->iterations_per_decade>0)
            {
                double limit=2.0*lis_mfamg_feedback_slow(f,lis_mfamg_feedback_decades(solver,
                    (double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]));
                if(limit<(double)maxiter)
                {
                    f->limited=LIS_TRUE;
                    solver->options[LIS_OPTIONS_MAXITER]=(LIS_INT)limit;
                }
            }
        }
        run_cap=solver->options[LIS_OPTIONS_MAXITER];
        err=lis_solve_kernel(A,b,x,solver,precon);
        solver->options[LIS_OPTIONS_MAXITER]=maxiter;
    } else
        err = lis_solve_kernel(A,b,x,solver,precon);

    if(remaining) {
        /* Iteration counters can report maxiter+1 at exhaustion. Charge
         * at most the actual kernel cap; for a hard kernel error reserve
         * the whole cap conservatively. Never charge setup-only failures. */
        LIS_INT used=err || solver->iter<0 ? run_cap : solver->iter;
        if(used>run_cap)used=run_cap;
        *remaining-=used;
        solver->options[LIS_OPTIONS_MAXITER]=saved_maxiter;
    }

	solver->options[LIS_OPTIONS_INITGUESS_ZEROS] =
		saved_initguess_zeros;
    solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]=saved_tol;

	if( err )
	{
		solver->retcode = err;
		return err;
	}

	/* Physical post-solve residual for certification/recovery. */
	err = lis_solver_compute_true_residual(
		A,b,x,&final_residual,&final_rhs_norm);
	if( err )
	{
		solver->retcode = err;
		return err;
	}

	solver->sequence_true_residual = final_residual;

	if( final_rhs_norm>0.0 )
	{
		solver->sequence_true_relative_residual =
			final_residual/final_rhs_norm;
	}
	else
	{
		solver->sequence_true_relative_residual =
			final_residual;
	}

	solver->sequence_solved_value_generation = A->value_generation;
	solver->sequence_true_residual_valid = LIS_TRUE;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

static LIS_INT
lis_solver_sequence_retryable(LIS_SOLVER solver)
{
	if( solver==NULL ) return LIS_FALSE;

    if(solver->sequence_diag_initial_residual_valid && solver->sequence_true_residual_valid &&
       lis_sequence_retry_target(solver,solver->A,solver->sequence_precon_matrix))
    {
        LIS_REAL norm=lis_sequence_original_norm(solver),res=solver->sequence_true_residual;
        LIS_REAL rel=norm>0?res/norm:res;
        LIS_INT finite=isfinite((double)norm) && norm>=0 && isfinite((double)res) && res>=0 &&
            isfinite((double)rel);
        if(solver->retcode==LIS_SUCCESS || solver->retcode==LIS_MAXITER ||
           solver->retcode==LIS_BREAKDOWN)
        {
            LIS_INT stopped=solver->retcode;
            /* Once this path owns the original target, never fall through
             * to the generic RHS-relative certificate with another scale. */
            solver->resid=finite?rel:NAN;
            if(!finite) {
                solver->retcode=LIS_BREAKDOWN;
                return LIS_TRUE;
            }
            if(rel<=fabs(solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN])) {
                solver->retcode=LIS_SUCCESS;
                return LIS_FALSE;
            }
            if(stopped==LIS_SUCCESS) {
                solver->retcode=LIS_MAXITER;
                /* Preserve the inexpensive Jacobi-specific extra retry.
                 * Other PCs must report nonconvergence without rebuilding
                 * a potentially costly factor for a rounded success. */
                return lis_sequence_native_retry_target(solver,solver->A,solver->sequence_precon_matrix);
            }
            return LIS_TRUE;
        }
    }

	/*
	 * A certified physical residual takes precedence over a solver-specific status.
	 *
	 * Sequence certification recomputes ||b-Ax|| independently of
	 * the iterative solver's internal stopping reason. A finite
	 * certified relative residual satisfying the requested tolerance
	 * therefore represents a successful physical solve.
	 */
	if( solver->sequence_true_residual_valid &&
	    solver->sequence_true_residual==
	        solver->sequence_true_residual &&
	    solver->sequence_true_relative_residual==
	        solver->sequence_true_relative_residual &&
	    lis_solver_real_abs(solver->sequence_true_residual)<=
	        LIS_SCALAR_MAX &&
	    lis_solver_real_abs(solver->sequence_true_relative_residual)<=
	        LIS_SCALAR_MAX &&
	    solver->sequence_true_relative_residual<=
	        fabs(solver->params[
	            LIS_PARAMS_RESID-LIS_OPTIONS_LEN]) )
	{
	    if(
	        solver->retcode==LIS_SUCCESS
	        ||
	        solver->sequence_true_relative_residual==0.0
	        ||
	        lis_solver_test_convergence(
	            solver,
	            solver->iter,
	            solver->sequence_true_relative_residual,
	            solver->params[
	                LIS_PARAMS_RESID-LIS_OPTIONS_LEN],
	            LIS_SOLVER_RESIDUAL_TRUE,
	            LIS_TRUE)
	    )
	    {
	        solver->retcode = LIS_SUCCESS;
	        solver->resid =
	            solver->sequence_true_relative_residual;
	        return LIS_FALSE;
	    }
	}

	if( solver->retcode==LIS_BREAKDOWN ||
	    solver->retcode==LIS_MAXITER )
	{
	    return LIS_TRUE;
	}

	/*
	 * S6 records the physical residual independently from the
	 * solver-specific convergence normalization.  A non-finite
	 * certified residual is a retryable numerical failure.
	 */
	if( solver->sequence_true_residual!=
	        solver->sequence_true_residual ||
	    solver->sequence_true_relative_residual!=
	        solver->sequence_true_relative_residual ||
	    lis_solver_real_abs(solver->sequence_true_residual)>
	        LIS_SCALAR_MAX ||
	    lis_solver_real_abs(solver->sequence_true_relative_residual)>
	        LIS_SCALAR_MAX )
	{
		solver->retcode = LIS_BREAKDOWN;
		return LIS_TRUE;
	}

	return LIS_FALSE;
}

/* Normwise backward error in the infinity norm (Rigal and Gaches):
 * ||b-A*x|| / (||A||*||x|| + ||b||). Negative if it cannot be computed. */
LIS_REAL lis_sequence_backward_error_internal(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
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

/* lis_solver_sequence_retryable(), then the optional -sequence_backward_error.
 * solver->resid keeps the relative residual, which is above the tolerance. */
static LIS_INT lis_sequence_check(LIS_MATRIX A,LIS_MATRIX P,LIS_VECTOR b,LIS_VECTOR x,
    LIS_SOLVER solver)
{
    LIS_INT retry=lis_solver_sequence_retryable(solver);
    if(solver->sequence_backward_error>0 && isfinite((double)solver->resid) &&
       (solver->retcode==LIS_MAXITER || solver->retcode==LIS_BREAKDOWN) &&
       lis_sequence_retry_target(solver,A,P))
    {
        LIS_REAL eta=lis_sequence_backward_error_internal(A,b,x);
        if(eta>=0 && eta<=solver->sequence_backward_error)
        {
            solver->retcode=LIS_SUCCESS;
            return LIS_FALSE;
        }
    }
    return retry;
}

/* -sequence_residual_restarts: on ill-conditioned systems the recursive residual
 * drifts away from b-A*x, and the solver stops although x can still be improved.
 * Start again from the true residual with the same preconditioner, as long as each
 * pass gained two digits. All passes together stay within -maxiter, and a pass
 * that gained nothing is undone. */
static LIS_INT lis_sequence_residual_restart(LIS_MATRIX A,LIS_MATRIX P,LIS_VECTOR b,
    LIS_VECTOR x,LIS_SOLVER solver,LIS_INT *remaining,LIS_INT *retry)
{
    LIS_VECTOR best=NULL;
    LIS_INT k,err=LIS_SUCCESS,left,before,total=solver->iter;
    for(k=0;k<solver->sequence_residual_restarts;k++)
    {
        LIS_REAL start=solver->sequence_warm_start_kept ?
            solver->sequence_initial_residual : solver->sequence_rhs_norm;
        const LIS_INT status=solver->retcode,previous_retry=*retry;
        const LIS_INT warm=solver->sequence_warm_start_kept;
        const LIS_REAL initial=solver->sequence_initial_residual;
        const LIS_REAL res=solver->sequence_true_residual;
        const LIS_REAL rel=solver->sequence_true_relative_residual,resid=solver->resid;
        if((solver->retcode!=LIS_MAXITER && solver->retcode!=LIS_BREAKDOWN) ||
           !solver->sequence_true_residual_valid || !lis_sequence_retry_target(solver,A,P) ||
           !(res<=(LIS_REAL)0.01*start))break;
        left=solver->options[LIS_OPTIONS_MAXITER]-total;
        if(remaining && *remaining<left)left=*remaining;
        if(left<=0)break;
        if(!best)err=lis_vector_duplicate(A,&best);
        if(!err)err=lis_vector_copy(x,best);
        if(err)
        {
            solver->retcode=err;
            break;
        }
        before=left;
        solver->sequence_diag_attempts++;
        solver->sequence_diag_total_attempts++;
        solver->sequence_diag_retries++;
        solver->sequence_diag_total_retries++;
        err=lis_solver_sequence_attempt(A,P,b,x,solver,&left);
        if(remaining)*remaining-=before-left;
        if(err)break;
        total+=before-left;
        solver->iter=total;
        *retry=lis_sequence_check(A,P,b,x,solver);
        if(solver->retcode!=LIS_SUCCESS && !(solver->sequence_true_residual<res))
        {
            err=lis_vector_copy(best,x);
            if(err)
            {
                solver->retcode=err;
                break;
            }
            /* Keep work counters, but base recovery and diagnostics on
             * the retained pass. Both passes used the same A and b. */
            *retry=previous_retry;
            solver->retcode=status;
            solver->sequence_warm_start_kept=warm;
            solver->sequence_initial_residual=initial;
            solver->sequence_true_residual=res;
            solver->sequence_true_relative_residual=rel;
            solver->resid=resid;
            break;
        }
    }
    if(best)lis_vector_destroy(best);
    return err;
}

/*
 * Clear only the recycle state owned by the active Krylov solver.
 *
 * Sequence recovery must not touch private state belonging to an
 * inactive recycling algorithm.  This is especially important when
 * solver options change during a persistent solver lifetime.
 */
static LIS_INT
lis_solver_sequence_clear_active_recycle(
    LIS_SOLVER solver)
{
    LIS_INT nsolver;

    if( solver==NULL )
        return LIS_SUCCESS;

    nsolver = solver->options[LIS_OPTIONS_SOLVER];

    if( nsolver==LIS_SOLVER_GCRODR )
        return lis_gcrodr_clear_recycle(solver);

    if( nsolver==LIS_SOLVER_FGCRODR )
        return lis_fgcrodr_clear_recycle(solver);

    return LIS_SUCCESS;
}


/* Adaptive ILUTP must not turn an unrelated hard solver error into a
 * successful solve or retry it. Numerical stopping statuses alone are
 * eligible for independent physical certification. */
static LIS_INT lis_sequence_ilutp_certify(LIS_SOLVER solver)
{
    LIS_REAL tol=solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
    if(solver->retcode!=LIS_SUCCESS && solver->retcode!=LIS_MAXITER &&
       solver->retcode!=LIS_BREAKDOWN)return LIS_FALSE;
    if(!solver->sequence_true_residual_valid ||
       !isfinite((double)solver->sequence_true_residual) ||
       !isfinite((double)solver->sequence_true_relative_residual)) {
        solver->retcode=LIS_BREAKDOWN;
        return LIS_TRUE;
    }
    if(solver->sequence_true_relative_residual<=tol) {
        solver->retcode=LIS_SUCCESS;
        solver->resid=solver->sequence_true_relative_residual;
        return LIS_FALSE;
    }
    if(solver->retcode==LIS_SUCCESS)solver->retcode=LIS_MAXITER;
    return LIS_TRUE;
}

/* Adaptive policy uses the existing independently computed physical
 * residual. The iteration budget is a rebuild trigger only for stale
 * hierarchies, never a new stopping tolerance for a fresh solve.
 * solve_tol is the tolerance the kernel used; it differs from the option
 * only when a refreshed hierarchy continued a limited solve. */
static LIS_INT lis_sequence_mfamg_adaptive_retry(LIS_SOLVER solver,double solve_tol)
{
    if(!solver->sequence_true_residual_valid ||
       !isfinite((double)solver->sequence_true_relative_residual))
    {
        solver->retcode=LIS_BREAKDOWN;
        return LIS_TRUE;
    }
    if(solver->sequence_true_relative_residual>
       fabs(solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]))
    {
        if(solver->retcode==LIS_SUCCESS)solver->retcode=LIS_MAXITER;
        return LIS_TRUE;
    }
    if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)
    {
        LIS_MFAMG_FEEDBACK *f=lis_precon_mfamg_feedback(solver->sequence_precon);
        double decades=lis_mfamg_feedback_decades(solver,solve_tol);
        /* Normalize by the requested residual reduction (including a warm
         * start with NRM2_B). A tighter Newton tolerance alone need not trigger
         * refresh. CG uses NRM2_B in this policy and starts a fresh recurrence
         * whenever a refreshed hierarchy continues the solve. */
        if(!f || solver->retcode!=LIS_SUCCESS || solver->iter<=0 ||
           !(solver->sequence_rhs_norm>0) ||
           (solver->sequence_warm_start_kept && solver->sequence_initial_residual==0))
            return LIS_FALSE;
        if(!f->iterations_per_decade && !solver->sequence_precon_age)
            f->iterations_per_decade=solver->iter/decades;
        else if((solver->sequence_precon_age || f->refreshed) &&
                (solver->iter>solver->sequence_mfamg_iteration_budget ||
                 (f->iterations_per_decade>0 &&
                  solver->iter>lis_mfamg_feedback_slow(f,decades))))
            f->next=solver->sequence_precon_age ? LIS_MFAMG_REFRESH : LIS_MFAMG_REBUILD;
        return LIS_FALSE;
    }
    return solver->sequence_precon_age>0 &&
           solver->iter>solver->sequence_mfamg_iteration_budget;
}

/* A stale hierarchy was given up at its iteration limit without convergence. */
static LIS_INT lis_sequence_mfamg_limited(LIS_SOLVER solver)
{
    LIS_MFAMG_FEEDBACK *f;
    if(solver->sequence_precon_refresh_policy!=LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK ||
       solver->retcode!=LIS_MAXITER || !solver->sequence_true_residual_valid ||
       !isfinite((double)solver->sequence_true_residual))
        return LIS_FALSE;
    f=lis_precon_mfamg_feedback(solver->sequence_precon);
    return f && f->limited;
}

/* Refresh the hierarchy between kernel calls and restart from x. In
 * particular, CG must not carry a conjugate direction across a change of
 * preconditioner. NRM2_R (FGMRES) needs a rescaled tolerance to preserve the
 * original goal; NRM2_B (including CG) already measures relative to b. */
static LIS_INT lis_sequence_mfamg_continue(LIS_MATRIX A,LIS_MATRIX precon_A,
    LIS_VECTOR b,LIS_VECTOR x,LIS_SOLVER solver,double *solve_tol,LIS_INT *remaining)
{
    LIS_SCALAR *option=&solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
    const LIS_SCALAR tol=*option;
    const double rhs=(double)solver->sequence_rhs_norm;
    const double begin=solver->sequence_warm_start_kept?
        (double)solver->sequence_initial_residual:rhs;
    const double now=fmin((double)solver->sequence_true_residual,rhs);
    LIS_INT err;
    /* NRM2_B already refers to b. */
    if(solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R && now>0 && begin>0)
        *solve_tol=fmin(0.5,0.999*(double)tol*(begin/now));
    lis_precon_mfamg_feedback(solver->sequence_precon)->next=LIS_MFAMG_REFRESH;
    *option=(LIS_SCALAR)*solve_tol;
    err=lis_solver_sequence_attempt(A,precon_A,b,x,solver,remaining);
    *option=tol;
    return err;
}

#undef __FUNC__
#define __FUNC__ "lis_solve_sequence_with_precon_matrix"
static LIS_INT lis_solve_sequence_impl(
    LIS_MATRIX A,
    LIS_MATRIX precon_A,
    LIS_VECTOR b,
    LIS_VECTOR x,
    LIS_SOLVER solver, LIS_INT *remaining)
{
    LIS_INT err;
    LIS_INT nsolver;
    LIS_INT had_sequence_precon;
    LIS_INT recycling_solver;
    LIS_INT adaptive, adaptive_ilutp, retry;
    LIS_INT first_known=LIS_FALSE; /* first_retcode of the diagnostics */
    double solve_tol;

    LIS_INT saved_num_threads;
    LIS_INT thread_scope_changed;
    LIS_VECTOR effective_b = b;
    LIS_VECTOR projected_b = NULL;
    LIS_DEBUG_FUNC_IN;

    if( A==NULL || precon_A==NULL || b==NULL || x==NULL || solver==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence solve arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    adaptive_ilutp=(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP);
    if(adaptive_ilutp)
    {
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
        solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
        return LIS_ERR_NOT_IMPLEMENTED;
#else
        if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8 || A!=precon_A ||
           A->matrix_type!=LIS_MATRIX_CSR || A->nprocs!=1 || A->is_scaled || A->is_splited ||
           solver->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO || solver->sequence_precon_max_age<=0 ||
           solver->sequence_mfamg_max_age || solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_ILUT ||
           solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES ||
           solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
           solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
           solver->options[LIS_OPTIONS_ADDS] || solver->nullspace_dim ||
           solver->near_nullspace_dim || solver->near_nullspace_balanced ||
           solver->setup || solver->convergence || solver->monitor ||
           solver->ilutp_enabled!=LIS_ILUTP_FP64 || !solver->ilutp_full ||
           !solver->ilutp_symbolic || !solver->ilutp_md || !solver->ilutp_reuse ||
           solver->ilutp_threshold!=0.0 || solver->ilut_rcm || solver->ilut_row_scale ||
           solver->ilut_equil || solver->ilut_ras_overlap>=0 || solver->ilut_schur ||
           solver->precon_half_mode!=LIS_PRECON_HALF_OFF)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"adaptive symbolic ILUTP requires AUTO FGMRES/full MD reuse, unscaled real-double serial CSR and positive max age");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(!isfinite((double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]) ||
           solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]<=0) {
            LIS_SETERR(LIS_ERR_ILL_ARG,"adaptive symbolic ILUTP requires a finite positive tolerance\n");
            solver->retcode=LIS_ERR_ILL_ARG;
            return LIS_ERR_ILL_ARG;
        }
#endif
    }
    adaptive=(solver->sequence_mfamg_max_age>0);
    if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK)
    {
        double tol=(double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
        if(!adaptive || solver->sequence_mfamg_iteration_budget<=0 || !(tol>0 && tol<1)){
            solver->retcode=LIS_ERR_ILL_ARG;
            return LIS_ERR_ILL_ARG;
        }
    }
    if(adaptive)
    {
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
        solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
        return LIS_ERR_NOT_IMPLEMENTED;
#else
        if(sizeof(LIS_SCALAR)!=8 || A!=precon_A ||
           A->matrix_type!=LIS_MATRIX_CSR || A->nprocs!=1 ||
           A->is_scaled || A->is_splited ||
           solver->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO ||
           solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
           (solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES &&
            !(solver->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_CG &&
              solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK &&
              sizeof(LIS_INT)==4 && solver->mfamg_smoothed_aggregation>0 &&
              solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B)) ||
           solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
           solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
           solver->options[LIS_OPTIONS_ADDS] || solver->nullspace_dim ||
           solver->setup || solver->convergence || solver->monitor)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "adaptive MFAMG requires AUTO standalone FGMRES/MFAMG (or feedback CG/SA-MFAMG with nrm2_b and int32), unscaled real-double serial CSR and default convergence");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
#endif
    }

    err = lis_solver_thread_scope_begin(
        solver,&saved_num_threads,&thread_scope_changed);
    if( err )
    {
        solver->retcode = err;
        return err;
    }


    /* Reset per-call diagnostics; lifetime counters survive. */
    solver->sequence_diag_attempts = 0;
    solver->sequence_diag_retries = 0;
    solver->sequence_diag_recycle_resets = 0;
    solver->sequence_diag_precon_rebuilds = 0;
    solver->sequence_diag_first_retcode = LIS_SUCCESS;
    solver->sequence_diag_final_retcode = LIS_SUCCESS;
    solver->sequence_diag_initial_warm_start_kept = LIS_FALSE;
    solver->sequence_diag_initial_residual_valid = LIS_FALSE;
    solver->sequence_diag_initial_residual = 0.0;
    solver->sequence_diag_rhs_norm = 0.0;

    solver->sequence_diag_total_solves++;

    err =
        lis_solver_prepare_rhs_for_solve(
            A,
            b,
            solver,
            &effective_b,
            &projected_b);

    if( err )
    {
        solver->retcode = err;
        solver->sequence_diag_first_retcode = err;
        solver->sequence_diag_final_retcode = err;

        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }

        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }
        lis_solver_thread_scope_end(
            saved_num_threads,
            thread_scope_changed);

        return err;
    }


    /*
     * Recovery must correspond to reusable state that existed before
     * attempt 0. Repeating a full Krylov solve after a no-op recycle
     * clear or rebuilding a preconditioner created in the same call
     * only duplicates work.
     */
    nsolver = solver->options[LIS_OPTIONS_SOLVER];

    had_sequence_precon =
        (solver->sequence_precon!=NULL);

    recycling_solver =
        (nsolver==LIS_SOLVER_GCRODR ||
         nsolver==LIS_SOLVER_FGCRODR);

    /*
     * Recovery is bounded to the useful recovery actions:
     *
     *   attempt 0: ordinary persistent sequence solve
     *   attempt 1: retry after clearing reusable Krylov state
     *   attempt 2: final retry after rebuilding the preconditioner
     *
     * There is no retry loop beyond attempt 2.
     */
    /* Attempt 0: ordinary persistent sequence solve. */
    solver->sequence_diag_attempts++;
    solver->sequence_diag_total_attempts++;

    err = lis_solver_sequence_attempt(A,precon_A,effective_b,x,solver,remaining);

    /*
     * Preserve diagnostics for the caller-provided initial x before
     * a recovery attempt overwrites the S6 per-attempt state.
     */
    solver->sequence_diag_initial_residual =
        solver->sequence_initial_residual;
    solver->sequence_diag_rhs_norm =
        solver->sequence_rhs_norm;
    solver->sequence_diag_initial_warm_start_kept =
        solver->sequence_warm_start_kept;

    solver->sequence_diag_initial_residual_valid =
        solver->sequence_initial_residual_valid;
    if( err )
    {
        solver->sequence_diag_first_retcode = solver->retcode;
        solver->sequence_diag_final_retcode = solver->retcode;
        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }
        lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
        return err;
    }

    if(adaptive_ilutp)
    {
        retry=lis_sequence_ilutp_certify(solver);
        solver->sequence_diag_first_retcode=solver->retcode;
        if(retry && solver->sequence_precon_age>0 && (!remaining || *remaining>0)) {
            /* Force exactly one eager refresh/rebuild, starting from zero.
             * The existing prepare path destroys invalid factors on failure. */
            solver->sequence_precon_age=solver->sequence_precon_max_age;
            solver->sequence_diag_retries++;
            solver->sequence_diag_total_retries++;
            solver->sequence_diag_attempts++;
            solver->sequence_diag_total_attempts++;
            err=lis_vector_set_all(0,x);
            if(!err)err=lis_solver_sequence_attempt(A,precon_A,effective_b,x,solver,remaining);
            if(err)solver->retcode=err;
            else (void)lis_sequence_ilutp_certify(solver);
        }
        solver->sequence_diag_final_retcode=solver->retcode;
        if(projected_b)lis_vector_destroy(projected_b);
        lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
        return err;
    }
    retry=lis_sequence_check(A,precon_A,effective_b,x,solver);
    if(retry || solver->retcode!=LIS_SUCCESS)
    {
        LIS_INT attempts=solver->sequence_diag_attempts,status=solver->retcode;
        err=lis_sequence_residual_restart(A,precon_A,effective_b,x,solver,remaining,&retry);
        if(solver->sequence_diag_attempts>attempts)
        {
            solver->sequence_diag_first_retcode=status;
            first_known=LIS_TRUE;
        }
        if(err)
        {
            solver->sequence_diag_final_retcode=solver->retcode;
            if(projected_b)lis_vector_destroy(projected_b);
            lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
            return err;
        }
    }
    solve_tol=(double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
    if(retry && lis_sequence_mfamg_limited(solver) && (!remaining || *remaining>0))
    {
        solver->sequence_diag_first_retcode=solver->retcode;
        solver->sequence_diag_retries++;
        solver->sequence_diag_total_retries++;
        solver->sequence_diag_attempts++;
        solver->sequence_diag_total_attempts++;
        first_known=LIS_TRUE;
        err=lis_sequence_mfamg_continue(A,precon_A,effective_b,x,solver,&solve_tol,remaining);
        if(err)
        {
            solver->retcode=err;
            solver->sequence_diag_final_retcode=err;
            if(projected_b)lis_vector_destroy(projected_b);
            lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
            return err;
        }
        retry=lis_solver_sequence_retryable(solver);
    }
    if(adaptive)
    {
        had_sequence_precon=(solver->sequence_precon_age>0);
        if(solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_MFAMG_FEEDBACK){
            LIS_MFAMG_FEEDBACK *f=lis_precon_mfamg_feedback(solver->sequence_precon);
            if(f && f->refreshed)had_sequence_precon=LIS_TRUE;
        }
        if(lis_sequence_mfamg_adaptive_retry(solver,solve_tol))retry=LIS_TRUE;
    }
    if(!retry || (remaining && *remaining<=0))
    {
        if(!first_known)solver->sequence_diag_first_retcode = solver->retcode;
        solver->sequence_diag_final_retcode = solver->retcode;

        LIS_DEBUG_FUNC_OUT;
        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }
        lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
        return LIS_SUCCESS;
    }

    /*
     * retryable() may convert a non-finite physical residual to
     * LIS_BREAKDOWN.
     */
    if(!first_known)solver->sequence_diag_first_retcode = solver->retcode;

    /*
     * Recycle recovery applies only to solvers that actually own
     * persistent Krylov recycling state. For ordinary GMRES-family
     * solvers this action is a no-op and must not trigger another
     * complete Krylov solve.
     */
    if( recycling_solver )
    {
        err = lis_solver_sequence_clear_active_recycle(solver);
        if( err )
        {
            solver->retcode = err;
            solver->sequence_diag_final_retcode = err;
            if( projected_b )
            {
                lis_vector_destroy(projected_b);
                projected_b = NULL;
            }
            lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
            return err;
        }

        solver->sequence_diag_recycle_resets++;
        solver->sequence_diag_total_recycle_resets++;

        solver->sequence_diag_retries++;
        solver->sequence_diag_total_retries++;

        solver->sequence_diag_attempts++;
        solver->sequence_diag_total_attempts++;

        err = lis_solver_sequence_attempt(A,precon_A,effective_b,x,solver,remaining);
        if( err )
        {
            solver->sequence_diag_final_retcode = solver->retcode;
            if( projected_b )
            {
                lis_vector_destroy(projected_b);
                projected_b = NULL;
            }
            lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
            return err;
        }

        if( !lis_sequence_check(A,precon_A,effective_b,x,solver) || (remaining && *remaining<=0) )
        {
            solver->sequence_diag_final_retcode = solver->retcode;

            LIS_DEBUG_FUNC_OUT;
            lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
            return LIS_SUCCESS;
        }
    }

    /*
     * A preconditioner created during attempt 0 is already fresh.
     * Rebuilding the same configuration in the same sequence call
     * cannot recover stale reusable state.
     */
    if( !had_sequence_precon )
    {
        solver->sequence_diag_final_retcode = solver->retcode;

        LIS_DEBUG_FUNC_OUT;
        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }
        lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
        return LIS_SUCCESS;
    }

    /*
     * Final recovery: discard reusable Krylov state and rebuild a
     * preconditioner that was inherited from an earlier sequence call.
     */
    if( recycling_solver )
    {
        err = lis_solver_sequence_clear_active_recycle(solver);
        if( err )
        {
            solver->retcode = err;
            solver->sequence_diag_final_retcode = err;
            if( projected_b )
            {
                lis_vector_destroy(projected_b);
                projected_b = NULL;
            }
            lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
            return err;
        }

        solver->sequence_diag_recycle_resets++;
        solver->sequence_diag_total_recycle_resets++;
    }

    err = lis_solver_sequence_precon_destroy(solver);
    if( err )
    {
        solver->retcode = err;
        solver->sequence_diag_final_retcode = err;
        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }
        lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
        return err;
    }

    solver->sequence_diag_precon_rebuilds++;
    solver->sequence_diag_total_precon_rebuilds++;

    solver->sequence_diag_retries++;
    solver->sequence_diag_total_retries++;

    solver->sequence_diag_attempts++;
    solver->sequence_diag_total_attempts++;

    err = lis_solver_sequence_attempt(A,precon_A,effective_b,x,solver,remaining);

    /* Apply the same physical-residual acceptance rule on the last
     * recovery attempt as on the preceding attempts. Restrict this
     * additional certification to the native unscaled retry and
     * existing paired CSR profiles: shell and application error codes may overlap numerical
     * nonconvergence codes. No further recovery is started here. */
    if(!err && lis_sequence_retry_target(solver,A,precon_A))
        (void)lis_sequence_check(A,precon_A,effective_b,x,solver);
    else if( !err && !solver->setup && A!=precon_A &&
        A->matrix_type==LIS_MATRIX_CSR &&
        precon_A->matrix_type==LIS_MATRIX_CSR &&
        (nsolver==LIS_SOLVER_GMRES || nsolver==LIS_SOLVER_FGMRES) &&
        (solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_JACOBI ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG ||
         solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG_ILUTP) &&
        (solver->retcode==LIS_MAXITER || solver->retcode==LIS_BREAKDOWN) )
        (void)lis_solver_sequence_retryable(solver);

    if(!err && adaptive)
    {
        (void)lis_solver_sequence_retryable(solver);
        (void)lis_sequence_mfamg_adaptive_retry(solver,
            (double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]);
    }
    solver->sequence_diag_final_retcode = solver->retcode;

    if( err )
    {
        if( projected_b )
        {
            lis_vector_destroy(projected_b);
            projected_b = NULL;
        }
        lis_solver_thread_scope_end(
            saved_num_threads,thread_scope_changed);
        return err;
    }
    /*
     * Preserve existing LIS solve semantics: API success means
     * execution completed; final iterative status is in retcode.
     */
    LIS_DEBUG_FUNC_OUT;
    if( projected_b )
    {
        lis_vector_destroy(projected_b);
        projected_b = NULL;
    }
    lis_solver_thread_scope_end(saved_num_threads,thread_scope_changed);
    return LIS_SUCCESS;
}


/* Private aggregate iteration budget for the adaptive CSR driver. Keep
 * the public sequence entry points and their historical retry limits intact. */
LIS_INT lis_solve_sequence_bounded(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_SOLVER solver,LIS_INT *remaining)
{
    if(!remaining || *remaining<=0)return LIS_ERR_ILL_ARG;
    return lis_solve_sequence_impl(A,A,b,x,solver,remaining);
}

LIS_INT lis_solve_sequence_with_precon_matrix(LIS_MATRIX A,LIS_MATRIX precon_A,
    LIS_VECTOR b,LIS_VECTOR x,LIS_SOLVER solver)
{
    return lis_solve_sequence_impl(A,precon_A,b,x,solver,NULL);
}

LIS_INT lis_solve_sequence(
    LIS_MATRIX A,
    LIS_VECTOR b,
    LIS_VECTOR x,
    LIS_SOLVER solver)
{
    return lis_solve_sequence_with_precon_matrix(
        A,A,b,x,solver);
}


#include "lis_solve_sequence_block.inc"
#include "lis_solve_modes.inc"

#undef __FUNC__
#define __FUNC__ "lis_solver_reset_sequence"
LIS_INT lis_solver_reset_sequence(LIS_SOLVER solver)
{
	LIS_INT err;
	LIS_INT ret = LIS_SUCCESS;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"solver is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	err = lis_solver_sequence_precon_destroy(solver);
	if( err && ret==LIS_SUCCESS ) ret = err;

	err = lis_solver_work_destroy(solver);
	if( err && ret==LIS_SUCCESS ) ret = err;

	err = lis_gcrodr_clear_recycle(solver);
	if( err && ret==LIS_SUCCESS ) ret = err;

	err = lis_fgcrodr_clear_recycle(solver);
	if( err && ret==LIS_SUCCESS ) ret = err;

	/*
	 * The user-provided near-nullspace vectors are solver
	 * configuration and intentionally survive a sequence reset.
	 * Only A-dependent coarse state is discarded.
	 */
	lis_solver_near_nullspace_coarse_destroy(solver);

	if( solver->rhistory!=NULL )
	{
		lis_free(solver->rhistory);
		solver->rhistory = NULL;
	}

	/* Clear transient borrowed/per-solve references. */
	solver->A = NULL;
	solver->b = NULL;
	solver->x = NULL;
	solver->xx = NULL;
	solver->precon = NULL;

	solver->sequence_initial_residual = 0.0;
	solver->sequence_rhs_norm = 0.0;
	solver->sequence_true_residual = 0.0;
	solver->sequence_true_relative_residual = 0.0;
	solver->sequence_warm_start_kept = LIS_FALSE;

	solver->sequence_initial_residual_valid = LIS_FALSE;
	solver->sequence_true_residual_valid = LIS_FALSE;
	/* Clear only diagnostics for the previous sequence call. */
	solver->sequence_diag_attempts = 0;
	solver->sequence_diag_retries = 0;
	solver->sequence_diag_recycle_resets = 0;
	solver->sequence_diag_precon_rebuilds = 0;
	solver->sequence_diag_first_retcode = LIS_SUCCESS;
	solver->sequence_diag_final_retcode = LIS_SUCCESS;
	solver->sequence_diag_initial_warm_start_kept = LIS_FALSE;
	solver->sequence_diag_initial_residual_valid = LIS_FALSE;
	solver->sequence_diag_initial_residual = 0.0;
	solver->sequence_diag_rhs_norm = 0.0;
	LIS_DEBUG_FUNC_OUT;
	return ret;
}

#undef __FUNC__
#define __FUNC__ "lis_solve_setup"
LIS_INT lis_solve_setup(LIS_MATRIX A, LIS_SOLVER solver)
{
	LIS_INT err, previous_setup;
	LIS_VECTOR b = NULL, x = NULL;

	LIS_DEBUG_FUNC_IN;

	if( A==NULL || solver==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"matrix or solver is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	previous_setup = solver->setup;

	err = lis_vector_duplicate(A,&b);
	if( err ) goto cleanup;

	err = lis_vector_duplicate(A,&x);
	if( err ) goto cleanup;

	/* The setup solve creates the preconditioner but skips execution. */
	solver->setup = LIS_TRUE;
	err = lis_solve(A,b,x,solver);
	if( err )
	{
		lis_solver_work_destroy(solver);
		/* Do not leave subsequent solves in setup-only mode on failure. */
		solver->setup = previous_setup;
	}

cleanup:
	lis_vector_destroy(x);
	lis_vector_destroy(b);
	if( err )
	{
		solver->retcode = err;
		return err;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solve_kernel"
static LIS_INT lis_solve_kernel_impl(LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x, LIS_SOLVER solver, LIS_PRECON precon,LIS_FGMRES_STOP stop,void *data)
{
	LIS_Comm comm;  
	LIS_INT	nsolver, precon_type, maxiter, maxiter_noimp;
	LIS_INT	err;
	LIS_REAL *rhistory;
	LIS_VECTOR xx;

	LIS_INT output;
	LIS_INT scale;
	LIS_INT conv_cond;
	LIS_INT precision,is_use_at,storage,block;
	LIS_INT i,n,shell_scale;
	double p_c_time, p_i_time,itime;
	LIS_REAL nrm2,tol,tol_w;
	LIS_VECTOR t;
	LIS_INT residual_err;
	LIS_VECTOR bb,shell_b;
	LIS_MATRIX AA,B,shell_A;
	LIS_MATRIX Ah;
	char buf[64];

	LIS_VECTOR r,z;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	nsolver     = solver->options[LIS_OPTIONS_SOLVER];
	precon_type = solver->options[LIS_OPTIONS_PRECON];
	maxiter     = solver->options[LIS_OPTIONS_MAXITER];
	output      = solver->options[LIS_OPTIONS_OUTPUT];
	scale       = solver->options[LIS_OPTIONS_SCALE];
	precision   = solver->options[LIS_OPTIONS_PRECISION];
	is_use_at   = solver->options[LIS_OPTIONS_USE_AT];
	storage     = solver->options[LIS_OPTIONS_STORAGE];
	block       = solver->options[LIS_OPTIONS_STORAGE_BLOCK];
	conv_cond   = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	tol         = solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
	tol_w       = solver->params[LIS_PARAMS_RESID_WEIGHT-LIS_OPTIONS_LEN];
	solver->precision = precision;

	shell_scale =
	    (A->matrix_type==LIS_MATRIX_USER ||
	     A->matrix_type==LIS_MATRIX_OPERATOR) &&
	    scale==LIS_SCALE_SYMM_DIAG;

	shell_A = NULL;
	shell_b = NULL;

	if( nsolver < 1 || nsolver > LIS_SOLVERS_LEN )
	{
		LIS_SETERR2(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_SOLVER is %D (Set between 1 to %D)\n",nsolver, LIS_SOLVERS_LEN);
		return LIS_ERR_ILL_ARG;
	}
	if( precon_type < 0 ||
	    precon_type == LIS_PRECON_TYPE_ADDS ||
	    precon_type >= precon_register_type )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Invalid LIS_OPTIONS_PRECON value %D\n",precon_type);
		return LIS_ERR_ILL_ARG;
	}
	err = lis_solver_check_user_matrix(A,solver,precon);
	if( err ) return err;
	if( maxiter<0 )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_MAXITER(=%D) is less than 0\n",maxiter);
		return LIS_ERR_ILL_ARG;
	}
	if (maxiter_noimp < 0)
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG, "Parameter LIS_OPTIONS_MAXITER_NO_IMP(=%D) is less than 0\n", maxiter_noimp);
		return LIS_ERR_ILL_ARG;
	}
	if( conv_cond>0 && lis_solver_execute_conv_cond[nsolver]==NULL )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Option conv_cond is not implemented for solver %s\n",lis_solvername[nsolver]);
		return LIS_ERR_ILL_ARG;
	}
	/* The projected residual of these solvers is a 2-norm in FP64. */
	if( (nsolver==LIS_SOLVER_GMRES || nsolver==LIS_SOLVER_FGMRES ||
	     nsolver==LIS_SOLVER_GCRODR || nsolver==LIS_SOLVER_FGCRODR) &&
	    (conv_cond==LIS_CONV_COND_NRM1_B ||
	     (conv_cond==LIS_CONV_COND_NRM2_B && precision!=LIS_PRECISION_DEFAULT)) )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Option conv_cond is not implemented for solver %s with this norm or precision\n",lis_solvername[nsolver]);
		return LIS_ERR_ILL_ARG;
	}
	#ifdef USE_MPI
	if( precon_type == LIS_PRECON_TYPE_SAAMG  && solver->A->nprocs < 2)
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Parameter A->nprocs (=%D) is less than 2 (Set more than 1 when using parallel version of SAAMG)\n",solver->A->nprocs);
		return LIS_ERR_ILL_ARG;
	}
	#endif
	#ifdef USE_QUAD_PRECISION
		/*
		 * The double-double arithmetic kernels operate on real hi/lo
		 * components.  A complex LIS_SCALAR is not a complex
		 * double-double value; running these kernels drops imaginary
		 * components and can silently produce incorrect results.
		 */
		#ifdef _COMPLEX
		if( precision==LIS_PRECISION_QUAD ||
		    precision==LIS_PRECISION_SWITCH )
		{
			LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			           "Complex quad/switch precision is not supported\n");
			solver->retcode = LIS_ERR_NOT_IMPLEMENTED;
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		#endif
		if( precision==LIS_PRECISION_QUAD && lis_solver_execute_quad[nsolver]==NULL )
		{
			LIS_SETERR1(LIS_ERR_NOT_IMPLEMENTED,"Quad precision solver %s is not implemented\n",lis_solvername[nsolver]);
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		else if( precision==LIS_PRECISION_SWITCH && lis_solver_execute_switch[nsolver]==NULL )
		{
			LIS_SETERR1(LIS_ERR_NOT_IMPLEMENTED,"Switch solver %s is not implemented\n",lis_solvername[nsolver]);
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		if( precision==LIS_PRECISION_SWITCH &&
			solver->options[LIS_OPTIONS_SWITCH_MAXITER]==-1 )
		{
			solver->options[LIS_OPTIONS_SWITCH_MAXITER] = maxiter;
		}
	#else		
		if( precision==LIS_PRECISION_QUAD )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"Quad precision is not enabled\n");
			return LIS_ERR_ILL_ARG;
		}
	#endif

	err = lis_solver_check_params[nsolver](solver);
	if( err )
	{
		solver->retcode = err;
		return err;
	}
	/* end parameter check */

   /*
    * A-dependent coarse data is rebuilt for every valid solve.
    *
    * Keep this feature-specific validation after the ordinary
    * solver/preconditioner/precision parameter checks so existing
    * error semantics remain unchanged.
    */
   lis_solver_near_nullspace_coarse_destroy(solver);


    /*
     * Exact right-nullspace deflation.
     *
     * The configured basis spans ker(A). For the orthogonal
     * projector
     *
     *     P = I - Q Q^H
     *
     * A*P = A whenever A*Q = 0. Solution-space corrections can
     * therefore be projected without changing their image under A.
     *
     * A right nullspace alone does not define a compatible
     * projection of b or the residual for a general nonsymmetric
     * operator. Neither is projected here.
     *
     * This integration supports unscaled default-precision
     * GMRES, FGMRES, GCRO-DR and FGCRO-DR.
     */
    /*
     * The typed preflight and solve kernel share ONE source for the
     * solver/precision/scaling compatibility rules.  Preserve the
     * existing error precedence and physical-basis validation here.
     */
    {
        LIS_INT null_issues=0;
        err=lis_solver_check_nullspace_configuration(solver,&null_issues);
        if(err)
        {
            solver->retcode=err;
            return err;
        }
        if(null_issues & LIS_NULLSPACE_CONFIG_EXACT_SOLVER)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "exact nullspace deflation currently requires GMRES, FGMRES, GCRO-DR or FGCRO-DR\n");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(null_issues & LIS_NULLSPACE_CONFIG_EXACT_SCALE)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "exact nullspace deflation currently requires -scale none\n");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(null_issues & LIS_NULLSPACE_CONFIG_EXACT_PRECISION)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "exact nullspace deflation currently requires default precision\n");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(null_issues & LIS_NULLSPACE_CONFIG_NEAR_COMBINATION)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "near-nullspace correction requires FGMRES, FGCRO-DR or MFAMG; balanced mode requires CG/FGMRES with unscaled Jacobi and a basis\n");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(null_issues & LIS_NULLSPACE_CONFIG_NEAR_PRECISION)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "near-nullspace two-level correction currently requires double precision\n");
            solver->retcode=LIS_ERR_NOT_IMPLEMENTED;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
    }

    if(solver->nullspace_dim>0)
    {
        if(solver->nullspace==NULL ||
           solver->nullspace[0]==NULL ||
           !lis_solver_vector_compatible(solver->nullspace[0],x))
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "exact nullspace basis is incompatible with the solution vector\n");
            solver->retcode=LIS_ERR_ILL_ARG;
            return LIS_ERR_ILL_ARG;
        }
    }

	solver->A        = A;
	solver->b        = b;

	/* create initial vector */
	#ifndef USE_QUAD_PRECISION
		err = lis_vector_duplicate(A,&xx);
	#else
		if( precision==LIS_PRECISION_DOUBLE )
		{
			err = lis_vector_duplicate(A,&xx);
		}
		else
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,A,&xx);
		}
	#endif
	if( err )
	{
		solver->retcode = err;
		return err;
	}
	if( solver->options[LIS_OPTIONS_INITGUESS_ZEROS] )
	{
	  if( output ) lis_printf(comm,"initial vector x      : all components set to 0\n");
		#ifndef USE_QUAD_PRECISION
	                lis_vector_set_all(0.0,xx);
		#else
			if( precision==LIS_PRECISION_DOUBLE )
			{
				lis_vector_set_all(0.0,xx);
			}
			else
			{
				lis_vector_set_allex_nm(0.0,xx);
			}
		#endif
	}
	else
	{
	  if( output ) lis_printf(comm,"initial vector x      : user defined\n"); 
		#ifndef USE_QUAD_PRECISION
			lis_vector_copy(x,xx);
		#else
			if( precision==LIS_PRECISION_DOUBLE )
			{
				lis_vector_copy(x,xx);
			}
			else
			{
				lis_vector_copyex_nm(x,xx);
			}
		#endif
	}

	/* discard residual history from the previous solve */
	if( solver->rhistory )
	{
		lis_free(solver->rhistory);
		solver->rhistory = NULL;
	}


	n       = A->n;
	t       = NULL;
	Ah      = NULL;


	p_c_time = lis_wtime();

	if( shell_scale )
	{
	        /*
	         * solver->d may survive repeated solves, but the
	         * scaling values are recomputed from the current A.
	         */
	        if( solver->d==NULL ||
	            !lis_solver_work_vector_compatible(
	                solver->d,A,LIS_PRECISION_DEFAULT) )
	        {
	                if( solver->d!=NULL )
	                {
	                        lis_vector_destroy(solver->d);
	                        solver->d = NULL;
	                }

	                err = lis_vector_duplicate(A,&solver->d);
	                if( err )
	                {
	                        lis_vector_destroy(xx);
	                        solver->retcode = err;
	                        return err;
	                }
	        }

	        err = lis_matrix_get_diagonal(A,solver->d);
	        if( err )
	        {
	                lis_vector_destroy(xx);
	                solver->retcode = err;
	                return err;
	        }

		/*
		 * Use the same symmetric-diagonal validation and
		 * scaling semantics as explicitly stored matrices.
		 */
		err = lis_matrix_prepare_symm_diag_scaling(solver->d);
		if( err )
		{
			lis_vector_destroy(xx);
			solver->retcode = err;
			return err;
		}

	        err = lis_vector_duplicate(A,&shell_b);
	        if( err )
	        {
	                lis_vector_destroy(xx);
	                solver->retcode = err;
	                return err;
	        }

	        /*
	         * shell_b = D*b
	         */
	        #ifdef _OPENMP
	        #pragma omp parallel for
	        #endif
	        for(i=0;i<n;i++)
	        {
	                shell_b->value[i] =
	                    solver->d->value[i] *
	                    b->value[i];
	        }

	        /*
	         * shell_A is a non-owning operator:
	         *
	         *     shell_A = D*A*D
	         */
	        err = lis_matrix_create_scaled_operator(
	                A,solver->d,&shell_A);
	        if( err )
	        {
	                lis_vector_destroy(shell_b);
	                shell_b = NULL;

	                lis_vector_destroy(xx);
	                solver->retcode = err;
	                return err;
	        }
	        /*
	         * The public initial guess is the physical x.
	         * Krylov solves for y with x = D*y, therefore
	         *
	         *     y0 = D^-1*x0.
	         */
	        if( !solver->options[LIS_OPTIONS_INITGUESS_ZEROS] )
	        {
	                #ifdef _OPENMP
	                #pragma omp parallel for
	                #endif
	                for(i=0;i<n;i++)
	                {
	                        xx->value[i] =
	                            xx->value[i] /
	                            solver->d->value[i];
	                }
	        }
	}
	else if( precon_type==LIS_PRECON_TYPE_IS )
	{
		if( solver->d==NULL )
		{
			err = lis_vector_duplicate(A,&solver->d);
			if( err )
			{
				return err;
			}
		}
		if( !A->is_scaled )
		{
			lis_matrix_scale(A,b,solver->d,LIS_SCALE_JACOBI);
		}
		else if( !b->is_scaled )
		{
			#ifdef _OPENMP
			#pragma omp parallel for
			#endif
			for(i=0;i<n;i++)
			{
				b->value[i] = b->value[i]*solver->d->value[i];
			}
		}
		if( nsolver >= LIS_SOLVER_JACOBI && nsolver <= LIS_SOLVER_SOR )
		{
			solver->options[LIS_OPTIONS_ISLEVEL] = 0;
		}
	}
	else if( nsolver >= LIS_SOLVER_JACOBI && nsolver <= LIS_SOLVER_SOR && precon_type!=LIS_PRECON_TYPE_NONE )
	{
		if( solver->d==NULL )
		{
			err = lis_vector_duplicate(A,&solver->d);
			if( err )
			{
				return err;
			}
		}
		if( !A->is_scaled )
		{
			lis_matrix_scale(A,b,solver->d,LIS_SCALE_JACOBI);
		}
	}
	else if( scale )
	{
		if( storage==LIS_MATRIX_BSR && scale==LIS_SCALE_JACOBI )
		{
			if( A->matrix_type!=LIS_MATRIX_BSR )
			{
				err = lis_matrix_duplicate(A,&B);
				if( err ) return err;
				err = lis_matrix_set_blocksize(B,block,block,NULL,NULL);
				if( err )
				{
					lis_matrix_destroy(B);
					return err;
				}
				err = lis_matrix_set_type(B,storage);
				if( err )
				{
					lis_matrix_destroy(B);
					return err;
				}
				err = lis_matrix_convert(A,B);
				if( err )
				{
					lis_matrix_destroy(B);
					return err;
				}
				lis_matrix_storage_destroy(A);
				lis_matrix_DLU_destroy(A);
				lis_matrix_diag_destroy(A->WD);
				if( A->l2g_map ) lis_free( A->l2g_map );
				if( A->commtable ) lis_commtable_destroy( A->commtable );
				if( A->ranges ) lis_free( A->ranges );
				err = lis_matrix_copy_struct(B,A);
				if( err ) return err;
				lis_free(B);
			}
			err = lis_matrix_split(A);
			if( err ) return err;
			err = lis_matrix_diag_duplicate(A->D,&solver->WD);
			if( err ) return err;
			lis_matrix_diag_copy(A->D,solver->WD);
			lis_matrix_diag_inverse(solver->WD);
			lis_matrix_bscale_bsr(A,solver->WD);
			lis_vector_duplicate(A,&t);
			lis_matrix_diag_matvec(solver->WD,b,t);
			lis_vector_copy(t,b);
			lis_vector_destroy(t);
			t = NULL;
		}
		else
		{
			if( solver->d==NULL )
			{
				err = lis_vector_duplicate(A,&solver->d);
				if( err )
				{
					return err;
				}
			}
			if( scale==LIS_SCALE_JACOBI && nsolver==LIS_SOLVER_CG )
			{
				scale = LIS_SCALE_SYMM_DIAG;
			}
			if( !A->is_scaled )
			{
				err = lis_matrix_scale(A,b,solver->d,scale);
				if( err )
				{
					lis_vector_destroy(xx);
					solver->retcode = err;
					return err;
				}
			}
			else if( !b->is_scaled )
			{
				#ifdef _OPENMP
				#pragma omp parallel for
				#endif
				for(i=0;i<n;i++)
				{
					b->value[i] = b->value[i]*solver->d->value[i];
				}
			}
		}
	}

/*	precon_type = precon->precon_type;*/
	if( shell_scale )
	{
		AA = shell_A;
		bb = shell_b;
	}
	else if( precon_type==LIS_PRECON_TYPE_IS )
	{
		if( nsolver < LIS_SOLVER_JACOBI || nsolver > LIS_SOLVER_SOR )
		{
			AA = solver->A;
			bb = solver->b;
		}
		else
		{
			AA = precon->A;
			bb = precon->Pb;
		}
	}
	else
	{
		AA = A;
		bb = b;
	}

	p_c_time = lis_wtime() - p_c_time;
	itime = lis_wtime();

	/* convert matrix */
	solver->A  = AA;
	solver->b  = bb;
	if( AA->matrix_type!=LIS_MATRIX_USER &&
	    AA->matrix_type!=LIS_MATRIX_OPERATOR )
	{
		err = lis_matrix_convert_self(solver);
		if( err )
		{
			lis_vector_destroy(xx);
			lis_solver_work_destroy(solver);

			if( shell_scale )
			{
			        solver->A = A;
			        solver->b = b;

			        lis_matrix_destroy(shell_A);
			        shell_A = NULL;

			        lis_vector_destroy(shell_b);
			        shell_b = NULL;
			}

			solver->retcode = err;
			return err;
		}
	}
	/*
	 * Build the generic two-level coarse correction only when the
	 * selected preconditioner does not already own the near-nullspace
	 * hierarchy.
	 *
	 * MFAMG consumes the near-nullspace directly.  The same rule applies
	 * when MFAMG is nested one level below Hybrid; stacking the generic
	 * outer correction on top of the inner MFAMG hierarchy would apply
	 * the same coarse context twice.
	 */
	if( solver->near_nullspace_dim>0 &&
	    precon_type!=LIS_PRECON_TYPE_MFAMG &&
	    precon_type!=LIS_PRECON_TYPE_MFAMG_ILUTP &&
	    !(precon_type==LIS_PRECON_TYPE_KKT && solver->kkt_triangular==3) &&
	    !(precon_type==LIS_PRECON_TYPE_HYBRID &&
	      solver->options[LIS_OPTIONS_PPRECON]==
	          LIS_PRECON_TYPE_MFAMG) )
	{
            /* Balanced setup validates the actual Jacobi factor. The
             * solve kernel does not publish precon until later. */
            LIS_PRECON saved_precon=solver->precon;
            if(solver->near_nullspace_balanced)solver->precon=precon;
	        err =
	                lis_solver_near_nullspace_coarse_setup(
	                        solver,
	                        solver->A,
	                        scale);
            solver->precon=saved_precon;

	        if( err )
	        {
	                lis_vector_destroy(xx);
	                lis_solver_work_destroy(solver);

	                if( shell_scale )
	                {
	                        solver->A = A;
	                        solver->b = b;
	                        lis_matrix_destroy(shell_A);
	                        shell_A = NULL;
	                        lis_vector_destroy(shell_b);
	                        shell_b = NULL;
	                }

	                solver->retcode = err;
	                return err;
	        }
	}

	block = solver->A->bnr;

	if( A->my_rank==0 )
	{
#ifdef _LONG__DOUBLE
	  if( output ) printf("precision             : long double\n");
#else
 	  if( output ) printf("precision             : %s\n", lis_precisionname[precision]); 
#endif
	  if( output ) printf("linear solver         : %s\n", lis_solvername[nsolver]); 
		switch( precon_type )
		{
		case LIS_PRECON_TYPE_ILU:
			i = solver->options[LIS_OPTIONS_FILL];
			if( A->matrix_type==LIS_MATRIX_BSR || A->matrix_type==LIS_MATRIX_VBR )
			{
#ifdef _LONG__LONG
			  if( output ) sprintf(buf,"Block %s(%lld)",lis_preconname[precon_type],i); 
#else
			  if( output ) sprintf(buf,"Block %s(%d)",lis_preconname[precon_type],i); 
#endif
			}
			else
			{
#ifdef _LONG__LONG
			  if( output ) sprintf(buf,"%s(%lld)",lis_preconname[precon_type],i); 
#else
			  if( output ) sprintf(buf,"%s(%d)",lis_preconname[precon_type],i); 
#endif
			}
			break;		default:
		  if( output )
		  {
			if( precon_type>=LIS_PRECON_TYPE_USERDEF )
			  sprintf(buf,"%s",precon_register_top[precon_type-LIS_PRECON_TYPE_USERDEF].name);
			else
			  sprintf(buf,"%s",lis_preconname[precon_type]);
		  }
			break;
		}
		if( solver->options[LIS_OPTIONS_ADDS] && precon_type )
		{
 		  if( output ) printf("preconditioner        : %s + Additive Schwarz\n", buf);
		}
		else
		{
		  if( output ) printf("preconditioner        : %s\n", buf); 
		}
	}
	switch(conv_cond)
	{
	case LIS_CONV_COND_NRM2_R:
	  if( output ) lis_printf(comm,"convergence condition : ||b-Ax||_2 <= %6.1e * ||b-Ax_0||_2\n", (double)tol); 		  
		break;		
	case LIS_CONV_COND_NRM2_B:
		lis_vector_nrm2(b,&nrm2);
		nrm2 = nrm2*tol;
		if( output ) lis_printf(comm,"convergence condition : ||b-Ax||_2 <= %6.1e*||b||_2 = %6.1e\n", (double)tol,(double)nrm2);
		break;
	case LIS_CONV_COND_NRM1_B:
		lis_vector_nrm1(b,&nrm2);
		nrm2 = nrm2*tol_w + tol;
		if( output ) lis_printf(comm,"convergence condition : ||b-Ax||_1 <= %6.1e*||b||_1 + %6.1e = %6.1e\n", (double)tol_w,(double)tol,(double)nrm2);
		break;
	}
	if( AA->matrix_type==LIS_MATRIX_BSR || AA->matrix_type==LIS_MATRIX_BSC )
	  {
	    if( output ) lis_printf(comm,"matrix storage format : %s(%D x %D)\n", lis_storagename[AA->matrix_type-1],block,block); 
	  }	else if( AA->matrix_type==LIS_MATRIX_USER )
	  {
	    if( output ) lis_printf(comm,"matrix storage format : user/shell\n");
	  }
	  else if( AA->matrix_type==LIS_MATRIX_OPERATOR )
	  {
	    if( output ) lis_printf(comm,"matrix storage format : operator/shell\n");
	  }
	else
	  {
	    if( output ) lis_printf(comm,"matrix storage format : %s\n", lis_storagename[AA->matrix_type-1]);
	  }

	/* create or reuse work vectors */
	if( solver->work!=NULL )
	{
	    if( lis_solver_work_compatible(solver) )
	    {
	        err = lis_solver_work_reset(solver);
	        if( err )
	        {
	            lis_vector_destroy(xx);

	            if( shell_scale )
	            {
	                    solver->A = A;
	                    solver->b = b;

	                    lis_matrix_destroy(shell_A);
	                    shell_A = NULL;

	                    lis_vector_destroy(shell_b);
	                    shell_b = NULL;
	            }
	            solver->retcode = err;
	            return err;
	        }
	    }
	    else
	    {
	        lis_solver_work_destroy(solver);
	    }
	}

	if( solver->work==NULL )
	{
	    err = lis_solver_malloc_work[nsolver](solver);
	    if( err )
	    {
	        lis_vector_destroy(xx);

	        if( shell_scale )
	        {
	                solver->A = A;
	                solver->b = b;

	                lis_matrix_destroy(shell_A);
	                shell_A = NULL;

	                lis_vector_destroy(shell_b);
	                shell_b = NULL;
	        }
	        solver->retcode = err;
	        return err;
	    }
	}
	if( nsolver==LIS_SOLVER_BICG && is_use_at )
	{
	  if( output ) lis_printf(comm,"Use Ah\n"); 
	  lis_matrix_duplicate(AA,&Ah);
	  lis_matrix_set_type(Ah,LIS_USE_AT_TYPE[AA->matrix_type]);
	  lis_matrix_convert(AA,Ah);
	  solver->Ah = Ah;
	}

	/* create residual history after solver setup succeeds */
	rhistory = (LIS_REAL *)lis_malloc((maxiter+2)*sizeof(LIS_REAL),"lis_solve::rhistory");
	if( rhistory==NULL )
	{
		LIS_SETERR_MEM((maxiter+2)*sizeof(LIS_REAL));
		lis_solver_work_destroy(solver);
		lis_vector_destroy(xx);

		if( shell_scale )
		{
		        solver->A = A;
		        solver->b = b;

		        lis_matrix_destroy(shell_A);
		        shell_A = NULL;

		        lis_vector_destroy(shell_b);
		        shell_b = NULL;
		}
		solver->retcode = LIS_ERR_OUT_OF_MEMORY;
		return LIS_ERR_OUT_OF_MEMORY;
	}
	rhistory[0] = 1.0;

	solver->x        = xx;
	solver->xx       = x;
	solver->precon   = precon;
	solver->rhistory = rhistory;

	/* Do not call lis_solve_execute if solver->setup is true. 
	   See esolver/lis_esolver_cg.c, where only preconditioner is called.
	   solver->setup is initialized in lis_solver_init, 
	   and reset by lis_solve_setup.
	*/
	
	if (!solver->setup)
	  {
	    /* Do not carry a previous sequence's status into this solve. */
	    solver->retcode = LIS_SUCCESS;
#ifndef USE_QUAD_PRECISION
	    err = stop ? lis_fgmres_with_stop(solver,stop,data) : lis_solver_execute[nsolver](solver);
#else
	    if( precision==LIS_PRECISION_DOUBLE )
	      {
		err = stop ? lis_fgmres_with_stop(solver,stop,data) : lis_solver_execute[nsolver](solver);
	      }
	    else if( precision==LIS_PRECISION_QUAD )
	      {
		err = lis_solver_execute_quad[nsolver](solver);
	      }
	    else if( precision==LIS_PRECISION_SWITCH )
	      {
		err = lis_solver_execute_switch[nsolver](solver);
	      }
#endif
	    /* Some solvers map the initial-residual early-exit sentinel to
	     LIS_SUCCESS. Preserve any callback error recorded by the helper. */
	    if( err==LIS_SUCCESS && solver->retcode!=LIS_SUCCESS )
	      err = solver->retcode;
	    solver->retcode = err;
	  }

	if( scale==LIS_SCALE_SYMM_DIAG && precon_type!=LIS_PRECON_TYPE_IS)
	{
		#ifdef _OPENMP
		#pragma omp parallel for
		#endif
		for(i=0;i<n;i++)
		{
			x->value[i] = xx->value[i]*solver->d->value[i];
		}
	}
	else
	{
		#ifndef USE_QUAD_PRECISION
			lis_vector_copy(xx,x);
		#else
			if( precision==LIS_PRECISION_DOUBLE )
			{
				lis_vector_copy(xx,x);
			}
			else
			{
				lis_vector_copyex_mn(xx,x);
			}
		#endif
	}
	itime = lis_wtime() - itime - solver->ptime;
	p_i_time = solver->ptime;
	solver->ptime = p_c_time + p_i_time;
	solver->p_c_time = p_c_time;
	solver->p_i_time = p_i_time;
	solver->time  = solver->ptime + itime;
	solver->itime = itime;
	/* Certify ordinary native numerical nonconvergence too. Callback
	 * codes can overlap MAXITER/BREAKDOWN, so keep the conservative
	 * no-reentry rule for shell operands and application preconditioners. */
	t = NULL;
	xx->precision = LIS_PRECISION_DEFAULT;
	if( err!=LIS_SUCCESS &&
	    ((err!=LIS_MAXITER && err!=LIS_BREAKDOWN) ||
	     A->matrix_type==LIS_MATRIX_USER ||
	     A->matrix_type==LIS_MATRIX_OPERATOR ||
	     precon_type>=LIS_PRECON_TYPE_USERDEF ||
	     precon_type==LIS_PRECON_TYPE_HYBRID) )
	    goto residual_done;
	residual_err = lis_vector_duplicate(A,&t);
	if( residual_err==LIS_SUCCESS )
	{
		residual_err = shell_scale
		    ? lis_matvec(A,x,t)
		    : lis_matvec(A,xx,t);
	}
	if( residual_err==LIS_SUCCESS )
		residual_err = lis_vector_xpay(b,-1.0,t);
	if( residual_err==LIS_SUCCESS && !shell_scale &&
	    scale==LIS_SCALE_SYMM_DIAG &&
	    precon_type!=LIS_PRECON_TYPE_IS )
	{
		#ifdef _OPENMP
		#pragma omp parallel for
		#endif
		for(i=0;i<n;i++)
		{
			t->value[i] = t->value[i]/solver->d->value[i];
		}
	}

    /*
     * Exact right-nullspace deflation: select the orthogonal
     * representative before true-residual certification.
     * Since A*Q=0, this leaves A*x unchanged.
     */
    if(
        err==LIS_SUCCESS
        &&
        residual_err==LIS_SUCCESS
        &&
        solver->nullspace_dim>0)
    {
        err =
            lis_solver_project_nullspace(
                solver,
                x);

        if(err)
        {
            solver->retcode = err;
        }
    }

	/* A callback or allocation failure is never certified as convergence. */
	if( residual_err==LIS_SUCCESS )
	{
		residual_err = lis_solver_get_residual[conv_cond](t,solver,&nrm2);
	}
	if( residual_err!=LIS_SUCCESS )
	{
		if( err==LIS_SUCCESS ) err=residual_err;
		solver->retcode = err;
		solver->resid = NAN;
		if(nsolver==LIS_SOLVER_GCRODR) lis_gcrodr_clear_recycle(solver);
		if(nsolver==LIS_SOLVER_FGCRODR) lis_fgcrodr_clear_recycle(solver);
	}

	if( !solver->setup && residual_err==LIS_SUCCESS )
	{
		solver->resid = nrm2;

		/* Preserve native nonconvergence status, even if the residual
		 * happens to satisfy tolerance. Only reject claimed success. */
		if( err==LIS_SUCCESS &&
		    (nrm2!=nrm2 || lis_solver_real_abs(nrm2)>LIS_SCALAR_MAX || nrm2>solver->tol) )
		{
			err = LIS_BREAKDOWN;
			solver->retcode = LIS_BREAKDOWN;
		}
	}

residual_done:
	/* Discard an uncertified recycle relation on a hard failure, but
	 * preserve reuse after ordinary nonconvergence. */
	if( err!=LIS_SUCCESS && err!=LIS_MAXITER && err!=LIS_BREAKDOWN )
	{
		if(nsolver==LIS_SOLVER_GCRODR) lis_gcrodr_clear_recycle(solver);
		if(nsolver==LIS_SOLVER_FGCRODR) lis_fgcrodr_clear_recycle(solver);
	}

	if( err )
	  {
	    if( output )
	    {
	      /* USER callbacks may return LIS_FAILS (-1) or an application
	       * error outside the built-in returncode table. Never index it
	       * with an unchecked callback result. */
	      const char *status_name =
	          (err>=LIS_SUCCESS &&
	           err<(LIS_INT)(sizeof(lis_returncode)/sizeof(lis_returncode[0])))
	          ? lis_returncode[err] : "LIS_CALLBACK_ERROR";
	      lis_printf(comm,"linear solver status  : %s(code=%D)\n\n",
	                 status_name,err);
	    }
	  }
	else
	  {
	    if( output ) lis_printf(comm,"linear solver status  : normal end\n\n"); 
	  }

	if( precision==LIS_PRECISION_DOUBLE )
	{
		solver->iter2 = solver->iter;
	}
	else if( precision==LIS_PRECISION_QUAD )
	{
		solver->iter2 = 0;
	}


	lis_vector_destroy(t);

	if( shell_scale )
	{
	        solver->A = A;
	        solver->b = b;

	        lis_matrix_destroy(shell_A);
	        shell_A = NULL;

	        lis_vector_destroy(shell_b);
	        shell_b = NULL;
	}

	/* lis_vector_destroy(d); */
	lis_vector_destroy(xx);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/* Keep resource lifetime outside the implementation, which has multiple
 * early returns. The public solver and callback ABI stays unchanged.
 */
#if defined(LIS_ENABLE_OPENCL) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern void *lis_opencl_solve_begin(void);
extern void lis_opencl_solve_end(void *token);
#define LIS_OPENCL_SOLVE_SCOPE
#endif

static LIS_INT lis_solve_kernel_scoped(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_SOLVER solver,LIS_PRECON precon,LIS_FGMRES_STOP stop,void *data)
{
#ifdef LIS_OPENCL_SOLVE_SCOPE
    void *token = lis_opencl_solve_begin();
    LIS_INT err = lis_solve_kernel_impl(A,b,x,solver,precon,stop,data);
    lis_opencl_solve_end(token);
    return err;
#else
    return lis_solve_kernel_impl(A,b,x,solver,precon,stop,data);
#endif
}

LIS_INT lis_solve_kernel(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,LIS_SOLVER solver,LIS_PRECON precon)
{
    return lis_solve_kernel_scoped(A,b,x,solver,precon,NULL,NULL);
}

/* Internal FGMRES execution hook. Each call owns its callback; callers
 * are responsible for application-specific policy checks and, under MPI,
 * for returning the same stop decision on every participating rank. */
LIS_INT lis_solve_kernel_fgmres_stop(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_SOLVER solver,LIS_PRECON precon,LIS_FGMRES_STOP stop,void *data)
{
    if(!A || !b || !x || !solver || !precon || !stop || solver->setup ||
       solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE)
        return LIS_ERR_ILL_ARG;
    return lis_solve_kernel_scoped(A,b,x,solver,precon,stop,data);
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_initial_residual"
LIS_INT lis_solver_get_initial_residual(LIS_SOLVER solver, LIS_PRECON M, LIS_VECTOR t, LIS_VECTOR r, LIS_REAL *bnrm2)
{
	LIS_Comm comm;  
	LIS_INT	output,conv,err;
	#ifdef USE_QUAD_PRECISION
	LIS_INT	i;
	#endif
	LIS_MATRIX A;
	LIS_VECTOR x,xx,b,p;
	LIS_REAL nrm2;
	LIS_REAL tol,tol_w,tol_switch;
	
	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A  = solver->A;
	b  = solver->b;
	x  = solver->x;
	xx = solver->x;
	output     = solver->options[LIS_OPTIONS_OUTPUT];
	conv       = solver->options[LIS_OPTIONS_CONV_COND];
	tol        = solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
	tol_w      = solver->params[LIS_PARAMS_RESID_WEIGHT-LIS_OPTIONS_LEN];
	tol_switch = solver->params[LIS_PARAMS_SWITCH_RESID-LIS_OPTIONS_LEN];


	/* initial residual */
	if( M==NULL )
	{
		p = r;
	}
	else
	{
		p = t;
	}

	if( !solver->options[LIS_OPTIONS_INITGUESS_ZEROS] )
	{
		#ifndef USE_QUAD_PRECISION
			err = lis_matvec(A,x,p);     /* p = Ax    */
			if( err )
			{
				solver->retcode = err;
				solver->iter = 0;
				LIS_DEBUG_FUNC_OUT;
				return LIS_FAILS;
			}
			lis_vector_xpay(b,-1,p);     /* p = b - p */
		#else
			if( solver->precision==LIS_PRECISION_DOUBLE )
			{
				err = lis_matvec(A,x,p);     /* p = Ax    */
			if( err )
			{
				solver->retcode = err;
				solver->iter = 0;
				LIS_DEBUG_FUNC_OUT;
				return LIS_FAILS;
			}
				lis_vector_xpay(b,-1,p);     /* p = b - p */
			}
			else
			{
				err = lis_matvec(A,xx,p);    /* p = Ax    */
				if( err )
				{
					solver->retcode = err;
					solver->iter = 0;
					LIS_DEBUG_FUNC_OUT;
					return LIS_FAILS;
				}
				lis_vector_xpay(b,-1,p);     /* p = b - p */
				
				#ifdef _OPENMP
				#pragma omp parallel for private(i)
				#endif
				for(i=0;i<A->n;i++)
				{
					p->value_lo[i] = 0.0;
				}
				
			}
		#endif
	}
	else
	{
		#ifndef USE_QUAD_PRECISION
			lis_vector_copy(b,p);
		#else
			if( solver->precision==LIS_PRECISION_DOUBLE )
			{
				lis_vector_copy(b,p);
			}
			else
			{
				lis_vector_copyex_nm(b,p);
			}
		#endif
	}

	switch(conv)
	{
	case LIS_CONV_COND_NRM2_R:
		lis_vector_nrm2(p,&nrm2);
		*bnrm2 = nrm2;
		solver->tol = tol;
		solver->tol_switch = tol_switch;
		break;
	case LIS_CONV_COND_NRM2_B:
		lis_vector_nrm2(p,&nrm2);
		lis_vector_nrm2(b,bnrm2);
		solver->tol = tol;
		solver->tol_switch = tol_switch;
		break;
	case LIS_CONV_COND_NRM1_B:
		lis_vector_nrm1(p,&nrm2);
		lis_vector_nrm1(b,bnrm2);
		solver->tol = *bnrm2*tol_w + tol;
		solver->tol_switch = *bnrm2*tol_w + tol_switch;
		break;
	}
	if( *bnrm2 == 0.0 )
	{
		*bnrm2 = 1.0;
	}
	else
	{
		*bnrm2 = 1.0 / *bnrm2;
	}
	solver->bnrm = *bnrm2;
	nrm2 = nrm2 * *bnrm2;

	if( output && (r->precision==LIS_PRECISION_QUAD && solver->precision!=LIS_PRECISION_SWITCH) )
	{
	  if( output & LIS_PRINT_MEM ) solver->rhistory[0] = nrm2;
	  if( output & LIS_PRINT_OUT ) lis_printf(comm,"iteration: %5d  relative residual = %e\n", 0, (double)nrm2); 
	}
	lis_solver_monitor_residual(
		solver,
		0,
		nrm2,
		fabs(solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]),
		LIS_SOLVER_RESIDUAL_TRUE);

	if(
		nrm2 <= fabs(solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN])
		&&
		(
			nrm2==0.0
			||
			lis_solver_test_convergence(
				solver,
				0,
				nrm2,
				fabs(solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]),
				LIS_SOLVER_RESIDUAL_TRUE,
				LIS_TRUE)
		)
	)
	{
		solver->retcode = LIS_SUCCESS;
		solver->iter    = 1;
		solver->resid   = nrm2;
		LIS_DEBUG_FUNC_OUT;
		return LIS_FAILS;
	}

	if( M!=NULL )
	{
		/* r = M^-1 * p */
		err = lis_psolve(solver, p, r);
		if( err )
		{
			solver->retcode = err;
			solver->iter = 0;
			LIS_DEBUG_FUNC_OUT;
			return LIS_FAILS;
		}
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_optionC"
LIS_INT lis_solver_set_optionC(LIS_SOLVER solver)
{
	LIS_INT err;    
	LIS_ARGS p;

	LIS_DEBUG_FUNC_IN;

	p = cmd_args->next;
	while( p!=cmd_args )
	{
		err = lis_solver_set_option2(p->arg1,p->arg2,solver);
		if( err )
		  {
		    lis_solver_work_destroy(solver);
		    solver->retcode = err;
		    LIS_DEBUG_FUNC_OUT;		    
		    return err;
		  }
		p = p->next;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/* These options live outside the fixed public option/parameter arrays. */
enum {
    LIS_MEM_BUDGET=0, LIS_MEM_CONSISTENT, LIS_MEM_FAST, LIS_MEM_THREADS,
    LIS_MEM_DIRECT, LIS_MEM_ARENA, LIS_MEM_DROP_L, LIS_MEM_DROP_U,
    LIS_MEM_STORE_L, LIS_MEM_LAZY, LIS_MEM_OPENCL_CAP
};
static const char *const lis_memory_option_names[]={
    "-ilutp_budget","-ilutp_consistent_drop","-ilutp_fast","-ilutp_threads",
    "-ilutp_direct_csr","-ilutp_arena_target","-ilutp_drop_l",
    "-ilutp_drop_u","-ilutp_store_l","-krylov_lazy","-opencl_krylov_lazy_max_bytes"
};
static int lis_memory_token_equal(const char *s,size_t len,const char *lower)
{
    size_t j;
    if(strlen(lower)!=len)return 0;
    for(j=0;j<len;j++)
        if(tolower((unsigned char)s[j])!=lower[j])return 0;
    return 1;
}
static int lis_memory_option_id(const char *s,size_t len)
{
    size_t i;
    for(i=0;i<sizeof(lis_memory_option_names)/sizeof(*lis_memory_option_names);i++)
        if(lis_memory_token_equal(s,len,lis_memory_option_names[i]))return (int)i;
    return -1;
}
#undef __FUNC__
#define __FUNC__ "lis_memory_option_set"
static LIS_INT lis_memory_option_set(LIS_SOLVER solver,int id,const char *value)
{
    LIS_ILUTP_MEMORY_OPTIONS next=solver->ilutp_memory;
    char *end=NULL;
    unsigned long long parsed,min=0,max=UINT64_MAX;
    double d;
    if(id>=LIS_MEM_DROP_L && id<=LIS_MEM_STORE_L){
        if(!value)goto invalid;
        if(lis_memory_token_equal(value,strlen(value),"default"))d=-1.0;
        else {
            errno=0;
            d=strtod(value,&end);
            if(end==value||*end||errno==ERANGE||!isfinite(d)||d<0||d>1)goto invalid;
        }
        if(id==LIS_MEM_DROP_L)next.drop_l=d;
        else if(id==LIS_MEM_DROP_U)next.drop_u=d;
        else next.store_l=d;
    } else {
        if(id==LIS_MEM_THREADS){min=1;max=8;}
        else if(id==LIS_MEM_ARENA){min=4096;max=262144;}
        else if(id==LIS_MEM_FAST)max=7;
        else if(id!=LIS_MEM_BUDGET && id!=LIS_MEM_OPENCL_CAP)max=1;
        if(!value||value[0]<'0'||value[0]>'9')goto invalid;
        errno=0;
        parsed=strtoull(value,&end,10);
        if(end==value||*end||errno==ERANGE||parsed<min||parsed>max)goto invalid;
        switch(id){
        case LIS_MEM_BUDGET:next.budget=(uint64_t)parsed;break;
        case LIS_MEM_CONSISTENT:next.consistent_drop=(unsigned)parsed;break;
        case LIS_MEM_FAST:next.fast=(unsigned)parsed;break;
        case LIS_MEM_THREADS:next.threads=(unsigned)parsed;break;
        case LIS_MEM_DIRECT:next.direct_csr=(unsigned)parsed;break;
        case LIS_MEM_ARENA:next.arena_target=(unsigned)parsed;break;
        case LIS_MEM_LAZY:solver->krylov_lazy=(LIS_INT)parsed;return LIS_SUCCESS;
        case LIS_MEM_OPENCL_CAP:
            solver->opencl_krylov_lazy_max_bytes=(uint64_t)parsed;
            solver->opencl_krylov_lazy_cap_configured=1;
            return LIS_SUCCESS;
        default:goto invalid;
        }
    }
    next.configured=1;
    solver->ilutp_memory=next;
    return LIS_SUCCESS;
invalid:
    LIS_SETERR1(LIS_ERR_ILL_ARG,"invalid value for %s\n",lis_memory_option_names[id]);
    return LIS_ERR_ILL_ARG;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option"
LIS_INT lis_solver_set_option(char *text, LIS_SOLVER solver)
{
	LIS_INT err;  
	LIS_ARGS args,p;
	const char *token=text;
	static const char name[]="-omp_block_size";

	LIS_DEBUG_FUNC_IN;

	/* Initialization-only option: reject before parsing or mutating any
	 * solver options, including a trailing token without a value. Command
	 * line options already processed by lis_initialize use set_optionC. */
	while(token && *token)
	{
		size_t len,i;
		token+=strspn(token," \t\n\r");
		len=strcspn(token," \t\n\r");
		if(len==sizeof(name)-1)
		{
			for(i=0;i<len && tolower((unsigned char)token[i])==name[i];i++) {}
			if(i==len)
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"-omp_block_size must be passed to lis_initialize, not lis_solver_set_option");
				if(solver) solver->retcode=LIS_ERR_ILL_ARG;
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
		token+=len;
	}
    /* lis_text2args historically ignores a trailing key without a value.
     * Reject that specifically for the new memory options. This prescan
     * mirrors its whitespace delimiters (space/tab/LF/CR) and key/value
     * pairs; the actual parsing and case normalization stay in lis_text2args. */
    for(token=text;token && *token;){
        size_t len;
        const char *value;
        int id;
        token+=strspn(token," \t\n\r");
        len=strcspn(token," \t\n\r");
        if(!len)break;
        id=lis_memory_option_id(token,len);
        value=token+len;
        value+=strspn(value," \t\n\r");
        if(id>=0 && !*value){
            LIS_SETERR1(LIS_ERR_ILL_ARG,"missing value for %s\n",lis_memory_option_names[id]);
            if(solver)solver->retcode=LIS_ERR_ILL_ARG;
            LIS_DEBUG_FUNC_OUT;
            return LIS_ERR_ILL_ARG;
        }
        token=value+strcspn(value," \t\n\r");
    }
	err=lis_text2args(text,&args);
	if(err)
	{
		if(solver) solver->retcode=err;
		LIS_DEBUG_FUNC_OUT;
		return err;
	}
	p = args->next;
	while( p!=args )
	{
		err = lis_solver_set_option2(p->arg1,p->arg2,solver);
		if( err )
		  {
		    lis_args_free(args);
		    lis_solver_work_destroy(solver);
		    solver->retcode = err;
		    LIS_DEBUG_FUNC_OUT;		    
		    return err;
		  }
		p = p->next;
	}
	lis_args_free(args);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option2"
LIS_INT lis_solver_set_option2(char* arg1, char *arg2, LIS_SOLVER solver)
{
	LIS_INT err;
	LIS_INT i;	
	double double_value;

	LIS_DEBUG_FUNC_IN;

    {
        int memory_id=lis_memory_option_id(arg1,strlen(arg1));
        if(memory_id>=0){
            err=lis_memory_option_set(solver,memory_id,arg2);
            LIS_DEBUG_FUNC_OUT;
            return err;
        }
    }

	if( strcmp(arg1,"-mfamg_contact_aware")==0 )
	{
		LIS_INT enabled;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&enabled,&extra)!=1 ||
		   (enabled!=0 && enabled!=1))
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&enabled,&extra)!=1 ||
		   (enabled!=0 && enabled!=1))
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-mfamg_contact_aware must be 0 or 1\n");
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_contact_aware = enabled;
		return LIS_SUCCESS;
	}

	if(strcmp(arg1,"-mfamg_terminal_spai")==0)
	{
		if(arg2==NULL || (strcmp(arg2,"0")!=0 && strcmp(arg2,"1")!=0))
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"-mfamg_terminal_spai must be 0 or 1\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_terminal_spai = (arg2[0]=='1');
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-mfamg_fine_agg_factor")==0 )
	{
		LIS_INT factor;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&factor,&extra)!=1 ||
		   (factor!=0 && factor!=2 && factor!=3 && factor!=4))
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&factor,&extra)!=1 ||
		   (factor!=0 && factor!=2 && factor!=3 && factor!=4))
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-mfamg_fine_agg_factor accepts 0, 2, 3 or 4\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_fine_agg_factor = factor;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-mfamg_vcycle_smooth_steps")==0 )
	{
		LIS_INT steps;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&steps,&extra)!=1 ||
		   steps<1 || steps>3)
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&steps,&extra)!=1 ||
		   steps<1 || steps>3)
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-mfamg_vcycle_smooth_steps must be 1, 2 or 3\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_vcycle_smooth_steps = steps;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-mfamg_smoothed_aggregation")==0 )
	{
		LIS_INT degree;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&degree,&extra)!=1 ||
		   degree<0 || degree>4)
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&degree,&extra)!=1 ||
		   degree<0 || degree>4)
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-mfamg_smoothed_aggregation must be 0 (off) or a smoother degree 1 to 4\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_smoothed_aggregation = degree;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-mfamg_sa_refresh")==0 )
	{
		if(arg2==NULL || (strcmp(arg2,"0")!=0 && strcmp(arg2,"1")!=0 && strcmp(arg2,"2")!=0))
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"-mfamg_sa_refresh must be 0, 1 or 2\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_sa_refresh = arg2[0]-'0';
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	if( strcmp(arg1,"-mfamg_sa_fp32")==0 )
	{
		if(arg2==NULL || (strcmp(arg2,"-1")!=0 && strcmp(arg2,"0")!=0 && strcmp(arg2,"1")!=0))
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"-mfamg_sa_fp32 must be -1 (automatic), 0 or 1\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_sa_fp32 = atoi(arg2);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-projected_maxiter")==0 )
	{
		LIS_INT limit;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&limit,&extra)!=1 ||
		   limit<-1)
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&limit,&extra)!=1 ||
		   limit<-1)
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-projected_maxiter must be -1 (automatic), 0 (off) or an iteration limit\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->projected_maxiter = limit;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-sequence_residual_restarts")==0 )
	{
		LIS_INT count;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&count,&extra)!=1 || count<0)
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&count,&extra)!=1 || count<0)
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-sequence_residual_restarts must be 0 (off) or a number of restarts\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->sequence_residual_restarts = count;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	if( strcmp(arg1,"-sequence_backward_error")==0 )
	{
		double value;
		char extra;
		if(arg2==NULL || sscanf(arg2,"%lf %c",&value,&extra)!=1 || !(value>=0 && value<1))
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-sequence_backward_error must be 0 (off) or less than 1\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->sequence_backward_error = (LIS_REAL)value;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-mfamg_deep_sibling_merge")==0 )
	{
		LIS_INT enabled;
		char extra;
#ifdef _LONG__LONG
		if(arg2==NULL || sscanf(arg2,"%lld %c",&enabled,&extra)!=1 ||
		   (enabled!=0 && enabled!=1))
#else
		if(arg2==NULL || sscanf(arg2,"%d %c",&enabled,&extra)!=1 ||
		   (enabled!=0 && enabled!=1))
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"-mfamg_deep_sibling_merge must be 0 or 1\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->mfamg_deep_sibling_merge = enabled;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-mfamg_block_size")==0 )
	{
		LIS_INT value;
		char extra;

#ifdef _LONG__LONG
		if(
			arg2==NULL
			||
			sscanf(arg2,"%lld %c",&value,&extra)!=1
			||
			value<1
			||
			value>16)
#else
		if(
			arg2==NULL
			||
			sscanf(arg2,"%d %c",&value,&extra)!=1
			||
			value<1
			||
			value>16)
#endif
		{
			LIS_SETERR(
				LIS_ERR_ILL_ARG,
				"Parameter -mfamg_block_size must satisfy 1 <= value <= 16\n");

			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}

		solver->mfamg_block_size =
			value;

		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}


	/* A native complete-fill mode: no SuperLU symbols or dependency. */
	if(strcmp(arg1,"-ilutp_full")==0)
	{
		if(arg2 && (!strcmp(arg2,"0") || !strcmp(arg2,"1")))
		{
			solver->ilutp_full = (arg2[0]=='1');
			return LIS_SUCCESS;
		}
		LIS_SETERR(LIS_ERR_ILL_ARG,"-ilutp_full expects 0 or 1");
		return LIS_ERR_ILL_ARG;
	}
	if(strcmp(arg1,"-ilutp_symbolic")==0 || strcmp(arg1,"-ilutp_md")==0 ||
	   strcmp(arg1,"-ilutp_reuse")==0)
	{
		LIS_INT enabled, maxmode=1;
		if(!strcmp(arg1,"-ilutp_md")) maxmode=2;
		else if(!strcmp(arg1,"-ilutp_reuse")) maxmode=4;
		if(!arg2 || arg2[0]<'0' || arg2[0]>'0'+maxmode || arg2[1]!='\0')
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"symbolic ILUTP options expect 0 or 1 (md: 0-2, reuse: 0-4)");
			return LIS_ERR_ILL_ARG;
		}
		enabled=arg2[0]-'0';
		if(!strcmp(arg1,"-ilutp_symbolic")) solver->ilutp_symbolic=enabled;
		else if(!strcmp(arg1,"-ilutp_md")) solver->ilutp_md=enabled;
		else solver->ilutp_reuse=enabled;
		return LIS_SUCCESS;
	}
    if(strcmp(arg1,"-kkt_max_nnz")==0)
    {
        char *end=NULL;
        unsigned long long parsed,maxval =
            sizeof(LIS_INT)==4 ? INT32_MAX : INT64_MAX;
        if(!arg2 || arg2[0]<'0' || arg2[0]>'9')
            return LIS_ERR_ILL_ARG;
        errno=0;
        parsed=strtoull(arg2,&end,10);
        if(errno==ERANGE || end==arg2 || *end!='\0' || parsed>maxval)
            return LIS_ERR_ILL_ARG;
        solver->kkt_max_nnz=(LIS_INT)parsed;
        return LIS_SUCCESS;
    }
    if(strcmp(arg1,"-kkt_primal")==0)
    {
        char *end=NULL;
        unsigned long long parsed,maxval =
            sizeof(LIS_INT)==4 ? INT32_MAX : INT64_MAX;
        if(!arg2 || arg2[0]<'0' || arg2[0]>'9')
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,"-kkt_primal requires a positive integer");
            return LIS_ERR_ILL_ARG;
        }
        errno=0;
        parsed=strtoull(arg2,&end,10);
        if(errno==ERANGE || end==arg2 || *end!='\0' || !parsed || parsed>maxval)
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,"-kkt_primal is out of LIS_INT range");
            return LIS_ERR_ILL_ARG;
        }
        solver->kkt_primal=(LIS_INT)parsed;
        return LIS_SUCCESS;
    }
    if(strcmp(arg1,"-kkt_triangular")==0)
    {
        if(!arg2 || arg2[0]<'0' || arg2[0]>'3' || arg2[1])
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,"-kkt_triangular expects 0 to 3");
            return LIS_ERR_ILL_ARG;
        }
        solver->kkt_triangular=(LIS_INT)(arg2[0]-'0');
        return LIS_SUCCESS;
    }
	if(strcmp(arg1,"-ilutp_full_limit")==0)
	{
		char *end=NULL;
		unsigned long long parsed,maxval =
			sizeof(LIS_INT)==4 ? INT32_MAX : INT64_MAX;
		if(!arg2 || !arg2[0] || arg2[0]=='-')
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"-ilutp_full_limit expects a nonnegative integer");
			return LIS_ERR_ILL_ARG;
		}
		errno=0;
		parsed=strtoull(arg2,&end,10);
		if(errno==ERANGE || end==arg2 || *end!='\0' || parsed>maxval)
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"-ilutp_full_limit is out of LIS_INT range");
			return LIS_ERR_ILL_ARG;
		}
		solver->ilutp_full_limit=(LIS_INT)parsed;
		return LIS_SUCCESS;
	}

	/* Opt-in two-sided max-absolute-value scaling (rows, then columns). */
	if(strcmp(arg1,"-ilut_equil")==0)
	{
		if(arg2 && (!strcmp(arg2,"0") || !strcmp(arg2,"1")))
		{
			solver->ilut_equil = (arg2[0]=='1');
			return LIS_SUCCESS;
		}
		LIS_SETERR(LIS_ERR_ILL_ARG,"-ilut_equil expects 0 or 1\n");
		return LIS_ERR_ILL_ARG;
	}

	/* ILUTP is opt-in and is limited to serial real-double CSR. */
	if(strcmp(arg1,"-ilutp")==0)
	{
		if(arg2!=NULL && strcmp(arg2,"1")==0)
			solver->ilutp_enabled=LIS_ILUTP_FP64;
		else if(arg2!=NULL && strcmp(arg2,"2")==0)
			solver->ilutp_enabled=LIS_ILUTP_FP32;
		else if(arg2!=NULL && strcmp(arg2,"0")==0)
			solver->ilutp_enabled=LIS_ILUTP_OFF;
		else
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"-ilutp expects 0, 1 (FP64), or 2 (FP32 L/U)\n");
			return LIS_ERR_ILL_ARG;
		}
		return LIS_SUCCESS;
	}
	if(strcmp(arg1,"-ilutp_threshold")==0)
	{
		char *end=NULL;
		double t;
		if(arg2==NULL || arg2[0]=='\0')
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "-ilutp_threshold requires a value in [0,1]");
            return LIS_ERR_ILL_ARG;
        }
		t=strtod(arg2,&end);
		if(end==arg2 || *end!='\0' || !isfinite(t) ||
		   t<0.0 || t>1.0)
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
			   "-ilutp_threshold expects a number in [0,1]\n");
			return LIS_ERR_ILL_ARG;
		}
		solver->ilutp_threshold=(LIS_REAL)t;
		return LIS_SUCCESS;
	}

	/* Experimental per-solver setup policies. Zero disables either path. */
	if(strcmp(arg1,"-ilut_ras_view")==0 || strcmp(arg1,"-mfamg_galerkin_cache_mib")==0)
	{
		char *end;
		long value;
		int ras=strcmp(arg1,"-ilut_ras_view")==0;
		if(!arg2) return LIS_ERR_ILL_ARG;
		value=strtol(arg2,&end,10);
		if(end==arg2 || *end!='\0' || value<0 || value>(ras?1:1024))
			return LIS_ERR_ILL_ARG;
		if(ras) solver->ilut_ras_view=(LIS_INT)value;
		else solver->mfamg_galerkin_cache_mib=(LIS_INT)value;
		return LIS_SUCCESS;
	}

	/* Opt-in serial overlapping restricted additive Schwarz and Schur. */
	if(strcmp(arg1,"-ilut_ras_overlap")==0 ||
	   strcmp(arg1,"-ilut_ras_domains")==0 ||
	   strcmp(arg1,"-ilut_schur")==0)
	{
		long value=0;
		char *end=NULL;
		if(arg2) value=strtol(arg2,&end,10);
		if(!arg2 || end==arg2 || *end!='\0' ||
		   (strcmp(arg1,"-ilut_ras_overlap")==0 && (value<0 || value>2)) ||
		   (strcmp(arg1,"-ilut_ras_domains")==0 && (value<2 || value>4096)) ||
		   (strcmp(arg1,"-ilut_schur")==0 && (value<0 || value>1)))
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
			   "invalid ILUT RAS option (overlap 0..2, domains 2..4096; legacy max 16, schur 0/1)");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		if(strcmp(arg1,"-ilut_ras_overlap")==0) solver->ilut_ras_overlap=value;
		else if(strcmp(arg1,"-ilut_ras_domains")==0) solver->ilut_ras_domains=value;
		else solver->ilut_schur=value;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	/* ILUT setup policies are intentionally per-solver, not global. */
	if(strcmp(arg1,"-ilut_rcm")==0 ||
	   strcmp(arg1,"-ilut_row_scale")==0)
	{
		LIS_INT on;
		if(arg2!=NULL && (strcmp(arg2,"1")==0 ||
		   strcmp(arg2,"rcm")==0)) on=1;
		else if(arg2!=NULL && (strcmp(arg2,"0")==0 ||
		   strcmp(arg2,"none")==0)) on=0;
		else
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
			    "ILUT option expects 0/1 or none/rcm\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		if(strcmp(arg1,"-ilut_rcm")==0) solver->ilut_rcm=on;
		else solver->ilut_row_scale=on;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-precon_half")==0 )
	{
		LIS_INT value;
		char extra;

#ifdef _LONG__LONG
		if( arg2==NULL ||
			sscanf(arg2,"%lld %c",&value,&extra)!=1 )
#else
		if( arg2==NULL ||
			sscanf(arg2,"%d %c",&value,&extra)!=1 )
#endif
		{
			LIS_SETERR(
				LIS_ERR_ILL_ARG,
				"Parameter -precon_half must be 0, 1 or 2\n");

			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}

		err = lis_solver_set_precon_half(
			solver,
			value);

		LIS_DEBUG_FUNC_OUT;
		return err;
	}




	/*
	 * GCRO-DR solver-specific textual controls.
	 *
	 * -gcrodr_keep specifies the target number of recycle vectors.
	 * Quality-policy thresholds use explicit names to avoid ambiguity.
	 */
	if( strncmp(arg1,"-fgcrodr_",9)==0 )
	{
	        err = lis_fgcrodr_set_option(solver,arg1,arg2);
	        LIS_DEBUG_FUNC_OUT;
	        return err;
	}

	if( strcmp(arg1,"-gcrodr_keep")==0 )
	{
		LIS_INT value;
		char extra;
#ifdef _LONG__LONG
		if( arg2==NULL || sscanf(arg2,"%lld %c",&value,&extra)!=1 || value<0 )
#else
		if( arg2==NULL || sscanf(arg2,"%d %c",&value,&extra)!=1 || value<0 )
#endif
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"Parameter -gcrodr_keep must be a nonnegative integer\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		if( solver->recycle_target_dim!=value )
		{
			lis_gcrodr_clear_recycle(solver);
			solver->recycle_target_dim = value;
		}
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-gcrodr_keep_quality")==0 )
	{
		double value;
		char extra;
		if( arg2==NULL || sscanf(arg2,"%lg %c",&value,&extra)!=1 ||
			value!=value || value<0.0 || value>1.0 )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"Parameter -gcrodr_keep_quality must satisfy 0 <= value <= 1\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->recycle_keep_threshold = (LIS_REAL)value;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( strcmp(arg1,"-gcrodr_reject_quality")==0 )
	{
		double value;
		char extra;
		if( arg2==NULL || sscanf(arg2,"%lg %c",&value,&extra)!=1 ||
			value!=value || value<0.0 || value>1.0 )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
				"Parameter -gcrodr_reject_quality must satisfy 0 <= value <= 1\n");
			LIS_DEBUG_FUNC_OUT;
			return LIS_ERR_ILL_ARG;
		}
		solver->recycle_reject_threshold = (LIS_REAL)value;
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	/* Explicit ILUT spellings retain the established ILUC parameter IDs. */
	if(strcmp(arg1,"-ilut_drop")==0) arg1="-iluc_drop";
	else if(strcmp(arg1,"-ilut_rate")==0) arg1="-iluc_rate";

	err = 0;

	for(i=0;i<LIS_SOLVER_OPTION_LEN;i++)
	{
		if( strcmp(arg1, LIS_SOLVER_OPTNAME[i])==0 )
		{
			switch( LIS_SOLVER_OPTACT[i] )
			{
			case LIS_OPTIONS_FILE:
				break;
			case LIS_OPTIONS_HELP:
				break;
			case LIS_OPTIONS_VER:
				break;
			case LIS_OPTIONS_SOLVER:
				err = lis_solver_set_option_solver(arg2,solver);
				break;
			case LIS_OPTIONS_PRECON:
				err = lis_solver_set_option_precon(arg2,solver);
				break;
			case LIS_OPTIONS_SCALE:
				err = lis_solver_set_option_scale(arg2,solver);
				break;
			case LIS_OPTIONS_OUTPUT:
				err = lis_solver_set_option_print(arg2,solver);
				break;
			case LIS_OPTIONS_PSOLVER:
				err = lis_solver_set_option_psolver(arg2,solver);
				break;
			case LIS_OPTIONS_PPRECON:
				err = lis_solver_set_option_pprecon(arg2,solver);
				break;
			case LIS_OPTIONS_INITGUESS_ZEROS:
				err = lis_solver_set_option_truefalse(arg2,LIS_OPTIONS_INITGUESS_ZEROS,solver);
				break;
			case LIS_OPTIONS_ADDS:
				err = lis_solver_set_option_truefalse(arg2,LIS_OPTIONS_ADDS,solver);
				break;
			case LIS_OPTIONS_PRECISION:
				err = lis_solver_set_option_precision(arg2,LIS_OPTIONS_PRECISION,solver);
				break;
			case LIS_OPTIONS_USE_AT:
				err = lis_solver_set_option_truefalse(arg2,LIS_OPTIONS_USE_AT,solver);
				break;
			case LIS_OPTIONS_SAAMG_UNSYM:
				err = lis_solver_set_option_truefalse(arg2,LIS_OPTIONS_SAAMG_UNSYM,solver);
				if (solver->options[LIS_OPTIONS_SAAMG_UNSYM])
				  {
				    solver->params[LIS_PARAMS_SAAMG_THETA  -LIS_OPTIONS_LEN] = 0.12;
				  }
				break;
			case LIS_OPTIONS_STORAGE:
				err = lis_solver_set_option_storage(arg2,solver);
				break;
			case LIS_OPTIONS_CONV_COND:
				err = lis_solver_set_option_conv_cond(arg2,solver);
				break;
			default:
				if( LIS_SOLVER_OPTACT[i] < LIS_OPTIONS_LEN )
				{
#ifdef _LONG__LONG
					sscanf(arg2, "%lld", &solver->options[LIS_SOLVER_OPTACT[i]]);
#else
					sscanf(arg2, "%d", &solver->options[LIS_SOLVER_OPTACT[i]]);
#endif
				}
				else
				{
					sscanf(arg2, "%lg", &double_value);
					solver->params[LIS_SOLVER_OPTACT[i]-LIS_OPTIONS_LEN] = double_value;
				}
				break;
			}
		}
		if( err )
		  {
		    lis_solver_work_destroy(solver);
		    solver->retcode = err;
		    LIS_DEBUG_FUNC_OUT;
		    return err;
		  }
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_solver"
LIS_INT lis_solver_set_option_solver(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='9' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_SOLVER]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_SOLVER]);
#endif
	}
	else 
	{
		for(i=0;i<LIS_SOLVER_LEN;i++)
		{
			if( strcmp(argv,lis_solver_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_SOLVER] = i+1;
				break;
			}
			else if( i==LIS_SOLVER_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_SOLVER is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_psolver"
LIS_INT lis_solver_set_option_psolver(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='9' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_PSOLVER]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_PSOLVER]);
#endif
	}
	else
	{
		for(i=0;i<LIS_SOLVER_LEN;i++)
		{
			if( strcmp(argv,lis_solver_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_PSOLVER] = i+1;
				break;
			}
			else if( i==LIS_SOLVER_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_PSOLVER is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_precon"
LIS_INT lis_solver_set_option_precon(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;
	if( argv[0]>='0' && argv[0]<='9' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_PRECON]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_PRECON]);
#endif
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	/* Alias: separate opt-in name, canonical MFAMG implementation. */
	if(strcmp(argv,"ca-mfamg")==0)
	{
		solver->options[LIS_OPTIONS_PRECON] = LIS_PRECON_TYPE_MFAMG;
		solver->mfamg_contact_aware = 1;
		return LIS_SUCCESS;
	}

	for(i=0;i<LIS_PRECON_TYPE_LEN;i++)
	{
		if( strcmp(argv,lis_precon_atoi[i])==0 )
		{
			solver->options[LIS_OPTIONS_PRECON] = i;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
	}
	for(i=0;i<precon_register_type-LIS_PRECON_TYPE_USERDEF;i++)
	{
		if( strcmp(argv,precon_register_top[i].name)==0 )
		{
			solver->options[LIS_OPTIONS_PRECON] = i+LIS_PRECON_TYPE_USERDEF;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
	}

	LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_PRECON is not correct\n");
	LIS_DEBUG_FUNC_OUT;
	return LIS_ERR_ILL_ARG;
}
#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_pprecon"
LIS_INT lis_solver_set_option_pprecon(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='9' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_PPRECON]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_PPRECON]);
#endif
	}
	else
	{
		for(i=0;i<LIS_PRECON_TYPE_LEN;i++)
		{
			if( strcmp(argv,lis_precon_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_PPRECON] = i;
				LIS_DEBUG_FUNC_OUT;
				return LIS_SUCCESS;
			}
			else if( i==LIS_PRECON_TYPE_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_PPRECON is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
		for(i=0;i<precon_register_type-LIS_PRECON_TYPE_USERDEF;i++)
		{
			if( strcmp(argv,precon_register_top[i].name)==0 )
			{
				solver->options[LIS_OPTIONS_PPRECON] = i+LIS_PRECON_TYPE_USERDEF;
				LIS_DEBUG_FUNC_OUT;
				return LIS_SUCCESS;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_print"
LIS_INT lis_solver_set_option_print(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='3' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_OUTPUT]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_OUTPUT]);
#endif
	}
	else
	{
		for(i=0;i<LIS_PRINT_LEN;i++)
		{
			if( strcmp(argv,lis_print_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_OUTPUT] = i;
				break;
			}
			else if( i==LIS_PRINT_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_OUTPUT is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_scale"
LIS_INT lis_solver_set_option_scale(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='2' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_SCALE]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_SCALE]);
#endif
	}
	else
	{
		for(i=0;i<LIS_SCALE_LEN;i++)
		{
			if( strcmp(argv,lis_scale_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_SCALE] = i;
				break;
			}
			else if( i==LIS_SCALE_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_SCALE is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_truefalse"
LIS_INT lis_solver_set_option_truefalse(char *argv, LIS_INT opt, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='1' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[opt]);
#else
		sscanf(argv, "%d", &solver->options[opt]);
#endif
	}
	else
	{
		for(i=0;i<LIS_TRUEFALSE_LEN;i++)
		{
			if( strcmp(argv,lis_truefalse_atoi[i])==0 )
			{
				solver->options[opt] = i;
				break;
			}
			else if( i==LIS_TRUEFALSE_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_TRUEFALSE is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_precision"
LIS_INT lis_solver_set_option_precision(char *argv, LIS_INT opt, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='1' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[opt]);
#else
		sscanf(argv, "%d", &solver->options[opt]);
#endif
	}
	else
	{
		for(i=0;i<LIS_PRECISION_LEN;i++)
		{
			if( strcmp(argv,lis_precision_atoi[i])==0 )
			{
				solver->options[opt] = i;
				break;
			}
			else if( i==LIS_PRECISION_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_PRECISION is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_storage"
LIS_INT lis_solver_set_option_storage(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='9' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_STORAGE]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_STORAGE]);
#endif
	}
	else
	{
		for(i=0;i<LIS_STORAGE_LEN;i++)
		{
			if( strcmp(argv,lis_storage_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_STORAGE] = i+1;
				break;
			}
			else if( i==LIS_STORAGE_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_STORAGE is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_conv_cond"
LIS_INT lis_solver_set_option_conv_cond(char *argv, LIS_SOLVER solver)
{
	LIS_INT i;

	LIS_DEBUG_FUNC_IN;

	if( argv[0]>='0' && argv[0]<='3' )
	{
#ifdef _LONG__LONG
		sscanf(argv, "%lld", &solver->options[LIS_OPTIONS_CONV_COND]);
#else
		sscanf(argv, "%d", &solver->options[LIS_OPTIONS_CONV_COND]);
#endif
	}
	else
	{
		for(i=0;i<LIS_CONV_COND_LEN;i++)
		{
			if( strcmp(argv,lis_conv_cond_atoi[i])==0 )
			{
				solver->options[LIS_OPTIONS_CONV_COND] = i;
				break;
			}
			else if( i==LIS_CONV_COND_LEN-1 )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_CONV_COND is not correct\n");
				LIS_DEBUG_FUNC_OUT;
				return LIS_ERR_ILL_ARG;
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_iter"
LIS_INT lis_solver_get_iter(LIS_SOLVER solver, LIS_INT *iter)
{
	LIS_DEBUG_FUNC_IN;

	*iter = solver->iter;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_iterex"
LIS_INT lis_solver_get_iterex(LIS_SOLVER solver, LIS_INT *iter, LIS_INT *iter_double, LIS_INT *iter_quad)
{
	LIS_DEBUG_FUNC_IN;

	*iter = solver->iter;
	*iter_double = solver->iter2;
	*iter_quad = solver->iter - solver->iter2;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_time"
LIS_INT lis_solver_get_time(LIS_SOLVER solver, double *time)
{
	LIS_DEBUG_FUNC_IN;

	*time  = solver->time;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_timeex"
LIS_INT lis_solver_get_timeex(LIS_SOLVER solver, double *time, double *itime, double *ptime, double *p_c_time, double *p_i_time)
{
	LIS_DEBUG_FUNC_IN;

	*time  = solver->time;
	if( itime ) *itime = solver->itime;
	if( ptime ) *ptime = solver->ptime;
	if( p_c_time ) *p_c_time = solver->p_c_time;
	if( p_i_time ) *p_i_time = solver->p_i_time;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_residualnorm"
LIS_INT lis_solver_get_residualnorm(LIS_SOLVER solver, LIS_REAL *residual)
{
	LIS_DEBUG_FUNC_IN;

	*residual  = solver->resid;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_solver"
LIS_INT lis_solver_get_solver(LIS_SOLVER solver, LIS_INT *nsol)
{
	LIS_DEBUG_FUNC_IN;

	*nsol = solver->options[LIS_OPTIONS_SOLVER];

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_precon"
LIS_INT lis_solver_get_precon(LIS_SOLVER solver, LIS_INT *precon_type)
{
	LIS_DEBUG_FUNC_IN;

	*precon_type = solver->options[LIS_OPTIONS_PRECON];

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_sequence_diagnostics"
LIS_INT lis_solver_get_sequence_diagnostics(
    LIS_SOLVER solver,
    LIS_SEQUENCE_DIAGNOSTICS *diag)
{
    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || diag==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid sequence diagnostics arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    diag->attempts =
        solver->sequence_diag_attempts;
    diag->retries =
        solver->sequence_diag_retries;
    diag->recycle_resets =
        solver->sequence_diag_recycle_resets;
    diag->precon_rebuilds =
        solver->sequence_diag_precon_rebuilds;

    diag->first_retcode =
        solver->sequence_diag_first_retcode;
    diag->final_retcode =
        solver->sequence_diag_final_retcode;

    diag->initial_warm_start_kept =
        solver->sequence_diag_initial_warm_start_kept;
    diag->last_warm_start_kept =
        solver->sequence_warm_start_kept;


    diag->initial_residual_valid =
        solver->sequence_diag_initial_residual_valid;
    diag->true_residual_valid =
        solver->sequence_true_residual_valid;
    diag->initial_residual =
        solver->sequence_diag_initial_residual;
    diag->rhs_norm =
        solver->sequence_diag_rhs_norm;

    diag->true_residual =
        solver->sequence_true_residual;
    diag->true_relative_residual =
        solver->sequence_true_relative_residual;

    diag->total_solves =
        solver->sequence_diag_total_solves;
    diag->total_attempts =
        solver->sequence_diag_total_attempts;
    diag->total_retries =
        solver->sequence_diag_total_retries;
    diag->total_recycle_resets =
        solver->sequence_diag_total_recycle_resets;
    diag->total_precon_rebuilds =
        solver->sequence_diag_total_precon_rebuilds;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_status"
LIS_INT lis_solver_get_status(LIS_SOLVER solver, LIS_INT *status)
{
	LIS_DEBUG_FUNC_IN;

	*status = solver->retcode;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_rhistory"
LIS_INT lis_solver_get_rhistory(LIS_SOLVER solver, LIS_VECTOR v)
{
	LIS_INT	i,n,maxiter;

	maxiter = solver->iter+1;
        if( solver->retcode!=LIS_SUCCESS )
	  {
	    maxiter--;
	  }
	n = _min(v->n,maxiter);
	for(i=0;i<n;i++)
	{
		v->value[i] = solver->rhistory[i];
	}
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_solvername"
LIS_INT lis_solver_get_solvername(LIS_INT solver, char *solvername)
{
	LIS_DEBUG_FUNC_IN;

	if( solver < 1 || solver > LIS_SOLVERS_LEN )
	{
		solvername = NULL;
		return LIS_FAILS;
	}
	strcpy(solvername,lis_solvername[solver]);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_preconname"
LIS_INT lis_solver_get_preconname(LIS_INT precon_type, char *preconname)
{
	LIS_DEBUG_FUNC_IN;

	if( precon_type>=0 && precon_type<LIS_PRECON_TYPE_LEN )
	{
		strcpy(preconname,lis_preconname[precon_type]);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	if( precon_type>=LIS_PRECON_TYPE_USERDEF &&
	    precon_type<precon_register_type && precon_register_top!=NULL )
	{
		strcpy(preconname,precon_register_top[precon_type-LIS_PRECON_TYPE_USERDEF].name);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	return LIS_FAILS;
}
#undef __FUNC__
#define __FUNC__ "lis_solver_get_residual_nrm2_r"
LIS_INT lis_solver_get_residual_nrm2_r(LIS_VECTOR r, LIS_SOLVER solver, LIS_REAL *res)
{
	LIS_DEBUG_FUNC_IN;

	lis_vector_nrm2(r,res);
	*res = *res * solver->bnrm;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_residual_nrm1_b"
LIS_INT lis_solver_get_residual_nrm1_b(LIS_VECTOR r, LIS_SOLVER solver, LIS_REAL *res)
{
	LIS_DEBUG_FUNC_IN;

	lis_vector_nrm1(r,res);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_shadowresidual"
LIS_INT lis_solver_set_shadowresidual(LIS_SOLVER solver, LIS_VECTOR r0, LIS_VECTOR rs0)
{
        unsigned long init[4]={0x123, 0x234, 0x345, 0x456}, length=4;
	LIS_INT i,n,resid;

	LIS_DEBUG_FUNC_IN;

	resid = solver->options[LIS_OPTIONS_INIT_SHADOW_RESID];
	if( resid==LIS_RANDOM )
	{
		n     = solver->A->n;
		init_by_array(init, length);

		#ifdef USE_QUAD_PRECISION
		if( solver->precision==LIS_PRECISION_DEFAULT )
		#endif
		{
			#ifdef _OPENMP
			#pragma omp parallel for private(i)
			#endif
			for(i=0;i<n;i++)
			{
				rs0->value[i] = genrand_real1();
			}
		}
		#ifdef USE_QUAD_PRECISION
		else
		{
			#ifdef _OPENMP
			#pragma omp parallel for private(i)
			#endif
			for(i=0;i<n;i++)
			{
				rs0->value[i]    = genrand_real1();
				rs0->value_lo[i] = 0.0;
			}
		}
		#endif
	}
	else
	{
		#ifdef USE_QUAD_PRECISION
		if( solver->precision==LIS_PRECISION_DEFAULT )
		#endif
		{
			lis_vector_copy(r0,rs0);
			lis_vector_conjugate(rs0);
		}
		#ifdef USE_QUAD_PRECISION
		else
		{
			lis_vector_copyex_mm(r0,rs0);
		}
		#endif
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
