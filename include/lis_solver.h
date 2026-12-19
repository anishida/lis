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


#ifndef __LIS_SOLVER_H__
#define __LIS_SOLVER_H__

typedef LIS_INT (*LIS_SOLVER_CHECK_PARAMS)(LIS_SOLVER solver);
typedef LIS_INT (*LIS_SOLVER_MALLOC_WORK)(LIS_SOLVER solver);
typedef LIS_INT (*LIS_SOLVER_EXECUTE)(LIS_SOLVER solver);
typedef LIS_INT (*LIS_SOLVER_GET_RESIDUAL)(LIS_VECTOR r, LIS_SOLVER solver, LIS_REAL *res);

#ifdef __cplusplus
extern "C"
{
#endif
    /* Internal configuration comparison, without comparing struct padding. */
    extern int lis_solver_ilutp_memory_equal(const LIS_ILUTP_MEMORY_OPTIONS *a,
                                             const LIS_ILUTP_MEMORY_OPTIONS *b);
	extern LIS_INT lis_solver_init(LIS_SOLVER solver);
	/* Internal borrowed effective interpolation basis (explicit or legacy). */
	extern LIS_INT lis_solver_amg_basis_dim(LIS_SOLVER solver);
	extern LIS_VECTOR *lis_solver_amg_basis_vectors(LIS_SOLVER solver);
	extern LIS_INT lis_solver_work_destroy(LIS_SOLVER solver);
	extern LIS_INT lis_solver_sequence_prepare_precon(LIS_MATRIX A, LIS_SOLVER solver, LIS_PRECON *precon);
	extern LIS_INT lis_solver_sequence_precon_destroy(LIS_SOLVER solver);
	/* Internal managed A/P transfer; old and next remain caller owned.
	 * Decision codes are defined in lis_matrix_materialize.h. */
	extern LIS_INT lis_solver_sequence_refresh_mfamg_snapshot(LIS_SOLVER solver,LIS_MATRIX old,LIS_MATRIX next,LIS_INT *decision);
	extern LIS_INT lis_solver_compute_true_residual(LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x, LIS_REAL *residual_norm, LIS_REAL *rhs_norm);
	extern LIS_INT lis_solver_work_vector_compatible(LIS_VECTOR v, LIS_MATRIX A, LIS_INT precision);
	extern LIS_INT lis_solver_work_compatible(LIS_SOLVER solver);
	extern LIS_INT lis_solver_get_initial_residual(LIS_SOLVER solver, LIS_PRECON M, LIS_VECTOR t, LIS_VECTOR r, LIS_REAL *bnrm2);
	extern void lis_solver_monitor_residual(
		LIS_SOLVER solver, LIS_INT iter,
		LIS_REAL residual, LIS_REAL tolerance,
		LIS_INT residual_kind);
	extern LIS_INT lis_solver_test_convergence(
		LIS_SOLVER solver, LIS_INT iter,
		LIS_REAL residual, LIS_REAL tolerance,
		LIS_INT residual_kind, LIS_INT default_converged);
	extern LIS_INT lis_solver_set_option2(char* arg1, char *arg2, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_solver(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_psolver(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_precon(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_pprecon(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_scale(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_print(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_truefalse(char *argv, LIS_INT opt, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_precision(char *argv, LIS_INT opt, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_storage(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_set_option_conv_cond(char *argv, LIS_SOLVER solver);
	extern LIS_INT lis_solver_get_residual_nrm2_r(LIS_VECTOR r, LIS_SOLVER solver, LIS_REAL *res);
	extern LIS_INT lis_solver_get_residual_nrm1_b(LIS_VECTOR r, LIS_SOLVER solver, LIS_REAL *res);
	extern LIS_INT lis_solver_set_shadowresidual(LIS_SOLVER solver, LIS_VECTOR r0, LIS_VECTOR rs0);
	extern LIS_SOLVER_GET_RESIDUAL lis_solver_get_residual[3];

/*******************/
/* CG              */
/*******************/

	extern LIS_INT lis_cg(LIS_SOLVER solver);
	extern LIS_INT lis_cg_quad(LIS_SOLVER solver);
	extern LIS_INT lis_cg_switch(LIS_SOLVER solver);
	extern LIS_INT lis_cg_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_cg_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCG            */
/*******************/

	extern LIS_INT lis_bicg(LIS_SOLVER solver);
	extern LIS_INT lis_bicg_quad(LIS_SOLVER solver);
	extern LIS_INT lis_bicg_switch(LIS_SOLVER solver);
	extern LIS_INT lis_bicg_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicg_malloc_work(LIS_SOLVER solver);

/*******************/
/* CGS             */
/*******************/

	extern LIS_INT lis_cgs(LIS_SOLVER solver);
	extern LIS_INT lis_cgs_quad(LIS_SOLVER solver);
	extern LIS_INT lis_cgs_switch(LIS_SOLVER solver);
	extern LIS_INT lis_cgs_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_cgs_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCGSTAB        */
/*******************/

	extern LIS_INT lis_bicgstab(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstab_quad(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstab_switch(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstab_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstab_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCGSTAB(l)     */
/*******************/

	extern LIS_INT lis_bicgstabl(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstabl_quad(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstabl_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicgstabl_malloc_work(LIS_SOLVER solver);

/*******************/
/* GPBiCG          */
/*******************/

	extern LIS_INT lis_gpbicg(LIS_SOLVER solver);
	extern LIS_INT lis_gpbicg_quad(LIS_SOLVER solver);
	extern LIS_INT lis_gpbicg_switch(LIS_SOLVER solver);
	extern LIS_INT lis_gpbicg_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_gpbicg_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCGSafe        */
/*******************/

	extern LIS_INT lis_bicgsafe(LIS_SOLVER solver);
	extern LIS_INT lis_bicgsafe_quad(LIS_SOLVER solver);
	extern LIS_INT lis_bicgsafe_switch(LIS_SOLVER solver);
	extern LIS_INT lis_bicgsafe_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicgsafe_malloc_work(LIS_SOLVER solver);

/*******************/
/* TFQMR           */
/*******************/

	extern LIS_INT lis_tfqmr(LIS_SOLVER solver);
	extern LIS_INT lis_tfqmr_quad(LIS_SOLVER solver);
	extern LIS_INT lis_tfqmr_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_tfqmr_malloc_work(LIS_SOLVER solver);

/*******************/
/* Orthomin(m)     */
/*******************/

	extern LIS_INT lis_orthomin(LIS_SOLVER solver);
	extern LIS_INT lis_orthomin_quad(LIS_SOLVER solver);
	extern LIS_INT lis_orthomin_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_orthomin_malloc_work(LIS_SOLVER solver);

/*******************/
/* GMRES(m)        */
/*******************/

	extern LIS_INT lis_gmres(LIS_SOLVER solver);
	extern LIS_INT lis_gmres_quad(LIS_SOLVER solver);
	extern LIS_INT lis_gmres_switch(LIS_SOLVER solver);
	extern LIS_INT lis_gmres_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_gmres_malloc_work(LIS_SOLVER solver);

/*******************/
/* Jacobi          */
/*******************/

	extern LIS_INT lis_jacobi(LIS_SOLVER solver);
	extern LIS_INT lis_jacobi_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_jacobi_malloc_work(LIS_SOLVER solver);

/*******************/
/* Gauss-Seidel    */
/*******************/

	extern LIS_INT lis_gs(LIS_SOLVER solver);
	extern LIS_INT lis_gs_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_gs_malloc_work(LIS_SOLVER solver);

/*******************/
/* SOR             */
/*******************/

	extern LIS_INT lis_sor(LIS_SOLVER solver);
	extern LIS_INT lis_sor_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_sor_malloc_work(LIS_SOLVER solver);

/*******************/
/* CR              */
/*******************/

	extern LIS_INT lis_cr(LIS_SOLVER solver);
	extern LIS_INT lis_cr_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_cr_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_cr_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_cr_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCR            */
/*******************/

	extern LIS_INT lis_bicr(LIS_SOLVER solver);
	extern LIS_INT lis_bicr_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_bicr_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_bicr_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicr_malloc_work(LIS_SOLVER solver);

/*******************/
/* CRS             */
/*******************/

	extern LIS_INT lis_crs(LIS_SOLVER solver);
	extern LIS_INT lis_crs_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_crs_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_crs_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_crs_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCRSTAB        */
/*******************/

	extern LIS_INT lis_bicrstab(LIS_SOLVER solver);
	extern LIS_INT lis_bicrstab_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_bicrstab_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_bicrstab_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicrstab_malloc_work(LIS_SOLVER solver);

/*******************/
/* GPBiCR          */
/*******************/

	extern LIS_INT lis_gpbicr(LIS_SOLVER solver);
	extern LIS_INT lis_gpbicr_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_gpbicr_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_gpbicr_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_gpbicr_malloc_work(LIS_SOLVER solver);

/*******************/
/* BiCRSafe        */
/*******************/

	extern LIS_INT lis_bicrsafe(LIS_SOLVER solver);
	extern LIS_INT lis_bicrsafe_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_bicrsafe_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_bicrsafe_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_bicrsafe_malloc_work(LIS_SOLVER solver);

/*******************/
/* FGMRES(m)       */
/*******************/

	/* Experimental internal projected-residual stop, synchronous and scoped
	 * to one native solve. Nonzero requests a numerical stop after the
	 * current Krylov approximation is applied, not convergence. */
	typedef LIS_INT (*LIS_FGMRES_STOP)(LIS_INT,LIS_REAL,void *);
	extern LIS_INT lis_fgmres_with_stop(LIS_SOLVER solver,LIS_FGMRES_STOP stop,void *data);
	extern LIS_INT lis_solve_kernel_fgmres_stop(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
	    LIS_SOLVER solver,LIS_PRECON precon,LIS_FGMRES_STOP stop,void *data);
	extern LIS_INT lis_fgmres(LIS_SOLVER solver);
	extern LIS_INT lis_fgmres_quad(LIS_SOLVER solver);
/*	extern LIS_INT lis_fgmres_switch(LIS_SOLVER solver);*/
	extern LIS_INT lis_fgmres_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_fgmres_malloc_work(LIS_SOLVER solver);

/*******************/
/* GCRO-DR         */
/*******************/
	extern LIS_INT lis_gcrodr(LIS_SOLVER solver);
	extern LIS_INT lis_gcrodr_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_gcrodr_malloc_work(LIS_SOLVER solver);
	extern LIS_INT lis_gcrodr_clear_recycle(LIS_SOLVER solver);

/*******************/
/* FGCRO-DR        */
/*******************/
        extern LIS_INT lis_fgcrodr(LIS_SOLVER solver);
        extern LIS_INT lis_fgcrodr_quad(LIS_SOLVER solver);
        extern LIS_INT lis_fgcrodr_check_params(LIS_SOLVER solver);
        extern LIS_INT lis_fgcrodr_malloc_work(LIS_SOLVER solver);
        extern LIS_INT lis_fgcrodr_clear_recycle(LIS_SOLVER solver);
        extern LIS_INT lis_fgcrodr_state_destroy(LIS_SOLVER solver);
        /* Internal config-only profile hooks; never copy recycle vectors. */
        extern LIS_INT lis_fgcrodr_profile_equal(LIS_SOLVER active,LIS_SOLVER fresh);
        extern LIS_INT lis_fgcrodr_profile_prepare(LIS_SOLVER active,LIS_SOLVER fresh);
        extern void lis_fgcrodr_profile_copy(LIS_SOLVER active,LIS_SOLVER fresh);
        extern LIS_INT lis_fgcrodr_validate_recycle(
                LIS_SOLVER solver, LIS_REAL *orth_error,
                LIS_REAL *relation_error);
        /* Read-only serial CSR diagnostic; unsupported on MPI builds. */
        extern LIS_INT lis_fgcrodr_validate_recycle_normwise(
                LIS_SOLVER solver, LIS_REAL *orth_error,
                LIS_REAL *relation_error, LIS_REAL *scaled_error,
                LIS_REAL *abs_az_norm_max);
        /* Internal single-column diagnostic used by the regression. */
        extern LIS_INT lis_fgcrodr_normwise_relation_one(
                LIS_MATRIX A, LIS_VECTOR z, LIS_VECTOR c,
                LIS_VECTOR scratch, LIS_REAL *ratio,
                LIS_REAL *abs_az_norm);
        /* Internal overlap kernel; exposed for numerical regression only. */
        extern LIS_INT lis_fgcrodr_flexible_overlap(
                LIS_VECTOR *q, LIS_INT nq, LIS_VECTOR *z, LIS_INT nz,
                LIS_SCALAR *f, LIS_INT ld, LIS_INT row_offset,
                LIS_INT col_offset);



extern LIS_INT lis_fgcrodr_get_lifecycle_state(
        LIS_SOLVER solver,
        LIS_INT *valid,
        LIS_MATRIX *matrix,
        LIS_UNSIGNED_INT *structure_generation,
        LIS_UNSIGNED_INT *value_generation);
extern LIS_INT lis_fgcrodr_get_stats(
        LIS_SOLVER solver,
        LIS_UNSIGNED_INT *builds,
        LIS_UNSIGNED_INT *updates,
        LIS_UNSIGNED_INT *uses,
        LIS_UNSIGNED_INT *rejects);

extern LIS_INT lis_fgcrodr_get_policy_stats(
        LIS_SOLVER solver,
        LIS_UNSIGNED_INT *cross_uses,
        LIS_UNSIGNED_INT *keeps,
        LIS_UNSIGNED_INT *transports,
        LIS_UNSIGNED_INT *rejects);


        extern LIS_INT lis_fgcrodr_set_option(
                LIS_SOLVER solver, const char *name, const char *value);


/*******************/
/* IDR(s)          */
/*******************/

	extern LIS_INT lis_idrs(LIS_SOLVER solver);
	extern LIS_INT lis_idrs_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_idrs_malloc_work(LIS_SOLVER solver);

/*******************/
/* IDR(1)          */
/*******************/

	extern LIS_INT lis_idr1(LIS_SOLVER solver);
	extern LIS_INT lis_idr1_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_idr1_malloc_work(LIS_SOLVER solver);

/*******************/
/* GMRES(m)        */
/*******************/

	extern LIS_INT lis_minres(LIS_SOLVER solver);
	extern LIS_INT lis_minres_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_minres_malloc_work(LIS_SOLVER solver);

/*******************/
/* COCG            */
/*******************/

	extern LIS_INT lis_cocg(LIS_SOLVER solver);
	extern LIS_INT lis_cocg_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_cocg_malloc_work(LIS_SOLVER solver);

/*******************/
/* COCR            */
/*******************/

	extern LIS_INT lis_cocr(LIS_SOLVER solver);
	extern LIS_INT lis_cocr_check_params(LIS_SOLVER solver);
	extern LIS_INT lis_cocr_malloc_work(LIS_SOLVER solver);

  

/************************************************/
/* Experimental compatibility callback for fixed-diagonal Block FGMRES.
 * user_data is a borrowed immutable LIS_VECTOR of finite nonzero inverse
 * diagonal entries compatible with v and z. This symbol remains exported;
 * it is not part of the stable solver-selection interface. */
extern LIS_INT lis_bfg_diag_precon(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *data);

/* Exact right-nullspace projection */
extern LIS_INT lis_solver_project_nullspace(LIS_SOLVER solver, LIS_VECTOR vector);

/* Near-nullspace coarse state                  */
/************************************************/

struct LIS_NEAR_NULLSPACE_COARSE_STRUCT
{
        LIS_INT dim;
        LIS_VECTOR *Z;
        LIS_VECTOR *AZ;
        LIS_SCALAR *E;
        LIS_SCALAR *LU;
        LIS_INT *pivots;

        /*
         * Reusable two-level apply storage.
         */
        LIS_VECTOR work;
        LIS_SCALAR *rhs;
        LIS_SCALAR *coeff;

        LIS_INT ready;
        LIS_INT balanced;
        LIS_MATRIX matrix;
        LIS_UNSIGNED_INT structure_generation,value_generation;
};

extern LIS_INT lis_solver_near_nullspace_coarse_setup(
	LIS_SOLVER solver, LIS_MATRIX A, LIS_INT scale);
extern LIS_INT lis_solver_near_nullspace_coarse_destroy(
	LIS_SOLVER solver);
extern LIS_INT lis_solver_near_nullspace_coarse_solve(
	LIS_SOLVER solver, const LIS_SCALAR *rhs, LIS_SCALAR *x);
extern LIS_INT lis_solver_near_nullspace_apply(
        LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x,
        LIS_PSOLVE_XXX psolve);
#ifdef __cplusplus
}
#endif
#endif
