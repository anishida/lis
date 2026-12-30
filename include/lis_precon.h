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


#ifndef __LIS_PRECON_H__
#include <stddef.h>
#include <stdint.h>
#define __LIS_PRECON_H__
#include "lis_matrix.h"






#define lis_psolve(solver,b,x) lis_psolve_dispatch((solver),(b),(x))
#define lis_psolveh(solver,b,x) lis_psolveh_dispatch((solver),(b),(x))
#ifdef __cplusplus
extern "C"
{
#endif
	extern LIS_INT lis_precon_init(LIS_PRECON precon);
	extern void lis_ilutp_destroy_attached(LIS_PRECON precon);
	extern LIS_INT lis_precon_create(LIS_SOLVER solver, LIS_PRECON *precon);
	extern LIS_INT lis_precon_psd_create(LIS_SOLVER solver, LIS_PRECON *precon);
	extern LIS_INT lis_precon_psd_update(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_destroy(LIS_PRECON precon);

	extern LIS_PRECON_CREATE_XXX lis_precon_create_xxx[];
	extern LIS_PSOLVE_XXX lis_psolve_xxx[];
	extern LIS_PSOLVEH_XXX lis_psolveh_xxx[];
	extern LIS_INT lis_psolve_dispatch(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_psolveh_dispatch(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);

        extern LIS_REAL lis_precon_csr_row_scale(LIS_MATRIX A, LIS_INT row);

/*
 * Internal row access used by preconditioner setup.
 *
 * CSR rows are exposed directly. LIS_MATRIX_USER rows are obtained
 * through the USER row callback and kept only in a reusable row-sized
 * buffer. Operator rows additionally keep reusable merge scratch so that
 * repeated row access does not allocate/free temporary storage per row.
 */
typedef struct LIS_PRECON_ROW_SOURCE_STRUCT
{
	LIS_MATRIX A;
	LIS_INT raw_scratch; /* private libc allocation, never LIS registry */
	LIS_INT capacity;
	LIS_INT *index_buffer;
	LIS_SCALAR *value_buffer;
	const LIS_INT *index;
	const LIS_SCALAR *value;
	LIS_INT nnz;
	struct LIS_PRECON_ROW_SOURCE_STRUCT *operator_A;
	struct LIS_PRECON_ROW_SOURCE_STRUCT *operator_B;
	void *operator_entries;
	LIS_INT operator_entries_capacity;

    /* Optional sixteen-row USER cache; one per row source / OpenMP worker.
     * The inline offsets keep callback-query storage allocation-free.
     * All other cache arrays use the source's ordinary/raw allocator. */
    LIS_MATRIX_USER_GET_ROWS_BATCH batch_callback;
    LIS_INT batch_disabled; /* Internal scratch OOM: use scalar rows. */
    /* Locality heuristic: stop fetching 16-row batches after two distant
     * cache misses; resume once eight consecutive rows have been requested.
     * Independent of the permanent internal-scratch-OOM fallback. */
    LIS_INT batch_seen,batch_previous_row,batch_remote_misses;
    LIS_INT batch_linear_streak,batch_prefer_scalar;
    LIS_INT batch_scratch_oom; /* Distinguish LIS OOM from callback error. */
    LIS_INT batch_first,batch_last,batch_capacity;
    LIS_INT batch_offset[17];
    LIS_INT *batch_index;
    LIS_SCALAR *batch_value;
} LIS_PRECON_ROW_SOURCE;

extern LIS_INT lis_precon_row_source_init(
	LIS_MATRIX A,
	LIS_PRECON_ROW_SOURCE *source);

/* Worker-local scratch must bypass the process-global LIS allocation table.
 * The ordinary row-source ABI and allocator remain unchanged.
 */
extern LIS_INT lis_precon_row_source_init_mode(
    LIS_MATRIX A,LIS_PRECON_ROW_SOURCE *source,LIS_INT raw_scratch);
extern void *lis_precon_row_source_alloc(
    LIS_PRECON_ROW_SOURCE *source,size_t bytes,char *tag);
extern void lis_precon_row_source_release(
    LIS_PRECON_ROW_SOURCE *source,void *ptr);

extern LIS_INT lis_precon_row_source_get(
	LIS_PRECON_ROW_SOURCE *source,
	LIS_INT local_row);

extern LIS_INT lis_precon_row_source_count_nnz(
	LIS_MATRIX A,
	LIS_INT *nnz);

extern void lis_precon_row_source_destroy(
	LIS_PRECON_ROW_SOURCE *source);

extern LIS_INT lis_precon_operator_row_source_init(
	LIS_PRECON_ROW_SOURCE *source);
extern LIS_INT lis_precon_operator_row_source_get(
	LIS_PRECON_ROW_SOURCE *source, LIS_INT local_row);
extern void lis_precon_operator_row_source_destroy(
	LIS_PRECON_ROW_SOURCE *source);

        extern LIS_INT lis_precon_check_ilu_pivot_tol(LIS_MATRIX A, LIS_REAL tol);
        extern LIS_SCALAR lis_precon_regularize_ilu_pivot(LIS_SCALAR pivot, LIS_REAL row_scale, LIS_REAL tol);

/*******************/
/* NONE            */
/*******************/

	extern LIS_INT lis_precon_create_mfamg(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_create_mfamg_ilutp(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_destroy_mfamg_ilutp(LIS_PRECON precon);
	extern LIS_INT lis_psolve_mfamg_ilutp(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_precon_psd_update_mfamg(LIS_SOLVER solver, LIS_PRECON precon);
	/* Internal: caller owns cleanup on partial refresh failure.
	 * Decision codes are defined in lis_matrix_materialize.h. */
	extern LIS_INT lis_precon_mfamg_refresh_snapshot(LIS_SOLVER solver,LIS_PRECON precon,LIS_MATRIX old,LIS_INT *decision);
	extern LIS_INT lis_precon_mfamg_sa_local_rows(LIS_PRECON precon);
	/* Internal: cycles for w interleaved vectors, w 2, 4, 8, 12 or 16. */
	extern LIS_INT lis_precon_mfamg_block_create(LIS_PRECON precon,LIS_INT n,LIS_INT w,void **block);
	extern LIS_INT lis_precon_mfamg_block_upgrade(void **block);
	extern void lis_precon_mfamg_block_apply(void *block,const LIS_SCALAR *b,LIS_SCALAR *x);
	extern void lis_precon_mfamg_block_free(void *block);
	/* Internal: smoothed aggregation for the leading block of a system. */
	extern LIS_INT lis_mfamg_sa_part_create(LIS_SOLVER solver,LIS_INT n,const LIS_INT *ptr,const LIS_INT *index,const LIS_SCALAR *value,void **part);
    /* Refresh returns 1 on success. A refusal may have modified *part;
     * its owner must discard it before another application. */
    extern LIS_INT lis_mfamg_sa_part_refresh(LIS_SOLVER solver,LIS_INT n,const LIS_INT *ptr,const LIS_INT *index,const LIS_SCALAR *value,void *part);
    extern LIS_INT lis_mfamg_sa_part_refreshes(void *part);
    extern LIS_INT lis_mfamg_sa_part_local_rows(void *part);
    extern LIS_INT lis_precon_kkt_sa_refreshes(LIS_PRECON precon);
    extern LIS_INT lis_precon_kkt_sa_local_rows(LIS_PRECON precon);
	extern void lis_mfamg_sa_part_apply(void *part,const LIS_SCALAR *b,LIS_SCALAR *x);
	extern void lis_mfamg_sa_part_free(void *part);
    /* Owned by the private hierarchy, discarded with a full rebuild. */
    enum { LIS_MFAMG_KEEP, LIS_MFAMG_REFRESH, LIS_MFAMG_REBUILD };
    typedef struct {
        double iterations_per_decade;
        LIS_INT next, refreshed;
        LIS_INT limited; /* the last solve ran with an iteration limit */
    } LIS_MFAMG_FEEDBACK;
    extern LIS_MFAMG_FEEDBACK *lis_precon_mfamg_feedback(LIS_PRECON precon);
	extern LIS_INT lis_precon_mfamg_sa_refreshes(LIS_PRECON precon); /* internal diagnostic */
	extern LIS_INT lis_precon_destroy_mfamg(LIS_PRECON precon);
	extern LIS_INT lis_psolve_mfamg(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	/* Internal regression diagnostic; not part of the installed public API. */
	extern LIS_INT lis_mfamg_terminal_spai_info_for_test(LIS_PRECON precon,
		int *active, unsigned long *attempts, unsigned long *accepted);
	extern LIS_INT lis_precon_create_none(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_none(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_psolveh_none(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);

/*******************/
/* Jacobi          */
/*******************/

	extern LIS_INT lis_precon_create_jacobi(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_update_jacobi(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_jacobi(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_psolveh_jacobi(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_precon_create_bjacobi(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_bjacobi(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_psolveh_bjacobi(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);

/*******************/
/* ILU             */
/*******************/

	extern LIS_INT lis_precon_create_iluk(LIS_SOLVER solver, LIS_PRECON precon);
/*NEH support for extended "solve_kernel" workflow*/
	extern LIS_INT lis_precon_psd_create_iluk(LIS_SOLVER solver, LIS_PRECON precon);
/*NEH support for extended "solve_kernel" workflow*/
	extern LIS_INT lis_precon_psd_update_iluk(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_iluk_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolve_iluk_bsr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolve_iluk_vbr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_iluk_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_iluk_bsr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_iluk_vbr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/*******************/
/* SSOR            */
/*******************/

	extern LIS_INT lis_precon_create_ssor(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_ssor(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_ssor(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/*******************/
/* Hybrid          */
/*******************/

	extern LIS_INT lis_precon_create_hybrid(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_hybrid(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_hybrid(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/*******************/
/* I+S             */
/*******************/

	extern LIS_INT lis_precon_create_is(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_create_is_csr(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_is(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_is(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/*******************/
/* SAINV           */
/*******************/

	extern LIS_INT lis_precon_create_sainv(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_create_sainv_csr(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_sainv(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_sainv(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/*******************/
/* SAAMG           */
/*******************/

	extern LIS_INT lis_precon_create_saamg(LIS_SOLVER solver, LIS_PRECON precon);
/*NEH support for extended "solve_kernel" workflow*/
	extern LIS_INT lis_precon_psd_create_saamg(LIS_SOLVER solver, LIS_PRECON precon);
/*NEH support for extended "solve_kernel" workflow*/
    extern LIS_INT lis_precon_psd_update_saamg(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_saamg(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);
	extern LIS_INT lis_psolveh_saamg(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x);

/*******************/
/* Crout ILU       */
/*******************/

	extern LIS_INT lis_precon_create_iluc(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_create_iluc_csr(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_create_iluc_bsr(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_iluc(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_iluc(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolve_iluc_bsr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/*******************/
/* ILUT            */
/*******************/

    /* Private bounded-profile capability and failure arbitration.
     * The capability uses the LINKED library's build configuration and
     * is callable before any LIS_INT/LIS_SCALAR-dependent entry point. */
    extern int lis_ilutp_bounded_profile_supported_internal(void);
    extern int lis_ilutp_bounded_preferred_error_internal(int prior,int rc);
    /* Private native ordering adapter for in-tree real FEA examples.
     * Caller supplies assembled sorted local CSR, validated permutation
     * and inverse, weights, and an empty destination CSR of the same size.
     * Not part of the stable public API. */
    extern LIS_INT lis_ilut_order_select_internal(LIS_MATRIX A, LIS_INT *perm, uint64_t limit);
    extern LIS_INT lis_ilut_permute_internal(LIS_MATRIX A, LIS_MATRIX P,
        const LIS_INT *perm, const LIS_INT *inv, const LIS_SCALAR *weights,
        const LIS_SCALAR *colweights);
	extern LIS_INT lis_precon_create_ilut(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_ilut_factor_stats(LIS_PRECON precon, LIS_INT *nnz_l,
		LIS_INT *nnz_u, LIS_REAL *min_pivot, LIS_REAL *max_pivot);
	extern LIS_INT lis_precon_create_ilut_csr(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_update_ilut_frozen(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_ilut_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_ilut_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_precon_create_ilut_ras(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_precon_create_ilutp_view(LIS_SOLVER solver, LIS_PRECON precon,
	    const LIS_INT *map,LIS_INT n);
	/* Private owned RAS domain snapshot for CPU or device adapters.
	 * Forward apply: w[i]=b[global[row_perm[i]]]*row_scale[i];
	 * solve L then U (diag is the inverse U pivot), then q=col_perm[i],
	 * x[global[row_perm[q]]]=w[i]*col_scale[q] for core rows only.
	 * Cache by factor_epoch AND domain; matrix generations alone are
	 * insufficient. Epoch is process-local, not a persistent identifier.
	 * No Schur correction, half or packed FP32 factors. */
	typedef struct {
		LIS_INT n,global_n,core_begin,core_end,domains,domain,overlap,direct;
		LIS_UNSIGNED_INT structure_generation,value_generation;
		uint64_t factor_epoch;
		LIS_ILU_CSR_EXPORT L,U;
		LIS_INT *global,*row_perm,*col_perm;
		LIS_SCALAR *diag,*row_scale,*col_scale;
	} LIS_ILUTP_BLOCK_EXPORT;
	extern LIS_INT lis_ilutp_ras_export_domain(LIS_SOLVER solver,LIS_INT domain,
	    LIS_ILUTP_BLOCK_EXPORT *out);
	extern void lis_ilutp_ras_export_destroy(LIS_ILUTP_BLOCK_EXPORT *out);
	/* Owned, block-diagonal triangular factors for existing resident
	 * device adapters. Only zero overlap, full disjoint coverage, no
	 * Schur. Permutations use global factor ordering, not physical order.
	 * Rebuild for each trial; do not cache by matrix generation alone. */
	typedef struct {
		LIS_INT n,domains;
		uint64_t factor_epoch;
		LIS_MATRIX_ILU L,U;
		LIS_INT *perm,*colperm;
		LIS_SCALAR *diag,*row_scale,*col_scale;
	} LIS_ILUTP_DISJOINT_EXPORT;
	extern LIS_INT lis_ilutp_ras_export_disjoint(LIS_SOLVER solver,
	    LIS_ILUTP_DISJOINT_EXPORT *out);
	extern void lis_ilutp_ras_export_disjoint_destroy(LIS_ILUTP_DISJOINT_EXPORT *out);
	extern LIS_INT lis_psolve_ilut_ras(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_ilut_ras(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern void lis_precon_ilut_ras_destroy(struct LIS_ILUT_RAS_STRUCT *ras);
	extern LIS_INT lis_precon_create_ilutblk(LIS_SOLVER solver, LIS_PRECON precon, LIS_REAL budget);
	extern LIS_INT lis_precon_create_ilutras(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_ilutblk(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_ilutblk(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

/********************/
/* Additive Schwarz */
/********************/

	extern LIS_INT lis_precon_create_adds(LIS_SOLVER solver, LIS_PRECON precon);
	extern LIS_INT lis_psolve_adds(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);
	extern LIS_INT lis_psolveh_adds(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X);

#ifdef __cplusplus
}
#endif
#endif
