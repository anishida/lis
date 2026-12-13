/* Generic cached CSR materialization for row-backed matrices. */
#ifndef LIS_MATRIX_MATERIALIZE_H
#define LIS_MATRIX_MATERIALIZE_H

#include <stddef.h>
#include <stdint.h>
#include "lis.h"
#include "lis_solver_options.h"
#include "lis_matrix_split_view.h"
#include "lis_nullspace_candidates.h"

#ifdef __cplusplus
extern "C" {
#endif

#define LIS_MATRIX_MATERIALIZE_REUSE   0
#define LIS_MATRIX_MATERIALIZE_VALUES  1
#define LIS_MATRIX_MATERIALIZE_REBUILD 2

#define LIS_MATRIX_POLICY_DIRECT       0
#define LIS_MATRIX_POLICY_CACHED_CSR   1
#define LIS_MATRIX_POLICY_ACTION_DIRECT (-1)

typedef struct LIS_MATRIX_CSR_CACHE_STRUCT *LIS_MATRIX_CSR_CACHE;

/*
 * Return a cache-owned CSR materialization of source.
 *
 * The first call builds the CSR. Subsequent calls reuse it when the source
 * identity and effective structure/value generations are unchanged. A pure
 * value change refreshes the existing CSR allocation; a structural change
 * rebuilds it transactionally. Nested LIS_MATRIX_OPERATOR operands are
 * included in the generation stamp, so operand updates are observed even
 * when the top-level operator object itself is unchanged.
 *
 * The returned CSR pointer is borrowed from cache and remains valid until the
 * next successful rebuild or lis_matrix_csr_cache_destroy(). The initial
 * implementation requires a single-process row distribution. On OpenMP
 * builds, sufficiently large USER/OPERATOR matrices are built using
 * independent per-thread row sources only when every USER leaf has explicitly
 * opted in to concurrent row callback access. Refresh stays serial after a
 * full index-by-index pattern check. Other callbacks and smaller inputs keep
 * the serial path. No matrix values or callback state may be mutated while
 * materialization is in progress.
 */
/*
 * One-shot owned CSR materialization.  *csr is a new, caller-owned matrix
 * with no dependency on a materialization cache.  No extra duplicate/copy
 * step is required; destroy it with lis_matrix_destroy().
 * Row callbacks and source values must be stable during the call.
 * On failure *csr remains NULL.
 */
LIS_INT lis_matrix_materialize_csr_owned(
    LIS_MATRIX source,
    LIS_MATRIX *csr);

LIS_INT lis_matrix_materialize_csr_cached(
    LIS_MATRIX source,
    LIS_MATRIX_CSR_CACHE *cache,
    LIS_MATRIX *csr,
    LIS_INT *action);


/*
 * Select the matrix representation for a configured solver.
 *
 * This policy is applied to LIS_MATRIX_USER and LIS_MATRIX_OPERATOR sources.
 * Native CSR and other explicit formats are returned unchanged so existing
 * LIS format/conversion behavior is preserved.
 *
 * USER/OPERATOR matrices are passed through directly when the configured
 * preconditioner can consume their available callbacks. Otherwise, a cached
 * CSR view is selected. The cache tracks source generations and reports
 * REUSE, VALUES, or REBUILD through action.
 *
 * selected is borrowed. For DIRECT it aliases source; for CACHED_CSR it is
 * owned by cache and remains valid until a successful rebuild or cache
 * destruction. action is LIS_MATRIX_POLICY_ACTION_DIRECT for the direct path.
 *
 * The function does not change solver configuration and does not call
 * lis_solve(); the caller must use the returned selected matrix.
 *
 * This is an advanced, opt-in helper declared in this separate header,
 * not an implicit part of lis_solve(). Neither the source nor the
 * returned selected matrix should be destroyed by the helper's caller.
 * For CACHED_CSR, the cache owns the matrix and may replace its pointer
 * on a subsequent structural update; no borrowed pointer may be retained
 * beyond a successful rebuild or explicit cache destruction.
 * On failed materialization, selected remains NULL and errors propagate.
 * The cached materialization fallback is currently serial-only.
 */
LIS_INT lis_matrix_prepare_solver_matrix(
    LIS_MATRIX source,
    LIS_SOLVER solver,
    LIS_MATRIX_CSR_CACHE *cache,
    LIS_MATRIX *selected,
    LIS_INT *policy,
    LIS_INT *action);

void lis_matrix_csr_cache_destroy(
    LIS_MATRIX_CSR_CACHE cache);

/*
 * Optional, owned AUTO matrix/sequence session.
 *
 * The session owns a LIS_SOLVER and (when needed) a CSR materialization cache.
 * It chooses DIRECT or CACHED_CSR using lis_matrix_prepare_solver_matrix()
 * and calls lis_solve_sequence() on the selected matrix. Its solver uses
 * LIS_SEQUENCE_POLICY_AUTO by default; callers configure it through the
 * borrowed solver handle returned by get_solver().
 *
 * The source matrix and RHS/solution vectors are borrowed, never destroyed
 * by the session. They must remain valid while in use. The caller must mark
 * source structure/value changes using the existing generation API; this is
 * also required for nested operator operands. Each call determines the matrix
 * policy before materialization and releases incompatible persistent state
 * BEFORE any cache mutation. The session tracks cache rebuild epochs rather
 * than CSR pointer identity, which can be recycled by an allocator.
 * Unchanged inputs can retain persistent solver/preconditioner state.
 * A value-only cached CSR change normally resets that state before any
 * mutation of derived matrix storage. As an explicit, narrowly limited
 * exception, selecting LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC permits
 * a Jacobi preconditioner with independently owned diagonal storage to be
 * refreshed in place after a verified CSR pattern match. Only default-
 * precision GMRES/FGMRES, without nullspaces or CSR split/diagonal caches,
 * currently qualify. Other preconditioners and structure changes retain the
 * conservative reset-first behavior.
 *
 * A session is not thread-safe: do not use, configure or destroy it
 * concurrently. Destroy it (or reset it) before destroying a source matrix
 * used by the session. The borrowed solver must not be destroyed separately.
 * reset() drops both reusable solver state and the CSR cache, while keeping
 * solver options and the AUTO sequence policy.
 *
 * The policy/action outputs in solve() are optional. They are written only
 * after a successful solve, and retain their previous values on any error.
 * MPI-enabled one-rank operation is tested; this API does not add distributed
 * cached CSR support or guarantee collective synchronization across ranks.
 * The session does not change lis_solve() or lis_solve_sequence() behavior.
 */
typedef struct LIS_MATRIX_AUTO_SESSION_STRUCT *LIS_MATRIX_AUTO_SESSION;

LIS_INT lis_matrix_auto_session_create(
    LIS_MATRIX_AUTO_SESSION *session);

LIS_INT lis_matrix_auto_session_get_solver(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_SOLVER *solver);

LIS_INT lis_matrix_auto_session_solve(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_MATRIX source,
    LIS_VECTOR b,
    LIS_VECTOR x,
    LIS_INT *policy,
    LIS_INT *action);

/*
 * Contiguous application-owned real64 arrays for the single-matrix session.
 * The session retains two internal vectors and starts each solve at zero;
 * preconditioner and Krylov recycling state follow the normal AUTO policy.
 * rhs and solution each have length entries (the matrix dimension).
 * They may alias, including rhs==solution for an in-place solve.
 * No application array is retained. The solution and optional policy/action
 * outputs are written only after API success, solver convergence and a
 * successful finite, lossless real64 export. Output integers must not
 * overlap the arrays or each other. A nonconverged solver status is returned
 * directly; the underlying solver diagnostics remain available.
 *
 * Initially supported on non-MPI, real-double builds, with default solver
 * precision and no scaling. The usual source lifetime/generation and
 * nonconcurrent-use rules apply. This is not an additional physical-residual
 * certification; the underlying solver's convergence contract applies.
 */
LIS_INT lis_matrix_auto_session_solve_real64(
    LIS_MATRIX_AUTO_SESSION session, LIS_MATRIX source,
    const double *rhs, double *solution, LIS_INT length,
    LIS_INT *policy, LIS_INT *action);

/* Last real64-array attempt: distinguish wrapper/API/status/export failure.
 * Diagnostics are snapshots, not a physical certificate. They are valid
 * only when diagnostics_available is true. Policy/action are meaningful
 * only after the underlying AUTO solve API succeeded. The report remains
 * historical across reset/rollback and is replaced by the next array call.
 */
#define LIS_AUTO_REAL64_REPORT_VERSION 1u
#define LIS_AUTO_REAL64_STAGE_PREFLIGHT 1
#define LIS_AUTO_REAL64_STAGE_PREPARE   2
#define LIS_AUTO_REAL64_STAGE_SOLVE     3
#define LIS_AUTO_REAL64_STAGE_EXPORT    4
#define LIS_AUTO_REAL64_STAGE_COMPLETE  5
typedef struct {
    uint32_t struct_size,version;
    LIS_INT stage,return_code,solver_called,api_return;
    LIS_INT diagnostics_available,output_committed;
    LIS_INT policy,action;
    LIS_SOLVE_REPORT solver;
    LIS_SEQUENCE_DIAGNOSTICS sequence;
} LIS_AUTO_REAL64_REPORT;
#define LIS_AUTO_REAL64_REPORT_V1_SIZE \
    (offsetof(LIS_AUTO_REAL64_REPORT,sequence)+sizeof(LIS_SEQUENCE_DIAGNOSTICS))
LIS_INT lis_matrix_auto_session_get_real64_report(
    LIS_MATRIX_AUTO_SESSION session,LIS_AUTO_REAL64_REPORT *report,size_t size);

/* Limit only the two owned default-precision array work vectors, including
 * their struct/payload bytes. Zero means unlimited. During resize both old
 * and replacement payloads count toward the limit. No global memory cap:
 * matrix, solver work, preconditioner, other allocations and allocator
 * overhead are excluded. Lowering below current owned bytes is rejected. */
LIS_INT lis_matrix_auto_session_set_array_workspace_limit(
    LIS_MATRIX_AUTO_SESSION session,size_t bytes);
LIS_INT lis_matrix_auto_session_get_array_workspace(
    LIS_MATRIX_AUTO_SESSION session,size_t *owned_bytes,size_t *limit_bytes);

/* Optional non-nesting trial lifecycle. Commit retains sequence state;
 * rollback discards numerical solver state, retaining a valid single-source
 * CSR cache for generation-checked reuse; paired mode resets both caches.
 * It does not restore application matrices, vectors or solver options.
 * The application MUST restore its physical state and publish changed
 * matrix generations (update/mark_values_changed, or mark_structure_changed)
 * before retrying, even when restoring values in the same buffer.
 * As a rollback-specific safeguard, the next cached CSR use checks the
 * complete pattern and refreshes values even if the generation is unchanged.
 * This does not relax the general generation contract for other consumers. */
LIS_INT lis_matrix_auto_session_begin_trial(LIS_MATRIX_AUTO_SESSION session);
LIS_INT lis_matrix_auto_session_commit_trial(LIS_MATRIX_AUTO_SESSION session);
LIS_INT lis_matrix_auto_session_rollback_trial(LIS_MATRIX_AUTO_SESSION session);

/*
 * Sequential multiple-RHS solve using the same AUTO session. Columns
 * have length entries and are separated by leading dimensions ldb/ldx
 * (in double elements). Exact in-place aliasing requires ldb==ldx;
 * otherwise the complete input/output spans must not overlap.
 * Stops at the first failure: the first *completed columns are committed,
 * and remaining columns (including the failed column) are unchanged.
 * Padding is never written. completed is required and must not alias
 * either array. Invalid batch arguments leave completed unchanged.
 * Uses the same configuration limits as solve_real64; this is not a
 * block Krylov method and does not allocate nrhs work vectors.
 */
LIS_INT lis_matrix_auto_session_solve_many_real64(
    LIS_MATRIX_AUTO_SESSION session, LIS_MATRIX source,
    const double *rhs, size_t ldb, double *solution, size_t ldx,
    LIS_INT length, LIS_INT nrhs, LIS_INT *completed);

/*
 * Separate physical operator and preconditioning matrix. For distinct
 * inputs this path supports single-process, unscaled, default precision
 * GMRES/FGMRES with Jacobi, ILUT or MFAMG; MFAMG_ILUTP requires FGMRES.
 * Global ILUT/ILUTP requires one active worker; explicit RAS supports
 * domain-parallel local factors and their approximate interface Schur
 * correction, including the ILUTP child of MFAMG_ILUTP.
 * Existing native RAS overlap/domain/interface limits apply.
 * These paths exclude half storage. MFAMG-based profiles require
 * an explicit AMG coarse basis; mathematical nullspaces are not supported
 * in paired mode. Non-Jacobi paths initially require real-double builds.
 * A USER/OPERATOR P is materialized into a second owned cache; A is
 * applied directly. Composite residual correction uses P, not A.
 * Both inputs are borrowed and must publish generation changes. Changes
 * to either input's identity/structure or to P values reset the sequence
 * before materialization. A values-only change can retain P; the solver
 * still checks P configuration and certifies the physical residual.
 * Passing source==precon_source delegates to the original single path.
 * Outputs remain unchanged on API failure; check solver status separately.
 */
LIS_INT lis_matrix_auto_session_solve_with_precon_matrix(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_MATRIX source, LIS_MATRIX precon_source,
    LIS_VECTOR b, LIS_VECTOR x,
    LIS_INT *policy, LIS_INT *action,
    LIS_INT *precon_policy, LIS_INT *precon_action);

/* Experimental collective native-CSR A/P path. All MPI_COMM_WORLD ranks
 * must call in the same order, with assembled matrices and identical
 * solver configuration. A, P, b and x must have congruent world
 * communicators and the same distribution. Real double, GMRES/FGMRES,
 * Jacobi, default precision, no scaling, no nullspaces, no half storage.
 * Use a dedicated session; reset it before releasing any borrowed object.
 * Local preflight errors and invalidating generation changes are reduced
 * collectively. A values-only change can retain Jacobi of unchanged P.
 * The underlying native MPI solver's failure contract still applies:
 * this does not add collective recovery for arbitrary internal allocation
 * failures or MPI failures. USER/OPERATOR materialization is not supported.
 * Non-MPI builds return LIS_ERR_NOT_IMPLEMENTED.
 */
LIS_INT lis_matrix_auto_session_solve_distributed_csr(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,LIS_MATRIX precon_source,
    LIS_VECTOR b,LIS_VECTOR x);

LIS_INT lis_matrix_auto_session_reset(
    LIS_MATRIX_AUTO_SESSION session);

void lis_matrix_auto_session_destroy(
    LIS_MATRIX_AUTO_SESSION session);

/*
 * Owned two-term affine operator and AUTO session for A*alpha+B*beta.
 * Borrowed operands must remain alive until successful rebind, reset or
 * destroy. Repeated bind with identical operands updates coefficients
 * only when changed; publish operand generations normally. A different
 * operand pair is installed after retiring prior solver state.
 * Coefficients must be finite. Single-process real-double non-MPI only.
 * reset releases the bound operator, preserving solver configuration.
 * No concurrent use; do not destroy the borrowed solver separately.
 */
typedef struct LIS_MATRIX_AFFINE2_SESSION_STRUCT *LIS_MATRIX_AFFINE2_SESSION;
LIS_INT lis_matrix_affine2_session_create(LIS_MATRIX_AFFINE2_SESSION *session);
LIS_INT lis_matrix_affine2_session_get_solver(LIS_MATRIX_AFFINE2_SESSION session,
    LIS_SOLVER *solver);
LIS_INT lis_matrix_affine2_session_bind(LIS_MATRIX_AFFINE2_SESSION session,
    double alpha,LIS_MATRIX A,double beta,LIS_MATRIX B);
LIS_INT lis_matrix_affine2_session_solve_real64(LIS_MATRIX_AFFINE2_SESSION session,
    const double *rhs,double *solution,LIS_INT length,LIS_INT *policy,LIS_INT *action);
LIS_INT lis_matrix_affine2_session_reset(LIS_MATRIX_AFFINE2_SESSION session);
void lis_matrix_affine2_session_destroy(LIS_MATRIX_AFFINE2_SESSION session);

/*
 * Managed real64 split-triangular embedding session. The session owns
 * topology, USER view, matrix and AUTO solver; application numerical
 * arrays are borrowed until the next successful update/bind or reset.
 * Call bind_i32/i64 only on pattern/numbering changes; call update on
 * each numerical refresh, even if pointers do not change. Same-size bind
 * preserves the matrix identity. Changing dimension retires old state
 * before releasing the matrix/view. No concurrent access. Non-MPI
 * real-double configurations only; options use the underlying solver.
 */
typedef struct LIS_SPLIT_AUTO_SESSION_STRUCT *LIS_SPLIT_AUTO_SESSION;
LIS_INT lis_split_auto_session_create(LIS_SPLIT_AUTO_SESSION *session);
LIS_INT lis_split_auto_session_get_solver(LIS_SPLIT_AUTO_SESSION session,LIS_SOLVER *solver);
LIS_INT lis_split_auto_session_bind_i32(LIS_SPLIT_AUTO_SESSION session,
    int32_t n,int32_t nnz,const int32_t *ptr,const int32_t *index,int32_t origin,
    const double *diag,const double *lower,const double *upper);
LIS_INT lis_split_auto_session_bind_i64(LIS_SPLIT_AUTO_SESSION session,
    int64_t n,int64_t nnz,const int64_t *ptr,const int64_t *index,int64_t origin,
    const double *diag,const double *lower,const double *upper);
LIS_INT lis_split_auto_session_update(LIS_SPLIT_AUTO_SESSION session,
    const double *diag,const double *lower,const double *upper);
LIS_INT lis_split_auto_session_solve(LIS_SPLIT_AUTO_SESSION session,
    const double *rhs,double *solution,LIS_INT length);
LIS_INT lis_split_auto_session_solve_many(LIS_SPLIT_AUTO_SESSION session,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_INT *completed);
LIS_INT lis_split_auto_session_get_report(LIS_SPLIT_AUTO_SESSION session,
    LIS_AUTO_REAL64_REPORT *report,size_t size);
LIS_INT lis_split_auto_session_set_workspace_limit(LIS_SPLIT_AUTO_SESSION session,size_t bytes);
LIS_INT lis_split_auto_session_begin_trial(LIS_SPLIT_AUTO_SESSION session);
LIS_INT lis_split_auto_session_commit_trial(LIS_SPLIT_AUTO_SESSION session);
LIS_INT lis_split_auto_session_rollback_trial(LIS_SPLIT_AUTO_SESSION session);
LIS_INT lis_split_auto_session_reset(LIS_SPLIT_AUTO_SESSION session);
void lis_split_auto_session_destroy(LIS_SPLIT_AUTO_SESSION session);

/* Generic borrowed real64 sparse storage, single-process real-double
 * non-MPI. Input indices are copied into row topology; numerical arrays
 * are borrowed. CSR/CSC accept unsorted unique entries, COO accepts
 * arbitrary order with unique coordinates. Duplicates are rejected.
 * For CSR/CSC, ptr has n+1 entries, index has nnz entries; for COO, ptr
 * contains nnz row indices and index contains nnz column indices.
 * For SPLIT, ptr/index describe strict-lower columns; values is lower,
 * diagonal has n entries, upper==NULL mirrors lower.
 * index_bytes is 4 or 8, origin 0 or 1. Caller provides valid spans.
 * Keep values alive until update/destroy; notify after in-place edits.
 * Destroy/reset dependent solvers before destroying the view. The
 * returned matrix is borrowed from the view; never destroy separately.
 */
#define LIS_SPARSE_REAL64_CSR   1u
#define LIS_SPARSE_REAL64_CSC   2u
#define LIS_SPARSE_REAL64_COO   3u
#define LIS_SPARSE_REAL64_SPLIT 4u
typedef struct {
    uint32_t struct_size,version,format,index_bytes,origin,reserved;
    int64_t n,nnz;
    const void *ptr,*index;
    const double *values,*diagonal,*upper;
} LIS_SPARSE_REAL64_DESC;
#define LIS_SPARSE_REAL64_DESC_VERSION 1u
#define LIS_SPARSE_REAL64_DESC_V1_SIZE \
    (offsetof(LIS_SPARSE_REAL64_DESC,upper)+sizeof(const double *))
typedef struct LIS_SPARSE_REAL64_VIEW_STRUCT *LIS_SPARSE_REAL64_VIEW;
LIS_INT lis_sparse_real64_view_create(const LIS_SPARSE_REAL64_DESC *desc,
    LIS_SPARSE_REAL64_VIEW *view,LIS_MATRIX *borrowed_matrix);
LIS_INT lis_sparse_real64_view_update(LIS_SPARSE_REAL64_VIEW view,
    const double *values,const double *diagonal,const double *upper);
void lis_sparse_real64_view_destroy(LIS_SPARSE_REAL64_VIEW view);

/* Explicit algebraic class hints: do NOT infer SPD from symmetry.
 * These conservative starting profiles are opt-in and intentionally
 * independent of application physics. Equivalent profiles retain
 * sequence state. The caller is responsible for correctness of hints.
 */
#define LIS_AUTO_CLASS_GENERAL 0
#define LIS_AUTO_CLASS_SPD 1
#define LIS_AUTO_CLASS_SYMMETRIC_INDEFINITE 2
LIS_INT lis_matrix_auto_session_configure_class(LIS_MATRIX_AUTO_SESSION session,
    LIS_INT matrix_class,LIS_REAL tolerance,LIS_INT maxiter,LIS_INT restart);
LIS_INT lis_split_auto_session_configure_class(LIS_SPLIT_AUTO_SESSION session,
    LIS_INT matrix_class,LIS_REAL tolerance,LIS_INT maxiter,LIS_INT restart);

/* Certified primary AUTO solve, with optional native fallback portfolio.
 * The primary uses the configured session including its normal retry
 * policy. fallback_budget is reserved for the native fallback stages
 * ONLY (not a total primary+fallback iteration or time budget).
 * After numerical failure or residual rejection, retire primary state
 * before running the native CSR fallback on a separate materialization.
 * Non-numerical errors are not retried. Recheck the accepted fallback
 * against the ORIGINAL source matvec; output stays unchanged on failure.
 * Certification uses ||b-Ax||2/||b||2, or absolute norm for zero RHS.
 * This is a residual certificate, not a forward-error guarantee.
 * Fallback is restricted to real-double int32 non-MPI, row-accessible
 * input and no bound nullspace or application solver callbacks. Primary
 * without fallback supports the ordinary array solve configurations.
 * Caller arrays must not overlap matrix storage or report.
 */
#define LIS_AUTO_CERTIFIED_REPORT_VERSION 1u
#define LIS_AUTO_CERTIFIED_NONE 0
#define LIS_AUTO_CERTIFIED_PRIMARY 1
#define LIS_AUTO_CERTIFIED_FALLBACK 2
typedef struct {
    uint32_t struct_size,version;
    LIS_INT return_code,primary_status,primary_certificate;
    LIS_INT fallback_called,fallback_status,accepted_path;
    LIS_REAL physical_residual;
    LIS_FALLBACK_REPORT fallback;
} LIS_AUTO_CERTIFIED_REPORT;
LIS_INT lis_matrix_auto_session_solve_certified_real64(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,
    const double *rhs,double *solution,LIS_INT length,
    LIS_REAL physical_tol,LIS_INT count,const LIS_FALLBACK_STAGE *stages,
    LIS_INT fallback_budget,LIS_AUTO_CERTIFIED_REPORT *report);
LIS_INT lis_split_auto_session_solve_certified(
    LIS_SPLIT_AUTO_SESSION session,const double *rhs,double *solution,
    LIS_INT length,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *report);

/* Managed generic sparse session, owning view, matrix and AUTO state.
 * Bind creates a new topology; update changes only borrowed values.
 * A failed bind preserves the previous bound matrix. A dimension change
 * with incompatible installed layout metadata is rejected. Before any
 * equation renumbering (even same dimension), clear/rebuild that metadata.
 * External dependent spectral/affine sessions must be reset before bind,
 * reset or destroy. The matrix and solver accessors are borrowed.
 */
typedef struct LIS_SPARSE_AUTO_SESSION_STRUCT *LIS_SPARSE_AUTO_SESSION;
LIS_INT lis_sparse_auto_session_create(LIS_SPARSE_AUTO_SESSION *session);
LIS_INT lis_sparse_auto_session_bind(LIS_SPARSE_AUTO_SESSION session,
    const LIS_SPARSE_REAL64_DESC *desc);
LIS_INT lis_sparse_auto_session_update(LIS_SPARSE_AUTO_SESSION session,
    const double *values,const double *diagonal,const double *upper);
LIS_INT lis_sparse_auto_session_get_matrix(LIS_SPARSE_AUTO_SESSION session,LIS_MATRIX *matrix);
LIS_INT lis_sparse_auto_session_get_solver(LIS_SPARSE_AUTO_SESSION session,LIS_SOLVER *solver);
LIS_INT lis_sparse_auto_session_configure_class(LIS_SPARSE_AUTO_SESSION session,
    LIS_INT matrix_class,LIS_REAL tolerance,LIS_INT maxiter,LIS_INT restart);
LIS_INT lis_sparse_auto_session_solve(LIS_SPARSE_AUTO_SESSION session,
    const double *rhs,double *solution,LIS_INT length);
LIS_INT lis_sparse_auto_session_solve_many(LIS_SPARSE_AUTO_SESSION session,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_INT *completed);
LIS_INT lis_sparse_auto_session_solve_certified(LIS_SPARSE_AUTO_SESSION session,
    const double *rhs,double *solution,LIS_INT length,LIS_REAL physical_tol,
    LIS_INT count,const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *report);
LIS_INT lis_sparse_auto_session_get_report(LIS_SPARSE_AUTO_SESSION session,
    LIS_AUTO_REAL64_REPORT *report,size_t size);
LIS_INT lis_sparse_auto_session_set_workspace_limit(LIS_SPARSE_AUTO_SESSION session,size_t bytes);
LIS_INT lis_sparse_auto_session_begin_trial(LIS_SPARSE_AUTO_SESSION session);
LIS_INT lis_sparse_auto_session_commit_trial(LIS_SPARSE_AUTO_SESSION session);
LIS_INT lis_sparse_auto_session_rollback_trial(LIS_SPARSE_AUTO_SESSION session);
LIS_INT lis_sparse_auto_session_reset(LIS_SPARSE_AUTO_SESSION session);
void lis_sparse_auto_session_destroy(LIS_SPARSE_AUTO_SESSION session);

/* Geometry and contact metadata for either managed session. Metadata
 * input is copied/prepared by LIS; no pointers are retained. The equation
 * node indices are zero-based, signed 32/64-bit. DOF classes follow
 * lis_nullspace_candidates.h. Coordinates are interleaved XYZ.
 * The application must map constraints, numbering and coordinate frames.
 * A partition update compares labels before replacing solver state.
 * A NULL partition with count=0 clears the partition.
 */
#define LIS_FEA_GEOMETRY_DESC_VERSION 1u
typedef struct {
    uint32_t struct_size,version,index_bytes,reserved;
    int64_t equation_count,node_count;
    const void *equation_node;
    const int32_t *dof_class;
    const double *xyz,*reference_xyz;
    LIS_REAL relative_tolerance;
} LIS_FEA_GEOMETRY_DESC;
#define LIS_FEA_GEOMETRY_DESC_V1_SIZE \
    (offsetof(LIS_FEA_GEOMETRY_DESC,relative_tolerance)+sizeof(LIS_REAL))
LIS_INT lis_sparse_auto_session_prepare_geometry(LIS_SPARSE_AUTO_SESSION session,
    const LIS_FEA_GEOMETRY_DESC *geometry,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);
LIS_INT lis_split_auto_session_prepare_geometry(LIS_SPLIT_AUTO_SESSION session,
    const LIS_FEA_GEOMETRY_DESC *geometry,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);
LIS_INT lis_sparse_auto_session_set_partition(LIS_SPARSE_AUTO_SESSION session,
    int64_t count,uint32_t index_bytes,const void *labels);
LIS_INT lis_split_auto_session_set_partition(LIS_SPLIT_AUTO_SESSION session,
    int64_t count,uint32_t index_bytes,const void *labels);
/* Clear equation-layout-dependent exact/left/near bases, AMG basis and
 * contact labels before renumbering. This is a conservative invalidation,
 * not a transactional restoration of prior metadata. Other solver options
 * remain configured. Reinstall required metadata before the next solve. */
LIS_INT lis_sparse_auto_session_clear_layout(LIS_SPARSE_AUTO_SESSION session);
LIS_INT lis_split_auto_session_clear_layout(LIS_SPLIT_AUTO_SESSION session);
LIS_INT lis_split_auto_session_get_matrix(LIS_SPLIT_AUTO_SESSION session,LIS_MATRIX *matrix);

/* Sequential independent residual certification for each RHS.
 * Same layout/prefix-commit contract as solve_many_real64. reports is
 * optional; if supplied, nrhs entries are required, and only attempted
 * entries are written. Budget applies independently to each RHS.
 * Array spans, reports and completed must be mutually disjoint except
 * exact in-place rhs/solution with equal leading dimensions.
 */
LIS_INT lis_matrix_auto_session_solve_many_certified_real64(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *reports,LIS_INT *completed);
LIS_INT lis_split_auto_session_solve_many_certified(
    LIS_SPLIT_AUTO_SESSION session,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *reports,LIS_INT *completed);
LIS_INT lis_sparse_auto_session_solve_many_certified(
    LIS_SPARSE_AUTO_SESSION session,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *reports,LIS_INT *completed);


/* Managed certified A/P sessions (experimental, real64, single process).
 * Owns both sparse views, an immutable CSR snapshot of the preconditioning
 * source and the existing AUTO sequence solver. Numerical arrays are
 * borrowed until update/bind/destroy. P==NULL at bind uses A as the source
 * of the snapshot, not as the physical operator during preconditioner setup.
 * The application must publish every numerical change using update_a/p.
 * Bind both descriptors on topology changes; clear equation-dependent
 * metadata before renumbering. No concurrent access. The borrowed solver
 * may be configured but must not be destroyed or used for other solves.
 * Initial support follows the existing distinct-A/P GMRES/FGMRES path;
 * no FGCRO-DR, distributed sessions or new numeric factor-refresh algorithm.
 */
typedef struct LIS_FEA_AP_SESSION_STRUCT *LIS_FEA_AP_SESSION;
#define LIS_FEA_AP_REBUILD 1
#define LIS_FEA_AP_REUSE 2
/* A new snapshot with preserved scalar MFAMG aggregate maps. */
#define LIS_FEA_AP_REFRESH 3
/* First refresh decision in the last preflight-valid solve. These codes
 * complement the wrapper's REASON and first/final_action. */
#define LIS_FEA_MFAMG_REFRESH_NOT_REQUESTED 0
#define LIS_FEA_MFAMG_REFRESH_ACCEPTED 1
#define LIS_FEA_MFAMG_REFRESH_DISABLED 2
#define LIS_FEA_MFAMG_REFRESH_REBUILD_TRIGGER 3
#define LIS_FEA_MFAMG_REFRESH_COUNT_LIMIT 4
#define LIS_FEA_MFAMG_REFRESH_ZERO_DRIFT 5
#define LIS_FEA_MFAMG_REFRESH_STEP_DRIFT 6
#define LIS_FEA_MFAMG_REFRESH_CUMULATIVE_DRIFT 7
#define LIS_FEA_MFAMG_REFRESH_SOLVER_KIND 8
#define LIS_FEA_MFAMG_REFRESH_MANAGED_STATE 9
#define LIS_FEA_MFAMG_REFRESH_SEQUENCE_STATE 10
#define LIS_FEA_MFAMG_REFRESH_CONFIGURATION 11
#define LIS_FEA_MFAMG_REFRESH_GENERATION 12
#define LIS_FEA_MFAMG_REFRESH_HIERARCHY 13
#define LIS_FEA_MFAMG_REFRESH_PATTERN 14
#define LIS_FEA_MFAMG_REFRESH_ERROR 15
#define LIS_FEA_AP_REASON_NONE 0
/* INITIAL also covers rebind, rollback and successful invalidation. */
#define LIS_FEA_AP_REASON_INITIAL 1
#define LIS_FEA_AP_REASON_DISABLED 2
#define LIS_FEA_AP_REASON_AGE 3
#define LIS_FEA_AP_REASON_PATTERN 4
#define LIS_FEA_AP_REASON_DRIFT 5
#define LIS_FEA_AP_REASON_ITERATIONS 6
#define LIS_FEA_AP_REASON_RETRY 7
/* Initial unreleased experimental layout. Build clients against the
 * matching library headers. struct_size/version are output metadata, not
 * a negotiated buffer size or compatibility with earlier draft layouts. */
#define LIS_FEA_AP_REPORT_VERSION 1u
typedef struct {
    uint32_t struct_size,version;
    LIS_INT return_code,first_status,attempts,first_action,final_action,reason;
    LIS_INT snapshot_reuses,rebuild_next,output_committed,diagnostics_available;
    LIS_REAL relative_drift,physical_residual;
    LIS_SOLVE_REPORT solver;
    LIS_SEQUENCE_DIAGNOSTICS sequence;
    LIS_INT first_certificate_checked,first_certificate_status;
    LIS_INT certificate_checked,certificate_status;
} LIS_FEA_AP_REPORT;

LIS_INT lis_fea_ap_session_create(LIS_FEA_AP_SESSION *session);
LIS_INT lis_fea_ap_session_bind(LIS_FEA_AP_SESSION session,
    const LIS_SPARSE_REAL64_DESC *a,const LIS_SPARSE_REAL64_DESC *p);
LIS_INT lis_fea_ap_session_get_solver(LIS_FEA_AP_SESSION session,LIS_SOLVER *solver);
/* Non-mutating option preflight; may be called before bind, and again
 * after installing required geometry/basis. NOT_IMPLEMENTED indicates
 * unsupported build or solver policy; ILL_ARG indicates invalid or missing
 * required configuration. Before bind, matrix-dependent eligibility cannot
 * be checked. Solve repeats preflight and validates the bound matrices. */
LIS_INT lis_fea_ap_session_check_config(LIS_FEA_AP_SESSION session);
LIS_INT lis_fea_ap_session_update_a(LIS_FEA_AP_SESSION session,
    const double *values,const double *diagonal,const double *upper);
LIS_INT lis_fea_ap_session_update_p(LIS_FEA_AP_SESSION session,
    const double *values,const double *diagonal,const double *upper);
/* max_reuses=0 (default) rebuilds every solve. Otherwise reuse is allowed
 * for at most max_reuses successful solves after construction, with exact
 * matching CSR pattern and relative Frobenius value drift <= max_drift.
 * max_iterations=0 disables the optional iteration guard; exceeding it
 * after a certified solve requests a rebuild on the next call.
 * These are snapshot decisions, not a guarantee of native factor reuse.
 */
LIS_INT lis_fea_ap_session_set_reuse_policy(LIS_FEA_AP_SESSION session,
    LIS_INT max_reuses,LIS_REAL max_drift,LIS_INT max_iterations);
/* Optional frozen-aggregation scalar MFAMG refresh (default disabled).
 * At an age/drift rebuild trigger, nonzero drift within max_drift may
 * qualify, up to max_refreshes since the last wrapper full rebuild.
 * The same max_drift also caps a conservative accumulated relative
 * drift estimate from that rebuild (not just successive snapshots).
 * Zero drift at age expiry still requests a full rebuild.
 * Requires enabled ordinary reuse and the native scalar refresh path.
 * Unsupported cases rebuild; errors in numeric refresh retire state.
 * Policy changes are not allowed in an active trial.
 */
LIS_INT lis_fea_ap_session_set_mfamg_refresh_policy(LIS_FEA_AP_SESSION session,
    LIS_INT max_refreshes,LIS_REAL max_drift);
/* Completed refreshes since last wrapper full rebuild/invalidation, plus
 * wall seconds in the native refresh helper on the last preflight-valid
 * solve (including declined/failed checks). The latter is not included in
 * the ordinary solver report's setup/iteration timing. */
LIS_INT lis_fea_ap_session_get_mfamg_refresh_info(LIS_FEA_AP_SESSION session,
    LIS_INT *refreshes,double *last_seconds);
/* Separate diagnostics preserve the existing report ABI. decision records
 * the first refresh decision, even if a subsequent solve retries with a
 * full rebuild. retained_bound is the current accumulated drift estimate
 * (zero after full rebuild/invalidation); candidate_bound is the estimate
 * evaluated at the last preflight-valid solve, infinity when not evaluated.
 * Both describe the snapshot/aggregation relation, not the physical A
 * or forward error. The caller supplies three distinct output pointers. */
LIS_INT lis_fea_ap_session_get_mfamg_refresh_diagnostics(LIS_FEA_AP_SESSION session,
    LIS_INT *decision,LIS_REAL *retained_bound,LIS_REAL *candidate_bound);
/* Optional caller-provided initial guess (NULL: zero); existing AUTO decides
 * whether to keep it. Arrays may alias each other but not the report or
 * borrowed matrix values. Solution is committed only on independent
 * certification against current A. A rejected reused or refreshed snapshot
 * may trigger one full-rebuild retry only on MAXITER/BREAKDOWN, including those
 * returned by the independent physical certificate. API/OOM errors do not
 * retry. Native sequence recovery remains bounded independently.
 * Report covers the last wrapper attempt; first_status is meaningful
 * when attempts>0, and each certificate status only when its corresponding
 * checked flag is true. Drift is infinity if not measured/representable.
 * Report must be disjoint from all arrays and use the exact linked layout.
 * Both diagnostic records are zeroed if diagnostics_available is false.
 * The current P CSR cache, owned snapshot and three temporary vectors are
 * additional memory; during rebuild old and replacement snapshots coexist.
 * Global tracked payload limit applies where tracked.
 */
LIS_INT lis_fea_ap_session_solve_certified(LIS_FEA_AP_SESSION session,
    const double *rhs,const double *initial,double *solution,LIS_INT length,
    LIS_REAL physical_tol,LIS_FEA_AP_REPORT *report);
LIS_INT lis_fea_ap_session_prepare_geometry(LIS_FEA_AP_SESSION session,
    const LIS_FEA_GEOMETRY_DESC *geometry,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);
LIS_INT lis_fea_ap_session_set_partition(LIS_FEA_AP_SESSION session,
    int64_t count,uint32_t index_bytes,const void *labels);
LIS_INT lis_fea_ap_session_clear_layout(LIS_FEA_AP_SESSION session);
/* Begin marks a non-nesting trial; commit clears the marker and retains
 * the current numerical state, age and iteration guard. Destroy in a trial
 * releases all owned state without committing/restoring application data. */
LIS_INT lis_fea_ap_session_begin_trial(LIS_FEA_AP_SESSION session);
LIS_INT lis_fea_ap_session_commit_trial(LIS_FEA_AP_SESSION session);
/* Rollback discards all numerical snapshots and factors but preserves bound
 * sparse topology. Application restores values and calls update_a/p.
 * No nested trials or bind/layout changes during a trial.
 */
LIS_INT lis_fea_ap_session_rollback_trial(LIS_FEA_AP_SESSION session);
void lis_fea_ap_session_destroy(LIS_FEA_AP_SESSION session);

#ifdef __cplusplus
}
#endif

#endif
