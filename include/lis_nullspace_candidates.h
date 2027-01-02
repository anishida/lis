/* Copyright (C) 2005 The Scalable Software Infrastructure Project.
 *
 * Generic exact/near-nullspace candidate classification.
 */
#ifndef LIS_NULLSPACE_CANDIDATES_H
#define LIS_NULLSPACE_CANDIDATES_H

#include "lis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Bind accepted near-null directions to the solver. */
#define LIS_NULLSPACE_CANDIDATE_BIND_NEAR          0x01
/*
 * Also test right-exact directions against A^H and bind those that are
 * exact on the left. This flag does not accept a separate left-candidate
 * set; it only derives a left basis from the same candidates supplied for
 * right-side classification.
 */
#define LIS_NULLSPACE_CANDIDATE_BIND_LEFT          0x02
/* Include exact directions in the near-nullspace basis as well. */
#define LIS_NULLSPACE_CANDIDATE_NEAR_INCLUDE_EXACT 0x04

typedef struct LIS_NULLSPACE_CANDIDATE_DIAGNOSTICS_STRUCT
{
    LIS_INT input_count;
    LIS_INT independent_count;
    LIS_INT exact_count;
    LIS_INT near_count;
    LIS_INT left_exact_count;

    LIS_REAL operator_scale;
    LIS_REAL max_exact_defect;
    LIS_REAL max_near_defect;
}
LIS_NULLSPACE_CANDIDATE_DIAGNOSTICS;

typedef struct LIS_COMPONENT_NULLSPACE_DIAGNOSTICS_STRUCT
{
    LIS_INT component_count;
    LIS_INT localized_candidate_count;
    LIS_NULLSPACE_CANDIDATE_DIAGNOSTICS classifier;
}
LIS_COMPONENT_NULLSPACE_DIAGNOSTICS;

/*
 * Classify application-provided candidate vectors into exact and near
 * nullspace directions.
 *
 * The candidates are orthogonalized within each group, transformed by A,
 * and rotated by a small one-sided Jacobi SVD-like process so that their
 * scaled defects can be tested independently. groups may be NULL, in which
 * case all candidates belong to one group. Otherwise groups[i] identifies
 * the independent candidate group for candidates[i].
 *
 * operator_scale is an application-supplied positive scale for A. The
 * classification defects are ||A q||_2 / operator_scale. Therefore
 * exact_tolerance and near_tolerance are dimensionless relative tolerances,
 * not absolute matrix norms. near_tolerance must be at least
 * exact_tolerance.
 *
 * Exact directions are bound with lis_solver_set_nullspace(). When
 * LIS_NULLSPACE_CANDIDATE_BIND_NEAR is set, accepted near directions are
 * bound with lis_solver_set_near_nullspace(). When
 * LIS_NULLSPACE_CANDIDATE_BIND_LEFT is set, each right-exact direction is
 * additionally tested with ||A^H q||_2 / operator_scale and the accepted
 * subset is bound as the left nullspace.
 */
LIS_INT lis_solver_classify_nullspace_candidates(
    LIS_MATRIX A,
    LIS_SOLVER solver,
    LIS_INT nvec,
    LIS_VECTOR candidates[],
    const LIS_INT groups[],
    LIS_REAL operator_scale,
    LIS_REAL exact_tolerance,
    LIS_REAL near_tolerance,
    LIS_INT flags,
    LIS_NULLSPACE_CANDIDATE_DIAGNOSTICS *diagnostics);

/*
 * Split global candidates over weakly connected matrix components and pass
 * the resulting nonzero component-local candidates through the generic
 * classifier above.  This is useful when applications know a small global
 * candidate basis but disconnected matrix components must receive independent
 * nullspace directions.
 *
 * The initial implementation is intentionally serial, matching
 * lis_matrix_connected_components().
 */
LIS_INT lis_solver_classify_component_nullspace_candidates(
    LIS_MATRIX A,
    LIS_SOLVER solver,
    LIS_INT nvec,
    LIS_VECTOR candidates[],
    LIS_REAL graph_drop_tolerance,
    LIS_REAL operator_scale,
    LIS_REAL exact_tolerance,
    LIS_REAL near_tolerance,
    LIS_INT flags,
    LIS_COMPONENT_NULLSPACE_DIAGNOSTICS *diagnostics);

/* Generic interpolation-mode preparation, independent of A*q defects. */
/* Version 1 is the stable prefix for sized diagnostics. */
#define LIS_AMG_BASIS_DIAGNOSTICS_VERSION 1u
typedef struct LIS_AMG_BASIS_DIAGNOSTICS_STRUCT
{
    uint32_t struct_size,version;
    LIS_INT input_count;
    LIS_INT group_count;
    LIS_INT accepted_count;
    LIS_INT zero_count;
    LIS_INT dependent_count;
} LIS_AMG_BASIS_DIAGNOSTICS;
#define LIS_AMG_BASIS_DIAGNOSTICS_V1_SIZE \
    (offsetof(LIS_AMG_BASIS_DIAGNOSTICS,dependent_count)+sizeof(LIS_INT))

/* Normalize and remove dependent candidates by two-pass modified
 * Gram-Schmidt. Groups are processed in first-occurrence order; rank is
 * global, so overlapping groups cannot install duplicate directions.
 * Disjoint supports remain disjoint. No matrix-vector products or
 * exact/near classification are performed. The matrix supplies layout only.
 * Serial default-precision vectors are currently supported.
 * 0 < relative_tolerance < 1 is required. Input vectors are not modified.
 * A nonempty accepted basis is installed transactionally through
 * lis_solver_set_amg_coarse_basis. If all candidates are zero/dependent,
 * return LIS_BREAKDOWN without changing the prior basis. Diagnostics are
 * published on success or this all-rejected result, otherwise unchanged.
 * Retire caller-owned preconditioners before calling. */
LIS_INT lis_solver_prepare_amg_coarse_basis(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR candidates[],
    const LIS_INT groups[],LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);
/* Size-aware form: v1 minimum, copy only available bytes. NULL is allowed. */
LIS_INT lis_solver_prepare_amg_coarse_basis_ex(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR candidates[],
    const LIS_INT groups[],LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics,size_t diagnostics_size);

/*
 * Explicit equation-to-geometry descriptor for conventional global
 * Cartesian rigid-body interpolation modes. Node IDs are zero-based;
 * xyz has 3*node_count entries, interleaved by node. Each local equation
 * has a node index and a DOF class (-1 excluded, 0..2 translations XYZ,
 * 3..5 infinitesimal rotations XYZ). Excluded equations receive zeros
 * and their node index is ignored. Optional reference_xyz is the origin
 * for rotations; NULL uses the coordinate origin.
 * Constructs translations and omega cross (r-reference), with unit
 * angular DOFs for the rotational modes, then delegates to the existing
 * rank-revealing AMG basis preparation. Does not infer exact nullspace,
 * constraints, equation numbering, units or DOF axes. Inputs are borrowed
 * only during the call. Single-process layouts; the previous basis is
 * preserved on invalid input or all-rejected candidates.
 */
#define LIS_AMG_DOF_EXCLUDED (-1)
#define LIS_AMG_DOF_TX 0
#define LIS_AMG_DOF_TY 1
#define LIS_AMG_DOF_TZ 2
#define LIS_AMG_DOF_RX 3
#define LIS_AMG_DOF_RY 4
#define LIS_AMG_DOF_RZ 5
LIS_INT lis_solver_prepare_amg_rigid_body_basis(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,
    const double *reference_xyz,LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);

/* Displacement solids with unit or scaled normals[3*node_count] and
 * signed offsets[node_count] from the midsurface. TX, TY, TZ or EXCLUDED.
 * Six rigid and six quadratic candidates. Preserve the existing node map. */
LIS_INT lis_solver_prepare_amg_curved_shell_basis(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,
    const double *normals,const double *offsets,
    const double *reference_xyz,LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);

/* Choose the smallest true residual. choice: 0 current x, 1 zero,
 * 2 previous, 3 twice previous minus older. Use distinct history vectors.
 * Solve with -conv_cond nrm2_b: the default test is relative to the initial
 * residual, so a better guess would only tighten it. */
LIS_INT lis_solver_predict_newton(
    LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,LIS_VECTOR previous,
    LIS_VECTOR older,LIS_INT *choice);

/* After a certified GCRO-DR sequence solve, promote independent physical
 * directions to an explicit basis with at most max_modes (1..16) columns. */
LIS_INT lis_solver_recycle_mfamg_basis(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_INT max_modes,LIS_REAL relative_tolerance,
    LIS_INT *added);

/* Calibrate on two assembled serial CSR tangents with identical pattern.
 * Times private probes with CG, GMRES, FGMRES or GCRO-DR. The current setup is kept unless another
 * one takes at least 20 % less time. On success install the chosen prefix
 * (min_modes or full), degree (1..max_degree) and refresh policy (0..2). */
LIS_INT lis_solver_tune_mfamg(
    LIS_MATRIX first,LIS_MATRIX second,LIS_VECTOR b,LIS_SOLVER solver,
    LIS_INT min_modes,LIS_INT max_degree,LIS_INT *modes,LIS_INT *degree,LIS_INT *refresh);

/* Flat shell modeled with displacement-only solid elements. Same geometry
 * layout as above, with TX, TY, TZ or EXCLUDED only. normal[3] must be finite
 * and nonzero. Choose reference_xyz on the midsurface (NULL means zero).
 * Adds three quadratic bending fields to the six rigid candidates and filters
 * dependent modes. Preserves the caller's node map, including paired faces.
 * Single process. No change to solver options or exact nullspace. */
LIS_INT lis_solver_prepare_amg_shell_basis(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,
    const double *reference_xyz,const double *normal,LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics);

/* Call after lis_solve_sequence and before changing A or the solution.
 * For unscaled smoothed-aggregation MFAMG, append at most one independent
 * correction after a certified solve above iteration_budget. max_modes
 * includes the original basis and must be in [1,16]. A successful addition
 * resets the sequence cache and per-call diagnostics. Read these first.
 * No change to solver options, node labels or exact nullspace. */
LIS_INT lis_solver_enrich_mfamg_basis(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_VECTOR correction,
    LIS_INT iteration_budget,LIS_INT max_modes,LIS_REAL relative_tolerance);

/* Try one previously certified correction in a serial MFAMG solve with CG,
 * GMRES, FGMRES, GCRO-DR or FGCRO-DR.
 * Requires 1..15 explicit columns. Zero disables either cost limit.
 * A slow certified solve keeps x and restores the original basis. Numerical
 * failure retries once from the original x. Check API and solver status. */
#define LIS_MFAMG_TRIAL_SKIPPED  0
#define LIS_MFAMG_TRIAL_ACCEPTED 1
#define LIS_MFAMG_TRIAL_RESTORED 2
#define LIS_MFAMG_TRIAL_RETRIED  3
LIS_INT lis_solve_sequence_mfamg_trial(
    LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,LIS_SOLVER solver,
    LIS_VECTOR snapshot,LIS_REAL relative_tolerance,LIS_INT iteration_limit,
    double seconds_limit,LIS_INT *outcome);

/* Return the dimension of the exact right-nullspace currently bound. */
LIS_INT lis_solver_get_nullspace_dim(
    LIS_SOLVER solver,
    LIS_INT *nvec);

/* Copy one exact right-nullspace vector into an application vector. */
LIS_INT lis_solver_copy_nullspace_vector(
    LIS_SOLVER solver,
    LIS_INT index,
    LIS_VECTOR vector);

/*
 * Rigid body modes of every part of a model, for the classifiers above and for
 * lis_solver_prepare_amg_coarse_basis(). Geometry as for
 * lis_solver_prepare_amg_rigid_body_basis().
 *
 * part[A->n] labels the part of every equation. A negative label skips the equation
 * and its geometry. Labels need not be
 * consecutive. NULL means one part. A mode is zero outside its part, and rotations refer
 * to the center of the part. Modes that vanish or depend on others of the part are left
 * out, e.g. the rotation of a single node. The modes of a part are orthonormal.
 *
 * modes[max_modes] receives vectors that the caller destroys, group[max_modes], or NULL,
 * the number of the part in the order of the first equation. Six modes per part are
 * always enough. More than max_modes: LIS_ERR_ILL_ARG. On error no vector is returned.
 */
LIS_INT lis_rigid_body_modes(
    LIS_MATRIX A,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,const LIS_INT *part,
    LIS_INT max_modes,LIS_VECTOR modes[],LIS_INT group[],LIS_INT *mode_count);

typedef struct LIS_RIGID_BODY_DIAGNOSTICS_STRUCT
{
    LIS_INT part_count;            /* given, or components of the matrix */
    LIS_INT candidate_count;
    LIS_REAL operator_norm;        /* infinity norm of A */
    LIS_NULLSPACE_CANDIDATE_DIAGNOSTICS classifier;
} LIS_RIGID_BODY_DIAGNOSTICS;

/*
 * Find the rigid body modes that A leaves free and bind them to the solver, in one call:
 * lis_rigid_body_modes(), classification with the infinity norm of A as scale, and the
 * policy for the right-hand side.
 *
 * part: as above. NULL means the connected components of the matrix graph. Give labels
 * when something weak, such as contact springs, connects the parts. At most
 * LIS_RIGID_BODY_MAX_PARTS parts.
 *
 * flags, exact_tolerance and near_tolerance as for lis_solver_classify_nullspace_candidates.
 * With free left modes the solver projects the right-hand side
 * (LIS_RHS_POLICY_PROJECT); otherwise the policy is LIS_RHS_POLICY_ASSUME_COMPATIBLE.
 * rhs_tolerance is the compatibility tolerance. A structure without free modes clears
 * the modes of the solver. The interpolation basis of MFAMG is not changed.
 *
 * diagnostics may be NULL. To test a matrix only, use a temporary solver.
 * lis_solver_build_nullspace_lift() gives the motion that a soft support would allow.
 */
#define LIS_RIGID_BODY_MAX_PARTS 64
LIS_INT lis_solver_bind_rigid_body_nullspace(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,const LIS_INT *part,
    LIS_REAL exact_tolerance,LIS_REAL near_tolerance,LIS_REAL rhs_tolerance,LIS_INT flags,
    LIS_RIGID_BODY_DIAGNOSTICS *diagnostics);

#ifdef __cplusplus
}
#endif

#endif
