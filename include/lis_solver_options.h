/* Transactional solver option-profile and runtime helpers. */

#ifndef __LIS_SOLVER_OPTIONS_H__
#define __LIS_SOLVER_OPTIONS_H__

#include "lis.h"

#ifdef __cplusplus
extern "C"
{
#endif

/*
 * Opt-in FEA profile selection. The application supplies the analysis and
 * potential-contact class; neither is inferred from CSR sparsity or the
 * number of currently active contact constraints.
 *
 * KEEP means that the application retains its existing solver policy.
 * Selection is read-only: it neither configures a solver nor certifies
 * the tangent matrix, basis, convergence, or physical equilibrium.
 */
#define LIS_FEA_PROFILE_OFF                  0
#define LIS_FEA_PROFILE_AUTO_V2              1
#define LIS_FEA_PROFILE_AUTO_V3              2
#define LIS_FEA_PROFILE_AUTO_V4              3
#define LIS_FEA_PROFILE_AUTO_V5              4
#define LIS_FEA_PROFILE_AUTO_V6              5

#define LIS_FEA_ANALYSIS_UNKNOWN             0
#define LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE 1
#define LIS_FEA_ANALYSIS_OTHER               2
#define LIS_FEA_ANALYSIS_LINEAR_STRUCTURE    3

#define LIS_FEA_CONTACT_UNKNOWN              0
#define LIS_FEA_CONTACT_NONE                 1
#define LIS_FEA_CONTACT_FRICTIONLESS         2
#define LIS_FEA_CONTACT_OTHER                3
#define LIS_FEA_CONTACT_FRICTION             4

#define LIS_FEA_PROFILE_KEEP                 0
#define LIS_FEA_PROFILE_MFAMG                1
#define LIS_FEA_PROFILE_CA_MFAMG              2
#define LIS_FEA_PROFILE_MFAMG_SA              3
#define LIS_FEA_PROFILE_KKT_AMG               4
#define LIS_FEA_PROFILE_MFAMG_SA_FGMRES       5

/* Stable reason strings for this API version. */
#define LIS_FEA_REASON_OFF                         "off"
#define LIS_FEA_REASON_EXPLICIT_OPTIONS            "explicit-options"
#define LIS_FEA_REASON_ANALYSIS                    "analysis"
#define LIS_FEA_REASON_CONTACT_CLASS               "contact-class"
#define LIS_FEA_REASON_OPERATOR_CLASS              "operator-class"
#define LIS_FEA_REASON_BACKEND_OR_LAYOUT           "backend-or-layout"
#define LIS_FEA_REASON_BUILD                       "build"
#define LIS_FEA_REASON_DIMENSION                   "dimension"
#define LIS_FEA_REASON_AMG_BASIS                   "amg-basis"
#define LIS_FEA_REASON_CONTACT_PARTITION           "contact-partition"
#define LIS_FEA_REASON_FRICTIONLESS_CONTACT        "frictionless-contact"
#define LIS_FEA_REASON_FRICTION_CONTACT            "friction-contact"
#define LIS_FEA_REASON_NONLINEAR_NO_CONTACT        "nonlinear-no-contact"
#define LIS_FEA_REASON_LINEAR_NO_CONTACT           "linear-no-contact"
#define LIS_FEA_REASON_KKT_OPERATOR                 "kkt-operator"
#define LIS_FEA_REASON_KKT_PROFILE                  "kkt-profile"
#define LIS_FEA_REASON_KKT_AMG                      "symmetric-kkt-amg"

typedef struct
{
    size_t struct_size;              /* set to sizeof(LIS_FEA_PROFILE_INPUT) */
    LIS_INT requested;
    LIS_INT analysis;
    LIS_INT contact;
    LIS_INT n;                       /* equation count; zero if unknown */
    LIS_INT basis_count;             /* validated AMG interpolation vectors */
    LIS_INT partition_count;         /* validated local DOF labels, not parts */
    LIS_INT explicit_options;        /* application/user overrides: 0 or 1 */
    LIS_INT symmetric_psd;            /* caller-confirmed PSD tangent: 0 or 1 */
    LIS_INT cpu_serial_fp64_csr;      /* confirmed CPU/owned CSR/FP64: 0 or 1 */
} LIS_FEA_PROFILE_INPUT;

typedef struct
{
    LIS_INT profile;
    const char *reason;               /* immutable diagnostic string */
    const char *options;              /* immutable option text, NULL for KEEP */
} LIS_FEA_PROFILE_DECISION;

/*
 * Zero-initialize the input, then set struct_size to sizeof(input).
 * All remaining zero fields select OFF. The size is checked before any
 * other input field is read. Unsupported sizes, invalid enums, flags or
 * counts return LIS_ERR_ILL_ARG without changing *decision, even for OFF.
 * Valid requests return LIS_SUCCESS, including KEEP. Returned strings have
 * static lifetime; reason strings use the stable LIS_FEA_REASON_* constants.
 * The decision layout is fixed for this API version; incompatible layout
 * changes require a new entry point.
 * Counts describe caller-validated metadata, not a certificate issued by LIS.
 *
 * The experimental CPU candidates use FGCRO-DR + MFAMG or CA-MFAMG.
 * The caller must bind the actual basis, partition and exact/left/near
 * nullspaces, preserve its own runtime controls, and check compatibility
 * before solving. In particular, PSD does not imply invertibility: the
 * host must validate exact/left nullspaces and RHS compatibility for a
 * singular tangent. No predictor, RHS policy, fallback or refresh is applied.
 *
 * AUTO_V3 decides like AUTO_V2 with one exception: with basis_count equal to 6
 * it returns MFAMG_SA, CG with smoothed-aggregation MFAMG, without contact and
 * with frictionless contact. It finds stiff contact springs in the matrix and
 * needs no partition; partition_count is not evaluated then. By requesting AUTO_V3 the caller states that the equations are
 * displacements of a solid, up to three per mesh node, that the six vectors
 * are its rigid body modes, and that the tangent is positive definite, not
 * only semidefinite. Bind the modes and the node map, for instance with
 * lis_solver_prepare_amg_rigid_body_basis(). An indefinite tangent is
 * reported as LIS_BREAKDOWN; the AUTO_V2 candidate remains available then.
 *
 * AUTO_V4 decides like AUTO_V3 with these differences:
 * - Every candidate has -conv_cond nrm2_b: the tolerance is relative to b, so
 *   a good initial guess saves iterations. From zero nothing changes.
 * - MFAMG_SA is returned for 6 to 16 vectors, for instance the rigid body and
 *   bending modes of lis_solver_prepare_amg_curved_shell_basis().
 * - Without contact MFAMG_SA has -mfamg_sa_refresh 2: when few rows of the
 *   tangent change, only the affected part of the hierarchy is recomputed.
 *
 * AUTO_V6 decides like AUTO_V4, or AUTO_V5 in lis_fea_select_profile_v5(), and
 * accepts LIS_FEA_CONTACT_FRICTION; for earlier versions that class is like OTHER.
 * Friction makes the tangent unsymmetric. Under the conditions of MFAMG_SA, but
 * for any symmetric_psd, the candidate is MFAMG_SA_FGMRES: FGMRES with the same
 * preconditioner. With symmetric_psd=1, e.g. while all nodes stick, it is MFAMG_SA.
 * Contact without friction keeps its class.
 *
 * LINEAR_STRUCTURE, a linear static analysis, gets the candidates of
 * NONLINEAR_STRUCTURE from every version; without contact the reason is
 * LINEAR_NO_CONTACT. MFAMG_SA also suits lis_solve_sequence_block(), which
 * solves several load cases together.
 */
extern LIS_INT lis_fea_select_profile(
    const LIS_FEA_PROFILE_INPUT *input,
    LIS_FEA_PROFILE_DECISION *decision);

/* V5 extends, rather than enlarges, the old ABI. The old selector treats
 * AUTO_V5 like AUTO_V4; only this entry point can select KKT AMG.
 * Initialize both size fields. kkt_primal=0 delegates to the old policy.
 * Otherwise the caller explicitly supplies a contiguous primal split
 * and confirms the mode-3 assumptions: symmetric [K G^T; G -C],
 * positive K diagonal, PSD K, nonnegative C diagonal, positive Schur
 * weights, and constraints eliminating every K null mode. Never infer
 * these properties from matrix shape, contact labels or symmetry alone.
 * The basis has whole-system length and zero multiplier entries.
 *
 * Set kkt_block_size=0 for scalar aggregation (or a supplied node map),
 * or explicitly 1..16; kkt_max_nnz=0 disables the optional fill cap.
 * The result owns its complete option text; an empty string means KEEP.
 * No allocation, mutable static buffer, CPU/GPU selection or solver
 * configuration is performed. Invalid input leaves the result unchanged.
 * The host must bind the actual basis and choose AUTO sequence policy
 * to obtain numerical refresh. Keep separate physical residual checks. */
#define LIS_FEA_PROFILE_OPTIONS_CAPACITY 512
typedef struct
{
    size_t struct_size;
    LIS_FEA_PROFILE_INPUT common;
    LIS_INT kkt_primal;
    LIS_INT kkt_compatible;       /* caller-confirmed mode-3 assumptions, 0/1 */
    LIS_INT kkt_block_size;       /* 0 selects scalar/node-map default */
    LIS_INT kkt_max_nnz;
} LIS_FEA_PROFILE_INPUT_V5;

typedef struct
{
    LIS_INT profile;
    const char *reason;           /* immutable diagnostic string */
    char options[LIS_FEA_PROFILE_OPTIONS_CAPACITY];
} LIS_FEA_PROFILE_DECISION_V5;

extern LIS_INT lis_fea_select_profile_v5(
    const LIS_FEA_PROFILE_INPUT_V5 *input,
    LIS_FEA_PROFILE_DECISION_V5 *decision);

/*
 * Replace the complete text-configurable solver option profile.
 *
 * Unlike lis_solver_set_option(), which updates only options present in the
 * supplied string, this routine starts from LIS defaults, applies the string,
 * and then installs the resulting options/parameters on the target solver.
 *
 * Application-owned solver configuration that is not part of the option text
 * (callbacks, exact/left/near nullspaces, sequence policy, thread override and
 * half-storage policy) is preserved.  Solver work, sequence preconditioner and
 * recycle state are invalidated before the new profile becomes active.
 */
extern LIS_INT lis_solver_set_option_replace(
    const char *text,
    LIS_SOLVER solver);

/*
 * Replace the complete text-configurable solver profile only when
 * its effective options or parameters differ from the active profile.
 * An equivalent replacement preserves reusable solver state.
 */
extern LIS_INT lis_solver_set_option_replace_if_changed(
    const char *text,
    LIS_SOLVER solver,
    LIS_INT *changed);

/*
 * Typed solve-time controls.  These values are read for each solve and do not
 * change solver work dimensions or invalidate persistent preconditioner state.
 * Tolerance must be finite and non-negative; zero is accepted to retain
 * the underlying LIS solver-option semantics. Maximum iterations may be
 * zero (zero permitted iterations) but cannot be negative.
 */
extern LIS_INT lis_solver_set_tolerance(
    LIS_SOLVER solver,
    LIS_REAL tolerance);

extern LIS_INT lis_solver_get_tolerance(
    LIS_SOLVER solver,
    LIS_REAL *tolerance);

extern LIS_INT lis_solver_set_maxiter(
    LIS_SOLVER solver,
    LIS_INT maxiter);

extern LIS_INT lis_solver_get_maxiter(
    LIS_SOLVER solver,
    LIS_INT *maxiter);

/*
 * Compact snapshot of diagnostics already exposed by individual getters.
 * Time fields intentionally use double to match lis_solver_get_timeex().
 * Before any solve, values reflect the initialized solver state. After a
 * failed solve, status is the most recent return status and other fields
 * are whatever the underlying solver getters currently report; they do
 * not assert successful convergence.
 */
typedef struct
{
    LIS_INT status;
    LIS_INT iterations;
    LIS_INT iterations_double;
    LIS_INT iterations_quad;
    LIS_REAL residual_norm;
    double time;
    double iteration_time;
    double preconditioner_time;
    double preconditioner_create_time;
    double preconditioner_iteration_time;
} LIS_SOLVE_REPORT;

extern LIS_INT lis_solver_get_report(
    LIS_SOLVER solver,
    LIS_SOLVE_REPORT *report);

#ifdef __cplusplus
}
#endif

#endif
