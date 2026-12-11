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

#define LIS_FEA_ANALYSIS_UNKNOWN             0
#define LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE 1
#define LIS_FEA_ANALYSIS_OTHER               2

#define LIS_FEA_CONTACT_UNKNOWN              0
#define LIS_FEA_CONTACT_NONE                 1
#define LIS_FEA_CONTACT_FRICTIONLESS         2
#define LIS_FEA_CONTACT_OTHER                3

#define LIS_FEA_PROFILE_KEEP                 0
#define LIS_FEA_PROFILE_MFAMG                1
#define LIS_FEA_PROFILE_CA_MFAMG             2

typedef struct
{
    LIS_INT requested;
    LIS_INT analysis;
    LIS_INT contact;
    LIS_INT n;                       /* equation count; zero if unknown */
    LIS_INT basis_count;             /* validated AMG interpolation vectors */
    LIS_INT partition_count;         /* validated local DOF labels, not parts */
    LIS_INT explicit_options;        /* application/user overrides: 0 or 1 */
    LIS_INT symmetric_psd;            /* caller-confirmed PSD tangent: 0 or 1 */
    LIS_INT cpu_serial_fp64_csr;       /* confirmed CPU/owned CSR/FP64: 0 or 1 */
} LIS_FEA_PROFILE_INPUT;

typedef struct
{
    LIS_INT profile;
    const char *reason;               /* immutable diagnostic string */
    const char *options;              /* immutable option text, NULL for KEEP */
} LIS_FEA_PROFILE_DECISION;

/*
 * A zero-initialized input is safely OFF. Invalid enums, flags or counts
 * return LIS_ERR_ILL_ARG without changing *decision. Valid requests return
 * LIS_SUCCESS, including KEEP. Returned strings have static lifetime.
 * Counts describe caller-validated metadata, not a certificate issued by LIS.
 *
 * The experimental CPU candidates use FGCRO-DR + MFAMG or CA-MFAMG.
 * The caller must bind the actual basis, partition and exact/left/near
 * nullspaces, preserve its own runtime controls, and check compatibility
 * before solving. No predictor, RHS policy, fallback or refresh is applied.
 */
extern LIS_INT lis_fea_select_profile(
    const LIS_FEA_PROFILE_INPUT *input,
    LIS_FEA_PROFILE_DECISION *decision);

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
