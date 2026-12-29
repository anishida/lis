/* Optional real-double, single-process CSR sequence driver. */
#ifndef LIS_ADAPTIVE_H
#define LIS_ADAPTIVE_H
#include "lis.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct lis_adaptive_session lis_adaptive_session;
#define LIS_ADAPT_SPD         1  /* caller guarantees symmetry and positive definiteness */
#define LIS_ADAPT_MIXED       2  /* binary16 storage, float sweeps, double verification */
#define LIS_ADAPT_ORDER       4  /* compare total index span before accepting a permutation */
#define LIS_ADAPT_FIRST_TOUCH 8  /* static OpenMP first writes */
#define LIS_ADAPT_OFFLOAD    16  /* requires MIXED and an OpenMP target */
#define LIS_ADAPT_CONDENSE   32  /* discover internal blocks of up to 16 unknowns */
#define LIS_ADAPT_HISTORY    64  /* reuse successful strategy on the same pattern */
#define LIS_ADAPT_MFAMG_LOCAL 128 /* opt in to localized SA-MFAMG numeric refresh */
#define LIS_ADAPT_EARLY_EXIT 256  /* certify a supplied guess before setup */
#define LIS_ADAPT_MFAMG_FEEDBACK 512 /* bounded hierarchy reuse for CG/FGMRES */
#define LIS_ADAPT_PREDICT    1024 /* certify last/extrapolated solution guesses */
#define LIS_ADAPT_ILUTP     2048 /* opt-in limited-fill ILUTP profile tuning */

typedef struct {
    LIS_INT solver,precon,attempts,iterations,restart,history_used;
    LIS_INT reordered,first_touch_threads,device_rows,mixed_accepted,mixed_skipped;
    LIS_INT eliminated,condensation_reused,full_retry;
    double initial_residual,mixed_residual,relative_residual;
} lis_adaptive_report;

/* Diagnostics of the most recent validated call. No changes to the original
 * report layout. Prediction: 0 unused, 1 last solution, 2 extrapolation.
 * ILUTP levels: -1 unused, 0 economy, 1 balanced, 2 strong. */
typedef struct {
    LIS_INT prediction_trials,prediction_used;
    LIS_INT mfamg_age,mfamg_attempts;
    LIS_INT ilutp_profile,ilutp_next,ilutp_attempts;
    double prediction_initial,prediction_residual;
} lis_adaptive_tuning_report;
LIS_INT lis_adaptive_get_tuning(lis_adaptive_session *session,lis_adaptive_tuning_report *report);

/* A session owns private copies. Use one session per sequence, never concurrently.
 * The first attempt may use maxiter iterations, all fallbacks together the same
 * number again. On failure x remains unchanged.
 * Only use distinct, full-size, default-precision b and x. */
LIS_INT lis_adaptive_create(LIS_INT flags,lis_adaptive_session **out);
LIS_INT lis_adaptive_solve(lis_adaptive_session *session,LIS_MATRIX A,
    LIS_VECTOR b,LIS_VECTOR x,double tolerance,LIS_INT maxiter,lis_adaptive_report *report);
/* Try smoothed-aggregation MFAMG first. vectors: 1..16 modes on the full system,
 * e.g. rigid body modes, zero in constrained rows. node[n]: labels of the mesh
 * nodes, NULL for consecutive groups of block_size (1..16) unknowns. Copied.
 * nvec=0 returns to Jacobi and ILUT. Resets the history. */
LIS_INT lis_adaptive_set_mfamg(lis_adaptive_session *session,LIS_INT nvec,
    LIS_VECTOR vectors[],LIS_INT block_size,const LIS_INT *node);
void lis_adaptive_destroy(lis_adaptive_session *session);

#ifdef __cplusplus
}
#endif
#endif
