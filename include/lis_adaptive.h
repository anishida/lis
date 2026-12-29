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

typedef struct {
    LIS_INT solver,attempts,iterations,restart,history_used;
    LIS_INT reordered,first_touch_threads,device_rows,mixed_accepted,mixed_skipped;
    LIS_INT eliminated,condensation_reused,full_retry;
    double initial_residual,mixed_residual,relative_residual;
} lis_adaptive_report;

/* A session owns private copies. Use one session per sequence, never concurrently.
 * The iteration cap applies per attempt. On failure x remains unchanged.
 * Only use distinct, full-size, default-precision b and x. */
LIS_INT lis_adaptive_create(LIS_INT flags,lis_adaptive_session **out);
LIS_INT lis_adaptive_solve(lis_adaptive_session *session,LIS_MATRIX A,
    LIS_VECTOR b,LIS_VECTOR x,double tolerance,LIS_INT maxiter,lis_adaptive_report *report);
void lis_adaptive_destroy(lis_adaptive_session *session);

#ifdef __cplusplus
}
#endif
#endif
