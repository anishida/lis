/* Private synchronous snapshot for future resident OpenCL ILUTP.
 * No public API/ABI. Output must be zero initialized; destroy after use.
 * The snapshot owns copies, never the source solver or preconditioner.
 */
#ifndef LIS_ILUT_RAS_EXPORT_H
#define LIS_ILUT_RAS_EXPORT_H
#include "lis.h"
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
typedef struct {
    int n, domains, nnz[2], swaps;
    int *ptr[2], *index[2], *perm, *colperm;
    double *value[2], *diag, *row_scale, *col_scale;
} LIS_ILUT_RAS_EXPORT;
void lis_ilut_ras_export_destroy(LIS_ILUT_RAS_EXPORT *p);
int lis_ilut_ras_export(LIS_SOLVER solver,LIS_ILUT_RAS_EXPORT *out);
int lis_mfamg_ilutp_ras_export(LIS_SOLVER solver,LIS_ILUT_RAS_EXPORT *out);
int lis_opencl_mfamg_ilutp_partition_children(LIS_SOLVER solver,LIS_SOLVER *amg,LIS_SOLVER *ilu);
/* Exact packed host reference, input and output may alias. */
int lis_ilut_ras_export_apply(const LIS_ILUT_RAS_EXPORT *p,
                             const double *rhs,double *out);
#endif
#endif
