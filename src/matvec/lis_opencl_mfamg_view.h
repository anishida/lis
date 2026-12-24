/* Internal borrowed view of the native MFAMG hierarchy.
 * No OpenCL declarations or public ABI exposure. The caller copies data
 * into device buffers within a solve; views must not survive that solve.
 */
#ifndef LIS_OPENCL_MFAMG_VIEW_H
#define LIS_OPENCL_MFAMG_VIEW_H
#include <stdint.h>
#include "../precon/lis_mfamg_sa.h"
#define LIS_OPENCL_MFAMG_MAX_LEVELS 32
typedef struct {
    int n, nnz, nc;
    const int *ptr, *idx, *aggregate;
    const double *val, *diagonal, *prolong;
    int aggregate_count;
    const int *aggregate_rank, *aggregate_offset, *prolong_row_ptr;
    const uint16_t *diagonal_half, *prolong_half;
    int block_size, block_count;
    const double *block_lu;
    const uint16_t *block_lu_half;
    const int *block_pivots, *block_valid;
    double omega;
} lis_opencl_mfamg_level_view;
typedef int (*lis_opencl_mfamg_coarse_fn)(void *,const double *,double *);
typedef struct {
    int nlevels, smooth_steps;
    lis_opencl_mfamg_level_view level[LIS_OPENCL_MFAMG_MAX_LEVELS];
    void *context;
    lis_opencl_mfamg_coarse_fn coarse;
    const double *coarse_lu;
    const int *coarse_pivots;
    int sparse_passes, star_core, star_leaves;
    const int *star_core_rows,*star_leaf_rows,*star_partner;
    const double *star_d_inv,*star_d_cross,*star_f,*star_g;
    const lis_mfamg_sa *sa; /* replaces every other field when set */
    int sa_is_operator; /* its finest matrix equals the system matrix */
} lis_opencl_mfamg_view;
#endif
