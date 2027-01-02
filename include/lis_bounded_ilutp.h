/* GMRES with an incomplete factor of limited size.
 *
 * Opt-in; nothing in LIS calls it. Supported: serial real FP64, 32-bit indices,
 * OpenMP, GCC or Clang on Linux or MinGW-w64. Other builds return
 * LIS_ERR_NOT_IMPLEMENTED. See doc/bounded-ilutp.md.
 */
#ifndef __LIS_BOUNDED_ILUTP_H__
#define __LIS_BOUNDED_ILUTP_H__

#include <stdint.h>
#include "lis.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct
{
    LIS_INT status;              /* LIS_SUCCESS, LIS_MAXITER or LIS_BREAKDOWN */
    LIS_INT attempts;            /* factorizations */
    LIS_INT iterations;          /* of all attempts */
    LIS_REAL relative_residual;  /* of x for A and b, or NAN */
    uint64_t max_entries;        /* limit that was used */
    uint64_t entries;            /* of the last factor: L, U and diagonal */
} LIS_BOUNDED_ILUTP_REPORT;

extern LIS_INT lis_bounded_ilutp_supported(void);

/*
 * Solve A*x=b by GMRES, started from zero, with an ILUTP factor of at most
 * max_entries entries; 0 means six times those of A. The factorization runs on
 * setup_threads (2..8) threads. Up to four drop tolerances are tried.
 *
 * A: assembled, unscaled, unsplit CSR with unique columns, symmetric
 * pattern and nonzero diagonal, at most 262144 rows. Values may be
 * unsymmetric. Storage for x must be disjoint from A and b.
 * A and b are not changed. x is written only with
 * report->status==LIS_SUCCESS, when the residual of x, computed from A and b,
 * is at most tol times ||b||.
 *
 * As with lis_solve, the return value reports errors and the status
 * convergence. LIS_ERR_ILUTP_BUDGET: the factor does not fit. report is required.
 * Call it outside parallel regions.
 */
extern LIS_INT lis_solve_bounded_ilutp(
    LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,uint64_t max_entries,
    LIS_INT setup_threads,LIS_INT maxiter,LIS_REAL tol,
    LIS_BOUNDED_ILUTP_REPORT *report);

#ifdef __cplusplus
}
#endif
#endif
