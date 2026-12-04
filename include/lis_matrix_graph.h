/* Generic graph queries derived from matrix entries. */

#ifndef __LIS_MATRIX_GRAPH_H__
#define __LIS_MATRIX_GRAPH_H__

#include "lis.h"

#ifdef __cplusplus
extern "C"
{
#endif

/*
 * Compute weakly connected components of the matrix graph.
 *
 * Every off-diagonal entry whose algebraically combined magnitude is greater
 * than drop_tolerance creates an undirected edge.  Duplicate column entries in
 * one row are combined before the threshold test, matching matrix semantics.
 *
 * labels must contain space for A->n entries.  Returned labels are consecutive
 * integers in [0,*component_count).  CSR, row-backed LIS_MATRIX_USER and
 * explicit formats convertible to CSR are supported.  The initial API is
 * intentionally serial; distributed matrices return LIS_ERR_NOT_IMPLEMENTED.
 */
extern LIS_INT lis_matrix_connected_components(
    LIS_MATRIX A,
    LIS_REAL drop_tolerance,
    LIS_INT *labels,
    LIS_INT *component_count);


/* Read-only diagnostics; these flags are warnings, not a rank certificate. */
#define LIS_SINGULAR_ZERO_ROW        0x01
#define LIS_SINGULAR_ZERO_COLUMN     0x02
#define LIS_SINGULAR_MISSING_DIAG    0x04
#define LIS_SINGULAR_ZERO_DIAG       0x08
#define LIS_SINGULAR_SMALL_ROW       0x10
#define LIS_SINGULAR_SMALL_DIAG      0x20

#define LIS_SINGULAR_INDICATOR_OTHER 0
#define LIS_SINGULAR_INDICATOR_EXACT 1
#define LIS_SINGULAR_INDICATOR_NEAR  2

/* Fixed v1 result layouts. Any future extension uses a new API version. */
typedef struct
{
    LIS_INT size;
    LIS_REAL indicator_defect;
    LIS_INT indicator_class;
} LIS_MATRIX_COMPONENT_DIAGNOSTIC_V1;

typedef struct
{
    LIS_INT n, component_count;
    LIS_INT zero_rows, zero_columns, missing_diagonals, zero_diagonals;
    LIS_INT small_rows, small_diagonals;
    LIS_INT exact_indicators, near_indicators;
    LIS_REAL operator_scale;
} LIS_MATRIX_SINGULARITY_REPORT_V1;

/* Real-double non-MPI assembled, unscaled, unsplit CSR.
 * labels, flags and components each have capacity A->n (disjoint storage);
 * only the first report->component_count component records are written.
 * All outputs are published only on success. Empty matrices need only report.
 * graph_drop is absolute; exact_tol, near_tol and small_tol are relative.
 * Indicator defects are ||A 1_C||_2 / (sqrt(|C|) ||A||_inf).
 * The zero operator has zero indicator defects. No solver state is modified. */
extern LIS_INT lis_matrix_diagnose_singularity_v1(
    LIS_MATRIX A,LIS_REAL graph_drop,LIS_REAL exact_tol,
    LIS_REAL near_tol,LIS_REAL small_tol,
    LIS_INT labels[],LIS_INT flags[],
    LIS_MATRIX_COMPONENT_DIAGNOSTIC_V1 components[],
    LIS_MATRIX_SINGULARITY_REPORT_V1 *report);

#ifdef __cplusplus
}
#endif

#endif
