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

/*
 * Join mesh nodes with the same neighbours, as the two sides of a wall that is
 * one linear element thick, for lis_solver_set_mfamg_node_map.
 *
 * node[A->n] labels the mesh node of every equation; labels are arbitrary and a
 * negative one is a node of its own. node=NULL means consecutive nodes of block
 * equations; block=1 then finds the nodes of a mesh without stiff springs, too.
 * A->n has to be a multiple of block. block is ignored if node is given.
 *
 * group[A->n] returns labels 0,1,... in the order of the first equation, and
 * *size the unknowns per group, to be used for -mfamg_block_size. A group has at
 * most *size unknowns. Smaller ones are padded in the preconditioner; nodes are
 * joined only up to a size, at most max_size, with at most 10 % padding.
 * Otherwise the groups are the given nodes and *size is that of the largest.
 *
 * Nodes with the same neighbours are joined all together or, if they exceed the
 * size, packed whole into several groups; the size is that of a complete set.
 *
 * Only the pattern is used. Serial, assembled and unsplit CSR only.
 */
extern LIS_INT lis_matrix_find_node_groups(
    LIS_MATRIX A,
    LIS_INT block,
    const LIS_INT *node,
    LIS_INT max_size,
    LIS_INT *group,
    LIS_INT *size);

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
