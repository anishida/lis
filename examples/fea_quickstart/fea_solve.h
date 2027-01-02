/* Solve structural tangents with several methods in turn. See FEA_SOLVE.md.
 * Opt-in; nothing in LIS calls it. Serial real FP64 builds with 32-bit indices. */
#ifndef FEA_QUICKSTART_SOLVE_H
#define FEA_QUICKSTART_SOLVE_H

#include <stddef.h>
#include <stdint.h>
#include "lis.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct FEA_SESSION_STRUCT *FEA_SESSION;

/* The steps in their order. "Condensed": element-internal unknowns are eliminated first;
 * only for models that have them (lis_sc_solver_session_create_elastic). */
#define FEA_STEP_NONE            (-1)
#define FEA_STEP_CONDENSED_MFAMG 0  /* smoothed aggregation: CG, or FGMRES without spd */
#define FEA_STEP_MFAMG           1  /* the same on A; skipped after step 0 */
#define FEA_STEP_CONDENSED_CG    2  /* Jacobi; spd only */
#define FEA_STEP_CG              3  /* Jacobi; spd only */
#define FEA_STEP_ILUTP           4  /* lis_solve_bounded_ilutp */
#define FEA_STEPS                5

typedef struct
{
    size_t struct_size;             /* sizeof(FEA_SOLVE_CONTROL) */
    LIS_INT spd;                    /* 1: A is symmetric positive definite */
    LIS_REAL tolerance;             /* relative to ||b|| */
    LIS_REAL accept_tolerance;      /* accepted at the iteration limit; 0: tolerance */
    LIS_INT maxiter[FEA_STEPS]; /* iteration limits; 0 skips the step */
    LIS_INT stagnation;             /* -maxiter_noimp of the CG steps; 0: off */
    LIS_INT num_threads;            /* 0: as set for OpenMP */
    LIS_INT setup_threads;          /* of the ILUTP factorization, 2..8 */
    uint64_t max_entries;           /* of the ILUTP factor; 0: six times those of A */
} FEA_SOLVE_CONTROL;

typedef struct
{
    LIS_INT step;
    LIS_INT error;                  /* LIS error, or LIS_SUCCESS */
    LIS_INT status;                 /* LIS_SUCCESS: accepted */
    LIS_INT iterations;
    LIS_INT reused;                 /* hierarchy of an earlier matrix, refreshed */
    LIS_REAL relative_residual;     /* of A; NAN if unknown */
    double seconds;
} FEA_SOLVE_ATTEMPT;

#define FEA_MAX_ATTEMPTS (FEA_STEPS+1)
typedef struct
{
    LIS_INT step;                   /* that solved the system, or FEA_STEP_NONE */
    LIS_INT status;
    LIS_INT iterations;             /* of all attempts */
    LIS_REAL relative_residual;     /* of x */
    LIS_INT eliminated, reduced, node_size, modes;  /* condensed steps; eliminated=0: none */
    LIS_INT attempt_count;
    FEA_SOLVE_ATTEMPT attempt[FEA_MAX_ATTEMPTS];
} FEA_SOLVE_REPORT;

/* Defaults. spd: steps 0 to 3; otherwise 0, 1 and, where the build supports it, 4. */
extern LIS_INT fea_solve_defaults(LIS_INT spd,FEA_SOLVE_CONTROL *control);

extern LIS_INT fea_session_create(FEA_SESSION *session);
extern void fea_session_destroy(FEA_SESSION session);

/* Geometry as for lis_solver_prepare_amg_rigid_body_basis(), translations only. The arrays
 * are copied. Used whenever a hierarchy is built, so update it after large displacements.
 * Replacing it discards cached hierarchies and condensation data. Steps 0 to 2 need it. */
extern LIS_INT fea_session_set_geometry(FEA_SESSION session,LIS_INT n,int64_t node_count,
    const double *xyz,const int64_t *equation_node,const int32_t *dof_class);

/* Release the hierarchy of the last matrix. Required before that matrix is destroyed or its
 * pattern is changed. New values only need no call. The condensed system is kept: it has
 * its own copies and is used again for a matrix with the same pattern. */
extern void fea_session_reset(FEA_SESSION session);

/*
 * Solve A*x=b. The steps run in turn with the original b until one is accepted:
 * the residual of A is at most tolerance, or the normwise backward error at most 1e-14
 * with a residual of at most 1e-4. At the iteration limit accept_tolerance may
 * relax the residual threshold. x is written only for an accepted solution.
 *
 * x is not an initial guess. The condensed steps try the last condensed solution as one.
 * Matrices with the same pattern reuse the analysis and refresh the hierarchy. If a
 * refreshed hierarchy fails, a new one is built once.
 *
 * As with lis_solve, the return value reports errors and report->status convergence. An
 * error of one step is kept in its attempt and the next step follows. It is returned only
 * if no step ran to its end.
 * A: assembled, unscaled, unsplit CSR. Storage for x must be disjoint from A and b.
 * report is required.
 */
extern LIS_INT fea_session_solve(FEA_SESSION session,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    const FEA_SOLVE_CONTROL *control,FEA_SOLVE_REPORT *report);

#ifdef __cplusplus
}
#endif
#endif
