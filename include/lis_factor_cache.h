/* Opt-in cache of complete ILUTP factorizations for matrix sequences.
 *
 * Nothing in LIS calls it: existing solvers, defaults and results are
 * unchanged. Supported: real FP64, int32, non-MPI, assembled unscaled unsplit
 * CSR with unique column indices per row, in any order. Other builds return
 * LIS_ERR_NOT_IMPLEMENTED. A cache must not be used by two threads at once.
 */
#ifndef __LIS_FACTOR_CACHE_H__
#define __LIS_FACTOR_CACHE_H__

#include "lis.h"

#ifdef __cplusplus
extern "C"
{
#endif

/* Direct-like solves for a Newton sequence in which matrix states come back,
 * for example contact that opens and closes. Up to `slots` complete
 * factorizations are kept, each in its own solver: the first one stays as the
 * reference, the least used other one is replaced. A new system is first tried
 * with the stored factorization whose matrix differs least, as preconditioner
 * of a GMRES. The attempt is abandoned as soon as finishing it is predicted to
 * take longer than a new factorization. Whether an attempt is worthwhile at all
 * is learned online from the share of changed rows. An abandoned attempt never
 * damages a stored factorization.
 *
 * Every accepted solution satisfies ||b-Ax||/||b|| <= tolerance, computed from
 * the caller's data. Memory: slots times the factor size. A may be a different
 * matrix object with another pattern in every call; keeping one object and
 * pattern makes a new factorization cheaper. */
typedef struct LIS_FACTOR_CACHE_STRUCT *LIS_FACTOR_CACHE;

#define LIS_FACTOR_CACHE_SLOTS 4

typedef struct {
    LIS_INT slot;             /* factorization that gave the solution, or -1 */
    LIS_INT factorized;       /* 1: it was computed for this system */
    LIS_INT iterations;       /* of the accepted solve */
    LIS_INT abandoned;        /* iterations of an abandoned attempt, or 0 */
    double change;            /* rows changed by >50% against the tried slot, -1: none */
    double seconds;
    LIS_REAL residual;
} LIS_FACTOR_CACHE_REPORT;

/* options: a factorization with -p ilut, normally symbolic complete ILUTP with
 * FGMRES; without -tol, -scale and -print. Other preconditioners are rejected
 * because they refer to the matrix they were built from. An unsupported
 * combination of ILUTP options is reported here, not by the first solve. */
extern LIS_INT lis_factor_cache_create(const char *options, LIS_INT slots, LIS_REAL tolerance,
    LIS_FACTOR_CACHE *cache);
extern LIS_INT lis_factor_cache_destroy(LIS_FACTOR_CACHE cache);
/* Drop all factorizations and experience, for example for another model. A
 * change of the equation count does this automatically. */
extern LIS_INT lis_factor_cache_reset(LIS_FACTOR_CACHE cache);
/* 0 (default): decide with measured times. >0: a factorization counts as this
 * many iterations, which makes the decisions independent of the clock. */
extern LIS_INT lis_factor_cache_set_factor_iterations(LIS_FACTOR_CACHE cache, LIS_INT iterations);
/* x is output only and unchanged on failure. LIS_MAXITER: not certified. */
extern LIS_INT lis_factor_cache_solve(LIS_FACTOR_CACHE cache, LIS_MATRIX A, LIS_VECTOR b,
    LIS_VECTOR x, LIS_FACTOR_CACHE_REPORT *report);

#ifdef __cplusplus
}
#endif
#endif
