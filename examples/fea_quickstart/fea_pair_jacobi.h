/* Application-linked example: bounded symmetric 1x1/2x2 block Jacobi.
 * The normalized determinant and block inverse follow PR #269
 * (experimental/native-ldlt/bk_ldlt.c and packed_ldlt.c).
 * No multifrontal elimination or global factorization is performed.
 */
#ifndef FEA_PAIR_JACOBI_H
#define FEA_PAIR_JACOBI_H
#include "lis.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_COMPLEX) || defined(_LONG__DOUBLE) || defined(USE_MPI)
#error "This example requires a non-MPI real double LIS build."
#endif

typedef struct {
    LIS_INT mate;
    double diag, cross;
} fea_pair_row;

typedef struct {
    LIS_MATRIX A;
    LIS_INT n, pairs;
    LIS_UNSIGNED_INT structure, values;
    fea_pair_row *row;
    double *work;
} fea_pair_context;

/* Compute x / y / z with bounded intermediate mantissas. No dependency
 * on extended precision: all arithmetic is portable binary64. */
static int fea_pair_divide(double x, double y, double z, double *out)
{
    int ex, ey, ez;
    double mx, my, mz, v;
    if (!isfinite(x) || !isfinite(y) || !isfinite(z) || y == 0 || z == 0)
        return 0;
    if (x == 0) {
        *out = 0;
        return 1;
    }
    mx = frexp(x, &ex);
    my = frexp(y, &ey);
    mz = frexp(z, &ez);
    v = scalbn((mx / my) / mz, ex - ey - ez);
    if (!isfinite(v) || v == 0)
        return 0;
    *out = v;
    return 1;
}

/* Transactional normalized 2x2 inverse, derived from RFC #269.
 * rcond is the reciprocal infinity-norm condition estimate of this block.
 * The cancellation guard is local; it says nothing about global stability.
 */
static int fea_pair_inverse(double a, double b, double c, double out[3], double *rcond)
{
    double aa, bb, cc, s, det, norm, adj, tmp[3], cond;
    if (!out || !rcond || !isfinite(a) || !isfinite(b) || !isfinite(c))
        return 0;
    s = fmax(fabs(a), fmax(fabs(b), fabs(c)));
    if (s == 0)
        return 0;
    aa = a / s;
    bb = b / s;
    cc = c / s;
    if ((a != 0 && aa == 0) || (b != 0 && bb == 0) || (c != 0 && cc == 0))
        return 0;
    det = fma(aa, cc, -bb * bb);
    if (!isfinite(det) || fabs(det) <= 8 * DBL_EPSILON * (fabs(aa * cc) + bb * bb))
        return 0;
    norm = fmax(fabs(aa) + fabs(bb), fabs(cc) + fabs(bb));
    adj = fmax(fabs(cc) + fabs(bb), fabs(aa) + fabs(bb));
    cond = fabs(det) / (norm * adj);
    if (!isfinite(cond) || cond <= 0 || !fea_pair_divide(cc, det, s, &tmp[0]) ||
        !fea_pair_divide(-bb, det, s, &tmp[1]) || !fea_pair_divide(aa, det, s, &tmp[2]))
        return 0;
    memcpy(out, tmp, sizeof tmp);
    *rcond = cond;
    return 1;
}

static void fea_pair_free(fea_pair_context *p)
{
    if (!p)
        return;
    free(p->row);
    free(p->work);
    free(p);
}

/* Find a column in a validated, strictly sorted CSR row. */
static LIS_INT fea_pair_find(LIS_MATRIX A, LIS_INT i, LIS_INT j)
{
    LIS_INT lo = A->ptr[i], hi = A->ptr[i + 1];
    while (lo < hi) {
        LIS_INT mid = lo + (hi - lo) / 2;
        if (A->index[mid] < j)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo < A->ptr[i + 1] && A->index[lo] == j ? lo : -1;
}

static LIS_INT fea_pair_validate_csr(LIS_MATRIX A)
{
    LIS_INT i, j, k, q;
    if (!A || A->matrix_type != LIS_MATRIX_CSR || A->is_splited || A->is_scaled || A->n <= 0 ||
        A->n != A->gn || A->is != 0 || A->nnz < 0 || !A->ptr ||
        (A->nnz && (!A->index || !A->value)))
        return LIS_ERR_ILL_ARG;
    if ((uintmax_t)A->n > SIZE_MAX / sizeof(fea_pair_row) ||
        (uintmax_t)A->n > SIZE_MAX / sizeof(double))
        return LIS_ERR_ILL_ARG;
    /* Check every row boundary and index before doing any binary searches. */
    if (A->ptr[0] != 0 || A->ptr[A->n] != A->nnz)
        return LIS_ERR_ILL_ARG;
    for (i = 0; i < A->n; ++i) {
        if (A->ptr[i] < 0 || A->ptr[i] > A->ptr[i + 1] || A->ptr[i + 1] > A->nnz)
            return LIS_ERR_ILL_ARG;
        for (k = A->ptr[i]; k < A->ptr[i + 1]; ++k) {
            j = A->index[k];
            if (j < 0 || j >= A->n || !isfinite(A->value[k]) ||
                (k > A->ptr[i] && A->index[k - 1] >= j))
                return LIS_ERR_ILL_ARG;
        }
    }
    for (i = 0; i < A->n; i++)
        for (k = A->ptr[i]; k < A->ptr[i + 1]; k++) {
            j = A->index[k];
            if (j == i)
                continue;
            q = fea_pair_find(A, j, i);
            if (q < 0 || A->value[k] != A->value[q])
                return LIS_ERR_ILL_ARG;
        }
    return LIS_SUCCESS;
}

/* Keep numeric setup independently testable without internal LIS headers. */
static LIS_INT fea_pair_build(LIS_MATRIX A, fea_pair_context **out)
{
    fea_pair_context *p = NULL;
    double *diag = NULL, *rowmax = NULL;
    LIS_INT i, j, k, pass, rc = LIS_ERR_ILL_ARG;
    const double alpha = (1 + sqrt(17.0)) / 8;
    if (!out)
        return rc;
    *out = NULL;
    rc = fea_pair_validate_csr(A);
    if (rc)
        return rc;
    rc = LIS_ERR_ILL_ARG;
    p = calloc(1, sizeof *p);
    if (!p)
        return LIS_OUT_OF_MEMORY;
    p->A = A;
    p->n = A->n;
    p->row = calloc((size_t)p->n, sizeof *p->row);
    p->work = malloc((size_t)p->n * sizeof *p->work);
    diag = calloc((size_t)p->n, sizeof *diag);
    rowmax = calloc((size_t)p->n, sizeof *rowmax);
    if (!p->row || !p->work || !diag || !rowmax) {
        rc = LIS_OUT_OF_MEMORY;
        goto fail;
    }
    for (i = 0; i < p->n; ++i) {
        p->row[i].mate = -1;
        for (k = A->ptr[i]; k < A->ptr[i + 1]; ++k) {
            j = A->index[k];
            if (j == i) {
                diag[i] = A->value[k];
                continue;
            }
            rowmax[i] = fmax(rowmax[i], fabs(A->value[k]));
        }
    }
    /* Prefer zero-zero pairs before letting zero-diagonal rows consume
     * nonzero partners. Only consider mutually weak nonzero diagonals.
     * Compare against maxima of the COMPLETE off-diagonal rows, not just
     * unpaired neighbors. This is a deterministic greedy heuristic, not
     * Bunch-Kaufman elimination or a maximum matching algorithm. */
    for (pass = 0; pass < 3; ++pass) {
        for (i = 0; i < p->n; ++i) {
            LIS_INT best = -1;
            double strength = 0, inv[3], chosen[3] = {0, 0, 0};
            if (p->row[i].mate >= 0 || ((diag[i] == 0) != (pass < 2)))
                continue;
            for (k = A->ptr[i]; k < A->ptr[i + 1]; ++k) {
                double edge = A->value[k], mag = fabs(edge), rcond;
                j = A->index[k];
                if (j == i || p->row[j].mate >= 0 || mag <= strength ||
                    ((diag[j] == 0) != (pass == 0)))
                    continue;
                if (pass == 2 &&
                    (fabs(diag[i]) >= alpha * rowmax[i] || fabs(diag[j]) >= alpha * rowmax[j] ||
                     mag < 0.5 * rowmax[i] || mag < 0.5 * rowmax[j]))
                    continue;
                if (!fea_pair_inverse(diag[i], edge, diag[j], inv, &rcond) ||
                    rcond < sqrt(DBL_EPSILON))
                    continue;
                /* Compare inverse amplification, not condition numbers of
                 * differently scaled blocks. Equal tiny scalar pivots can
                 * have condition number one and still amplify enormously.
                 * Scale by the smaller diagonal before summing to avoid
                 * overflow in the norm of the inverse. */
                if (pass == 2) {
                    double dmin = fmin(fabs(diag[i]), fabs(diag[j]));
                    double cross = dmin * fabs(inv[1]);
                    double amp = fmax(dmin * fabs(inv[0]) + cross, dmin * fabs(inv[2]) + cross);
                    if (!isfinite(amp) || amp > 1 + 16 * DBL_EPSILON)
                        continue;
                }
                best = j;
                strength = mag;
                memcpy(chosen, inv, sizeof chosen);
            }
            if (best >= 0) {
                p->row[i] = (fea_pair_row){best, chosen[0], chosen[1]};
                p->row[best] = (fea_pair_row){i, chosen[2], chosen[1]};
                ++p->pairs;
            }
        }
    }
    for (i = 0; i < p->n; ++i) {
        double inv;
        if (p->row[i].mate >= 0)
            continue;
        if (diag[i] == 0 || !fea_pair_divide(1, diag[i], 1, &inv)) {
            rc = LIS_BREAKDOWN;
            goto fail;
        }
        p->row[i] = (fea_pair_row){i, inv, 0};
    }
    rc = lis_matrix_get_generation(A, &p->structure, &p->values);
    if (rc)
        goto fail;
    *out = p;
    free(diag);
    free(rowmax);
    return LIS_SUCCESS;
fail:
    free(diag);
    free(rowmax);
    fea_pair_free(p);
    return rc;
}

static LIS_INT fea_pair_create(LIS_SOLVER solver, LIS_PRECON precon)
{
    fea_pair_context *p = NULL;
    LIS_INT rc;
    if (!solver || !precon || solver->options[LIS_OPTIONS_SCALE] != LIS_SCALE_NONE ||
        solver->options[LIS_OPTIONS_PRECISION] != LIS_PRECISION_DEFAULT ||
        solver->options[LIS_OPTIONS_ADDS] ||
        (solver->options[LIS_OPTIONS_SOLVER] != LIS_SOLVER_FGMRES &&
         solver->options[LIS_OPTIONS_SOLVER] != LIS_SOLVER_GMRES))
        return LIS_ERR_ILL_ARG;
    rc = fea_pair_build(solver->A, &p);
    if (rc)
        return rc;
    rc = lis_precon_set_user_data(precon, p);
    if (rc)
        fea_pair_free(p);
    return rc;
}

static LIS_INT fea_pair_apply_context(fea_pair_context *p, LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x)
{
    LIS_UNSIGNED_INT structure, values;
    LIS_INT i, rc;
    if (!p || A != p->A || !b || !x || b->n != p->n || x->n != p->n || b->gn != p->n ||
        x->gn != p->n || !b->value || !x->value)
        return LIS_ERR_ILL_ARG;
    rc = lis_matrix_get_generation(p->A, &structure, &values);
    if (rc)
        return rc;
    if (structure != p->structure || values != p->values)
        return LIS_ERR_ILL_ARG;
    for (i = 0; i < p->n; ++i) {
        fea_pair_row r = p->row[i];
        double v = b->value[i], y;
        if (!isfinite(v))
            return LIS_BREAKDOWN;
        if (r.mate == i)
            y = r.diag * v;
        else {
            double w = b->value[r.mate], cross;
            if (!isfinite(w))
                return LIS_BREAKDOWN;
            cross = r.cross * w;
            if (!isfinite(cross))
                return LIS_BREAKDOWN;
            y = fma(r.diag, v, cross);
        }
        if (!isfinite(y))
            return LIS_BREAKDOWN;
        p->work[i] = y;
    }
    memcpy(x->value, p->work, (size_t)p->n * sizeof *p->work);
    return LIS_SUCCESS;
}

static LIS_INT fea_pair_apply(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
    void *data = NULL;
    LIS_INT rc;
    if (!solver || !solver->precon)
        return LIS_ERR_ILL_ARG;
    rc = lis_precon_get_user_data(solver->precon, &data);
    if (rc)
        return rc;
    return fea_pair_apply_context(data, solver->A, b, x);
}

static LIS_INT fea_pair_destroy(LIS_PRECON precon)
{
    void *data = NULL;
    LIS_INT rc = lis_precon_get_user_data(precon, &data);
    if (rc)
        return rc;
    fea_pair_free(data);
    return lis_precon_set_user_data(precon, NULL);
}

/* The inverse is real symmetric, so the adjoint is the same operation.
 * Register once in the application, not as a built-in LIS option.
 */
static LIS_INT fea_pair_register(void)
{
    return lis_precon_register_ex("pairjacobi", fea_pair_create, fea_pair_apply, fea_pair_apply,
                                  fea_pair_destroy);
}
#endif
