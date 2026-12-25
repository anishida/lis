/* Bounded local Bunch-Kaufman LDL^T kernel, adapted from RFC #269
 * bk_ldlt.c (pivot selection and symmetric swaps) and packed_ldlt.c
 * (packed L, block D solve). Not a sparse direct solver.
 */
#ifndef FEA_LOCAL_BK_H
#define FEA_LOCAL_BK_H
#include "fea_pair_jacobi.h"
#define FEA_BK_MAX_WIDTH 128

typedef struct {
    int n, pairs, swaps;
    int perm[FEA_BK_MAX_WIDTH];
    unsigned char kind[FEA_BK_MAX_WIDTH];
    double inv[2 * FEA_BK_MAX_WIDTH];
    double growth, max_multiplier;
    double *lower;
} fea_bk_factor;
static void fea_bk_free(fea_bk_factor *p)
{
    if (p) {
        free(p->lower);
        free(p);
    }
}
static size_t fea_bk_at(int i, int j)
{
    return (size_t)i * (i - 1) / 2 + j;
}
static void fea_bk_swap(double *a, int *perm, int n, int k, int i, int j)
{
    int r, t;
    double v;
    if (i == j)
        return;
    for (r = k; r < n; r++) {
        v = a[i * n + r];
        a[i * n + r] = a[j * n + r];
        a[j * n + r] = v;
    }
    for (r = k; r < n; r++) {
        v = a[r * n + i];
        a[r * n + i] = a[r * n + j];
        a[r * n + j] = v;
    }
    for (r = 0; r < k; r++) {
        v = a[i * n + r];
        a[i * n + r] = a[j * n + r];
        a[j * n + r] = v;
    }
    t = perm[i];
    perm[i] = perm[j];
    perm[j] = t;
}
/* Factor a single explicitly bounded dense principal patch. Input untouched.
 * No diagonal perturbation: singular or unsafe local blocks are rejected. */
static int fea_bk_factorize(int n, const double *input, double growth_limit,
                            double multiplier_limit, fea_bk_factor **out)
{
    fea_bk_factor *p = NULL;
    double *a = NULL, initial = 0;
    const double alpha = (1 + sqrt(17.0)) / 8;
    int i, j, k, r, step, chosen, target, rc = LIS_ERR_ILL_ARG;
    if (!out)
        return rc;
    *out = NULL;
    if (n <= 0 || n > FEA_BK_MAX_WIDTH || !input || !isfinite(growth_limit) || growth_limit < 1 ||
        !isfinite(multiplier_limit) || multiplier_limit < 1)
        return rc;
    for (i = 0; i < n; i++)
        for (j = 0; j <= i; j++) {
            double v = input[i * n + j];
            if (!isfinite(v) || v != input[j * n + i])
                return rc;
            initial = fmax(initial, fabs(v));
        }
    if (initial == 0)
        return LIS_BREAKDOWN;
    p = calloc(1, sizeof *p);
    a = malloc((size_t)n * n * sizeof *a);
    if (!p || !a) {
        rc = LIS_OUT_OF_MEMORY;
        goto done;
    }
    p->n = n;
    p->growth = 1;
    if (n > 1) {
        p->lower = malloc((size_t)n * (n - 1) / 2 * sizeof *p->lower);
        if (!p->lower) {
            rc = LIS_OUT_OF_MEMORY;
            goto done;
        }
    }
    memcpy(a, input, (size_t)n * n * sizeof *a);
    for (i = 0; i < n; i++)
        p->perm[i] = i;
    rc = LIS_BREAKDOWN;
    for (k = 0; k < n; k += step) {
        double col = 0, akk = fabs(a[k * n + k]);
        r = k;
        for (i = k + 1; i < n; i++)
            if (fabs(a[i * n + k]) > col) {
                col = fabs(a[i * n + k]);
                r = i;
            }
        if (akk == 0 && col == 0)
            goto done;
        step = 1;
        chosen = k;
        if (akk < alpha * col) {
            double row = 0;
            for (i = k; i < n; i++)
                if (i != r)
                    row = fmax(row, fabs(a[r * n + i]));
            if (akk < alpha * col * (col / row)) {
                chosen = r;
                if (fabs(a[r * n + r]) < alpha * row)
                    step = 2;
            }
        }
        target = k + step - 1;
        if (chosen != target) {
            fea_bk_swap(a, p->perm, n, k, target, chosen);
            p->swaps++;
        }
        if (step == 1) {
            double d = a[k * n + k];
            if (!fea_pair_divide(1, d, 1, &p->inv[2 * k]))
                goto done;
            p->kind[k] = 1;
            for (i = k + 1; i < n; i++)
                a[i * n + k] *= p->inv[2 * k];
        } else {
            double inv[3], cond;
            if (!fea_pair_inverse(a[k * n + k], a[(k + 1) * n + k], a[(k + 1) * n + k + 1], inv,
                                  &cond))
                goto done;
            p->kind[k] = 2;
            p->pairs++;
            p->inv[2 * k] = inv[0];
            p->inv[2 * k + 1] = inv[1];
            p->inv[2 * (k + 1)] = inv[2];
            a[(k + 1) * n + k] = 0;
            for (i = k + 2; i < n; i++) {
                double x = a[i * n + k], y = a[i * n + k + 1];
                a[i * n + k] = fma(inv[0], x, inv[1] * y);
                a[i * n + k + 1] = fma(inv[1], x, inv[2] * y);
            }
        }
        for (i = k + step; i < n; i++)
            for (j = k; j < k + step; j++) {
                double v = fabs(a[i * n + j]);
                if (!isfinite(v) || v > multiplier_limit)
                    goto done;
                p->max_multiplier = fmax(p->max_multiplier, v);
            }
        /* The upper triangle retains the original current pivot row(s). */
        for (i = k + step; i < n; i++)
            for (j = k + step; j <= i; j++) {
                double v = fma(-a[i * n + k], a[k * n + j], a[i * n + j]), g;
                if (step == 2)
                    v = fma(-a[i * n + k + 1], a[(k + 1) * n + j], v);
                g = fabs(v) / initial;
                if (!isfinite(v) || !isfinite(g) || g > growth_limit)
                    goto done;
                p->growth = fmax(p->growth, g);
                a[i * n + j] = a[j * n + i] = v;
            }
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < i; j++)
            p->lower[fea_bk_at(i, j)] = a[i * n + j];
    *out = p;
    p = NULL;
    rc = LIS_SUCCESS;
done:
    free(a);
    fea_bk_free(p);
    return rc;
}
/* Scratch is fixed-size, no allocations or output changes on failure. */
static int fea_bk_solve(const fea_bk_factor *p, const double *b, double *x)
{
    double t[FEA_BK_MAX_WIDTH];
    int i, j, k;
    if (!p || !b || !x)
        return LIS_ERR_ILL_ARG;
    for (i = 0; i < p->n; i++) {
        t[i] = b[p->perm[i]];
        if (!isfinite(t[i]))
            return LIS_BREAKDOWN;
    }
    for (i = 0; i < p->n; i++)
        for (j = 0; j < i; j++)
            t[i] -= p->lower[fea_bk_at(i, j)] * t[j];
    for (k = 0; k < p->n;) {
        if (p->kind[k] == 1) {
            t[k] *= p->inv[2 * k];
            k++;
        } else {
            double a = t[k], b0 = t[k + 1];
            t[k] = fma(p->inv[2 * k], a, p->inv[2 * k + 1] * b0);
            t[k + 1] = fma(p->inv[2 * k + 1], a, p->inv[2 * (k + 1)] * b0);
            k += 2;
        }
    }
    for (i = p->n; i-- > 0;)
        for (j = i + 1; j < p->n; j++)
            t[i] -= p->lower[fea_bk_at(j, i)] * t[j];
    for (i = 0; i < p->n; i++)
        if (!isfinite(t[i]))
            return LIS_BREAKDOWN;
    for (i = 0; i < p->n; i++)
        x[p->perm[i]] = t[i];
    return LIS_SUCCESS;
}
#endif
