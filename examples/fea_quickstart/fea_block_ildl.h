/* Bounded threshold incomplete block LDL^T (1x1/2x2).
 * Local inverse arithmetic from RFC #269 via fea_pair_jacobi.h.
 * Left-looking sparse Schur updates; no multifrontal/global direct engine.
 */
#ifndef FEA_BLOCK_ILDL_H
#define FEA_BLOCK_ILDL_H
#include "fea_pair_jacobi.h"
#include <limits.h>

typedef struct {
    int max_column;       /* retained off-diagonal blocks per column */
    size_t max_entries;   /* total retained blocks */
    uint64_t max_updates; /* block Schur updates (not flops) */
    double drop, pivot_floor, growth_limit;
    int reverse;             /* reverse static block ordering */
    const LIS_INT *ordering; /* optional caller permutation, new->old */
    size_t ordering_length;
} fea_ildl_options;
typedef struct {
    int row, extra;
    double scalar;
} fea_ildl_entry;
/* Incidence links are needed only during setup, not during apply. */
typedef struct {
    int col, next;
} fea_ildl_link;
typedef struct {
    int row;
    double score;
} fea_ildl_candidate;
typedef struct {
    LIS_MATRIX A;
    LIS_UNSIGNED_INT gs, gv;
    int n, m, pairs, shifts;
    size_t used, capacity, extra_used, extra_capacity;
    uint64_t updates, dropped, truncated;
    double growth;
    int *perm, *width, *ptr;
    fea_ildl_entry *e;
    double *d, *inv, *work, *extra;
} fea_ildl_context;

static void fea_ildl_free(fea_ildl_context *p)
{
    if (!p)
        return;
    free(p->perm);
    free(p->width);
    free(p->ptr);
    free(p->e);
    free(p->d);
    free(p->inv);
    free(p->work);
    free(p->extra);
    free(p);
}
static double fea_ildl_norm(const double *a)
{
    return fmax(fmax(fabs(a[0]), fabs(a[1])), fmax(fabs(a[2]), fabs(a[3])));
}
static int fea_ildl_finite(const double *a)
{
    return isfinite(a[0]) && isfinite(a[1]) && isfinite(a[2]) && isfinite(a[3]);
}
/* 2x2 zero-padded local kernels; scalar blocks use only element zero. */
static void fea_ildl_mul(double *c, const double *a, const double *b)
{
    c[0] = a[0] * b[0] + a[1] * b[2];
    c[1] = a[0] * b[1] + a[1] * b[3];
    c[2] = a[2] * b[0] + a[3] * b[2];
    c[3] = a[2] * b[1] + a[3] * b[3];
}
static void fea_ildl_sub(double *c, const double *a, const double *b)
{
    c[0] -= a[0] * b[0] + a[1] * b[1];
    c[1] -= a[0] * b[2] + a[1] * b[3];
    c[2] -= a[2] * b[0] + a[3] * b[1];
    c[3] -= a[2] * b[2] + a[3] * b[3];
}
static int fea_ildl_score_cmp(const void *a, const void *b)
{
    const fea_ildl_candidate *x = a, *y = b;
    if (x->score != y->score)
        return x->score > y->score ? -1 : 1;
    return (x->row > y->row) - (x->row < y->row);
}
static int fea_ildl_row_cmp(const void *a, const void *b)
{
    int x = ((const fea_ildl_candidate *)a)->row, y = ((const fea_ildl_candidate *)b)->row;
    return (x > y) - (x < y);
}
static int fea_ildl_grow(fea_ildl_context *p, fea_ildl_link **links, size_t need, size_t limit)
{
    size_t cap;
    fea_ildl_entry *e;
    fea_ildl_link *l;
    if (need > limit)
        return 0;
    if (need <= p->capacity)
        return 1;
    cap = p->capacity ? p->capacity : 1024;
    if (cap > limit)
        cap = limit;
    while (cap < need)
        cap = cap > limit / 2 ? limit : 2 * cap;
    e = realloc(p->e, cap * sizeof *e);
    if (!e)
        return 0;
    p->e = e;
    l = realloc(*links, cap * sizeof *l);
    if (!l)
        return 0;
    *links = l;
    p->capacity = cap;
    return 1;
}
/* Only entries touching a two-equation block need three extra numbers. */
static int fea_ildl_extra_grow(fea_ildl_context *p, size_t need, size_t limit)
{
    size_t cap;
    double *e;
    if (limit > INT_MAX / 3)
        limit = INT_MAX / 3;
    if (limit > SIZE_MAX / (3 * sizeof(double)))
        limit = SIZE_MAX / (3 * sizeof(double));
    if (need > limit)
        return 0;
    if (need <= p->extra_capacity)
        return 1;
    cap = p->extra_capacity ? p->extra_capacity : 128;
    if (cap > limit)
        cap = limit;
    while (cap < need)
        cap = cap > limit / 2 ? limit : 2 * cap;
    if (cap > INT_MAX / 3 || cap > SIZE_MAX / (3 * sizeof(double)))
        return 0;
    e = realloc(p->extra, 3 * cap * sizeof *e);
    if (!e)
        return 0;
    p->extra = e;
    p->extra_capacity = cap;
    return 1;
}
static void fea_ildl_unpack(const fea_ildl_context *p, const fea_ildl_entry *e, double l[4])
{
    l[0] = e->scalar;
    if (e->extra < 0)
        l[1] = l[2] = l[3] = 0;
    else
        memcpy(l + 1, p->extra + 3 * (size_t)e->extra, 3 * sizeof *l);
}
/* Guard tiny pivots relative to the original block-column scale. A signed
 * diagonal modification affects only P, never A. Retry is bounded. */
static int fea_ildl_pivot(double *d, double *inv, int width, double floor, int *shifted)
{
    double a = d[0], b = .5 * d[1] + .5 * d[2], c = d[3], rcond, v[3], delta = floor;
    int t;
    if (!fea_ildl_finite(d) || !(floor > 0) || !isfinite(floor))
        return 0;
    if (width == 1) {
        if (fabs(a) < floor) {
            a = copysign(floor, a);
            *shifted = 1;
        }
        d[0] = a;
        return fea_pair_divide(1, a, 1, inv);
    }
    for (t = 0; t < 6; t++) {
        if (fea_pair_inverse(a, b, c, v, &rcond) &&
            fmax(fabs(v[0]) + fabs(v[1]), fabs(v[1]) + fabs(v[2])) <= 1 / floor) {
            d[0] = a;
            d[1] = d[2] = b;
            d[3] = c;
            inv[0] = v[0];
            inv[1] = inv[2] = v[1];
            inv[3] = v[2];
            return 1;
        }
        a += copysign(delta, a);
        c += copysign(delta, c);
        delta *= 10;
        *shifted = 1;
    }
    return 0;
}
/* Workspace for one left-looking factorization. The column and incidence
 * data are temporary; only row indices and numerical factors are retained. */
typedef struct {
    int *id, *pos, *head, *mark, *touched;
    double *w;
    fea_ildl_candidate *cand;
    fea_ildl_link *links;
    int nt, nc;
} fea_ildl_workspace;

static void fea_ildl_workspace_free(fea_ildl_workspace *q)
{
    free(q->id);
    free(q->pos);
    free(q->head);
    free(q->mark);
    free(q->touched);
    free(q->w);
    free(q->cand);
    free(q->links);
}

static int fea_ildl_allocate(fea_ildl_context *p, fea_ildl_workspace *q)
{
    size_t n = (size_t)p->n;
    int i;
    p->perm = malloc(2 * n * sizeof *p->perm);
    p->width = malloc(n * sizeof *p->width);
    p->ptr = calloc(n + 1, sizeof *p->ptr);
    p->d = calloc(4 * n, sizeof *p->d);
    p->inv = calloc(4 * n, sizeof *p->inv);
    p->work = malloc(2 * n * sizeof *p->work);
    q->id = malloc(n * sizeof *q->id);
    q->pos = malloc(n * sizeof *q->pos);
    q->head = malloc(n * sizeof *q->head);
    q->mark = malloc(n * sizeof *q->mark);
    q->touched = malloc(n * sizeof *q->touched);
    q->w = malloc(4 * n * sizeof *q->w);
    q->cand = malloc(n * sizeof *q->cand);
    if (!p->perm || !p->width || !p->ptr || !p->d || !p->inv || !p->work || !q->id || !q->pos ||
        !q->head || !q->mark || !q->touched || !q->w || !q->cand)
        return 0;
    for (i = 0; i < p->n; i++)
        q->id[i] = q->head[i] = q->mark[i] = -1;
    return 1;
}

/* A resource refusal uses LIS_BREAKDOWN (no admissible bounded factor),
 * not ILL_ARG or a claim that malloc failed. Invalid options/inputs still
 * use ILL_ARG. Actual allocation failures use OUT_OF_MEMORY. */
static LIS_INT fea_ildl_group(fea_ildl_context *p, fea_ildl_workspace *q, const fea_ildl_options *o,
                              const fea_ildl_context *pattern, const fea_pair_context *pairs)
{
    int i, j, scan, m = 0, n = p->n;
    if (!pattern && o->ordering) {
        if (o->ordering_length != (size_t)n)
            return LIS_ERR_ILL_ARG;
        for (i = 0; i < n; i++) {
            LIS_INT r = o->ordering[i];
            if (r < 0 || r >= n || q->mark[r] >= 0)
                return LIS_ERR_ILL_ARG;
            q->mark[r] = i;
        }
        for (i = 0; i < n; i++)
            q->mark[i] = -1;
    } else if (!pattern && o->ordering_length)
        return LIS_ERR_ILL_ARG;
    if (pattern) {
        m = pattern->m;
        p->pairs = pattern->pairs;
        for (i = 0; i < m; i++) {
            if (pattern->ptr[i + 1] - pattern->ptr[i] > o->max_column)
                return LIS_BREAKDOWN;
            p->width[i] = pattern->width[i];
            p->perm[2 * i] = pattern->perm[2 * i];
            p->perm[2 * i + 1] = pattern->perm[2 * i + 1];
            for (j = 0; j < p->width[i]; j++) {
                int r = p->perm[2 * i + j];
                q->id[r] = i;
                q->pos[r] = j;
            }
        }
    } else {
        for (scan = 0; scan < n; scan++) {
            i = o->reverse ? n - 1 - scan : scan;
            if (o->ordering)
                i = (int)o->ordering[i];
            if (q->id[i] >= 0)
                continue;
            j = (int)pairs->row[i].mate;
            q->id[i] = m;
            q->pos[i] = 0;
            p->perm[2 * m] = i;
            p->perm[2 * m + 1] = -1;
            p->width[m] = 1;
            if (j != i) {
                q->id[j] = m;
                q->pos[j] = 1;
                p->perm[2 * m + 1] = j;
                p->width[m] = 2;
                p->pairs++;
            }
            m++;
        }
    }
    p->m = m;
    return LIS_SUCCESS;
}

static void fea_ildl_touch(fea_ildl_workspace *q, int k, int r)
{
    if (q->mark[r] == k)
        return;
    q->mark[r] = k;
    q->touched[q->nt++] = r;
    memset(q->w + 4 * r, 0, 4 * sizeof(double));
}

static double fea_ildl_scatter(const fea_ildl_context *p, fea_ildl_workspace *q,
                               const fea_ildl_context *pattern, int k)
{
    LIS_MATRIX A = p->A;
    double scale = 0;
    int i, j, u, v, z;
    q->nt = 0;
    q->nc = 0;
    fea_ildl_touch(q, k, k);
    if (pattern) {
        for (z = pattern->ptr[k]; z < pattern->ptr[k + 1]; z++)
            fea_ildl_touch(q, k, pattern->e[z].row);
    }
    for (u = 0; u < p->width[k]; u++) {
        i = p->perm[2 * k + u];
        for (z = A->ptr[i]; z < A->ptr[i + 1]; z++) {
            int c = (int)A->index[z];
            double a = A->value[z];
            j = q->id[c];
            v = q->pos[c];
            scale = fmax(scale, fabs(a));
            if (j < k || a == 0 || (pattern && q->mark[j] != k))
                continue;
            fea_ildl_touch(q, k, j);
            q->w[4 * j + 2 * v + u] = a;
        }
    }
    return scale;
}

/* Previous columns incident on k: update with retained L only. */
static LIS_INT fea_ildl_update(fea_ildl_context *p, fea_ildl_workspace *q,
                               const fea_ildl_options *o, const fea_ildl_context *pattern, int k)
{
    int h, z, i, j;
    for (h = q->head[k]; h >= 0; h = q->links[h].next) {
        double wk[4], lk[4];
        j = q->links[h].col;
        fea_ildl_unpack(p, p->e + h, lk);
        fea_ildl_mul(wk, lk, p->d + 4 * j);
        for (z = h; z < p->ptr[j + 1]; z++) {
            i = p->e[z].row;
            if (p->updates == o->max_updates)
                return LIS_BREAKDOWN;
            p->updates++;
            if (pattern && q->mark[i] != k)
                continue;
            fea_ildl_touch(q, k, i);
            if (p->e[z].extra < 0 && p->e[h].extra < 0) {
                q->w[4 * i] -= p->e[z].scalar * wk[0];
            } else {
                double li[4];
                fea_ildl_unpack(p, p->e + z, li);
                fea_ildl_sub(q->w + 4 * i, li, wk);
            }
        }
    }
    return LIS_SUCCESS;
}

static LIS_INT fea_ildl_select(fea_ildl_context *p, fea_ildl_workspace *q,
                               const fea_ildl_options *o, const fea_ildl_context *pattern, int k,
                               double scale)
{
    double schurmax = 0, *d = p->d + 4 * k, *inv = p->inv + 4 * k;
    int h, i, shifted = 0;
    if (!(scale > 0))
        return LIS_BREAKDOWN;
    for (h = 0; h < q->nt; h++) {
        i = q->touched[h];
        if (!fea_ildl_finite(q->w + 4 * i))
            return LIS_BREAKDOWN;
        schurmax = fmax(schurmax, fea_ildl_norm(q->w + 4 * i));
    }
    memcpy(d, q->w + 4 * k, 4 * sizeof *d);
    if (!fea_ildl_pivot(d, inv, p->width[k], o->pivot_floor * fmax(scale, schurmax), &shifted))
        return LIS_BREAKDOWN;
    p->shifts += shifted;
    for (h = 0; h < q->nt; h++) {
        double l[4], score, ratio;
        i = q->touched[h];
        ratio = fea_ildl_norm(q->w + 4 * i) / scale;
        if (!isfinite(ratio) || ratio > o->growth_limit)
            return LIS_BREAKDOWN;
        p->growth = fmax(p->growth, ratio);
        if (i == k)
            continue;
        fea_ildl_mul(l, q->w + 4 * i, inv);
        if (!fea_ildl_finite(l))
            return LIS_BREAKDOWN;
        score = fea_ildl_norm(l);
        if (score > o->growth_limit)
            return LIS_BREAKDOWN;
        if (!pattern && score <= o->drop) {
            p->dropped++;
            continue;
        }
        memcpy(q->w + 4 * i, l, sizeof l);
        q->cand[q->nc++] = (fea_ildl_candidate){i, score};
    }
    if (!pattern && q->nc > o->max_column) {
        qsort(q->cand, (size_t)q->nc, sizeof *q->cand, fea_ildl_score_cmp);
        p->truncated += (uint64_t)(q->nc - o->max_column);
        q->nc = o->max_column;
    }
    return LIS_SUCCESS;
}

static LIS_INT fea_ildl_store(fea_ildl_context *p, fea_ildl_workspace *q, const fea_ildl_options *o,
                              int k)
{
    int h, i;
    if ((size_t)q->nc > o->max_entries - p->used)
        return LIS_BREAKDOWN;
    if (!fea_ildl_grow(p, &q->links, p->used + (size_t)q->nc, o->max_entries))
        return LIS_OUT_OF_MEMORY;
    qsort(q->cand, (size_t)q->nc, sizeof *q->cand, fea_ildl_row_cmp);
    for (h = 0; h < q->nc; h++) {
        fea_ildl_entry *e = p->e + p->used;
        i = q->cand[h].row;
        e->row = i;
        e->scalar = q->w[4 * i];
        e->extra = -1;
        q->links[p->used] = (fea_ildl_link){k, q->head[i]};
        if (p->width[i] == 2 || p->width[k] == 2) {
            if (p->extra_used >= (size_t)INT_MAX / 3 ||
                p->extra_used >= SIZE_MAX / (3 * sizeof(double)))
                return LIS_BREAKDOWN;
            if (!fea_ildl_extra_grow(p, p->extra_used + 1, o->max_entries))
                return LIS_OUT_OF_MEMORY;
            e->extra = (int)p->extra_used++;
            memcpy(p->extra + 3 * (size_t)e->extra, q->w + 4 * i + 1, 3 * sizeof(double));
        }
        q->head[i] = (int)p->used++;
    }
    p->ptr[k + 1] = (int)p->used;
    return LIS_SUCCESS;
}

static LIS_INT fea_ildl_build_internal(LIS_MATRIX A, const fea_ildl_options *o,
                                       const fea_ildl_context *pattern, fea_ildl_context **out)
{
    fea_pair_context *pairs = NULL;
    fea_ildl_context *p = NULL;
    fea_ildl_workspace q = {0};
    LIS_INT rc = LIS_ERR_ILL_ARG;
    int k;
    if (!out)
        return rc;
    *out = NULL;
    if (!A || !o || A->n <= 0 || A->n > INT_MAX / 4 || A->nnz > INT_MAX ||
        (size_t)A->n > SIZE_MAX / (4 * sizeof(double)) || o->max_column < 1 || o->max_entries < 1 ||
        o->max_entries > INT_MAX || o->max_entries > SIZE_MAX / sizeof(fea_ildl_entry) ||
        o->max_entries > SIZE_MAX / sizeof(fea_ildl_link) || !o->max_updates ||
        !isfinite(o->drop) || o->drop < 0 || !isfinite(o->pivot_floor) || o->pivot_floor <= 0 ||
        !isfinite(o->growth_limit) || o->growth_limit < 1)
        return rc;
    if (pattern) {
        LIS_UNSIGNED_INT gs, gv;
        if (pattern->A != A || pattern->n != A->n || lis_matrix_get_generation(A, &gs, &gv) ||
            gs != pattern->gs)
            return LIS_ERR_ILL_ARG;
        if (pattern->used > o->max_entries)
            return LIS_BREAKDOWN;
        rc = fea_pair_validate_csr(A);
    } else {
        rc = fea_pair_build(A, &pairs);
    }
    if (rc)
        return rc;
    rc = LIS_OUT_OF_MEMORY;
    p = calloc(1, sizeof *p);
    if (!p)
        goto done;
    p->A = A;
    p->n = (int)A->n;
    if (!fea_ildl_allocate(p, &q))
        goto done;
    rc = lis_matrix_get_generation(A, &p->gs, &p->gv);
    if (rc)
        goto done;
    rc = fea_ildl_group(p, &q, o, pattern, pairs);
    if (rc)
        goto done;
    fea_pair_free(pairs);
    pairs = NULL;
    p->growth = 1;
    for (k = 0; k < p->m; k++) {
        double scale = fea_ildl_scatter(p, &q, pattern, k);
        rc = fea_ildl_update(p, &q, o, pattern, k);
        if (rc)
            goto done;
        rc = fea_ildl_select(p, &q, o, pattern, k, scale);
        if (rc)
            goto done;
        rc = fea_ildl_store(p, &q, o, k);
        if (rc)
            goto done;
    }
    *out = p;
    p = NULL;
    rc = LIS_SUCCESS;
done:
    fea_ildl_free(p);
    fea_pair_free(pairs);
    fea_ildl_workspace_free(&q);
    return rc;
}
static LIS_INT fea_ildl_build(LIS_MATRIX A, const fea_ildl_options *o, fea_ildl_context **out)
{
    return fea_ildl_build_internal(A, o, NULL, out);
}
/* Same object and structure generation only: preserve the old block map
 * and retained factor graph, recompute numeric values transactionally.
 * Ordering and dropping options are ignored; resource/pivot limits apply. */
static inline LIS_INT fea_ildl_refactor(LIS_MATRIX A, const fea_ildl_options *o,
                                        fea_ildl_context **slot)
{
    fea_ildl_context *next = NULL;
    LIS_INT rc;
    if (!slot || !*slot)
        return LIS_ERR_ILL_ARG;
    rc = fea_ildl_build_internal(A, o, *slot, &next);
    if (rc)
        return rc;
    fea_ildl_free(*slot);
    *slot = next;
    return LIS_SUCCESS;
}
/* Transactional replacement; previous factor is not usable against a
 * changed generation. No symbolic reuse is promised. */
static inline LIS_INT fea_ildl_rebuild(LIS_MATRIX A, const fea_ildl_options *o,
                                       fea_ildl_context **slot)
{
    fea_ildl_context *next = NULL;
    LIS_INT rc;
    if (!slot)
        return LIS_ERR_ILL_ARG;
    rc = fea_ildl_build(A, o, &next);
    if (rc)
        return rc;
    fea_ildl_free(*slot);
    *slot = next;
    return LIS_SUCCESS;
}
static LIS_INT fea_ildl_apply_context(fea_ildl_context *p, LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x)
{
    LIS_UNSIGNED_INT gs, gv;
    int i, k, j, u;
    double *t;
    if (!p || A != p->A || !b || !x || !b->value || !x->value || b->n != p->n || x->n != p->n ||
        b->gn != p->n || x->gn != p->n || lis_matrix_get_generation(A, &gs, &gv) || gs != p->gs ||
        gv != p->gv)
        return LIS_ERR_ILL_ARG;
    t = p->work;
    for (i = 0; i < p->m; i++) {
        t[2 * i] = b->value[p->perm[2 * i]];
        t[2 * i + 1] = p->width[i] == 2 ? b->value[p->perm[2 * i + 1]] : 0;
    }
    for (i = 0; i < p->m; i++)
        for (k = p->ptr[i]; k < p->ptr[i + 1]; k++) {
            const fea_ildl_entry *e = p->e + k;
            j = e->row;
            if (e->extra < 0)
                t[2 * j] -= e->scalar * t[2 * i];
            else {
                double l[4];
                fea_ildl_unpack(p, e, l);
                t[2 * j] -= l[0] * t[2 * i] + l[1] * t[2 * i + 1];
                t[2 * j + 1] -= l[2] * t[2 * i] + l[3] * t[2 * i + 1];
            }
        }
    for (i = 0; i < p->m; i++) {
        const double *v = p->inv + 4 * i;
        double a = t[2 * i], b0 = t[2 * i + 1];
        t[2 * i] = v[0] * a + v[1] * b0;
        t[2 * i + 1] = v[2] * a + v[3] * b0;
    }
    for (i = p->m; i-- > 0;)
        for (k = p->ptr[i]; k < p->ptr[i + 1]; k++) {
            const fea_ildl_entry *e = p->e + k;
            j = e->row;
            if (e->extra < 0)
                t[2 * i] -= e->scalar * t[2 * j];
            else {
                double l[4];
                fea_ildl_unpack(p, e, l);
                t[2 * i] -= l[0] * t[2 * j] + l[2] * t[2 * j + 1];
                t[2 * i + 1] -= l[1] * t[2 * j] + l[3] * t[2 * j + 1];
            }
        }
    for (i = 0; i < 2 * p->m; i++)
        if (!isfinite(t[i]))
            return LIS_BREAKDOWN;
    for (i = 0; i < p->m; i++)
        for (u = 0; u < p->width[i]; u++)
            x->value[p->perm[2 * i + u]] = t[2 * i + u];
    return LIS_SUCCESS;
}
/* Fixed bounded example profile. Application can call build with its own
 * explicit limits; no changes to the LIS option parser or defaults. */
static LIS_INT fea_ildl_create(LIS_SOLVER s, LIS_PRECON pc)
{
    fea_ildl_context *p = NULL;
    LIS_INT rc;
    const fea_ildl_options o = {64, 4000000, UINT64_C(600000000), .0001, .001, 1e10, 0, NULL, 0};
    if (!s || !pc || s->options[LIS_OPTIONS_SCALE] != LIS_SCALE_NONE ||
        s->options[LIS_OPTIONS_PRECISION] != LIS_PRECISION_DEFAULT ||
        s->options[LIS_OPTIONS_ADDS] ||
        (s->options[LIS_OPTIONS_SOLVER] != LIS_SOLVER_FGMRES &&
         s->options[LIS_OPTIONS_SOLVER] != LIS_SOLVER_GMRES))
        return LIS_ERR_ILL_ARG;
    rc = fea_ildl_build(s->A, &o, &p);
    if (rc)
        return rc;
    rc = lis_precon_set_user_data(pc, p);
    if (rc)
        fea_ildl_free(p);
    return rc;
}
static LIS_INT fea_ildl_apply(LIS_SOLVER s, LIS_VECTOR b, LIS_VECTOR x)
{
    void *data = NULL;
    LIS_INT rc;
    if (!s || !s->precon)
        return LIS_ERR_ILL_ARG;
    rc = lis_precon_get_user_data(s->precon, &data);
    if (rc)
        return rc;
    return fea_ildl_apply_context(data, s->A, b, x);
}
static LIS_INT fea_ildl_destroy(LIS_PRECON pc)
{
    void *data = NULL;
    LIS_INT rc = lis_precon_get_user_data(pc, &data);
    if (rc)
        return rc;
    fea_ildl_free(data);
    return lis_precon_set_user_data(pc, NULL);
}
static LIS_INT fea_ildl_register(void)
{
    return lis_precon_register_ex("blockildl", fea_ildl_create, fea_ildl_apply, fea_ildl_apply,
                                  fea_ildl_destroy);
}
#endif
