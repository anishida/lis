#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "fea_block_ildl.h"
#include "fea_local_bk.h"
#include <stdio.h>
#define CHECK(c)                                                                                   \
    do {                                                                                           \
        if (!(c)) {                                                                                \
            fprintf(stderr, "FAIL %d: %s\n", __LINE__, #c);                                        \
            return 1;                                                                              \
        }                                                                                          \
    } while (0)

static LIS_MATRIX dense_csr(int n, const double *a)
{
    LIS_MATRIX A = NULL;
    LIS_INT *p, *j, k = 0;
    LIS_SCALAR *v;
    int r, c;
    if (lis_matrix_create(LIS_COMM_WORLD, &A) || lis_matrix_set_size(A, 0, n) ||
        lis_matrix_malloc_csr(n, n * n, &p, &j, &v))
        return NULL;
    for (r = 0; r < n; r++) {
        p[r] = k;
        for (c = 0; c < n; c++) {
            j[k] = c;
            v[k++] = a[r * n + c];
        }
    }
    p[n] = k;
    if (lis_matrix_set_csr(k, p, j, v, A) || lis_matrix_assemble(A)) {
        lis_matrix_destroy(A);
        return NULL;
    }
    return A;
}
static double residual(LIS_MATRIX A, LIS_VECTOR b, LIS_VECTOR x)
{
    double rr = 0, bb = 0;
    LIS_INT i, k;
    for (i = 0; i < A->n; i++) {
        double v = b->value[i];
        for (k = A->ptr[i]; k < A->ptr[i + 1]; k++)
            v -= A->value[k] * x->value[A->index[k]];
        rr = hypot(rr, v);
        bb = hypot(bb, b->value[i]);
    }
    return bb ? rr / bb : rr;
}
static int kernel_test(void)
{
    /* The largest entry in the first column is nonadjacent: swap then 2x2.
     * A separate matrix requires a swapped 1x1 pivot. */
    const double a[16] = {0, .1, 2, 0, .1, 4, 0, .2, 2, 0, 0, .1, 0, .2, .1, -2};
    const double q[9] = {.01, 2, .1, 2, 8, .2, .1, .2, -3};
    const double singular[4] = {1, 1, 1, 1};
    const double grow[4] = {1, 1, 1, -1};
    double b[4], x[4], known[4] = {1, 2, 3, 4};
    fea_bk_factor *p = NULL;
    int t, i, j, n;
    for (t = 0; t < 2; t++) {
        const double *M = t ? q : a;
        n = t ? 3 : 4;
        CHECK(!fea_bk_factorize(n, M, 1e6, 1e6, &p));
        CHECK(p->swaps > 0);
        CHECK(p->pairs == (t ? 0 : 1));
        for (i = 0; i < n; i++) {
            b[i] = 0;
            for (j = 0; j < n; j++)
                b[i] += M[i * n + j] * known[j];
        }
        CHECK(!fea_bk_solve(p, b, x));
        for (i = 0; i < n; i++)
            CHECK(fabs(x[i] - known[i]) < 1e-12);
        CHECK(!fea_bk_solve(p, b, b));
        for (i = 0; i < n; i++)
            CHECK(fabs(b[i] - known[i]) < 1e-12);
        b[0] = NAN;
        for (i = 0; i < n; i++)
            x[i] = 7;
        CHECK(fea_bk_solve(p, b, x) == LIS_BREAKDOWN);
        for (i = 0; i < n; i++)
            CHECK(x[i] == 7);
        fea_bk_free(p);
        p = NULL;
    }
    CHECK(fea_bk_factorize(2, singular, 1e6, 1e6, &p) == LIS_BREAKDOWN && !p);
    CHECK(fea_bk_factorize(2, grow, 1, 1e6, &p) == LIS_BREAKDOWN && !p);
    CHECK(fea_bk_factorize(FEA_BK_MAX_WIDTH + 1, a, 1e6, 1e6, &p) == LIS_ERR_ILL_ARG && !p);
    /* Deterministic dense indefinite family, including dynamically selected
     * pivots in trailing Schur matrices. */
    for (t = 0; t < 32; t++) {
        double M[64], rhs[8], sol[8], exact[8];
        n = 8;
        for (i = 0; i < n; i++) {
            exact[i] = sin(i + .2 * t);
            for (j = 0; j <= i; j++)
                M[i * n + j] = M[j * n + i] =
                    i == j ? ((i % 2) ? -1.0 : 1.0) * (.2 + .01 * t) : sin(1.7 * i + 2.3 * j + t);
        }
        CHECK(!fea_bk_factorize(n, M, 1e6, 1e6, &p));
        for (i = 0; i < n; i++) {
            rhs[i] = 0;
            for (j = 0; j < n; j++)
                rhs[i] += M[i * n + j] * exact[j];
        }
        CHECK(!fea_bk_solve(p, rhs, sol));
        for (i = 0; i < n; i++)
            CHECK(fabs(sol[i] - exact[i]) < 1e-9);
        fea_bk_free(p);
        p = NULL;
    }
    return 0;
}
static int guard_test(void)
{
    const double a[16] = {0, .1, 2, 0, .1, 4, 0, .2, 2, 0, 0, .1, 0, .2, .1, -2};
    LIS_INT order[4] = {3, 1, 0, 2}, invalid[4] = {0, 1, 1, 3};
    LIS_MATRIX A = dense_csr(4, a);
    LIS_VECTOR b = NULL, x = NULL, exact = NULL;
    fea_ildl_context *p = NULL, *old;
    fea_ildl_options o = {4, 16, 100, 0, 1e-12, 1e6, 0, order, 4};
    int i;
    CHECK(A);
    CHECK(!lis_vector_duplicate(A, &b));
    CHECK(!lis_vector_duplicate(A, &x));
    CHECK(!lis_vector_duplicate(A, &exact));
    for (i = 0; i < 4; i++)
        exact->value[i] = i + 1;
    CHECK(!lis_matvec(A, exact, b));
    CHECK(!fea_ildl_build(A, &o, &p));
    CHECK(p->pairs == 1);
    CHECK(!fea_ildl_apply_context(p, A, b, x));
    CHECK(residual(A, b, x) < 1e-13);
    CHECK(!fea_ildl_apply_context(p, A, b, b));
    for (i = 0; i < 4; i++)
        CHECK(fabs(b->value[i] - exact->value[i]) < 1e-12);
    CHECK(!lis_matvec(A, exact, b));
    old = p;
    o.ordering = invalid;
    CHECK(fea_ildl_rebuild(A, &o, &p) == LIS_ERR_ILL_ARG && p == old);
    o.ordering = order;
    CHECK(p->used > 1 && p->updates > 1);
    o.max_entries = p->used - 1;
    CHECK(fea_ildl_rebuild(A, &o, &p) == LIS_BREAKDOWN && p == old);
    o.max_entries = 16;
    o.max_updates = p->updates - 1;
    CHECK(fea_ildl_rebuild(A, &o, &p) == LIS_BREAKDOWN && p == old);
    o.max_updates = 100;
    CHECK(!lis_vector_set_all(7, x));
    b->value[0] = NAN;
    CHECK(fea_ildl_apply_context(p, A, b, x) == LIS_BREAKDOWN);
    for (i = 0; i < 4; i++)
        CHECK(x->value[i] == 7);
    CHECK(!lis_matvec(A, exact, b));
    CHECK(!lis_matrix_mark_values_changed(A));
    CHECK(fea_ildl_apply_context(p, A, b, x) == LIS_ERR_ILL_ARG);
    for (i = 0; i < 4; i++)
        CHECK(x->value[i] == 7);
    {
        int saved_ptr[4], saved_row[16], used = (int)p->used, k;
        CHECK(p->m == 3 && used <= 16);
        memcpy(saved_ptr, p->ptr, 4 * sizeof(int));
        for (k = 0; k < used; k++)
            saved_row[k] = p->e[k].row;
        for (k = 0; k < A->nnz; k++)
            A->value[k] *= 2;
        CHECK(!lis_matrix_mark_values_changed(A));
        CHECK(!lis_matvec(A, exact, b));
        old = p;
        o.max_updates = p->updates - 1;
        CHECK(fea_ildl_refactor(A, &o, &p) == LIS_BREAKDOWN && p == old);
        o.max_updates = 100;
        CHECK(!fea_ildl_refactor(A, &o, &p));
        CHECK((int)p->used == used && !memcmp(saved_ptr, p->ptr, sizeof saved_ptr));
        for (k = 0; k < used; k++)
            CHECK(saved_row[k] == p->e[k].row);
    }
    CHECK(!fea_ildl_apply_context(p, A, b, x));
    CHECK(residual(A, b, x) < 1e-13);
    fea_ildl_free(p);
    lis_vector_destroy(exact);
    lis_vector_destroy(b);
    lis_vector_destroy(x);
    lis_matrix_destroy(A);
    return 0;
}
/* Two interleaved unknowns per cell, zero diagonals, strong indefinite
 * cross-pair coupling; near-singular long-range modes. Public algebraic
 * surrogate, not a physical FE contact benchmark. */
static LIS_MATRIX grid(int side)
{
    int n = 2 * side * side, i, r, c, u, at = 0, j, k;
    LIS_MATRIX A = NULL;
    LIS_INT *ptr, *idx;
    LIS_SCALAR *v;
    if (lis_matrix_create(LIS_COMM_WORLD, &A) || lis_matrix_set_size(A, 0, n) ||
        lis_matrix_malloc_csr(n, 6 * n, &ptr, &idx, &v))
        return NULL;
    for (i = 0; i < n; i++) {
        int col[6], count = 0;
        double val[6];
        ptr[i] = at;
        r = (i / 2) / side;
        c = (i / 2) % side;
        u = i % 2;
        col[count] = i;
        val[count++] = 0;
        col[count] = i ^ 1;
        val[count++] = 1;
        if (r > 0) {
            col[count] = i - 2 * side;
            val[count++] = .245;
        }
        if (r + 1 < side) {
            col[count] = i + 2 * side;
            val[count++] = .245;
        }
        if (c > 0) {
            col[count] = i - 2;
            val[count++] = .245;
        }
        if (c + 1 < side) {
            col[count] = i + 2;
            val[count++] = .245;
        }
        (void)u;
        for (j = 0; j < count; j++)
            for (k = j + 1; k < count; k++)
                if (col[k] < col[j]) {
                    int z = col[k];
                    double a = val[k];
                    col[k] = col[j];
                    val[k] = val[j];
                    col[j] = z;
                    val[j] = a;
                }
        for (j = 0; j < count; j++) {
            idx[at] = col[j];
            v[at++] = val[j];
        }
    }
    ptr[n] = at;
    if (lis_matrix_set_csr(at, ptr, idx, v, A) || lis_matrix_assemble(A)) {
        lis_matrix_destroy(A);
        return NULL;
    }
    return A;
}
/* The test compares three actual factor graphs. Assert that both the
 * numerical threshold and the column cap remove blocks; a smaller cap
 * alone is not evidence that the factorization is incomplete. */
static fea_ildl_options public_options;
static LIS_INT public_create(LIS_SOLVER s, LIS_PRECON pc)
{
    fea_ildl_context *p = NULL;
    LIS_INT rc = fea_ildl_build(s->A, &public_options, &p);
    if (rc)
        return rc;
    rc = lis_precon_set_user_data(pc, p);
    if (rc)
        fea_ildl_free(p);
    return rc;
}

static int public_test(void)
{
    LIS_MATRIX A = grid(32);
    LIS_VECTOR b = NULL, x = NULL, exact = NULL;
    LIS_SOLVER s = NULL;
    fea_ildl_context *p = NULL;
    const int caps[] = {64, 64, 8};
    const double drops[] = {0, 1e-4, 1e-4};
    size_t entries[3];
    LIS_INT i, it, mode, status, jacobi_iterations;
    double r;
    CHECK(A);
    CHECK(!lis_vector_duplicate(A, &b));
    CHECK(!lis_vector_duplicate(A, &x));
    CHECK(!lis_vector_duplicate(A, &exact));
    for (i = 0; i < A->n; i++)
        exact->value[i] = sin(.1 * i) + .1;
    CHECK(!lis_matvec(A, exact, b));
    CHECK(!lis_vector_set_all(0, x));
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option(
        "-i fgmres -p pairjacobi -scale none -tol 1e-10 -maxiter 300 -restart 80 -print none", s));
    (void)lis_solve(A, b, x, s);
    CHECK(!lis_solver_get_status(s, &status));
    CHECK(!lis_solver_get_iter(s, &jacobi_iterations));
    CHECK(status == LIS_SUCCESS && residual(A, b, x) < 1e-9);
    lis_solver_destroy(s);
    CHECK(!lis_precon_register_ex("auditildl", public_create, fea_ildl_apply, fea_ildl_apply,
                                  fea_ildl_destroy));
    for (mode = 0; mode < 3; mode++) {
        public_options = (fea_ildl_options){
            caps[mode], 4000000, UINT64_C(600000000), drops[mode], .001, 1e10, 0, NULL, 0};
        CHECK(!fea_ildl_build(A, &public_options, &p));
        entries[mode] = p->used;
        for (i = 0; i < p->m; i++)
            CHECK(p->ptr[i + 1] - p->ptr[i] <= caps[mode]);
        if (mode == 1)
            CHECK(p->dropped > 0 && entries[1] < entries[0]);
        if (mode == 2)
            CHECK(p->truncated > 0 && entries[2] < entries[1]);
        printf("PUBLIC_FACTOR cap=%d drop=%g entries=%zu dropped=%llu truncated=%llu "
               "entry_bytes=%zu\n",
               caps[mode], drops[mode], p->used, (unsigned long long)p->dropped,
               (unsigned long long)p->truncated, sizeof(fea_ildl_entry));
        CHECK(!fea_ildl_apply_context(p, A, b, x));
        /* A bounded factor must demonstrably NOT be an exact solve. */
        if (mode == 2)
            CHECK(residual(A, b, x) > 1e-6);
        fea_ildl_free(p);
        p = NULL;
        CHECK(!lis_vector_set_all(0, x));
        CHECK(!lis_solver_create(&s));
        CHECK(!lis_solver_set_option(
            mode == 1 ? "-i fgmres -p blockildl -scale none -tol 1e-10 -maxiter 300 -restart 80 -print none"
                      : "-i fgmres -p auditildl -scale none -tol 1e-10 -maxiter 300 -restart 80 -print none",
            s));
        (void)lis_solve(A, b, x, s);
        CHECK(!lis_solver_get_status(s, &status));
        CHECK(!lis_solver_get_iter(s, &it));
        r = residual(A, b, x);
        printf("PUBLIC_SOLVE cap=%d drop=%g status=%d iterations=%d residual=%.12g\n", caps[mode],
               drops[mode], (int)status, (int)it, r);
        CHECK(status == LIS_SUCCESS && isfinite(r) && r < 1e-9);
        if (mode == 2)
            CHECK(it < jacobi_iterations);
        lis_solver_destroy(s);
    }
    lis_vector_destroy(exact);
    lis_vector_destroy(b);
    lis_vector_destroy(x);
    lis_matrix_destroy(A);
    return 0;
}
int main(int argc, char **argv)
{
    CHECK(!lis_initialize(&argc, &argv));
    CHECK(!fea_pair_register());
    CHECK(!fea_ildl_register());
    CHECK(!kernel_test());
    CHECK(!guard_test());
    CHECK(!public_test());
    lis_precon_register_free();
    lis_finalize();
    puts("PASS: bounded sparse ILDL and local BK regression");
    return 0;
}
