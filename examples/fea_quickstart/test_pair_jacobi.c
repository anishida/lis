#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "fea_pair_jacobi.h"
#include <stdio.h>

#define CHECK(c)                                                                                   \
    do {                                                                                           \
        if (!(c)) {                                                                                \
            fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #c);                                   \
            return 1;                                                                              \
        }                                                                                          \
    } while (0)

static LIS_MATRIX matrix(const double a[16])
{
    LIS_MATRIX A = NULL;
    LIS_INT *ptr, *col, i, j, k = 0;
    LIS_SCALAR *v;
    if (lis_matrix_create(LIS_COMM_WORLD, &A) || lis_matrix_set_size(A, 0, 4) ||
        lis_matrix_malloc_csr(4, 16, &ptr, &col, &v))
        return NULL;
    for (i = 0; i < 4; i++) {
        ptr[i] = k;
        for (j = 0; j < 4; j++) {
            col[k] = j;
            v[k++] = a[4 * i + j];
        }
    }
    ptr[4] = k;
    if (lis_matrix_set_csr(k, ptr, col, v, A) || lis_matrix_assemble(A)) {
        lis_matrix_destroy(A);
        return NULL;
    }
    return A;
}

static int solve_test(LIS_MATRIX A, const char *opts)
{
    LIS_VECTOR b = NULL, x = NULL, exact = NULL;
    LIS_SOLVER s = NULL;
    LIS_INT i, j, k, it;
    double rr = 0, bb = 0;
    CHECK(!lis_vector_duplicate(A, &b));
    CHECK(!lis_vector_duplicate(A, &x));
    CHECK(!lis_vector_duplicate(A, &exact));
    for (i = 0; i < 4; i++)
        exact->value[i] = (double)(i + 1);
    CHECK(!lis_matvec(A, exact, b));
    CHECK(!lis_vector_set_all(0, x));
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option((char *)opts, s));
    CHECK(!lis_solve(A, b, x, s));
    CHECK(!lis_solver_get_iter(s, &it));
    CHECK(it > 0 && it <= 6);
    for (i = 0; i < 4; i++) {
        double e = b->value[i];
        for (k = A->ptr[i]; k < A->ptr[i + 1]; k++) {
            j = A->index[k];
            e -= A->value[k] * x->value[j];
        }
        rr += e * e;
        bb += b->value[i] * b->value[i];
        CHECK(fabs(x->value[i] - exact->value[i]) < 1e-10);
    }
    CHECK(sqrt(rr / bb) < 1e-12);
    lis_solver_destroy(s);
    lis_vector_destroy(exact);
    lis_vector_destroy(x);
    lis_vector_destroy(b);
    return 0;
}

static int lifecycle_test(LIS_MATRIX A)
{
    LIS_VECTOR b = NULL, x = NULL;
    fea_pair_context *ctx = NULL;
    LIS_INT i;
    CHECK(!fea_pair_build(A, &ctx));
    CHECK(ctx && ctx->pairs == 1);
    CHECK(ctx->row[0].mate == 2 && ctx->row[2].mate == 0);
    CHECK(ctx->row[1].mate == 1 && ctx->row[3].mate == 3);
    CHECK(!lis_vector_duplicate(A, &b));
    CHECK(!lis_vector_duplicate(A, &x));
    for (i = 0; i < 4; i++)
        b->value[i] = i + 1;
    CHECK(!fea_pair_apply_context(ctx, A, b, x));
    CHECK(fabs(x->value[0] - 1.5) < 1e-14);
    CHECK(fabs(x->value[2] - 0.5) < 1e-14);
    CHECK(fabs(x->value[1] - 0.5) < 1e-14);
    CHECK(fabs(x->value[3] + 2.0) < 1e-14);
    CHECK(!fea_pair_apply_context(ctx, A, b, b)); /* alias-safe */
    CHECK(fabs(b->value[0] - 1.5) < 1e-14 && fabs(b->value[2] - 0.5) < 1e-14);
    CHECK(!lis_vector_set_all(7, x));
    b->value[0] = NAN;
    CHECK(fea_pair_apply_context(ctx, A, b, x) == LIS_BREAKDOWN);
    for (i = 0; i < 4; i++)
        CHECK(x->value[i] == 7);
    b->value[0] = 1;
    CHECK(!lis_matrix_mark_values_changed(A));
    CHECK(fea_pair_apply_context(ctx, A, b, x) == LIS_ERR_ILL_ARG);
    for (i = 0; i < 4; i++)
        CHECK(x->value[i] == 7);
    fea_pair_free(ctx);
    lis_vector_destroy(b);
    lis_vector_destroy(x);
    return 0;
}

static int rejected(const double a[16], LIS_INT expected)
{
    LIS_MATRIX A = matrix(a);
    fea_pair_context *ctx = NULL;
    CHECK(A);
    CHECK(fea_pair_build(A, &ctx) == expected && ctx == NULL);
    lis_matrix_destroy(A);
    return 0;
}

static int rejected_options(LIS_MATRIX A, const char *opts)
{
    LIS_SOLVER s = NULL;
    LIS_VECTOR b = NULL, x = NULL;
    LIS_INT status;
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_vector_duplicate(A, &b));
    CHECK(!lis_vector_duplicate(A, &x));
    CHECK(!lis_vector_set_all(1, b));
    CHECK(!lis_vector_set_all(0, x));
    CHECK(!lis_solver_set_option((char *)opts, s));
    (void)lis_solve(A, b, x, s);
    CHECK(!lis_solver_get_status(s, &status));
    CHECK(status == LIS_ERR_ILL_ARG);
    lis_solver_destroy(s);
    lis_vector_destroy(x);
    lis_vector_destroy(b);
    return 0;
}

static int pairing_test(void)
{
    const double prefer[16] = {0, 10, 2, 0, 10, 4, 0, 0, 2, 0, 0, 0, 0, 0, 0, 3};
    const double weak[16] = {.01, 0, 2, 0, 0, 4, 0, 0, 2, 0, -.01, 0, 0, 0, 0, -2};
    LIS_MATRIX A = matrix(prefer);
    fea_pair_context *p = NULL;
    CHECK(A && !fea_pair_build(A, &p));
    CHECK(p->pairs == 1 && p->row[0].mate == 2 && p->row[2].mate == 0);
    fea_pair_free(p);
    lis_matrix_destroy(A);
    A = matrix(weak);
    CHECK(A && !fea_pair_build(A, &p));
    /* Both scalar pivots are nonzero and weak. Their diagonal block
     * has condition number one, but the pair reduces amplification. */
    CHECK(p->pairs == 1 && p->row[0].mate == 2 && p->row[2].mate == 0);
    CHECK(fabs(p->row[0].cross) > 0);
    fea_pair_free(p);
    lis_matrix_destroy(A);
    /* Reject a candidate that is not mutually weak. */
    {
        const double bad[16] = {.01, 0, 1, 0, 0, 4, 0, 0, 1, 0, 100, 0, 0, 0, 0, -2};
        A = matrix(bad);
        CHECK(A && !fea_pair_build(A, &p));
        CHECK(p->pairs == 0);
        fea_pair_free(p);
        lis_matrix_destroy(A);
    }
    return 0;
}

/* Public algebraic model: coupled indefinite pairs with zero diagonal.
 * This is a reproducible surrogate, NOT a CalculiX contact analysis. */
static int chain_test(void)
{
    const LIS_INT n = 4096;
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL, x = NULL, exact = NULL;
    LIS_SOLVER s = NULL;
    LIS_INT *ptr, *col, k = 0, i, j, status, it, mode;
    LIS_SCALAR *v;
    double residual[2];
    CHECK(!lis_matrix_create(LIS_COMM_WORLD, &A));
    CHECK(!lis_matrix_set_size(A, 0, n));
    CHECK(!lis_matrix_malloc_csr(n, 4 * n, &ptr, &col, &v));
    for (i = 0; i < n; i++) {
        ptr[i] = k;
        for (j = i - 2; j <= i + 2; j++) {
            if (j < 0 || j >= n)
                continue;
            if (j == i) {
                col[k] = j;
                v[k++] = 0;
            } else if (j == (i ^ 1)) {
                col[k] = j;
                v[k++] = 1 + .001 * (i / 2);
            } else if (j == i - 2 || j == i + 2) {
                col[k] = j;
                v[k++] = .005;
            }
        }
    }
    ptr[n] = k;
    CHECK(!lis_matrix_set_csr(k, ptr, col, v, A));
    CHECK(!lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A, &b));
    CHECK(!lis_vector_duplicate(A, &x));
    CHECK(!lis_vector_duplicate(A, &exact));
    for (i = 0; i < n; i++)
        exact->value[i] = sin(.1 * i) + .1;
    CHECK(!lis_matvec(A, exact, b));
    for (mode = 0; mode < 2; mode++) {
        double rr = 0, bb = 0;
        const char *opt =
            mode ? "-i fgmres -p pairjacobi -scale none -tol 1e-10 -maxiter 30 -restart 10 -print "
                   "none"
                 : "-i fgmres -p jacobi -scale none -tol 1e-10 -maxiter 30 -restart 10 -print none";
        CHECK(!lis_vector_set_all(0, x));
        CHECK(!lis_solver_create(&s));
        CHECK(!lis_solver_set_option((char *)opt, s));
        (void)lis_solve(A, b, x, s);
        CHECK(!lis_solver_get_status(s, &status));
        CHECK(!lis_solver_get_iter(s, &it));
        for (i = 0; i < n; i++) {
            double e = b->value[i];
            for (j = A->ptr[i]; j < A->ptr[i + 1]; j++)
                e -= A->value[j] * x->value[A->index[j]];
            rr += e * e;
            bb += b->value[i] * b->value[i];
        }
        residual[mode] = sqrt(rr / bb);
        printf("PUBLIC_CHAIN %s status=%d iterations=%d residual=%.12g\n",
               mode ? "pairjacobi" : "jacobi", (int)status, (int)it, residual[mode]);
        if (mode)
            CHECK(status == LIS_SUCCESS && isfinite(residual[mode]) && residual[mode] < 1e-9);
        else
            CHECK(status != LIS_SUCCESS || !isfinite(residual[mode]) || residual[mode] >= 1e-9);
        lis_solver_destroy(s);
    }
    lis_vector_destroy(exact);
    lis_vector_destroy(x);
    lis_vector_destroy(b);
    lis_matrix_destroy(A);
    return 0;
}

int main(int argc, char **argv)
{
    /* Nonadjacent pair, nonzero couplings to scalar blocks; indefinite. */
    const double a[16] = {0, .1, 2, 0, .1, 4, 0, .2, 2, 0, 0, .1, 0, .2, .1, -2};
    const double nonsym[16] = {0, 0, 2, 0, 0, 4, 0, 0, 1, 0, 0, 0, 0, 0, 0, -2};
    const double singular[16] = {0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 1, 0, 0, 0, 0, -2};
    const double diagonal[16] = {1, 0, 0, 0, 0, 4, 0, 0, 0, 0, 1, 0, 0, 0, 0, -2};
    double inv[3] = {7, 8, 9}, rcond = 7;
    LIS_MATRIX A;
    CHECK(fea_pair_inverse(0, 2, 0, inv, &rcond) && inv[0] == 0 && inv[1] == .5 && inv[2] == 0);
    CHECK(fea_pair_inverse(0, 1e300, 0, inv, &rcond) && fabs(inv[1] * 1e300 - 1) < 1e-14);
    CHECK(fea_pair_inverse(0, 1e-300, 0, inv, &rcond) && fabs(inv[1] * 1e-300 - 1) < 1e-14);
    inv[0] = 7;
    inv[1] = 8;
    inv[2] = 9;
    CHECK(!fea_pair_inverse(1, 1, 1, inv, &rcond) && inv[0] == 7 && inv[1] == 8 && inv[2] == 9);
    CHECK(!fea_pair_inverse(NAN, 1, 0, inv, &rcond));
    CHECK(!fea_pair_inverse(1, 1 + DBL_EPSILON, 1, inv, &rcond));
    CHECK(!lis_initialize(&argc, &argv));
    CHECK(!fea_pair_register());
    CHECK(!pairing_test());
    CHECK(!chain_test());
    A = matrix(a);
    CHECK(A);
    CHECK(!solve_test(
        A, "-i fgmres -p pairjacobi -scale none -tol 1e-13 -maxiter 20 -restart 4 -print none"));
    CHECK(!solve_test(
        A, "-i gmres -p pairjacobi -scale none -tol 1e-13 -maxiter 20 -restart 4 -print none"));
    CHECK(!lifecycle_test(A));
    lis_matrix_destroy(A);
    CHECK(!rejected(nonsym, LIS_ERR_ILL_ARG));
    CHECK(!rejected(singular, LIS_BREAKDOWN));
    A = matrix(diagonal);
    CHECK(A);
    CHECK(!rejected_options(A, "-i cg -p pairjacobi -scale none"));
    CHECK(!rejected_options(A, "-i fgmres -p pairjacobi -scale jacobi"));
    CHECK(!solve_test(
        A, "-i fgmres -p pairjacobi -scale none -tol 1e-13 -maxiter 20 -restart 4 -print none"));
    lis_matrix_destroy(A);
    lis_precon_register_free();
    lis_finalize();
    puts("PASS: symmetric pair kernels, GMRES/FGMRES, lifecycle and guards");
    return 0;
}
