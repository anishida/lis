/* GPU correctness and transfer-reuse regression. Exit 77 = no FP64 GPU. */
#include "../src/matvec/lis_matvec_opencl.h"
#include <stdio.h>
#include <math.h>

static int matches(const double *y, const double *expected, int n)
{
    int i;
    for (i = 0; i < n; ++i) {
        if (!(fabs(y[i] - expected[i]) <= 1e-12)) {
            fprintf(stderr, "row %d: got %.17g, expected %.17g\n",
                    i, y[i], expected[i]);
            return 0;
        }
    }
    return 1;
}

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #expr); goto done; \
} } while (0)

/* Non-power-of-two length forces multiple reduction passes. No vector
 * transfer between copy, scale, AXPY, DOT and NRM2.
 */
static int test_device_blas(lis_opencl_state *s)
{
    enum { N = 513 };
    double x[N], y[N], want = 0.0, result, extreme[2];
    cl_mem dx = NULL, dy = NULL;
    cl_int err;
    int i, ok = 0;
    for (i = 0; i < N; ++i) {
        x[i] = (double)(i % 19 - 9);
        want += x[i] * x[i];
    }
    dx = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE | CL_MEM_COPY_HOST_PTR,
                                sizeof(x), x, &err);
    if (err != CL_SUCCESS || !dx) goto done;
    dy = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE, sizeof(y), NULL, &err);
    if (err != CL_SUCCESS || !dy) goto done;

    if (!lis_opencl_vec_copy(s, N, dx, dy) ||
        !lis_opencl_vec_scale(s, N, -2.0, dy) ||
        !lis_opencl_vec_axpy(s, N, 3.0, dx, dy) ||
        !lis_opencl_vec_dot(s, N, dx, dy, &result) ||
        !(fabs(result - want) <= 1e-10) ||
        !lis_opencl_vec_nrm2(s, N, dy, &result) ||
        !(fabs(result - sqrt(want)) <= 1e-10))
        goto done;
    if (s->cl.clEnqueueReadBuffer(s->queue, dy, CL_TRUE, 0, sizeof(y),
                                y, 0, NULL, NULL) != CL_SUCCESS ||
        !matches(y, x, N)) goto done;

    /* Chain resident CSR (last uploaded matrix: diag(5,6)) and DOT. */
    extreme[0] = 2.0; extreme[1] = 3.0;
    if (s->cl.clEnqueueWriteBuffer(s->queue, dx, CL_TRUE, 0, sizeof(extreme),
                                  extreme, 0, NULL, NULL) != CL_SUCCESS ||
        !lis_opencl_spmv_device(s, 2, dx, dy) ||
        !lis_opencl_vec_dot(s, 2, dy, dy, &result) ||
        !(fabs(result - 424.0) <= 1e-12) ||
        lis_opencl_spmv_device(s, 2, dx, dx)) goto done;

    /* Scale-safe norm: direct squaring would overflow or underflow. */
    extreme[0] = 3e200; extreme[1] = -4e200;
    if (s->cl.clEnqueueWriteBuffer(s->queue, dx, CL_TRUE, 0, sizeof(extreme),
                                  extreme, 0, NULL, NULL) != CL_SUCCESS ||
        !lis_opencl_vec_nrm2(s, 2, dx, &result) ||
        !(fabs(result / 5e200 - 1.0) <= 1e-12)) goto done;
    extreme[0] = 3e-200; extreme[1] = 4e-200;
    if (s->cl.clEnqueueWriteBuffer(s->queue, dx, CL_TRUE, 0, sizeof(extreme),
                                  extreme, 0, NULL, NULL) != CL_SUCCESS ||
        !lis_opencl_vec_nrm2(s, 2, dx, &result) ||
        !(fabs(result / 5e-200 - 1.0) <= 1e-12)) goto done;
    if (!lis_opencl_vec_dot(s, 0, NULL, NULL, &result) || result != 0.0 ||
        !lis_opencl_vec_nrm2(s, 0, NULL, &result) || result != 0.0 ||
        !lis_opencl_vec_scale(s, 0, 1.0, NULL) ||
        lis_opencl_vec_axpy(s, -1, 1.0, dx, dy)) goto done;
    ok = 1;
done:
    if (s->queue) s->cl.clFinish(s->queue);
    if (dy) s->cl.clReleaseMemObject(dy);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (!ok) fprintf(stderr, "FAIL: native FP64 device BLAS\n");
    return ok;
}

/* A failed GPU trial is transactional, including its reported metadata. */
static int test_resident_krylov(lis_opencl_state *s)
{
    const int ptr[] = {0, 2, 5, 7};
    const int idx[] = {0, 1, 0, 1, 2, 1, 2};
    const double spd[] = {4, -1, -1, 4, -1, -1, 3};
    const double nonsym[] = {4, -2, 1, 4, -1, -1, 3};
    const double b[] = {2, 4, 7}, b2[] = {0, 6, 7}, exact[] = {1, 2, 3};
    const double initial[] = {0.5, 0.5, 0.5};
    const double r0[] = {0.5, 3, 6}, r2[] = {-1, 4, 6};
    const double diag[] = {0.25, 0.25, 1.0/3.0};
    const double bad_diag[] = {0.25, -0.25, 1.0/3.0};
    double x[3], residual, bnrm;
    int iter, method, pc;
    for (method=0;method<2;++method) {
        const double *a=method?nonsym:spd, *rhs=method?b2:b;
        const double *r=method?r2:r0;
        bnrm=1.0/hypot(hypot(rhs[0],rhs[1]),rhs[2]);
        for (pc=0;pc<2;++pc) {
            const double *d=pc?diag:NULL;
            memcpy(x,initial,sizeof(x));
            iter=-1; residual=99;
            if (lis_opencl_krylov_trial(s,method,3,7,ptr,idx,a,rhs,r,d,
                   x,bnrm,1e-12,1,&iter,&residual) ||
                memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99)
                return 0;
            if (!lis_opencl_krylov_trial(s,method,3,7,ptr,idx,a,rhs,r,d,
                   x,bnrm,1e-12,20,&iter,&residual) ||
                iter<1 || iter>20 || !(residual<=1e-12) ||
                !matches(x,exact,3)) return 0;
        }
    }
    /* Restarted GMRES: force one incomplete cycle and then converge. */
    for (pc=0;pc<2;++pc) {
        const double *d=pc?diag:NULL;
        bnrm=1.0/hypot(b2[1],b2[2]);
        memcpy(x,initial,sizeof(x)); iter=-1; residual=99;
        if (lis_opencl_gmres_trial(s,3,7,ptr,idx,nonsym,b2,r2,d,x,
                bnrm,1e-12,1,2,&iter,&residual) ||
            memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99) return 0;
        if (!lis_opencl_gmres_trial(s,3,7,ptr,idx,nonsym,b2,r2,d,x,
                bnrm,1e-12,100,2,&iter,&residual) ||
            iter<=2 || !(residual<=1e-12) || !matches(x,exact,3)) return 0;
    }
    memcpy(x,initial,sizeof(x));
    iter=-1; residual=99;
    if (lis_opencl_krylov_trial(s,0,3,7,ptr,idx,spd,b,r0,bad_diag,
            x,1,1e-12,20,&iter,&residual) ||
        memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99)
        return 0;
    return 1;
}

int main(int argc, char **argv)
{
    int ptr[] = {0, 2, 2, 4, 5};
    int idx[] = {0, 2, 1, 3, 3};
    double val[] = {2, -1, 3, 4, -2};
    double x[] = {1, 2, 3, 4};
    double y[] = {99, 99, 99, 99};
    const double first[] = {-1, 0, 22, -8};
    const double changed_x[] = {3, 0, 22, -8};
    const double changed_val[] = {9, 0, 22, -8};
    const double changed_idx[] = {10, 0, 22, -8};
    const double changed_ptr[] = {12, -2, 22, -8};
    const int ptr2[] = {0, 1, 2};
    const int idx2[] = {0, 1};
    const double val2[] = {5, 6}, x2[] = {2, 3}, exp2[] = {10, 18};
    lis_opencl_state s = {0};
    lis_opencl_device selected;
    cl_context context;
    cl_kernel kernel;
    cl_mem buffers[5];
    int rc = 1;

    CHECK(!lis_opencl_csr_spmv_cached(&s, 0, 0, ptr, idx, val, x, y));
    CHECK(y[0] == 99);
    /* Version policy regressions run even without a GPU. */
    CHECK(lis_opencl_language_bit(3, 1) == LIS_CL_C31);
    CHECK(lis_opencl_language_bit(3, 0) == LIS_CL_C30);
    CHECK(lis_opencl_language_bit(2, 0) == LIS_CL_C20);
    CHECK(lis_opencl_language_bit(1, 2) == LIS_CL_C12);
    CHECK(lis_opencl_language_bit(2, 2) == 0);
    CHECK(lis_opencl_choose_language(LIS_CL_C31 | LIS_CL_C30 | LIS_CL_C12, 120) == 310);
    CHECK(lis_opencl_choose_language(LIS_CL_C30 | LIS_CL_C12, 120) == 300);
    CHECK(lis_opencl_choose_language(LIS_CL_C20 | LIS_CL_C12, 120) == 200);
    CHECK(lis_opencl_choose_language(LIS_CL_C12, 120) == 120);
    CHECK(lis_opencl_choose_language(LIS_CL_C30 | LIS_CL_C12, 310) == 0);
    CHECK(lis_opencl_choose_language(LIS_CL_C20 | LIS_CL_C12, 300) == 0);
    CHECK(lis_opencl_choose_language(0, 120) == 0);
    CHECK(strcmp(lis_opencl_build_option(310), "-cl-std=CL3.1") == 0);
    CHECK(strcmp(lis_opencl_build_option(300), "-cl-std=CL3.0") == 0);
    CHECK(strcmp(lis_opencl_build_option(200), "-cl-std=CL2.0") == 0);
    CHECK(strcmp(lis_opencl_build_option(120), "-cl-std=CL1.2") == 0);
    CHECK(lis_opencl_build_option(312) == NULL);
    puts("PASS: OpenCL language selection policy");
    if (argc == 2 && !strcmp(argv[1], "--policy-only")) { rc = 0; goto done; }

    if (!lis_cl_load(&s.cl)) {
        CHECK(!lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
        CHECK(s.disabled && !s.cl.handle && y[0] == 99);
        puts("SKIP: OpenCL runtime unavailable; CPU fallback contract checked");
        rc = 77;
        goto done;
    }
    selected = lis_opencl_select_gpu(&s.cl);
    if (!selected.device) {
        CHECK(!lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
        CHECK(s.disabled && !s.cl.handle && y[0] == 99);
        puts("SKIP: no compatible GPU; CPU fallback contract checked");
        rc = 77;
        goto done;
    }
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(s.api_version == selected.api_version);
    CHECK(s.c_version == selected.c_version);
    printf("OpenCL runtime %d.%d, kernel language %s\n",
           s.api_version / 100, (s.api_version % 100) / 10,
           lis_opencl_build_option(s.c_version));
    CHECK(matches(y, first, 4));
    CHECK(s.matrix_uploads == 3);
    context = s.context;
    kernel = s.kernel;
    memcpy(buffers, s.buffers, sizeof(buffers));

    /* Same matrix, new vector: no CSR uploads and no resource recreation. */
    x[0] = 3;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_x, 4));
    CHECK(s.matrix_uploads == 3);
    CHECK(s.context == context && s.kernel == kernel);
    CHECK(memcmp(buffers, s.buffers, sizeof(buffers)) == 0);

    /* In-place changes must invalidate exactly the modified CSR buffer. */
    val[0] = 4;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_val, 4));
    CHECK(s.matrix_uploads == 4);
    idx[1] = 1;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_idx, 4));
    CHECK(s.matrix_uploads == 5);
    ptr[1] = 1;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_ptr, 4));
    CHECK(s.matrix_uploads == 6);

    /* Different matrix sizes keep the context/program but resize buffers. */
    CHECK(lis_opencl_csr_spmv_cached(&s, 2, 2, ptr2, idx2, val2, x2, y));
    CHECK(matches(y, exp2, 2));
    CHECK(s.matrix_uploads == 9);
    CHECK(s.context == context && s.kernel == kernel);
    CHECK(s.sizes[0] == 3 * sizeof(cl_int));
    CHECK(s.sizes[4] == 2 * sizeof(cl_double));

    /* Invalid input cannot corrupt the caller's output or cached state. */
    CHECK(!lis_opencl_csr_spmv_cached(&s, 2, 2, NULL, idx2, val2, x2, y));
    CHECK(matches(y, exp2, 2));
    CHECK(s.matrix_uploads == 9);
    CHECK(test_device_blas(&s));
    CHECK(test_resident_krylov(&s));
    rc = 0;
    puts("PASS: OpenCL CSR SpMV, matrix transfer reuse and native FP64 BLAS");
done:
    lis_opencl_state_destroy(&s);
    return rc;
}
