/* Compare operations on matrices in every storage format with the same
 * operation on the entries themselves: products and transposed products, before
 * and after splitting the matrix into L, D and U.
 * Also conversion, copy, shift and norm, which must not leak memory.
 * Also diagonal scaling.
 * Also the triangular solves and the SSOR preconditioner.
 * Also the ILU preconditioner.
 *
 * With OpenMP, everything runs with one and with three threads. The program
 * can be started on one or more MPI processes.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define TOL 1.0e-9

/* not declared in the headers */
extern LIS_INT lis_matrix_normf_bsr(LIS_MATRIX A, LIS_SCALAR *nrm);
extern LIS_INT lis_matrix_normf_bsc(LIS_MATRIX A, LIS_SCALAR *nrm);

static const char *format[] = {"", "CSR", "CSC", "MSR", "DIA", "ELL", "JAD", "BSR", "BSC", "VBR", "COO", "DNS"};
static int nfail = 0;
static int rank = 0;

static double size_of(LIS_SCALAR x)
{
#ifdef _COMPLEX
	return (double)cabs(x);
#else
	return fabs((double)x);
#endif
}

/* Dense blocks of 2, 3, 1 and 4 rows, coupled to the blocks next to them.
 * The matrix is not symmetric.
 */
static LIS_INT group(LIS_INT i)
{
	LIS_INT q = i % 10;
	return 4 * (i / 10) + (q < 2 ? 0 : q < 5 ? 1 : q < 6 ? 2 : 3);
}

static LIS_SCALAR entry(LIS_INT i, LIS_INT j)
{
	LIS_INT d = group(i) - group(j);
	double  a = 0.0;

	if (i == j) a = 12.0 + i % 7;
	else if (d == 0) a = 1.0 + 0.3 * (i % 3) - 0.2 * (j % 4);
	else if (d == 1) a = -0.5 - 0.1 * (j % 4);
	else if (d == -1) a = 0.7 + 0.1 * (i % 3);
#ifdef _COMPLEX
	return (LIS_SCALAR)(a + (i == j ? 0.0 : 0.3 * a * ((i + 2 * j) % 3)) * _Complex_I);
#else
	return (LIS_SCALAR)a;
#endif
}

static LIS_SCALAR xvalue(LIS_INT i)
{
#ifdef _COMPLEX
	return (LIS_SCALAR)(1.0 + i % 5 + (i % 3) * _Complex_I);
#else
	return (LIS_SCALAR)(1.0 + i % 5);
#endif
}

/* Count a failure once, although every process calls this. */
static void check(int bad, const char *what, LIS_INT type, LIS_INT block, LIS_INT n, int split)
{
#ifdef USE_MPI
	int all;
	MPI_Allreduce(&bad, &all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
	bad = all;
#endif
	if (!bad) return;
	nfail++;
	if (rank == 0) printf("%s, block size %d, n = %d%s: %s failed\n", format[type], (int)block, (int)n, split ? ", split" : "", what);
}

static LIS_INT convert(LIS_MATRIX A, LIS_INT type, LIS_INT block, LIS_MATRIX *B)
{
	LIS_INT err;

	err = lis_matrix_duplicate(A, B);
	if (err) return err;
	lis_matrix_set_type(*B, type);
	if (type == LIS_MATRIX_BSR || type == LIS_MATRIX_BSC) lis_matrix_set_blocksize(*B, block, block, NULL, NULL);
	return lis_matrix_convert(A, *B);
}

static LIS_INT build(LIS_INT type, LIS_INT block, LIS_INT n, LIS_MATRIX *A)
{
	LIS_MATRIX B;
	LIS_INT    err, i, j, is, ie;

	err = lis_matrix_create(LIS_COMM_WORLD, &B);
	if (err) return err;
	lis_matrix_set_size(B, 0, n);
	lis_matrix_get_range(B, &is, &ie);
	for (i = is; i < ie; i++)
		for (j = 0; j < n; j++)
			if (size_of(entry(i, j)) != 0.0) lis_matrix_set_value(LIS_INS_VALUE, i, j, entry(i, j), B);
	lis_matrix_set_type(B, LIS_MATRIX_CSR);
	err = lis_matrix_assemble(B);
	if (err || type == LIS_MATRIX_CSR)
	{
		*A = B;
		return err;
	}
	err = convert(B, type, block, A);
	lis_matrix_destroy(B);
	return err;
}

/* What the matrix should hold: entry(i,j), changed by one of the operations */
enum change { NONE, SHIFTED, JACOBI, SYMMETRIC };

static LIS_SCALAR expected(enum change c, LIS_INT i, LIS_INT j)
{
	LIS_SCALAR a = entry(i, j);

	if (c == SHIFTED) return a - (LIS_SCALAR)0.25 * a;
	if (c == JACOBI) return a / entry(i, i);
	if (c == SYMMETRIC) return a / (LIS_SCALAR)sqrt(size_of(entry(i, i)) * size_of(entry(j, j)));
	return a;
}

/* y = A x and y = A^H x, twice, as the second call finds the values the first
 * one left in y */
static int products_differ(LIS_MATRIX A, enum change c)
{
	LIS_VECTOR x, y;
	LIS_SCALAR value, sum;
	LIS_INT    i, j, is, ie, n, ln;
	int        k, bad = 0;

	lis_matrix_get_size(A, &ln, &n);
	lis_matrix_get_range(A, &is, &ie);
	lis_vector_duplicate(A, &x);
	lis_vector_duplicate(A, &y);
	for (i = is; i < ie; i++) lis_vector_set_value(LIS_INS_VALUE, i, xvalue(i), x);
	for (k = 0; k < 4; k++)
	{
		if (k < 2) lis_matvec(A, x, y);
		else lis_matvech(A, x, y);
		for (i = is; i < ie; i++)
		{
			sum = 0.0;
			for (j = 0; j < n; j++) sum += (k < 2 ? expected(c, i, j) : conj(expected(c, j, i))) * xvalue(j);
			lis_vector_get_value(y, i, &value);
			if (!(size_of(value - sum) <= TOL * (1.0 + size_of(sum)))) bad = 1;
		}
	}
	lis_vector_destroy(x);
	lis_vector_destroy(y);
	return bad;
}

static void test_products(LIS_INT type, LIS_INT block, LIS_INT n)
{
	LIS_MATRIX A;
	LIS_INT    err;

	err = build(type, block, n, &A);
	check(err != LIS_SUCCESS, "building the matrix", type, block, n, 0);
	if (err) return;
	check(products_differ(A, NONE), "product", type, block, n, 0);
	err = lis_matrix_split(A);
	check(err != LIS_SUCCESS || products_differ(A, NONE), "product", type, block, n, 1);
	lis_matrix_destroy(A);
}

static void test_conversion(LIS_INT type, LIS_INT block, LIS_INT n, int split)
{
	LIS_MATRIX A, B;
	LIS_INT    err, target;
	size_t     before = 0, after = 0;
#ifndef _COMPLEX
	LIS_SCALAR norm;
	LIS_INT    i, j, is, ie;
	double     sum = 0.0;
#endif

	lis_memory_get_payload_stats(&before, NULL, NULL, NULL);
	if (build(type, block, n, &A)) return;
	if (split) lis_matrix_split(A);

	target = type == LIS_MATRIX_CSR ? LIS_MATRIX_CSC : LIS_MATRIX_CSR;
	err = convert(A, target, 1, &B);
	check(err != LIS_SUCCESS || products_differ(B, NONE), "conversion", type, block, n, split);
	lis_matrix_destroy(B);

	lis_matrix_duplicate(A, &B);
	lis_matrix_set_type(B, type);
	err = lis_matrix_copy(A, B);
	check(err != LIS_SUCCESS || products_differ(B, NONE), "copy", type, block, n, split);
	lis_matrix_destroy(B);

#ifndef _COMPLEX
	/* The norms do not take the absolute values of complex numbers. */
	if (type == LIS_MATRIX_BSR || type == LIS_MATRIX_BSC)
	{
		lis_matrix_get_range(A, &is, &ie);
		for (i = is; i < ie; i++)
			for (j = 0; j < n; j++) sum += size_of(entry(i, j)) * size_of(entry(i, j));
		if (type == LIS_MATRIX_BSR) lis_matrix_normf_bsr(A, &norm);
		else lis_matrix_normf_bsc(A, &norm);
		check(!(fabs(size_of(norm) - sqrt(sum)) <= TOL * sqrt(sum)), "norm", type, block, n, split);
	}
#endif

	if (!split)
	{
		build(LIS_MATRIX_CSR, 1, n, &B);
		err = lis_matrix_shift_matrix(A, B, (LIS_SCALAR)0.25);
		check(err != LIS_SUCCESS || products_differ(A, SHIFTED), "shift by a matrix", type, block, n, 0);
		lis_matrix_destroy(B);
	}
	lis_matrix_destroy(A);
	lis_memory_get_payload_stats(&after, NULL, NULL, NULL);
	check(after != before, "freeing the memory", type, block, n, split);
}

/* The vectors are created without the matrix, as a caller would do. */
static void test_scaling(LIS_INT type, LIS_INT block, LIS_INT n, int split, LIS_INT action)
{
	LIS_MATRIX A;
	LIS_VECTOR b, d;

	if (build(type, block, n, &A)) return;
	if (split) lis_matrix_split(A);
	lis_vector_create(LIS_COMM_WORLD, &b);
	lis_vector_set_size(b, 0, n);
	lis_vector_create(LIS_COMM_WORLD, &d);
	lis_vector_set_size(d, 0, n);
	lis_matrix_scale(A, b, d, action);
	if (action == LIS_SCALE_JACOBI) check(products_differ(A, JACOBI), "Jacobi scaling", type, block, n, split);
	else check(products_differ(A, SYMMETRIC), "symmetric scaling", type, block, n, split);
	lis_vector_destroy(b);
	lis_vector_destroy(d);
	lis_matrix_destroy(A);
}

static LIS_SCALAR dot(LIS_VECTOR a, LIS_VECTOR b, LIS_INT n)
{
	LIS_SCALAR sum = 0.0;
	LIS_INT    i;

	for (i = 0; i < n; i++) sum += conj(a->value[i]) * b->value[i];
	return sum;
}

/* lis_matrix_solveh must be the conjugate transpose of lis_matrix_solve:
 * (q, S p) = (S^H q, p) on every process. The transposed lower solve is an
 * upper solve. For the formats without blocks, the result of the lower and the
 * upper solve is also checked against the entries. */
static void test_solves(LIS_INT type, LIS_INT block, LIS_INT n)
{
	static const LIS_INT flag[3] = {LIS_MATRIX_LOWER, LIS_MATRIX_UPPER, LIS_MATRIX_SSOR};
	static const LIS_INT flagh[3] = {LIS_MATRIX_UPPER, LIS_MATRIX_LOWER, LIS_MATRIX_SSOR};
	static const char *name[3] = {"lower solve", "upper solve", "SSOR solve"};
	LIS_MATRIX A;
	LIS_VECTOR p, q, x, y;
	LIS_SCALAR s, t;
	LIS_INT    i, j, is, ie;
	int        k, bad;

	if (build(type, block, n, &A)) return;
	lis_matrix_get_range(A, &is, &ie);
	lis_matrix_split(A);
	lis_matrix_diag_duplicateM(A, &A->WD);
	lis_matrix_diag_copy(A->D, A->WD);
	lis_matrix_diag_inverse(A->WD);
	lis_vector_duplicate(A, &p);
	lis_vector_duplicate(A, &q);
	lis_vector_duplicate(A, &x);
	lis_vector_duplicate(A, &y);
	for (i = is; i < ie; i++)
	{
		lis_vector_set_value(LIS_INS_VALUE, i, xvalue(i), p);
		lis_vector_set_value(LIS_INS_VALUE, i, xvalue(3 * i + 1), q);
	}
	for (k = 0; k < 3; k++)
	{
		/* The solves must not use what is stored for other processes. */
		for (i = ie - is; i < A->np + A->pad; i++) x->value[i] = 1.0e3;
		lis_matrix_solve(A, p, x, flag[k]);
		lis_matrix_solveh(A, q, y, flagh[k]);
		s = dot(q, x, ie - is);
		t = dot(y, p, ie - is);
		bad = !(size_of(s - t) <= TOL * (1.0 + size_of(s)));
		if (k < 2 && type != LIS_MATRIX_BSR && type != LIS_MATRIX_BSC && type != LIS_MATRIX_VBR)
			for (i = is; i < ie; i++)
			{
				s = 0.0;
				for (j = k == 0 ? is : i; j < (k == 0 ? i + 1 : ie); j++) s += entry(i, j) * x->value[j - is];
				if (!(size_of(s - p->value[i - is]) <= TOL * (1.0 + size_of(s)))) bad = 1;
			}
		check(bad, name[k], type, block, n, 1);
	}
	lis_vector_destroy(p);
	lis_vector_destroy(q);
	lis_vector_destroy(x);
	lis_vector_destroy(y);
	lis_matrix_destroy(A);
}

/* BiCG also needs the transposed preconditioner. */
static void test_solver(LIS_INT type, LIS_INT block, LIS_INT n, char *options)
{
	LIS_MATRIX A;
	LIS_VECTOR b, x, u;
	LIS_SOLVER solver;
	LIS_INT    i, is, ie, err, status = LIS_SUCCESS;
	LIS_REAL   error;

	if (build(type, block, n, &A)) return;
	lis_matrix_get_range(A, &is, &ie);
	lis_vector_duplicate(A, &b);
	lis_vector_duplicate(A, &x);
	lis_vector_duplicate(A, &u);
	for (i = is; i < ie; i++) lis_vector_set_value(LIS_INS_VALUE, i, xvalue(i), u);
	lis_matvec(A, u, b);
	lis_solver_create(&solver);
	lis_solver_set_option("-i bicg -tol 1.0e-11 -maxiter 60 -print none", solver);
	lis_solver_set_option(options, solver);
	err = lis_solve(A, b, x, solver);
	lis_solver_get_status(solver, &status);
	lis_vector_axpy(-1.0, u, x);
	lis_vector_nrm2(x, &error);
	check(err != LIS_SUCCESS || status != LIS_SUCCESS || !((double)error < 1.0e-6), options, type, block, n, 0);
	lis_solver_destroy(solver);
	lis_vector_destroy(b);
	lis_vector_destroy(x);
	lis_vector_destroy(u);
	lis_matrix_destroy(A);
}

/* The diagonal of a VBR matrix, and a block of more than 1024 rows */
static void test_vbr(void)
{
	LIS_MATRIX A, B;
	LIS_VECTOR d, x, y;
	LIS_SCALAR value;
	LIS_INT    i, j, is, ie;
	LIS_INT    n = 47, m = 1100;
	int        k, bad = 0;

	if (build(LIS_MATRIX_VBR, 1, n, &A)) return;
	lis_matrix_get_range(A, &is, &ie);
	lis_vector_duplicate(A, &d);
	for (k = 0; k < 2; k++)
	{
		if (k == 1) lis_matrix_shift_diagonal(A, (LIS_SCALAR)0.5);
		lis_matrix_get_diagonal(A, d);
		for (i = is; i < ie; i++)
		{
			lis_vector_get_value(d, i, &value);
			if (!(size_of(value - entry(i, i) + (LIS_SCALAR)(0.5 * k)) <= TOL)) bad = 1;
		}
	}
	check(bad, "diagonal", LIS_MATRIX_VBR, 1, n, 0);
	lis_vector_destroy(d);
	lis_matrix_destroy(A);

	lis_matrix_create(LIS_COMM_WORLD, &B);
	lis_matrix_set_size(B, m, 0);
	lis_matrix_get_range(B, &is, &ie);
	for (i = is; i < ie; i++)
		for (j = is; j < ie; j++) lis_matrix_set_value(LIS_INS_VALUE, i, j, (LIS_SCALAR)(i == j ? 2.0 * m : 0.5), B);
	lis_matrix_set_type(B, LIS_MATRIX_CSR);
	lis_matrix_assemble(B);
	bad = convert(B, LIS_MATRIX_VBR, 1, &A) != LIS_SUCCESS;
	lis_matrix_destroy(B);
	if (!bad)
	{
		/* With one block, the SSOR solve gives the exact solution. */
		lis_vector_duplicate(A, &x);
		lis_vector_duplicate(A, &y);
		lis_vector_set_all(1.0, x);
		lis_matvec(A, x, y);
		lis_matrix_split(A);
		lis_matrix_diag_duplicateM(A, &A->WD);
		lis_matrix_diag_copy(A->D, A->WD);
		lis_matrix_diag_inverse(A->WD);
		lis_matrix_solve(A, y, x, LIS_MATRIX_SSOR);
		for (i = 0; i < m; i++)
			if (!(size_of(x->value[i] - (LIS_SCALAR)1.0) <= TOL)) bad = 1;
		lis_vector_destroy(x);
		lis_vector_destroy(y);
	}
	check(bad, "solve with a large block", LIS_MATRIX_VBR, m, m, 1);
	lis_matrix_destroy(A);
}

int main(int argc, char *argv[])
{
	static const LIS_INT size[] = {13, 31, 64};
	LIS_INT type, block, last, n;
	int     k, t;
	int     split;
	int     fill;
	char    options[64];

#ifdef _OPENMP
	/* Lis takes its thread capacity from the setting at initialization. */
	omp_set_num_threads(3);
#endif
	if (lis_initialize(&argc, &argv)) return 1;
#ifdef USE_MPI
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
	for (t = 1; t <= 3; t += 2)
	{
#ifdef _OPENMP
		omp_set_num_threads(t);
#else
		if (t > 1) break;
#endif
		for (k = 0; k < 3; k++)
		{
			n = size[k];
			for (type = LIS_MATRIX_CSR; type <= LIS_MATRIX_DNS; type++)
			{
				last = type == LIS_MATRIX_BSR || type == LIS_MATRIX_BSC ? 4 : 1;
				for (block = 1; block <= last; block++)
				{
					test_products(type, block, n);
					for (split = 0; split < 2; split++)
					{
						test_conversion(type, block, n, split);
						test_scaling(type, block, n, split, LIS_SCALE_JACOBI);
						/* Lis has no symmetric scaling for VBR. */
						if (type != LIS_MATRIX_VBR) test_scaling(type, block, n, split, LIS_SCALE_SYMM_DIAG);
					}
					if (type == LIS_MATRIX_COO) continue; /* no solves */
					test_solves(type, block, n);
					test_solver(type, block, n, "-p ssor");
				}
			}
			for (block = 1; block <= 6; block++)
				for (fill = 0; fill < 2; fill++)
				{
					sprintf(options, "-p ilu -ilu_fill %d", fill);
					test_solver(LIS_MATRIX_BSR, block, n, options);
					if (block > 1) continue;
					test_solver(LIS_MATRIX_CSR, 1, n, options);
					test_solver(LIS_MATRIX_VBR, 1, n, options);
				}
		}
		test_vbr();
	}
	if (rank == 0)
	{
		if (nfail) printf("testmatrixformats: %d checks failed\n", nfail);
		else printf("testmatrixformats: all checks passed\n");
	}
	lis_finalize();
	return nfail != 0;
}
