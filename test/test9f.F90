! Test of the Fortran module "lis" (src/fortran/lis_module.F90).
! Returns a nonzero exit code if a check fails.

#ifdef COMPLEX
#define LIS_SCALAR_TYPE complex(LIS_SCALAR)
#else
#define LIS_SCALAR_TYPE real(LIS_SCALAR)
#endif

MODULE test9f_callbacks
USE, INTRINSIC :: ISO_C_BINDING
USE lis
IMPLICIT NONE
CONTAINS

! y = tridiag(-1, 2, -1)*x; user_data points to n
FUNCTION laplace(user_data, x, y) RESULT(ierr) BIND(C)
  TYPE(C_PTR), VALUE :: user_data
  LIS_SCALAR_TYPE, INTENT(IN) :: x(*)
  LIS_SCALAR_TYPE, INTENT(INOUT) :: y(*)
  INTEGER(LIS_INT) :: ierr
  INTEGER(LIS_INT), POINTER :: n
  INTEGER(LIS_INT) :: i

  CALL C_F_POINTER(user_data, n)
  DO i = 1, n
    y(i) = 2*x(i)
    IF (i > 1) y(i) = y(i) - x(i - 1)
    IF (i < n) y(i) = y(i) - x(i + 1)
  END DO
  ierr = LIS_SUCCESS
END FUNCTION laplace

SUBROUTINE monitor(solver, iter, residual, tolerance, kind_, user_data) BIND(C)
  TYPE(LIS_SOLVER), VALUE :: solver
  INTEGER(LIS_INT), VALUE :: iter
  REAL(LIS_REAL), VALUE :: residual, tolerance
  INTEGER(LIS_INT), VALUE :: kind_
  TYPE(C_PTR), VALUE :: user_data
  INTEGER(LIS_INT), POINTER :: counter
  INTEGER(LIS_INT) :: ierr, nsol

  CALL C_F_POINTER(user_data, counter)
  ierr = lis_solver_get_solver(solver, nsol)
  IF (nsol == LIS_SOLVER_CG .AND. iter >= 0 .AND. residual >= 0 .AND. &
      tolerance > 0 .AND. kind_ >= 0) counter = counter + 1
END SUBROUTINE monitor
END MODULE test9f_callbacks

PROGRAM test9f
USE, INTRINSIC :: ISO_C_BINDING
USE lis
USE test9f_callbacks
#ifdef USE_MPI
USE mpi
#endif
IMPLICIT NONE

INTEGER(LIS_INT), PARAMETER :: n = 50
REAL(LIS_REAL), PARAMETER :: tol = 1.0E-8_LIS_REAL
INTEGER :: nfail = 0, me = 0, np = 1
#ifdef USE_MPI
INTEGER :: mpierr, total
#endif
INTEGER(LIS_INT) :: ierr

ierr = lis_initialize()
CALL check(ierr == LIS_SUCCESS, "initialize")
#ifdef USE_MPI
CALL MPI_COMM_RANK(LIS_COMM_WORLD, me, mpierr)
CALL MPI_COMM_SIZE(LIS_COMM_WORLD, np, mpierr)
#endif

CALL test_vector()
CALL test_vector_ranges()
CALL test_solve()
CALL test_csr()
CALL test_matrix_ops()
CALL test_file()
CALL test_eigen()
CALL test_block_cg()
IF (np == 1) CALL test_user_matrix()
#ifndef USE_MPI
IF (LIS_REAL == C_DOUBLE .AND. LIS_INT == C_INT .AND. &
    .NOT. LIS_SCALAR_IS_COMPLEX) CALL test_sparse_session()
#endif

#ifdef USE_MPI
CALL MPI_ALLREDUCE(nfail, total, 1, MPI_INTEGER, MPI_SUM, LIS_COMM_WORLD, &
                   mpierr)
nfail = total
#endif
IF (me == 0) THEN
  IF (nfail == 0) PRINT '(a)', "LIS_FORTRAN_MODULE=PASS"
  IF (nfail /= 0) PRINT '(a,i0)', "LIS_FORTRAN_MODULE=FAIL ", nfail
END IF
ierr = lis_finalize()
IF (nfail /= 0) STOP 1

CONTAINS

SUBROUTINE check(ok, name)
  LOGICAL, INTENT(IN) :: ok
  CHARACTER(*), INTENT(IN) :: name
  IF (ok) RETURN
  nfail = nfail + 1
  PRINT '(a,i0,2a)', "rank ", me, " FAILED: ", name
END SUBROUTINE check

FUNCTION s(x)
  INTEGER(LIS_INT), INTENT(IN) :: x
  LIS_SCALAR_TYPE :: s
  s = x
END FUNCTION s

! Laplace matrix through lis_matrix_set_value
SUBROUTINE laplace_matrix(A)
  TYPE(LIS_MATRIX), INTENT(INOUT) :: A
  INTEGER(LIS_INT) :: i, is, ie

  ierr = lis_matrix_create(LIS_COMM_WORLD, A)
  CALL check(ierr == LIS_SUCCESS, "matrix_create")
  ierr = lis_matrix_set_size(A, 0_LIS_INT, n)
  ierr = lis_matrix_get_range(A, is, ie)
  DO i = is, ie - 1
    IF (i > 1) ierr = lis_matrix_set_value(LIS_INS_VALUE, i, i - 1, &
                                           s(-1_LIS_INT), A)
    IF (i < n) ierr = lis_matrix_set_value(LIS_INS_VALUE, i, i + 1, &
                                           s(-1_LIS_INT), A)
    ierr = lis_matrix_set_value(LIS_INS_VALUE, i, i, s(2_LIS_INT), A)
  END DO
  ierr = lis_matrix_set_type(A, LIS_MATRIX_CSR)
  ierr = lis_matrix_assemble(A)
  CALL check(ierr == LIS_SUCCESS, "matrix_assemble")
END SUBROUTINE laplace_matrix

! x(i) = i, 1-based global numbering
SUBROUTINE ramp(x)
  TYPE(LIS_VECTOR), INTENT(IN) :: x
  INTEGER(LIS_INT) :: i, is, ie
  ierr = lis_vector_get_range(x, is, ie)
  DO i = is, ie - 1
    ierr = lis_vector_set_value(LIS_INS_VALUE, i, s(i), x)
  END DO
END SUBROUTINE ramp

FUNCTION distance(x, y) RESULT(ans)
  TYPE(LIS_VECTOR), INTENT(IN) :: x, y
  REAL(LIS_REAL) :: ans
  TYPE(LIS_VECTOR) :: d
  ierr = lis_vector_duplicate(x, d)
  ierr = lis_vector_copy(x, d)
  ierr = lis_vector_axpy(s(-1_LIS_INT), y, d)
  ierr = lis_vector_nrm2(d, ans)
  ierr = lis_vector_destroy(d)
END FUNCTION distance

SUBROUTINE test_vector()
  TYPE(LIS_VECTOR) :: x, y
  INTEGER(LIS_INT) :: ln, gn, is, ie, i
  LIS_SCALAR_TYPE :: v
  LIS_SCALAR_TYPE :: all(n)
  LIS_SCALAR_TYPE, ALLOCATABLE, TARGET :: mine(:)
  REAL(LIS_REAL) :: r

  CALL check(lis_vector_is_null(x) == LIS_TRUE, "new handle is null")
  ierr = lis_vector_create(LIS_COMM_WORLD, x)
  CALL check(lis_vector_is_null(x) == LIS_TRUE, "vector without size is null")
  ierr = lis_vector_set_size(x, 0_LIS_INT, n)
  CALL check(ierr == LIS_SUCCESS, "vector_set_size")
  CALL check(lis_vector_is_null(x) == LIS_FALSE, "vector is not null")
  ierr = lis_vector_get_size(x, ln, gn)
  ierr = lis_vector_get_range(x, is, ie)
  CALL check(gn == n .AND. ie - is == ln, "vector size and range")
  IF (me == 0) CALL check(is == 1, "range is 1-based")
  IF (me == np - 1) CALL check(ie == n + 1, "range end")

  CALL ramp(x)
  ierr = lis_vector_get_value(x, is, v)
  CALL check(v == s(is), "get_value")
  ierr = lis_vector_gather(x, all)
  ! lis_vector_gather passes LIS_INT counts to MPI, which wants C ints
  IF (np == 1 .OR. LIS_INT == C_INT) &
    CALL check(MAXVAL(ABS(all - [(s(i), i=1, n)])) == 0, "gather")
  ierr = lis_vector_sum(x, v)
  CALL check(ABS(v - s(n*(n + 1)/2)) < tol, "sum")
  ierr = lis_vector_nrmi(x, r)
  CALL check(ABS(r - n) < tol, "nrmi")

  ierr = lis_vector_duplicate(x, y)
  ierr = lis_vector_set_all(s(2_LIS_INT), y)
  ierr = lis_vector_dot(x, y, v)
  CALL check(ABS(v - s(n*(n + 1))) < tol, "dot")

  ALLOCATE (mine(2*ln))
  mine = s(7_LIS_INT)
  CALL check(lis_vector_set_external(y, mine(1:2*ln:2)) /= LIS_SUCCESS, &
             "set_external rejects a strided array")
  ierr = lis_vector_set_external(y, mine)
  CALL check(ierr == LIS_SUCCESS, "set_external")
  ierr = lis_vector_scale(s(3_LIS_INT), y)
  CALL check(mine(1) == s(21_LIS_INT), "external storage is shared")

  ierr = lis_vector_destroy(y)
  CALL check(lis_vector_is_null(y) == LIS_TRUE, "destroy resets the handle")
  ierr = lis_vector_destroy(y)
  CALL check(ierr == LIS_SUCCESS, "second destroy")
  DEALLOCATE (mine)
  ierr = lis_vector_destroy(x)
END SUBROUTINE test_vector

! Strided and indexed access; every start is 1-based, also in value
SUBROUTINE test_vector_ranges()
  TYPE(LIS_VECTOR) :: v, w
  INTEGER(LIS_INT) :: is, ie, m, i
  LIS_SCALAR_TYPE :: a(2*n), b(2*n)

  ierr = lis_vector_create(LIS_COMM_WORLD, v)
  ierr = lis_vector_set_size(v, 0_LIS_INT, n)
  ierr = lis_vector_get_range(v, is, ie)
  m = (ie - is)/2
  a = [(s(i), i=1, 2*n)]

  ! Adding to a new vector starts from zero: v(is::2) = 2*a(1:m)
  ierr = lis_vector_set_values_strided(LIS_ADD_VALUE, is, 2_LIS_INT, m, a, &
                              v, s(2_LIS_INT), 1_LIS_INT, 1_LIS_INT)
  CALL check(ierr == LIS_SUCCESS, "set_values_strided")
  ierr = lis_vector_set_value_strided(LIS_INS_VALUE, is + 1, 2_LIS_INT, m, &
                                      s(-1_LIS_INT), v)
  b = 0
  ierr = lis_vector_get_values(v, is, 2*m, b)
  CALL check(ALL(b(1:2*m:2) == 2*a(1:m)) .AND. &
             ALL(b(2:2*m:2) == s(-1_LIS_INT)), "strided values")

  ! b(3), b(6), ... = v(is), v(is+2), ...
  b = 0
  ierr = lis_vector_get_values_strided(v, is, 2_LIS_INT, m, b, 3_LIS_INT, &
                                       3_LIS_INT)
  CALL check(ierr == LIS_SUCCESS .AND. ALL(b(3:3*m:3) == 2*a(1:m)) .AND. &
             b(1) == 0, "get_values_strided")

  ierr = lis_vector_set_values_indexed(LIS_INS_VALUE, 2_LIS_INT, &
                             [ie - 1, is], a(7:8), v, s(3_LIS_INT))
  ierr = lis_vector_get_values_indexed(v, 2_LIS_INT, [is, ie - 1], b)
  CALL check(ierr == LIS_SUCCESS .AND. b(1) == s(24_LIS_INT) .AND. &
             b(2) == s(21_LIS_INT), "indexed values")

  ierr = lis_vector_duplicate(v, w)
  ierr = lis_vector_set_all(s(0_LIS_INT), w)
  ierr = lis_vector_set_values_from_vector(LIS_INS_VALUE, is + 1, 1_LIS_INT, &
                 1_LIS_INT, v, w, s(2_LIS_INT), is, 1_LIS_INT)
  ierr = lis_vector_get_values(w, is, 2_LIS_INT, b)
  CALL check(ierr == LIS_SUCCESS .AND. b(1) == 0 .AND. &
             b(2) == s(48_LIS_INT), "set_values_from_vector")
  ierr = lis_vector_destroy(v)
  ierr = lis_vector_destroy(w)
END SUBROUTINE test_vector_ranges

SUBROUTINE test_block_cg()
  TYPE(LIS_MATRIX) :: A
  TYPE(LIS_VECTOR) :: b(2), x(2), u(2)
  INTEGER(LIS_INT) :: steps, scalar_steps(2)
  REAL(LIS_REAL) :: resid(2)
  INTEGER :: j

  CALL laplace_matrix(A)
  DO j = 1, 2
    ierr = lis_vector_duplicate(A, b(j))
    ierr = lis_vector_duplicate(A, x(j))
    ierr = lis_vector_duplicate(A, u(j))
    ierr = lis_vector_set_all(s(0_LIS_INT), x(j))
  END DO
  CALL ramp(u(1))
  ierr = lis_vector_set_all(s(1_LIS_INT), u(2))
  DO j = 1, 2
    ierr = lis_matvec(A, u(j), b(j))
  END DO
  ierr = lis_solve_block_cg(A, 2_LIS_INT, b, x, 200_LIS_INT, &
                            1.0E-12_LIS_REAL, steps, scalar_steps, resid)
  IF (ierr /= LIS_ERR_NOT_IMPLEMENTED) &
    CALL check(ierr == LIS_SUCCESS .AND. steps > 0 .AND. &
               distance(x(1), u(1)) < 1.0E-6_LIS_REAL .AND. &
               distance(x(2), u(2)) < 1.0E-6_LIS_REAL, "block_cg")
  DO j = 1, 2
    ierr = lis_vector_destroy(b(j))
    ierr = lis_vector_destroy(x(j))
    ierr = lis_vector_destroy(u(j))
  END DO
  ierr = lis_matrix_destroy(A)
END SUBROUTINE test_block_cg

#ifndef USE_MPI
! Managed session on 1-based CSR arrays, solved again after new values
SUBROUTINE test_sparse_session()
  TYPE(LIS_SPARSE_AUTO_SESSION) :: session
  TYPE(LIS_SPARSE_REAL64_DESC) :: desc
  TYPE(LIS_AUTO_CERTIFIED_REPORT) :: report
  TYPE(LIS_AUTO_REAL64_REPORT) :: full
  INTEGER(LIS_INT), ALLOCATABLE, TARGET :: ia(:), ja(:)
  LIS_SCALAR_TYPE, ALLOCATABLE, TARGET :: val(:)
  REAL(C_DOUBLE), ALLOCATABLE, TARGET :: rval(:)
  REAL(C_DOUBLE) :: rhs(n), sol(n)

  CALL laplace_csr(1_LIS_INT, n + 1, 1_LIS_INT, ia, ja, val)
  ALLOCATE (rval, source=REAL(val, C_DOUBLE))
  desc%struct_size = INT(C_SIZEOF(desc), C_INT32_T)
  desc%format = LIS_SPARSE_REAL64_CSR
  desc%index_bytes = 4
  desc%origin = 1
  desc%n = n
  desc%nnz = ia(n + 1) - 1
  desc%ptr = C_LOC(ia)
  desc%index = C_LOC(ja)
  desc%values = C_LOC(rval)

  ierr = lis_sparse_auto_session_create(session)
  CALL check(ierr == LIS_SUCCESS, "sparse session create")
  ierr = lis_sparse_auto_session_configure_class(session, &
           LIS_AUTO_CLASS_SPD, 1.0E-12_LIS_REAL, 500_LIS_INT, 40_LIS_INT)
  CALL check(ierr == LIS_SUCCESS, "sparse session class")
  ierr = lis_sparse_auto_session_bind(session, desc)
  CALL check(ierr == LIS_SUCCESS, "sparse session bind")

  rhs = 0
  rhs(1) = 1
  rhs(n) = 1              ! solution 1
  ierr = lis_sparse_auto_session_solve_certified(session, rhs, sol, n, &
           1.0E-9_LIS_REAL, 0_LIS_INT, fallback_budget=0_LIS_INT, &
           report=report)
  CALL check(ierr == LIS_SUCCESS .AND. &
             report%accepted_path == LIS_AUTO_CERTIFIED_PRIMARY .AND. &
             MAXVAL(ABS(sol - 1)) < 1.0E-7, "sparse session solve")

  rval = 2*rval
  ierr = lis_sparse_auto_session_update(session, rval)
  ierr = lis_sparse_auto_session_solve(session, rhs, sol, n)
  CALL check(ierr == LIS_SUCCESS .AND. &
             MAXVAL(ABS(sol - 0.5)) < 1.0E-7, "sparse session update")
  ierr = lis_sparse_auto_session_get_report(session, full, C_SIZEOF(full))
  CALL check(ierr == LIS_SUCCESS .AND. &
             full%stage == LIS_AUTO_REAL64_STAGE_COMPLETE .AND. &
             full%solver%iterations > 0, "sparse session report")
  CALL lis_sparse_auto_session_destroy(session)
END SUBROUTINE test_sparse_session
#endif

SUBROUTINE test_solve()
  TYPE(LIS_MATRIX) :: A
  TYPE(LIS_VECTOR) :: b, x, u
  TYPE(LIS_SOLVER) :: solver
  TYPE(LIS_SOLVE_REPORT) :: report
  TYPE(LIS_SEQUENCE_DIAGNOSTICS) :: diag
  INTEGER(LIS_INT) :: iter, stat, nsol
  INTEGER(LIS_INT), TARGET :: counter
  REAL(LIS_REAL) :: resid
  CHARACTER(20) :: name
  CHARACTER(2) :: short

  CALL check(lis_matrix_is_null(A) == LIS_TRUE, "new matrix is null")
  CALL laplace_matrix(A)
  CALL check(lis_matrix_is_null(A) == LIS_FALSE, "matrix is not null")
  ierr = lis_vector_duplicate(A, u)
  ierr = lis_vector_duplicate(A, b)
  ierr = lis_vector_duplicate(A, x)
  CALL ramp(u)
  ierr = lis_matvec(A, u, b)

  CALL check(lis_solver_is_null(solver) == LIS_TRUE, "new solver is null")
  ierr = lis_solver_create(solver)
  CALL check(lis_solver_is_null(solver) == LIS_FALSE, "solver is not null")
  ierr = lis_solver_set_option("-i cg -p jacobi -tol 1.0e-12   ", solver)
  CALL check(ierr == LIS_SUCCESS, "set_option")
  counter = 0
  ierr = lis_solver_set_monitor(solver, C_FUNLOC(monitor), C_LOC(counter))
  CALL check(ierr == LIS_SUCCESS, "set_monitor")
  ierr = lis_solve(A, b, x, solver)
  CALL check(ierr == LIS_SUCCESS, "solve")
  CALL check(distance(x, u) < 1.0E-6_LIS_REAL, "solution")
  ierr = lis_solver_get_status(solver, stat)
  ierr = lis_solver_get_iter(solver, iter)
  ierr = lis_solver_get_residualnorm(solver, resid)
  CALL check(stat == LIS_SUCCESS .AND. iter > 0 .AND. resid < 1.0E-11, &
             "solver status")
  CALL check(counter > 0, "monitor callback")
  ierr = lis_solver_get_report(solver, report)
  CALL check(report%iterations == iter .AND. report%residual_norm == resid &
             .AND. report%time >= 0 .AND. report%time < 60, "solve report")

  ierr = lis_solver_get_solver(solver, nsol)
  ierr = lis_solver_get_solvername(nsol, name)
  CALL check(nsol == LIS_SOLVER_CG .AND. name == "CG", "solver name")
  ierr = lis_solver_get_solvername(LIS_SOLVER_GMRES, short)
  CALL check(short == "GM", "solver name is truncated")
  ierr = lis_solver_get_preconname(LIS_PRECON_TYPE_JACOBI, name)
  CALL check(LEN_TRIM(name) > 0, "preconditioner name")

  ierr = lis_solve_sequence(A, b, x, solver)
  ierr = lis_solver_get_sequence_diagnostics(solver, diag)
  CALL check(ierr == LIS_SUCCESS .AND. diag%total_solves == 1 .AND. &
             diag%attempts >= 1, "sequence diagnostics")

  ierr = lis_solver_destroy(solver)
  CALL check(lis_solver_is_null(solver) == LIS_TRUE, "solver is destroyed")
  ierr = lis_vector_destroy(u)
  ierr = lis_vector_destroy(b)
  ierr = lis_vector_destroy(x)
  ierr = lis_matrix_destroy(A)
  CALL check(lis_matrix_is_null(A) == LIS_TRUE, "matrix is destroyed")
END SUBROUTINE test_solve

! Local rows of the Laplace matrix in CSR
SUBROUTINE laplace_csr(is, ie, base, ia, ja, val)
  INTEGER(LIS_INT), INTENT(IN) :: is, ie, base
  INTEGER(LIS_INT), ALLOCATABLE, INTENT(OUT) :: ia(:), ja(:)
  LIS_SCALAR_TYPE, ALLOCATABLE, INTENT(OUT) :: val(:)
  INTEGER(LIS_INT) :: i, j, k

  ALLOCATE (ia(ie - is + 1), ja(3*(ie - is)), val(3*(ie - is)))
  k = 0
  ia(1) = base
  DO i = is, ie - 1
    DO j = MAX(i - 1, 1_LIS_INT), MIN(i + 1, n)
      k = k + 1
      ja(k) = j - 1 + base
      val(k) = s(MERGE(2_LIS_INT, -1_LIS_INT, i == j))
    END DO
    ia(i - is + 2) = k + base
  END DO
END SUBROUTINE laplace_csr

SUBROUTINE test_csr()
  TYPE(LIS_MATRIX) :: A, C
  TYPE(LIS_VECTOR) :: x, y, z
  INTEGER(LIS_INT), ALLOCATABLE, TARGET :: ia(:), ja(:)
  LIS_SCALAR_TYPE, ALLOCATABLE, TARGET :: val(:), val2(:)
  INTEGER(LIS_INT) :: is, ie, base, nnz

  CALL laplace_matrix(A)
  ierr = lis_matrix_get_range(A, is, ie)
  ierr = lis_vector_duplicate(A, x)
  ierr = lis_vector_duplicate(A, y)
  CALL ramp(x)
  ierr = lis_matvec(A, x, y)

  DO base = 0, 1
    CALL laplace_csr(is, ie, base, ia, ja, val)
    ierr = lis_matrix_create(LIS_COMM_WORLD, C)
    ierr = lis_matrix_set_size(C, ie - is, 0_LIS_INT)
    CALL check(lis_matrix_import_csr(ia(1:1), ja, val, C) == &
               LIS_ERR_ILL_ARG, "import_csr checks the sizes")
    ierr = lis_matrix_import_csr(ia, ja, val, C)
    CALL check(ierr == LIS_SUCCESS, "import_csr")
    ierr = lis_matrix_assemble(C)
    CALL check(ia(1) == base .AND. ja(1) == MAX(is - 2, 0_LIS_INT) + base, &
               "import_csr leaves the arrays alone")
    DEALLOCATE (ia, ja, val)
    ierr = lis_vector_duplicate(C, z)
    ierr = lis_matvec(C, x, z)
    CALL check(distance(y, z) < tol, "import_csr matvec")
    ierr = lis_vector_destroy(z)
    ierr = lis_matrix_destroy(C)
  END DO

  ! Borrowed arrays: values can be replaced, and survive the matrix
  CALL laplace_csr(is, ie, 0_LIS_INT, ia, ja, val)
  nnz = ia(ie - is + 1)
  ierr = lis_matrix_create(LIS_COMM_WORLD, C)
  ierr = lis_matrix_set_size(C, ie - is, 0_LIS_INT)
  ierr = lis_matrix_set_csr(nnz, ia, ja, val, C)
  CALL check(ierr == LIS_SUCCESS, "set_csr")
  ierr = lis_matrix_assemble(C)
  ierr = lis_vector_duplicate(C, z)
  ierr = lis_matvec(C, x, z)
  CALL check(distance(y, z) < tol, "set_csr matvec")
  ALLOCATE (val2, source=2*val)
  ierr = lis_matrix_set_csr_values_external(val2, C)
  CALL check(ierr == LIS_SUCCESS, "set_csr_values_external")
  ierr = lis_matvec(C, x, z)
  ierr = lis_vector_scale(s(2_LIS_INT), y)
  CALL check(distance(y, z) < tol, "new values matvec")
  ierr = lis_vector_destroy(z)
  ierr = lis_matrix_destroy(C)
  CALL check(val2(1) == 2*val(1), "arrays survive")
  DEALLOCATE (ia, ja, val, val2)

  ! Borrowed COO, which Lis does not support with MPI
#ifndef USE_MPI
  IF (np == 1) THEN
    ALLOCATE (ia(n), ja(n), val(n))
    ia = [(is, is=0, n - 1)]
    ja = ia
    val = s(3_LIS_INT)
    ierr = lis_matrix_create(LIS_COMM_WORLD, C)
    ierr = lis_matrix_set_size(C, 0_LIS_INT, n)
    ierr = lis_matrix_set_coo(n, ia, ja, val, C)
    CALL check(ierr == LIS_SUCCESS, "set_coo")
    ierr = lis_matrix_assemble(C)
    ierr = lis_vector_duplicate(C, z)
    ierr = lis_matvec(C, x, z)
    ierr = lis_vector_axpy(s(-3_LIS_INT), x, z)
    BLOCK
      REAL(LIS_REAL) :: r
      ierr = lis_vector_nrm2(z, r)
      CALL check(r < tol, "set_coo matvec")
    END BLOCK
    ierr = lis_vector_destroy(z)
    ierr = lis_matrix_destroy(C)
    DEALLOCATE (ia, ja, val)
  END IF
#endif

  ierr = lis_vector_destroy(x)
  ierr = lis_vector_destroy(y)
  ierr = lis_matrix_destroy(A)
END SUBROUTINE test_csr

SUBROUTINE test_matrix_ops()
  TYPE(LIS_MATRIX) :: A, C
  TYPE(LIS_VECTOR) :: d, x, y, z
  INTEGER(LIS_INT) :: is, ie, ln, gn
  LIS_SCALAR_TYPE :: v

  CALL laplace_matrix(A)
  ierr = lis_matrix_get_size(A, ln, gn)
  CALL check(gn == n, "matrix size")
  ierr = lis_matrix_get_range(A, is, ie)
  CALL check(ie - is == ln, "matrix range")
  ierr = lis_vector_duplicate(A, d)
  ierr = lis_matrix_shift_diagonal(A, s(-3_LIS_INT))
  ierr = lis_matrix_get_diagonal(A, d)
  ierr = lis_vector_get_value(d, is, v)
  CALL check(v == s(5_LIS_INT) .OR. v == s(-1_LIS_INT), "shift_diagonal")

  ! C = 2*A + 3*A
  ierr = lis_matrix_create_operator(s(2_LIS_INT), A, s(3_LIS_INT), A, C)
  CALL check(ierr == LIS_SUCCESS, "create_operator")
  ierr = lis_vector_duplicate(A, x)
  ierr = lis_vector_duplicate(A, y)
  ierr = lis_vector_duplicate(C, z)
  CALL ramp(x)
  ierr = lis_matvec(C, x, z)
  ierr = lis_matvec(A, x, y)
  ierr = lis_vector_scale(s(5_LIS_INT), y)
  CALL check(distance(y, z) < 1.0E-6_LIS_REAL, "operator matvec")
  ierr = lis_vector_get_value(z, is, v)
  ierr = lis_vector_get_value(y, is, v)
  CALL ramp(z)
  CALL check(distance(x, z) == 0, "operator vectors are 1-based")
  ierr = lis_vector_destroy(d)
  ierr = lis_vector_destroy(x)
  ierr = lis_vector_destroy(y)
  ierr = lis_vector_destroy(z)
  ierr = lis_matrix_destroy(C)
  ierr = lis_matrix_destroy(A)
END SUBROUTINE test_matrix_ops

SUBROUTINE test_file()
  CHARACTER(*), PARAMETER :: file = "test9f.mtx"
  TYPE(LIS_MATRIX) :: A, C
  TYPE(LIS_VECTOR) :: x, y, z
  INTEGER :: unit

  CALL laplace_matrix(A)
  ierr = lis_vector_duplicate(A, x)
  ierr = lis_vector_duplicate(A, y)
  CALL ramp(x)
  ierr = lis_matvec(A, x, y)
  ierr = lis_output_matrix(A, LIS_FMT_MM, file)
  CALL check(ierr == LIS_SUCCESS, "output_matrix")
  ierr = lis_matrix_create(LIS_COMM_WORLD, C)
  ierr = lis_input_matrix(C, file)
  CALL check(ierr == LIS_SUCCESS, "input_matrix")
  ierr = lis_vector_duplicate(C, z)
  ierr = lis_matvec(C, x, z)
  CALL check(distance(y, z) < tol, "matrix read back")
#ifdef USE_MPI
  CALL MPI_BARRIER(LIS_COMM_WORLD, mpierr)
#endif
  IF (me == 0) THEN
    OPEN (NEWUNIT=unit, FILE=file, STATUS="OLD")
    CLOSE (unit, STATUS="DELETE")
  END IF
  ierr = lis_vector_destroy(x)
  ierr = lis_vector_destroy(y)
  ierr = lis_vector_destroy(z)
  ierr = lis_matrix_destroy(C)
  ierr = lis_matrix_destroy(A)
END SUBROUTINE test_file

SUBROUTINE test_eigen()
  TYPE(LIS_MATRIX) :: A
  TYPE(LIS_VECTOR) :: x
  TYPE(LIS_ESOLVER) :: esolver
  LIS_SCALAR_TYPE :: lambda, first
  REAL(LIS_REAL) :: exact
  CHARACTER(30) :: name

  exact = 2 - 2*COS(ACOS(-1.0_LIS_REAL)/(n + 1))
  CALL laplace_matrix(A)
  ierr = lis_vector_duplicate(A, x)
  ierr = lis_vector_set_all(s(1_LIS_INT), x)
  ierr = lis_esolver_create(esolver)
  ierr = lis_esolver_set_option("-e ii -etol 1.0e-10 -i cg", esolver)
  CALL check(ierr == LIS_SUCCESS, "esolver_set_option")
  lambda = 0
  ierr = lis_esolve(A, x, lambda, esolver)
  CALL check(ierr == LIS_SUCCESS, "esolve")
  CALL check(ABS(lambda - exact) < 1.0E-7_LIS_REAL, "eigenvalue")
  ierr = lis_esolver_destroy(esolver)

  ierr = lis_esolver_create(esolver)
  ierr = lis_esolver_set_option("-e si -ss 2 -etol 1.0e-10 -i cg", esolver)
  ierr = lis_esolve(A, x, lambda, esolver)
  CALL check(ierr == LIS_SUCCESS, "esolve si")
  ierr = lis_esolver_get_specific_evalue(esolver, 0_LIS_INT, first)
  CALL check(ierr == LIS_SUCCESS .AND. &
             ABS(first - exact) < 1.0E-7_LIS_REAL, "specific eigenvalue")
  ierr = lis_esolver_get_esolvername(LIS_ESOLVER_II, name)
  CALL check(LEN_TRIM(name) > 0, "esolver name")
  ierr = lis_esolver_destroy(esolver)
  ierr = lis_vector_destroy(x)
  ierr = lis_matrix_destroy(A)
END SUBROUTINE test_eigen

SUBROUTINE test_user_matrix()
  TYPE(LIS_MATRIX) :: A
  TYPE(LIS_VECTOR) :: b, x, u
  TYPE(LIS_SOLVER) :: solver
  INTEGER(LIS_INT), TARGET :: size_

  size_ = n
  ierr = lis_matrix_create(LIS_COMM_WORLD, A)
  ierr = lis_matrix_set_size(A, 0_LIS_INT, n)
  ierr = lis_matrix_set_user(A, C_LOC(size_), C_FUNLOC(laplace), &
                             C_FUNLOC(laplace))
  CALL check(ierr == LIS_SUCCESS, "set_user")
  ierr = lis_vector_duplicate(A, u)
  ierr = lis_vector_duplicate(A, b)
  ierr = lis_vector_duplicate(A, x)
  CALL ramp(u)
  ierr = lis_matvec(A, u, b)
  ierr = lis_solver_create(solver)
  ierr = lis_solver_set_option("-i cg -p none -tol 1.0e-12", solver)
  ierr = lis_solve(A, b, x, solver)
  CALL check(ierr == LIS_SUCCESS, "matrix free solve")
  CALL check(distance(x, u) < 1.0E-6_LIS_REAL, "matrix free solution")
  ierr = lis_solver_destroy(solver)
  ierr = lis_vector_destroy(u)
  ierr = lis_vector_destroy(b)
  ierr = lis_vector_destroy(x)
  ierr = lis_matrix_destroy(A)
END SUBROUTINE test_user_matrix
END PROGRAM test9f
