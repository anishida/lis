# Contiguous real64 arrays with AUTO sessions

Finite-element applications often own the right-hand side and solution
as ordinary C double arrays. The optional helper in
`lis_matrix_materialize.h` removes the need to construct and marshal
LIS_VECTOR objects on every call:

```c
/* A is an assembled matrix with n equations; lis_initialize was called. */
LIS_MATRIX_AUTO_SESSION session = NULL;
LIS_SOLVER solver = NULL;
char options[] = "-i gmres -p jacobi -scale none -tol 1e-10";
LIS_INT rc = lis_matrix_auto_session_create(&session);
if (!rc) rc = lis_matrix_auto_session_get_solver(session, &solver);
if (!rc) rc = lis_solver_set_option(options, solver);
if (!rc) rc = lis_matrix_auto_session_solve_real64(
    session, A, rhs, rhs, n, NULL, NULL);
/* Only on success does rhs contain the solution. */
lis_matrix_auto_session_destroy(session);
```

For repeated solves, keep the session, update the source matrix using its
normal generation protocol, and pass the next RHS. The two work vectors
belong to the session; resizing retires sequence state before releasing
old vector storage. A zero initial guess is used for every array solve;
Krylov recycling is governed by the existing sequence policy.

Separate output arrays and overlapping input/output arrays are supported.
On argument, allocation, solve, nonconvergence or export failure, the
application solution and optional policy/action outputs remain unchanged.
The return value includes numerical solver status; a successful underlying
API call alone is insufficient to publish the solution. This is not an
extra physical residual certification. Inspect the borrowed solver for
diagnostics and configure its convergence criterion as appropriate.

This initial API is restricted to non-MPI real-double configurations with
default solver precision and no scaling. Matrix and session ownership,
source lifetime, generation tracking and thread-safety requirements are
the same as for the underlying AUTO session. Reset or destroy the session
before destroying a source matrix; do not destroy its borrowed solver.
Reset drops reusable solver/cache state but retains the two array work
vectors until a resize or destruction.

## Report, workspace limit and nonlinear trial

Query the last array attempt with `lis_matrix_auto_session_get_real64_report`. It records the wrapper stage, return code, output publication, and (when available) existing solver and sequence diagnostics. It is not a new independent physical certificate. `lis_matrix_auto_session_set_array_workspace_limit` limits only the two session-owned vector structs and numeric payloads; a resize must fit old and new storage simultaneously. It excludes allocator overhead, all solver/preconditioner work, and matrix storage. Zero removes the limit. `begin_trial` / `commit_trial` / `rollback_trial` provide a non-nesting lifecycle: rollback resets reusable solver and cache state, not application matrices or physical state. The caller restores those and publishes changes before retrying. Reset retains allocated array workspace and the historical last array report.

## Multiple right-hand sides

`lis_matrix_auto_session_solve_many_real64(session, A, rhs, ldb, x, ldx, n, nrhs, &completed)` solves consecutive columns through the same session, using only two internal vectors independent of RHS count. `ldb` and `ldx` are in double elements. For exact in-place solves use the same pointer and leading dimension. Other overlapping spans are rejected. On failure the committed prefix has `completed` columns; the failed column, subsequent columns and all padding remain unchanged. This is sequential reuse, not block Krylov.
