# Bounded structural preconditioner reuse (experimental)

Related systems can have the same physical equation numbering while the sparse pattern changes. The structural-reuse session keeps a separate, owned preconditioning CSR snapshot P and applies the current physical matrix A. It never pads A or requires its old nonzero pattern to survive. It uses the existing paired native sequence solver and its independently recomputed physical residual.

```c
LIS_STRUCTURAL_REUSE session = NULL;
LIS_SOLVER solver = NULL;
LIS_INT action, status;
LIS_REAL residual;
/* Check every return code in production. */
lis_structural_reuse_create(2, 10000000, &session);
lis_structural_reuse_get_solver(session, &solver);
lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -scale none -tol 1e-8", solver);
lis_solver_set_num_threads(solver,1); /* conservative ILUTP contract */
/* For each related assembled CSR A, b, x: */
lis_structural_reuse_solve(session, A, b, x, &action, &residual);
lis_solver_get_status(solver, &status);
/* Destroy/reset the session before releasing its last borrowed A,b,x. */
lis_structural_reuse_destroy(session);
```

A successful API call is not sufficient: check status and the physical residual. Actions are REBUILT (new snapshot), RETAINED (attempt against existing snapshot) or RETRIED (a failed numerical probe followed by a fresh snapshot and zero initial guess). A retained certified solve consumes one unit of max_age. Zero max_age always rebuilds; exhausted age or changed dimensions rebuild. The caller must reset before reordering equations or changing solver configuration, even if dimensions stay the same. A,b,x are borrowed until the next solve or reset/destroy; retain all arrays during use. The borrowed solver must not be used independently or destroyed. The session owns P and the solver. No concurrent calls.

The existing paired solver can perform its bounded native recovery on P; this wrapper adds at most one fresh-P attempt. Hard API errors are not retried. A failed certificate is never reported as LIS_SUCCESS solver status. Snapshot allocation is bounded by the entry cap, not total factor memory. Replacement is allocated before old state is released; peak memory can include both snapshots. No speedup is claimed until measured.

Initial scope: non-MPI, real-double, 32-bit indices; sorted duplicate-free assembled, unsplit, unscaled CSR; FGMRES with native Jacobi or ILUT, no custom callbacks, scaling, nullspaces, half storage, adaptive refresh or recycle. Existing paired preconditioner restrictions apply. Matrix dimensions and equation numbering must remain physically compatible. The generic CSR union API remains available for applications that prefer a bounded union pattern instead of a stale snapshot.

ILUTP requires an effective single solver thread in this wrapper; incompatible configurations are rejected before snapshot setup. Reuse retains the native sequence convention (API success and separate numerical status, possibly an updated approximation on nonconvergence); unlike Ruiz/fallback it is not an output-only transactional solve. Matrix and vector storage must be disjoint, and vectors must have default precision.
