# Bounded native solver fallback (experimental)

The opt-in `lis_solve_fallback` API tries an ordered list of native solver/preconditioner configurations against the same physical CSR system. No subprocess, application-specific profile, or new default behavior is introduced.

```c
LIS_FALLBACK_STAGE stages[] = {
    {"-i bicgstab -p jacobi -tol 1e-10", 100},
    {"-i fgmres -p ilut -ilutp 1 -tol 1e-10", 300}
};
LIS_FALLBACK_REPORT report;
LIS_INT err = lis_solve_fallback(A,b,x,2,stages,400,1e-8,&report);
```

All configurations are validated before the first attempt. The stage maxiter field overrides the option string; each attempt reserves min(stage maxiter, remaining total iteration budget), without crediting unused iterations. At most eight stages are supported. The budget limits configured Krylov iteration counts, not actual matvecs, factorization work, wall time, or memory. Native iteration diagnostics are reported separately.

Each attempt uses a fresh solver, a private CSR copy and RHS, and zero initial guess. A and b are unchanged; x is output-only and unchanged on failure. Only numerical nonconvergence (MAXITER/BREAKDOWN) or a failed physical certificate can continue to another stage. Non-numerical API/solver failures stop immediately. A finite solution passing the independent relative two-norm certificate of the original equations (absolute for zero RHS) is accepted, even when the native stopping status is numerical nonconvergence. Return code LIS_SUCCESS means x has been published. The report includes zero-based accepted_stage (-1 on failure), attempt count, reserved iteration count and per-stage budget, native iteration count, API status, solver status and physical residual. Unexecuted stages have no diagnostics.

Supported initially: real double, int32, non-MPI, sorted assembled unscaled unsplit native CSR, default precision vectors, FGMRES/GMRES/BiCGSTAB with none/Jacobi/ILUT (including native ILUTP options). Additional scaling, half storage, callback preconditioners and custom convergence are excluded. The caller must provide valid, disjoint matrix and vector storage and must not mutate inputs concurrently. Existing native solver/preconditioner restrictions still apply. The private CSR costs extra memory, but it is freed between attempts. No hard RAM/time limit or performance benefit is claimed.

Regression in testmatrixgeneration checks an intentionally insufficient first iteration budget, success with a later stronger preconditioner, total-budget exhaustion, no retry after acceptance, invalid configuration rejection before solving, independent residual, and unchanged original data.

For each ILUTP stage the owned solver is explicitly configured for one thread before any attempt, even under a multi-thread OpenMP environment. Other stages retain the ambient thread count. Matrix-dependent errors may still occur during setup; option validation is not a guarantee of factorization success.

## Application-owned real64 arrays

`lis_solve_fallback_real64(A, rhs, rhs, n, count, stages, budget, physical_tol, &report)` provides the same physically certified bounded fallback without application-created vectors. The RHS is copied before execution, and the result is exported only on certification success. Separate or in-place arrays are supported; matrix/report overlap is rejected. This is a one-shot adapter, not a persistent AUTO-session fallback or a time/RAM budget.
