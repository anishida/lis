# Ruiz-equilibrated physical solve (experimental)

`lis_solve_ruiz` applies bounded iterative infinity-norm equilibration to an owned copy of a native CSR matrix. For each sweep, nonzero row and column maximum absolute values define inverse square-root scaling factors. The symmetric option uses a common factor derived from the larger row/column norm, forming a diagonal congruence and preserving symmetry and positive definiteness when the input has those properties. Zero rows or columns are left unchanged; equilibration is not a singularity detector. Equilibration terminates at the requested norm ratio or sweep limit, then solves the scaled system. The report records the achieved ratio, not a guarantee of convergence of the equilibration itself.

```c
LIS_RUIZ_REPORT report;
LIS_INT err = lis_solve_ruiz(A,b,x,1,30,0.05,1e-8,
    "-i cg -p jacobi -tol 1e-11 -maxiter 500", &report);
/* err==LIS_SUCCESS means x was published after the physical certificate. */
```

A and b remain unchanged; x is output-only and is not modified on failure. The internal solve starts from zero, uses a fresh solver, and requires no additional LIS scaling. The original equations are evaluated independently after mapping the solution back. The reported physical residual is the relative two-norm (absolute for zero RHS); the componentwise backward error is max |b-Ax|/(|A||x|+|b|), a diagnostic, not an additional acceptance threshold. Range errors, nonfinite results and loss of nonzero values to underflow in scaling are rejected. Numerical solver status and physical acceptance can differ, so use the API return code. Certification uses long double accumulation where available.

Supported initially: non-MPI, real-double int32, sorted duplicate-free assembled unsplit unscaled CSR, default precision vectors, FGMRES/GMRES/BiCGSTAB or CG in symmetric mode. None/Jacobi/ILUT preconditioners are supported subject to the underlying solver restrictions; CG excludes ILUT. Caller is responsible for SPD when selecting CG. The vectors and matrix storage must not overlap. No reuse, MPI, Fortran wrapper, AMG basis transformation or measured performance claim. The matrix copy and four n-length work arrays are required in addition to solve workspace. Existing solver defaults are unchanged.

MAXITER and BREAKDOWN are eligible for independent physical certification, as in fallback. Non-numerical errors are not accepted. The owned ILUTP solver is explicitly configured for one thread; other preconditioners retain the ambient thread count.
