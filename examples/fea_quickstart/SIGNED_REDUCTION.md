# Experimental bounded signed Schur reduction for contact systems

This application-side example extracts the bounded exact elimination mechanism
from signed-Schur contact experiments. It is not a
complete copy of their preconditioner. Unlike the existing native star-Schur
terminal path, it does not require an arrowhead or a prescribed coarse core;
unlike block ILDL it forms an explicit *remaining* signed operator for a
separate Krylov solve. There is no global direct factorization or full Gram
matrix. This example does not supersede either existing feature.

For eliminated and retained variables e,c, the exact reduction in arithmetic
without rounding is

```
S = A_cc - A_ce inv(A_ee) A_ec
r = b_c  - A_ce inv(A_ee) b_e
x_e = inv(A_ee) (b_e - A_ec x_c)
```

The implementation performs sequential 1x1 and genuinely indefinite 2x2
pivots, recomputing the current local coupling/amplification criterion. It
retains the pivot rows for forward/back substitution. The target is at most
floor(0.65*n) eliminated variables, degree limit 64, four sweeps, inverse
coupling amplification proxy at most 16, update-pair budget 8*nnz. It rejects
unsafe pivots, keeps at least one retained variable, and does not shift or drop
nonzero Schur updates. A conservative stored-entry limit 2*(nnz+n) counts
retained pivot rows too; the row-array capacity limit includes the transient
replacement allocation. These are local safeguards, not a proof of global
conditioning, stability or a bound on total process RSS. On failure the build
outputs remain empty; the caller can keep the original iterative solve.

Strictly sorted duplicate-free finite binary64 CSR with exact value symmetry,
allowing absent explicit zero counterparts; n<=250000, nnz<=6000000.
No silent symmetrization. Row-array allocations bounded to 16M
(int,double) slots; output CSR and other scratch are additional. There is no
matrix equilibration in this first reduced example. Related experiments also
used symmetric equilibration, normal-operator CA-MFAMG, paired inner GCR and
optional SPAI. Those remain separate work; no claim that this alone reproduces
contact results. The application owns the factors, rebuilds on matrix changes,
and supplies separate work arrays. `fsr_reduce`/`fsr_lift` scratch and output
are undefined on numerical failure; do not publish failed solutions.

Use the native FGCRO-DR solver on the retained matrix with `-p none -scale none`
then reconstruct and independently certify `||b-A*x||/||b||`. Never certify the
original system using just the reduced solver's status. No public API, ABI,
solver defaults or library build dependencies change. The native example is
non-MPI, real FP64 int32; the portable reduction kernel is independent of LIS.

## Validation

Portable C99 regression: 128 symmetric indefinite cases, 1280 2x2 pivots,
max absolute error in elimination/Schur row identities and exact-solution lift
8.88e-16; no-pivot and invalid-input checks. ASan/UBSan/leak detection passed.
Optional SciPy reference: 12 random RHS cases compared with independently
formed dense Schur complements and RHS. On a manufactured 256-equation chain,
256 -> 90 retained variables (41 pair pivots); restarted SciPy GMRES(24) took
44 full-system iterations (9.85e-13 original relative residual) vs 27 reduced
iterations (3.51e-13 after lift). Setup cost is not included in this iteration
comparison; no wall-time or general contact advantage is claimed.

Prior native CI on a manufactured 256-row system: FGCRO-DR 49 full-system
iterations versus 30 after reduction; both original residuals <1e-8.
Combined refactored native CI, fault/OOM injection and real contact
qualification remain open. No private matrix, RHS, geometry or solution data.
