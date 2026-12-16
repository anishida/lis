# Experimental CA-MFAMG on the normal operator of a signed Schur complement

This example extends SIGNED_REDUCTION.md. Keep the retained signed
operator `S` as the **outer** matrix. Build the bounded, sparse normal operator
`H=S^T S + 1e-5 diag(S^T S)` solely for the inner CA-MFAMG hierarchy. For a
nonzero residual `r`, generate a direction approximately `H^{-1} S^T r`
(one V-cycle). Since `S` is exactly symmetric, `S^T r=S r`. Up to four
inner GCR directions, paired two-pass MGS on `p, S p`, and an early stop at
0.3 of the input norm improve the approximate inverse application. Independently
recompute `||r-S y||` before publishing the correction. Nonfinite or
nondecreasing results return LIS_BREAKDOWN without publishing output; the
outer FGCRO-DR may stop. No unconditional fallback direction is substituted. The outer FGCRO-DR remains responsible for convergence.
This variable/nonlinear preconditioner is not suitable for CG or MINRES.

The application explicitly registers `signedca` through USERDEF; use
`-i fgcrodr -p signedca -scale none`, real FP64 int32, non-MPI/non-OpenCL.
It must supply application interpolation modes and contact partition labels
in the retained ordering. The regression uses a constant mode and artificial
contiguous labels; no physical mode/partition inference is attempted. Each
context owns a separate inner solver/preconditioner and scratch, and is tied
to the matrix generation. LIS duplicates interpolation basis vectors and
copies partition labels into the inner solver; no shared ownership. A fresh setup is required after changes. There is
no concurrent application on one context, no implicit activation and no core
API/ABI/default change. Alias-safe apply; failure leaves the output unchanged.
Normal equations are not substituted for the physical outer equations; after
Schur lift independently certify the original residual.

The builder rejects invalid CSR, nonmatching symmetric storage (even explicit
zeros), zero diagonal of S^T S, nonfinite or underflowing products, and exceeds
neither 250000 rows nor 6000000 input/output entries. Product work per pass is
bounded by min(64*nnz,100M), output entries by min(8*nnz,6M). Two passes count
then allocate, O(n) scratch and no dense global array. The regularizing term
is positive in exact arithmetic, not a proof of finite-precision SPD at
extreme scale; no global stability, timing or total process RSS guarantee.
Both signed and normal matrices are stored; normal setup can be expensive
and worsen conditioning. The first example omits the historical initial and
terminal equilibration. Separate SPAI experiments are not included in this application-only patch.

## Validation

Strict C99 standalone tests compare 128 independently generated matrices
against long-double dense sums (maximum scaled entry error 4.55e-16), with
four invalid/overflow/zero/work-budget guards. ASan/UBSan/leak detection
passed locally. Native regression tests the same reduced system with no
preconditioner and with signedca, 256 and 1152 original rows, one application
residual, aliasing, NaN and stale-generation rollback, final physical residual
and iteration reporting. Prior native CI showed 23 -> 5 and 30 -> 5 outer
iterations on 256/1152-row models (original residual <1e-8, SUCCESS).
On a later 4096-row cross-coupled fixture, setup outweighed iteration savings.
Combined native CI and real-contact qualification remain open.
