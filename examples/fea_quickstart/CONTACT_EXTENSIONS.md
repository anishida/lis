# Contact extensions: focused application-side review

The four bounded application-owned techniques are Gram/AV congruence with
native MINRES, signed Schur reduction, normal-operator CA-MFAMG with native
FGCRO-DR, and continuous MINRES. They preserve original A,b and require
independent physical residual certification. No new solver dispatch, core
preconditioner, public ABI, or default changes. The optional terminal and
alternating/adaptive/joint SPAI experiments are excluded from this patch.

The shared private CSR validator distinguishes sorted general CSR, exact
symmetric storage, and exact value symmetry allowing missing zero entries.
The examples retain their original numerical contracts. MINRES continuation
caches the immutable transform fingerprint but verifies borrowed CSR/RHS bytes.

Individual pre-refactoring CI results are documented in the corresponding
example files. The combined v2 integration draft passed 38/38 workflows,
including the native serial example regressions. This smaller extraction
requires its own CI. Private real-contact qualification remains necessary. No general convergence or wall-time guarantee.
