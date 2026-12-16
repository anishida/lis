# Experimental continuation of congruence MINRES

This application-owned module extends CONTACT_BLOCK_CONGRUENCE.md. It is a
standalone real FP64 short recurrence, not a change to native LIS MINRES or
its status API. With the optional fixed C from fcb_build it solves
`C^T A C y = C^T (b - A x0)`, returns `x = x0 + C y`, and independently
certifies the original physical residual. Identity C is also supported.
The original CSR and right-hand side are borrowed, read-only and must remain
valid, immutable and alive. Use distinct nonoverlapping output buffers.
Strict sorted exactly symmetric finite CSR only, n<=250000, nnz<=6000000.
Do not use a left-preconditioned Euclidean Lanczos recurrence.

The state stores x0, y, two Lanczos vectors, two solution directions,
iteration count, beta, eta, two cosine/sine rotations, initial norm and
estimated relative transformed residual. Six scratch vectors permit a
transactional step: a failed step does not modify the recurrence, while
previous successful steps remain committed. Repeated `fmc_advance` calls
continue without restarting. A zero initial or terminal beta stops the
recurrence; breakdown or nonfinite arithmetic is reported, not convergence.
Check `fmc_result` at desired chunk boundaries. For b=0 it reports absolute
residual; otherwise original relative residual. No independent physical
convergence claim is implied by a transformed residual or a return of FMC_OK.
The iteration ceiling is 1e9, not a recommended budget.

`fmc_checkpoint_size`, `fmc_save` and `fmc_restore` support local checkpoint
buffers containing the complete recurrence, not just x. Version, dimensions,
input/C fingerprint, exact length, finite fields and payload checksum are
checked before restoration. The format is same-build native binary; it does
not promise portability across endian, FP or compiler changes. FNV-1a is a
noncryptographic accidental-corruption check, not security authentication.
Use trusted local checkpoint buffers; the application is responsible for
atomic/durable disk writes and access controls. Every advance/result/save/restore call verifies the borrowed A,b fingerprint.
The internally owned immutable C fingerprint is computed once at creation
and included in that check; the checkpoint version is bumped. Old checkpoint
buffers are rejected. Use chunks to amortize the remaining O(nnz+n) input
hash; there is deliberately no unchecked fast path. 12*n doubles
for recurrence and scratch, plus the optional block setup/storage and caller
checkpoint/output buffers; no global dense matrix or total RSS guarantee.
No concurrent access to one state. No new LIS ABI/default/dependencies.

## Validation

Strict C99 and ASan/UBSan/leak local regression: 192 signed tridiagonal cases
(64 seeds, identity/Gram/AV), exact byte equality of uninterrupted 12 steps,
5+7 and save/restore 5+7 including final packed state. 768 checks for corrupt,
truncated, changed RHS and changed matrix; zero RHS; after further fixed
steps maximum physical residual 5.3871699030988888e-16. Optional NumPy
reference: 96 independent dense four-step Krylov QR/least-squares comparisons,
max normalized residual-norm error 2.3875229413269631e-16. NumPy is only a
reference-test dependency. Parent native USER MINRES regression remains.

Public n256 signed chain at equal 8-step budgets:
- Gram32: continuous 1.5782785820930454e-10, restarted 4+4 1.3851208984612037e-8.
- AV32: continuous 2.7738416349632639e-11, restarted 4+4 1.3487401533134097e-8.
These are standalone recurrence results, not native LIS status, a real contact
result, or evidence that continuation always outperforms restart. No timing
claim. Existing historical contact checkpoint format is not imported. The
current private input matrices and prior checkpoints were unavailable.
CI builds and runs the portable and sanitizer regressions; no native core
change or upstream submission. No private inputs or solution vectors.
