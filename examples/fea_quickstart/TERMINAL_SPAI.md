# Experimental sparse terminal SPAI correction for CA-MFAMG

This opt-in experiment extends the existing sparse terminal fallback,
not the ordinary dense/star terminal paths. It builds a fixed-pattern local
sparse approximate inverse `M` with up to 8 entries per column, by normalized
small least-squares problems with a ridge. The mean squared Frobenius defect
of `S M - I` must be at most 0.25 before activating the correction.

After the existing terminal smoothing passes, form `r=b-Sx`, `d=M r`,
`h=S d`, and try `x_trial=x+(r^T h)/(h^T h) d`. Recompute the actual terminal
residual, and accept only a finite candidate reducing its squared norm by more
than 1e-4 relatively. The correction is nonlinear and is limited to flexible
FGMRES in this first draft. It costs up to three terminal SpMV and one SPAI
application; local progress does not guarantee improvement of the full solve.

Opt in through the per-solver option (default 0):

```
-i fgmres -p ca-mfamg -scale none -mfamg_terminal_spai 1
```

Only 0 and 1 are valid. A requested correction requires real FP64 int32,
non-MPI/non-OpenCL, half off, CA-MFAMG and FGMRES; an incompatible solver
or build is rejected at setup. If the sparse terminal is not reached or
its CSR/setup fails the budget/quality gate, retain the ordinary smoother.
No process-global environment option controls activation.

The shared private `src/precon/lis_mfamg_spai.inc` uses tracked allocation
inside LIS and ordinary allocation in standalone tests. Its 64 MiB payload
estimate excludes allocator/runtime overhead. The cached source CSR view,
terminal matrix identity, dimensions, pointers and generations are checked
before applying the preconditioner. Changing the option requires a rebuild;
the configuration snapshot participates in sequence reuse decisions. Numeric
refresh rebuilds a requested SPAI hierarchy rather than reusing its factor.
As with other LIS matrix APIs, caller mutations must use generation marking;
raw unmarked writes are outside the contract. No concurrent apply on one
context. No change to physical A/b or solver defaults. Two fields are
appended to LIS_SOLVER_STRUCT, preserving existing offsets and option IDs;
rebuild clients with the new header (structure size changes).

## Validation and limitations

Portable tests: 16 allocation failure positions, 64 accepted corrections,
192 transactional rollbacks, malformed CSR and budget/quality rejection.
The prior native CI on the manufactured 1152-row stalled hierarchy reported
29 iterations without SPAI, 20 with SPAI (original residuals 6.49e-11 and
5.14e-11; both SUCCESS). The refactored native regression now compares both
options in one process, verifies actual solve activation, rejects incompatible
solver and option changes, checks aliasing and physical residual, and requires
fewer iterations on this particular fixture. It is not a universal speed or
iteration guarantee. The combined refactored patch passed all 38 workflow
runs at commit 05039b800d8a9781e2da4575c051e48f74c4030d; its native serial
FEA quickstart recorded 29 versus 20 iterations, with 20 accepted SPAI
corrections during the enabled solve. The expanded native regression also
checks requested-but-inactive dense and a different sparse hierarchy;
those additional cases require fresh CI. The internal diagnostic prototype
is declared in the non-installed lis_precon.h header.

A previous 16384-row fixture had equal outer iteration counts, and the sparse
terminal hook was inactive on a previously examined real contact hierarchy.
Physical contact qualification and controlled runtime measurements remain open.
Keep this correction opt-in and experimental.
