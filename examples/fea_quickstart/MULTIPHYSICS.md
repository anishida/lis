# FEA Multiphysics / P2

Eight application-side procedures. No installed API, default solver, or core changes.
Inspired by PETSc FieldSplit/Schur, Trilinos Teko and Belos, and shift-invert
spectral transformations in SLEPc. This layer requires the integrated
native extensions, not external solver dependencies.

| Profile | Model | Default / reference |
|---|---|---|
| thermomechanical-block | One-way coupled mechanical/thermal chain [K,-B;0,T] | Two field solves / monolithic FGMRES |
| incompressible-elasticity | Q1 displacement stiffness, independent patch divergence constraints G u=0 | Native dense Schur / lower Schur |
| mixed-pressure-displacement | Same explicit displacement-pressure fixture with C=0.2 I | Lower Schur / dense Schur |
| contact-kkt | Four unilateral upper bounds, primal-dual active set, exact zero multiplier block | Dense Schur / lower Schur |
| harmonic-real | Real block form of K-omega^2 M+i omega C; four frequencies | Affine CSR/fresh ILUTP / Jacobi numeric refresh |
| modal-shift-invert | Single nearest eigenpair of a known interior shifted generalized pencil | Retained ILUTP / fresh |
| buckling-inner | Four shifted K-lambda G inner solves on either side of first critical load | Fresh single-thread ILUTP |
| sensitivity-adjoint | Nonsymmetric operator, explicit transpose solve, parameter-dependent RHS | Primal/adjoint and two centered finite differences |

The Q1 fixture is genuine assembled elasticity stiffness with homogeneous
Dirichlet face; the pressure constraints are small explicitly constructed
independent patch constraints, **not** an inf-sup-stable general mixed FE
discretization. No automatic field split. The thermal fixture is one-way
coupled, not a fully coupled thermomechanical constitutive model. Contact
solves the active KKT equations and checks equilibrium, nonpenetration,
nonnegative multipliers and complementarity. Changing active-set
dimension forces rebuild; no structural reuse across numbering changes.
Harmonic example uses real arithmetic and separately checks real and
imaginary equations. The default rebuilds single-thread ILUTP factors
at every frequency; the persistent affine union is reused. The numeric
Jacobi reference retains diagonal refresh with restart=2*n (the full
real-system dimension), bounded by the small fixture size. During initial
qualification Jacobi with restart 30 exhausted 1000 iterations near
resonance; no tolerance was relaxed. This comparison changes both
preconditioner and Krylov storage, not merely a reuse flag. The spectral example implements a small outer
shift-invert inverse iteration with M-normalization and independent
eigenpair certificate; it extracts one selected eigenpair, not a complete
spectrum. Buckling is explicitly an **inner** solve, not critical-load
extraction. The adjoint uses A^T z=q and dJ/dp=z^T(b'-A'u);
finite differences check the derivative on two step sizes. No real
application data or large-mesh performance claims.

Build:
```sh
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra -Werror examples/fea_quickstart/fea_multiphysics.c src/liblis.la -lm -o examples/fea_quickstart/fea_multiphysics
examples/fea_quickstart/fea_multiphysics --describe
examples/fea_quickstart/fea_multiphysics thermomechanical-block --variant split
examples/fea_quickstart/fea_multiphysics incompressible-elasticity --side 8 --variant dense
examples/fea_quickstart/fea_multiphysics contact-kkt --variant lower
examples/fea_quickstart/fea_multiphysics modal-shift-invert --size 64
python3 examples/fea_quickstart/test_multiphysics.py
```
Scope: real-double int32 non-MPI, `--size` 16..256 or 2D
`--side` 4..16 for mixed elasticity. The inner iteration limit applies
per solve, not total work or a time/RSS bound. ILUTP is single-threaded.

CSV: iterations sums final reported native iterations across the explicit
linear calls (not hidden sequence retries); linear_solves counts calls.
linear_residual is the largest independent original-system relative
residual of those calls. state_error uses norm/max(1, reference norm)
or an eigenpair/gradient error; equilibrium is a separate model check.
field0/field1 are mechanical/thermal, primal/constraint, violation/
complementarity, real/imaginary, eigen residual/normalization defect,
shifted residual/unused, or primal/adjoint as applicable. quantity and
reference are the stabilization, active-set mask, frequency, eigenvalue,
shift/first critical load, or adjoint/finite-difference gradient depending
on profile. Unused scalar quantities are zero. Tests check both default
and reference variants with independent tolerances. Wall time has
profile-specific scope; no speedup is inferred.

References: [PETSc PCFIELDSPLIT](https://petsc.org/release/manualpages/PC/PCFIELDSPLIT/),
[Trilinos Teko](https://trilinos.github.io/teko.html),
[SLEPc spectral transformations](https://slepc.upv.es/release/documentation/manual/st.html).

## Spectral qualification limits

The ILUTP examples select full fill (`-ilutp_full 1 -ilutp_threshold 0`),
which can behave like direct factorization on these small fixtures. The
full-dimension Jacobi GMRES reference is not representative of a bounded
restart at larger sizes. The harmonic fixture uses positive damping; these
results do not establish robustness near undamped resonance or scalable
limited-fill performance. The profiles qualify operator composition and
independent physical/spectral certificates, not solver superiority.

The optional `harmonic-real --variant near-resonance` uses limited-fill
ILUTP (drop .005, rate 2, threshold .5) and damping 1e-4. Four
frequencies surround an exact analytical undamped eigenfrequency, including
the eigenfrequency itself. A resonant mode is included in the manufactured
solution. The damped operator is nonsingular; this is a small controlled
qualification, not an undamped singular solve, scalable modal or buckling
qualification, or measured performance superiority. The original default
full-fill variants remain references.
