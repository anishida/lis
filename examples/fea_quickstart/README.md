# FEA quickstart (experimental, application-side)
 
These opt-in examples use existing develop APIs without modifying the
installed library, public ABI, default solver settings or build system.
They are intended for real-double non-MPI CSR problems. The catalogue
is deliberately algebraic, not tied to an FE package. Start with one
OpenMP thread. They are not a contact algorithm or a Newton solver.

For structural tangents, [the multi-step solver example](FEA_SOLVE.md) shows
how to combine static condensation, MFAMG, Jacobi CG and bounded ILUTP while
checking the solution against the original system.

## Build and regression

From the repository root, after configuring and building LIS:

```sh
cc -std=c99 -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_rbm.c -lm -o /tmp/test_rbm
/tmp/test_rbm
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra \
  examples/fea_quickstart/fea_bench.c src/liblis.la -lm -o examples/fea_quickstart/fea_bench
```

See the adjacent reference driver for configuration and sanitizer flags.

## Experimental native FEA selection for nonlinear applications

The opt-in C API `lis_fea_select_profile()` in `lis_solver_options.h`
centralizes two CPU candidate profiles for applications with validated
finite-element metadata. It is not a new command-line option and does not
change any existing solver, preconditioner, quickstart profile, or default.
It returns a decision and immutable option text, without allocating,
modifying a solver, changing environment variables, or solving a system.

| Confirmed application problem | Candidate | Fine aggregate factor | V-cycle smoothing |
| --- | --- | ---: | ---: |
| Nonlinear structure, no possible contact | FGCRO-DR + MFAMG | 4 | 1 |
| Nonlinear structure, frictionless potential contact | FGCRO-DR + CA-MFAMG | 3 | 1 |

Both candidates use restart 48, recycle dimension 8, intra-cycle
recycling, projected-relative residuals, scalar block size 1, and no
outer scaling. These are experimental starting points, not universally
optimal parameters. The selection requires a caller-confirmed real FP64
owned serial CSR operator on CPU (OpenMP is allowed), a symmetric
positive-semidefinite tangent, at least 48 equations, and a validated
AMG interpolation basis. CA-MFAMG additionally requires one validated
partition label per local equation. MPI, complex, long-double and
64-bit-index builds keep their previous policy. Unknown or unsupported
analysis/contact/operator classes and explicit application options also
keep their previous policy.

A host must distinguish **potential contact** from currently active
constraints. Zero active contact springs in a model with a gap does
not make it a no-contact analysis. Symmetric storage is not a proof of
positive semidefiniteness; frictional, large-sliding, indefinite, mixed
and unclassified systems are not automatically eligible.

`LIS_FEA_PROFILE_AUTO_V3` decides like `AUTO_V2` with one exception: a
nonlinear structure with `basis_count == 6`, without contact or with
frictionless contact (no partition needed), gets
CG + smoothed-aggregation MFAMG, degree 2, block size 3
(`LIS_FEA_PROFILE_MFAMG_SA`). Request it only when

- the equations are displacements of a solid, up to three per mesh node,
- the six vectors are the rigid body modes, bound together with the node map
  by `lis_solver_prepare_amg_rigid_body_basis()`, and
- the tangent is positive definite, not only semidefinite.

An indefinite tangent is reported as `LIS_BREAKDOWN`, and a solve projected to
exceed 300 iterations ends with `LIS_MAXITER`. The host can then use the
`AUTO_V2` candidate or a direct solver. See
[the solver notes](../../doc/mfamg-smoothed-aggregation.md) for the limits.

Hex8 elasticity, 2 threads, relative residual 1e-8, setup included, one machine:

| matrix | AUTO_V2 | AUTO_V3 |
| --- | --- | --- |
| cantilever, n=90000 | 173 it, 5.8 s | 13 it, 0.6 s |
| cantilever, n=571320 | 211 it, 47.5 s | 14 it, 4.4 s |
| stiffness jumps, distorted, n=90000 | setup fails | 19 it, 1.4 s |
| thin plate, n=121200 | not solved in 120 s | 125 it, 7.3 s, ends with `LIS_BREAKDOWN` at 1.1e-7 |

### Linear static analyses

`LIS_FEA_ANALYSIS_LINEAR_STRUCTURE` selects the same candidates as
`LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE`, under the same conditions; without
contact the reason is `LIS_FEA_REASON_LINEAR_NO_CONTACT`. With `MFAMG_SA`,
several load cases such as pressure, weight and temperature can be solved
together by `lis_solve_sequence_block()`, see
[the notes](../../doc/block-cg.md).

Half cylinders of 20-node bricks, clamped at one end, 2 threads, relative
residual 1e-8, setup included, one run each. The selected profile is
AUTO_V4 with six rigid body modes:

| model | CG + Jacobi | CG + ILU(0) | profile | profile, 4 loads |
| --- | --- | --- | --- | --- |
| R/t 1, n=41472 | 810 it, 1.8 s | 162 it, 1.5 s | 28 it, 0.6 s | 31 it, 1.1 s |
| R/t 10, n=38016 | 3535 it, 6.5 s | 1554 it, 7.8 s | 61 it, 0.6 s | 61 it, 1.5 s |
| R/t 50, n=67584 | not converged in 20000 it, 64 s | not run | 127 it, 2.1 s | 130 it, 5.2 s |

Select the profile before anything splits the matrix: SSOR and ILU leave it in
split form, which smoothed aggregation refuses with `LIS_ERR_NOT_IMPLEMENTED`.

### AUTO_V6: contact with friction

Friction makes the tangent unsymmetric, and the older selectors keep the
application's solver (`contact-class`). AUTO_V6 accepts `LIS_FEA_CONTACT_FRICTION` and
returns FGMRES with smoothed-aggregation MFAMG. Bind the rigid body modes and the node
map as for AUTO_V4. All other cases are decided as before.

Tangents from CalculiX (penalty contact, friction coefficient 0.2, unsymmetric), relative
residual 1e-8, `-restart 60`, 2 threads, one run each, setup included:

| matrix | AUTO_V6 | MFAMG, `-mfamg_fine_agg_factor 3` | Jacobi | ILUTP, drop 1e-3 |
|---|---|---|---|---|
| two blocks, n=8304 | 12 it, 0.07 s | 104 it, 0.32 s | 138 it, 0.08 s | 51 it, 1.1 s |
| stack of three plates, n=15528 | 30 it, 0.22 s | 159 it, 1.2 s | 340 it, 0.43 s | 160 it, 3.8 s |
| the same, finer, n=51843 | 54 it, 1.2 s | 163 it, 5.4 s | not converged in 600 it | 179 it, 18 s |

Six rigid body modes of the whole model are enough: separate modes for every body gave
the same iteration count on the first matrix and a slower solve.

### AUTO_V4 and AUTO_V5

AUTO_V4 adds RHS-relative convergence (`-conv_cond nrm2_b`) for every
candidate, accepts 6–16 validated interpolation modes for primal SA,
and selects sparse SA refresh (`-mfamg_sa_refresh 2`) for no-contact
problems. The existing `lis_fea_select_profile()` treats AUTO_V5 like
AUTO_V4; its input layout and return contract are unchanged.

Use the versioned `lis_fea_select_profile_v5()` to explicitly describe
a symmetric KKT system with a contiguous primal/multiplier split.
This is a candidate for tied/MPC, normal or sticking constraints
(where the model is symmetric and compatible), or mixed displacement–
pressure systems. Potential sliding friction, unknown contact classes,
indefinite primal tangents, and unsupported builds are not automatically
eligible. The caller must actually verify the mode-3 assumptions in
[the KKT notes](../../doc/kkt-schur.md), supply whole-system interpolation
vectors with zero multiplier entries, and certify both residual blocks.

```c
LIS_FEA_PROFILE_INPUT_V5 v5 = {0};
LIS_FEA_PROFILE_DECISION_V5 selected;
v5.struct_size = sizeof(v5);
v5.common.struct_size = sizeof(v5.common);
v5.common.requested = LIS_FEA_PROFILE_AUTO_V5;
v5.common.analysis = LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
v5.common.contact = LIS_FEA_CONTACT_FRICTIONLESS;
v5.common.n = 45000;             /* verified total equation count */
v5.common.basis_count = 6;        /* actual validated AMG basis */
v5.common.cpu_serial_fp64_csr = 1;
v5.kkt_primal = 42000;            /* explicit split */
v5.kkt_compatible = 1;            /* caller has verified mode-3 assumptions */
v5.kkt_block_size = 3;            /* explicitly known layout */
v5.kkt_max_nnz = 10000000;        /* optional augmented CSR entry cap */
LIS_INT err = lis_fea_select_profile_v5(&v5, &selected);
/* On success, selected.options is empty for KEEP. Otherwise use the
 * supplied options at a configuration transition, bind actual modes,
 * then restore application controls and choose AUTO sequence policy. */
```

Unlike the legacy decision's immutable string pointer, V5 owns option
text in a caller-provided result struct. Set `kkt_primal=0` to delegate
to the existing primal candidates. V5 KKT uses FGMRES, mode 3,
RHS-relative convergence, degree 2 SA, and numeric refresh (full for
potential contact and sparse-local for no-contact). It does not choose
CPU/GPU or mutate a solver.

Example of selection in a host which has independently established all
of the following facts (not a recipe for inferring them from a matrix):

```c
#include "lis_solver_options.h"

LIS_FEA_PROFILE_INPUT input = {0};
LIS_FEA_PROFILE_DECISION decision;
LIS_INT err;

/* Populate from verified application metadata. */
input.struct_size = sizeof(input);
input.requested = LIS_FEA_PROFILE_AUTO_V2;
input.analysis = LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
input.contact = LIS_FEA_CONTACT_FRICTIONLESS;
input.n = 30720;
input.basis_count = 12;
input.partition_count = input.n;
input.symmetric_psd = 1;
input.cpu_serial_fp64_csr = 1;
/* Set explicit_options=1 if the user supplied its own option profile. */
err = lis_fea_select_profile(&input, &decision);
/* Handle err before reading decision. On success, decision.options
 * is NULL for KEEP; otherwise decision.options is the candidate text. */
```

The input size is mandatory, including for OFF; initialize all other fields
to zero before filling validated metadata. The `LIS_FEA_REASON_*` strings
are stable diagnostics for this API version. Invalid input leaves the
output unchanged. The example counts are illustrative, not an operator certificate. At a
configuration transition, the host may install the candidate using the
existing transactional option-profile API and bind its actual
`lis_solver_set_amg_coarse_basis()` vectors,
`lis_solver_set_mfamg_contact_partition()` labels and applicable
exact/left/near nullspaces. The returned string is an algorithm
candidate, **not a complete application option profile**: preserve
host-owned tolerance, iteration budget, output, initial-guess and
thread controls. In particular, a full
`lis_solver_set_option_replace()` resets omitted text options to LIS
defaults. Do not repeatedly replace the profile at each Newton step
after restoring typed controls; reuse the current configuration when
unchanged. Check `lis_solver_check_nullspace_configuration()` and
the real matrix/basis compatibility before solving.

For an incompatible RHS, the existing explicit projection and
nullspace-lift APIs retain their original contract. This selector
neither changes the RHS policy nor computes or applies a lift. A
projected linear residual is not a certificate of physical equilibrium.
The host owns the geometry-dependent predictor, acceptance of each
Newton step, active-set and structural invalidation, resource limits,
and any fallback policy. No automatic GPU eligibility or host nonlinear refresh policy is
implied. AUTO_V5 KKT numeric refresh requires AUTO sequence solves.

The regression in `testsolveroptionreplace` checks the opt-in policy,
rejection reasons, invalid input handling, real option parsing and
preservation of configured exact/left/near/AMG basis and CA partition
metadata through a profile transition. These tests are not a production
contact benchmark or qualification of FEA defaults.

### Native opt-in profiles in the existing quickstart catalogue

The native V2 selector supplies these two existing `fea_bench` names.
No solver strings are duplicated in the driver.

```sh
LIS_OPENCL=0 examples/fea_quickstart/fea_bench A.mtx sequence-mfamg-recycle geometry.txt
LIS_OPENCL=0 examples/fea_quickstart/fea_bench A.mtx contact-camfamg geometry.txt partition.txt
```

By choosing either name, the caller asserts a suitable symmetric PSD
nonlinear structural tangent; the second asserts frictionless potential
contact. Neither assertion is inferred from Matrix Market symmetry.
The partition file contains exactly one whitespace-separated integer
label per equation, in zero-based equation order, each in [0,n-1].
Only unsigned decimal digits are accepted; leading zeros are allowed.
Missing, short, extra, malformed or out-of-range labels are rejected.
Both names require explicit `LIS_OPENCL=0` before LIS initialization;
missing, empty, auto or other values are rejected, even in a CPU-only build.
The driver also verifies assembled owned unsplit unscaled CSR storage.
The first profile does not accept a partition file. Both use the existing
geometry reader for global translational interpolation candidates; these
do not establish exact modes or a complete component-wise RBM basis for
free disconnected bodies. Such models require an application-supplied
basis and explicit nullspace handling through the native API instead.

Both profiles use the existing three-step manufactured sequence with
AUTO SAFE sequence policy and independent residual checks. They do not
enable adaptive hierarchy reuse, change a contact active set, or solve
a nonlinear load history. Existing profiles, numerical defaults,
`fea_auto.py` fallback order and contact snapshot driver are unchanged.
In particular, the generic fallback cannot infer the metadata needed to
select these two candidates. For unsupported builds/layouts or incomplete
metadata, the example refuses the requested profile rather than silently
substituting another.

## Optional symmetric indefinite USERDEF examples

[PAIR_JACOBI.md](PAIR_JACOBI.md) describes the bounded 1x1/2x2 pair-Jacobi
example. [BLOCK_ILDL.md](BLOCK_ILDL.md) describes sparse threshold ILDL
and a local Bunch-Kaufman reference kernel. These are experimental,
application-linked examples for real symmetric CSR; no global direct
solver or contact profile is introduced. Their public regressions and
limitations are documented there.

## Profiles

| Name | Algorithm | Assumptions |
|---|---|---|
| spd | CG / Jacobi | SPD, positive diagonal |
| general | FGMRES / Jacobi | Nonsingular, usable diagonal |
| ilutp | FGMRES / column-pivoted ILUT | Real serial CSR; limited fill |
| ilutp-light / ilutp-strong / ilutp-max | FGMRES / ILUTP | Explicit alternative fill/drop tiers |
| elasticity | FGMRES / MFAMG | Geometry map; suitable AMG problem |
| balanced | CG / balanced Jacobi near-nullspace | SPD and positive coarse energies |
| sequence | FGMRES / adaptive MFAMG | Geometry; adaptive hierarchy sequence |
| contact-penalty | FGMRES / MFAMG+ILUTP | Geometry; experimental composite |
| sequence-mfamg-recycle | FGCRO-DR / MFAMG AGG4 S1 | Explicit PSD structural tangent; geometry; CPU int32 |
| contact-camfamg | FGCRO-DR / CA-MFAMG AGG3 S1 | Explicit PSD frictionless potential contact; geometry and partition labels; CPU int32 |
| spd-ssor | CG / SSOR | SPD; symmetric positive preconditioner |
| spd-amg | FGMRES / MFAMG | Suitable SPD scalar operator, explicit constant basis |
| symmetric-indefinite | MINRES / identity | Real symmetric, nonsingular; no SPD claim |
| indefinite-robust | FGMRES / stronger ILUTP | Indefinite or nonsymmetric; usable pivots |
| general-low-memory | BiCGSTAB / Jacobi | General; usable diagonal; bounded Krylov storage |
| general-fp32 | FGMRES / packed FP32 ILUTP | Real double arithmetic, reduced coefficient storage, one thread |
| sequence-jacobi | FGMRES / Jacobi numeric refresh | Fixed-pattern numerical changes, usable diagonal |
| sequence-recycle | FGCRO-DR / ILUTP, AUTO SAFE | Related general systems; recycle state |
| contrast-robust | FGCRO-DR / column-pivoted ILUT | Cold solve using sequence-recycle options; candidate for strong coefficient contrast or penalty stiffness |
| dynamic-implicit | CG / SSOR | Alias of spd-ssor; only verified SPD effective tangents |
| dynamic-implicit-jacobi | CG / Jacobi | Alias of spd; SPD, mass-dominated and usable positive diagonal |
| dynamic-implicit-sequence | FGMRES / Jacobi numeric refresh | Alias of sequence-jacobi; fixed CSR pattern and usable diagonal |
| sequence-amg | FGMRES / adaptive MFAMG | Suitable scalar operator; explicit constant basis |
| sequence-symbolic | FGMRES / full symbolic ND ILUTP | Structurally symmetric sorted CSR, no dynamic pivoting, bounded fill |
| sequence-symbolic-adaptive | FGMRES / adaptive symbolic ILUTP | Same, stale age max 3 with physical acceptance gate |
| saddle-point | FGMRES / lower KKT | Explicit contiguous split, positive primal/Schur diagonals |
| saddle-point-small | FGMRES / SGS + dense Schur | Same split; <=64 multiplier equations, numerically SPD Schur |
| saddle-point-amg | FGMRES / KKT SA-AMG | Explicit split, compatible symmetric KKT and primal geometry, serial FP64 int32 |
| saddle-point-amg-sequence | FGMRES / KKT SA-AMG with AUTO numeric refresh | Same; three fixed-pattern manufactured solves |

The two KKT AMG variants use AUTO_V5 and require an explicit CPU setting
and geometry file whose equation indices cover only the primal prefix.
The driver zero-pads the multiplier entries of its basis and uses scalar
aggregation to avoid assuming consecutive node blocks in a user map.
Choosing the profile asserts the compatible symmetric KKT class; the
driver does not certify the physical assumptions.

```sh
LIS_OPENCL=0 examples/fea_quickstart/fea_bench A.mtx saddle-point-amg 42000 primal_geometry.txt
LIS_OPENCL=0 examples/fea_quickstart/fea_bench A.mtx saddle-point-amg-sequence 42000 primal_geometry.txt
```

The three dynamic-* application-oriented aliases do not add solvers or change defaults. The separate contrast-robust profile uses sequence-recycle options in cold mode; it is a candidate, not a robustness guarantee.
For a mass-dominated effective tangent, compare simple Jacobi/SSOR with AMG
rather than assuming AMG is faster. Strong diagonal dominance can stall MFAMG
aggregation before its small dense terminal limit. In that case the default
setup reports `MFAMG HIERARCHY STALLED` and returns a nonzero exit; the
generic profiles do not silently change the preconditioner. For a serial
CSR experiment, explicitly set `LIS_MFAMG_SPARSE_TERMINAL=1` before running
`spd-amg` or `sequence-amg`. The approximate sparse terminal uses bounded
Jacobi smoothing (eight passes by default), not an exact coarse solve.
See [MFAMG sparse terminal](../../doc/mfamg-sparse-terminal.md).
The mass-dominated regression checks Jacobi/SSOR, the disabled-terminal
rejection diagnostic, and independently certified AMG results with the
sparse terminal explicitly enabled. It is not a timing comparison.
Large contrast or penalty stiffness may
make a small relative residual coexist with significant forward error; the
example reports both for its manufactured solution. The one-dimensional contrast fixture checks the reporting contract. A separate shifted 2D weighted Laplacian checks a nontrivial sparse pattern with 1e6 edge contrast and an explicit forward-error bound; neither proves robustness of ILUT on general sparse matrices. The shifted 2D fixture bounds the forward error by 1e-3 and is intended for regression, not performance qualification. These synthetic checks
do not establish performance or accuracy on arbitrary CalculiX matrices.

Profiles are starting points, not automatic classification or a guarantee
of convergence. The benchmark never assumes SPD just from Matrix Market
symmetry metadata. The user must choose the appropriate profile. There is
no automatic fallback within fea_bench; all API failures and failed
certificates produce a nonzero exit code. The optional fea_auto.py launcher
implements bounded fallback separately. Each sequence profile now solves three related systems on the same
owned CSR matrix. Existing diagonal entries are perturbed slightly and
nonuniformly, the value generation is marked changed, and the manufactured
RHS varies. The CSV schema is unchanged: three consecutive rows in step
order, one header. A previous solution is supplied as a warm-start
candidate; native sequence policy decides whether to retain it. These
are synthetic fixed-pattern changes, not actual nonlinear FE iterations.
No automatic classification, structural-change policy or application
nonlinear convergence criterion is implied.

## Translational rigid body modes

The independent helper fea_rbm_build constructs an orthonormal basis
from coordinates and explicit equation mappings: 3 possible modes in
2D and 6 in 3D. It centers/scales the coordinates, performs two-pass
modified Gram-Schmidt and removes rank-dependent candidates. It rejects
duplicate or out-of-range equation indices and nonfinite coordinates.
The output is a near-nullspace/interpolation candidate basis, **not**
a verified exact nullspace. A free disconnected body may require
additional component-wise modes. Eliminating constrained DOFs by
omitting rows is suitable for simple Dirichlet constraints, not
general MPC transformations. Shell/beam rotational DOFs require a
different physical basis; multiplier/unmapped equations receive zero.

Geometry file, whitespace-separated, with zero-based equation numbers.
The first line gives dimension and node count. Each remaining line has
dim coordinates followed by dim equation indices. Use -1 for eliminated
DOFs. For a two-node planar model with four equations:

```text
2 2
0 0 0 1
1 0 2 3
```

The benchmark copies the candidates into LIS vectors and calls either
the MFAMG interpolation setter or the balanced near-nullspace setter,
not both. The native setters own copies, so temporary vectors are freed.
Scalar AMG profiles explicitly install a constant interpolation vector.
The legacy geometry-based MFAMG profiles request fine aggregate target 2 times
the basis rank via -mfamg_fine_agg_factor 2, rather than the historical
pairwise target. The two opt-in native candidates use factors 4 and 3
respectively. Coarsening is still not guaranteed for every graph.
To integrate the helper into an application, use the same procedure
with your own coordinates and DOF map.

## Performance baseline

Use extracted Matrix Market files from the
[SuiteSparse Matrix Collection](https://sparse.tamu.edu/). Start with
smaller models, then af_shell3, audikw_1, ldoor and af_shell10 if memory
permits. These public matrices need not include compatible node/DOF
maps; do not invent geometry from matrix indices. Compare general and
ilutp without geometry; add spd only for confirmed SPD cases. The
geometry-dependent profiles require a genuine matching map.

```sh
OMP_NUM_THREADS=1 /usr/bin/time -v \
  examples/fea_quickstart/fea_bench /path/to/ldoor.mtx general > general.csv
OMP_NUM_THREADS=1 /usr/bin/time -v \
  examples/fea_quickstart/fea_bench /path/to/ldoor.mtx ilutp > ilutp.csv
```

Run each profile in a separate process, repeat at least three times,
record the exact LIS SHA, compiler, hardware and thread count. Use
an external timeout and memory limit for unknown matrices; the
program does not impose a factor-memory budget. GNU time reports peak
RSS including matrix loading, basis construction and the process.
The CSV reports wall time around solve (includes preconditioner setup),
LIS internal timing components, iterations, independent relative
residual, and relative error against a manufactured nonconstant
solution. Only success with finite residual <= 1e-8 is certified.
Relative forward error is informative, not a certificate for singular
or ill-conditioned problems. Real-matrix symbolic ILUTP timings are reported separately below.

Next steps: real Newton matrix sequences with the same sparsity
pattern, measured setup reuse, separate physical residual and
application-side equilibrium checks, then MPI/Fortran coverage.

## Bounded numerical fallback (Linux)

```sh
python3 examples/fea_quickstart/fea_auto.py /path/to/ldoor.mtx \
  --memory-mib 4096 --timeout 120 --max-attempts 5 > result.csv
```

With a genuine geometry map, pass --geometry geometry.txt. The launcher
tries elasticity then contact-penalty instead of general. Without a
map, it never invents geometry or assumes SPD. Subsequent tiers:

| Tier | ILUT drop | ILUT rate |
|---|---:|---:|
| ilutp-light | 0.05 | 1 |
| ilutp | 0.02 | 2 |
| ilutp-strong | 0.001 | 4 |
| ilutp-max | 0.0001 | 8 |

These are heuristic settings, not measured optimums or guaranteed
monotonic improvements. No full-fill LU is attempted. Each attempt starts
a fresh process (cold factors, zero initial iterate, one OpenMP thread),
which also avoids sharing corrupted state or holding multiple factors
at once. It stops at the first independently certified result. Only
numerical breakdown, iteration exhaustion or failed residual
certification (fea_bench exit 10) trigger escalation. API, input,
allocation and unsupported-configuration errors, signals and timeout
stop the policy rather than retrying. No attempt is counted as a speedup
until its complete elapsed time is included.

--memory-mib is a Linux RLIMIT_AS ceiling per child, covering its
virtual address space, including matrix and factors; it is not a
guaranteed RSS or total system memory bound. Allocation may fail earlier,
and externally imposed limits are never increased. --timeout covers
all attempts cumulatively (process startup/cleanup may add overhead).
Each attempt and its return code are reported on stderr; only the
successful child's output is sent to stdout. Exit 0 = success,
10 = numerical attempts exhausted, 11 = time budget, 12 = fatal/launch
failure, 2 = invalid launcher arguments. The launcher uses Python's
standard library and does not change installed LIS dependencies.

Policy tests: `python3 examples/fea_quickstart/test_auto.py`.
This is a cold-solve adaptive tier selector, not persistent tuning of
ILUTP parameters across Newton steps, and not a production solver policy.

## Native diagonal Block PCG and DOF classes

The opt-in native C entry point lis_solve_block_pcg_diag accepts a
fixed positive inverse diagonal, supporting standard Jacobi or
group-wise preconditioning without forming a scaled CSR copy.
See [Block CG documentation](../../doc/block-cg.md) for its API.
The application-side fea_dof_scale.h helper computes one reciprocal
maximum diagonal per caller-supplied DOF class (e.g. translations
versus rotations), up to 16 classes. This changes neither the
physical RHS nor the physical solution. It requires finite positive
diagonal entries; it is not intended for multiplier/KKT rows.
There is no automatic inference of field or rotational DOF labels.

```sh
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra \
  examples/fea_quickstart/test_block_pcg.c src/liblis.la -lm -o examples/fea_quickstart/test_block_pcg
examples/fea_quickstart/test_block_pcg
```

The regression compares unpreconditioned block CG, point Jacobi PCG
and class-scaled PCG on a manufactured diagonal SPD problem, then
exercises multiple block iterations on a coupled SPD operator. It
also verifies physical residuals, solution errors, repeated RHS,
zero budget, exact warm start, and invalid inverse diagonal rejection.
These synthetic fixtures do not establish large-mesh performance.

## Real structural matrix ILUTP level benchmark

The optional OpenMP driver bench_ilutp_levels.c separates cold factor
setup, first apply (including lazy level scheduling), average warm
apply, numeric refresh and total time of three FGMRES sequence solves.
The sequence changes only existing diagonal coefficients, by small
nonuniform positive factors. It uses a manufactured known solution on
the actual downloaded stiffness matrix, not an actual nonlinear FE load
history. The physical residual is independently certified (<=1e-8);
forward error is separately recorded and is not assumed to be small
on ill-conditioned systems. Complete-fill symbolic LU has no dynamic
pivoting; failures are retained, not repaired by silently changing A.

After configuring with --enable-omp and building LIS:

```sh
./libtool --tag=CC --mode=link cc -fopenmp -DHAVE_CONFIG_H -I. -Iinclude -O3 -g -Wall -Wextra \
  examples/fea_quickstart/bench_ilutp_levels.c src/liblis.la -lm -o examples/fea_quickstart/bench_ilutp_levels
python3 examples/fea_quickstart/bench_ilutp_matrix.py /path/to/bcsstk14.mtx \
  --bench examples/fea_quickstart/bench_ilutp_levels --out benchmark-results \
  --threads 1 2 4 8 --md 2 --reps 3 --applies 50 \
  --fill-limit 10000000 --memory-mib 4096 --timeout 40
```

All configurations use the same ordering (MD=1 or ND=2) and factor
entry limit. Modes 1, 2 and 3 differ in refresh and apply scheduling
only. Mode 3 first apply includes schedule construction; its warm
apply metric excludes it, whereas complete sequence includes setup and
reuse costs. A single benchmark process also includes a separate
microbenchmark factorization, so process wall time and peak RSS are
not interchangeable with sequence solve time. Peak RSS is measured
using GNU time. The launcher imposes RLIMIT_AS and per-process-group
timeout; neither is an exact physical memory limit. A result exceeding
the fill cap, timing out, failing allocation or failing certification
is logged as a failure. No median is produced for incomplete groups.

The launcher randomizes configuration order with a fixed seed, records
SHA256 of each input, exact git SHA, CPU information, compiler, affinity
and parameters, and stores raw CSV, median/min/max summary and all logs.
The GitHub workflow fea-ilutp-benchmark.yml runs the original public
NIST Matrix Market stiffness matrices bcsstk14, bcsstk24 and bcsstk25
on independent hosted runners, one runner per matrix. Compare modes
only within a matrix; do not aggregate different runners into a single
speedup. Check affinity and CPU count before interpreting 8-thread
measurements (oversubscription may occur). ND may fall back to MD;
the requested ordering is recorded, not proof of actual separator
selection. No performance threshold or speedup claim is built into CI.

Source metadata:
- https://math.nist.gov/MatrixMarket/data/Harwell-Boeing/bcsstruc2/bcsstk14.html
- https://math.nist.gov/MatrixMarket/data/Harwell-Boeing/bcsstruc3/bcsstk24.html
- https://math.nist.gov/MatrixMarket/data/Harwell-Boeing/bcsstruc3/bcsstk25.html

## Extended profile usage and typed solvers

```sh
examples/fea_quickstart/fea_bench --list
examples/fea_quickstart/fea_bench A.mtx symmetric-indefinite
examples/fea_quickstart/fea_bench A.mtx sequence-symbolic-adaptive
examples/fea_quickstart/fea_bench A.mtx saddle-point-small 240
```

The optional fourth argument is a geometry map for the existing
basis-based profiles or the positive count of contiguous primal
equations for the saddle-point profiles. The AMG variants also take a
primal-only geometry map as their following argument. No automatic split
inference is performed. Unknown extra arguments are rejected.
Symbolic profiles request ND (may fall back to MD), cap strict
factor entries at 10 million, and require a structurally symmetric
pattern, even if numerical values are nonsymmetric. The driver sorts
owned CSR column/value pairs once before the first symbolic setup;
Matrix Market coordinate order need not be sorted. It rejects duplicate
columns and invalid indices/values rather than silently changing the
operator, and the native ordering rejects a nonsymmetric pattern.
The entry cap is not an RSS cap. The default sequence symbolic profile deliberately
uses serial factor refresh/application pending workload-specific
performance evidence; parallel modes remain separately benchmarkable.

For multiple RHS and modal analysis, use the existing typed APIs
rather than inventing scalar solver options:

```sh
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra \
  examples/fea_quickstart/fea_typed.c src/liblis.la -lm -o examples/fea_quickstart/fea_typed
examples/fea_quickstart/fea_typed multi-rhs-spd K.mtx 4
examples/fea_quickstart/fea_typed multi-rhs-general A.mtx 4
examples/fea_quickstart/fea_typed modal-lowest K.mtx M.mtx 4
```

| Typed profile | API and restrictions |
|---|---|
| multi-rhs-spd | Block PCG with positive Jacobi inverse diagonal; 1–16 RHS; SPD |
| multi-rhs-general | Block FGMRES, identity correction; 1–8 RHS; general nonsingular |
| modal-lowest | Generalized LOBPCG, identity correction; 1–8 smallest algebraic modes; symmetric A, SPD B |

Both multi-RHS profiles manufacture distinct RHS and certify each
physical residual independently. Modal profile uses the native
normwise certificate and reports action-relative residual separately
(the latter is not a gate near zero modes). The eigenvalues are
algebraic, not converted to frequencies; there is no claim to
certify completeness of the requested spectrum. No indefinite mass
matrix, complex harmonic system, interior eigenspectrum or outer
buckling eigenanalysis is claimed by this profile. Native callbacks
allow application-defined correction operators.

## Selecting a profile by FE analysis

This table is a generic starting-point guide informed by the
[CalculiX CrunchiX 2.24 manual](https://www.dhondt.de/ccx_2.24.pdf),
particularly analysis types (6.9), convergence (6.10), sparse matrix
structure (10.6), linear/eigen solutions (10.7) and sensitivity (10.12).
It does not require CalculiX and applies equally to other FE codes.
The application must establish algebraic properties of its assembled
operator; the analysis name alone is not a certificate.

| Analysis or numerical situation | Candidate profile(s) | Condition / limitation |
|---|---|---|
| Linear elastic static, solids, shells, beams | spd-ssor, spd-amg, elasticity, balanced | Confirm SPD for CG; explicit compatible geometry for RBM |
| Geometric/material nonlinear static | sequence-amg, sequence, sequence-symbolic-adaptive, sequence-recycle, sequence-mfamg-recycle (experimental) | New native candidate requires confirmed PSD and no potential contact; fixed pattern in these demos; nonsymmetric tangent use general family |
| Penalty contact, friction, condensed mortar, tied constraints | sequence-recycle, indefinite-robust, contact-penalty, contact-camfamg (experimental) | CA candidate only for confirmed PSD frictionless potential contact with explicit labels; condensed operator is not automatically a KKT system |
| Explicit Lagrange multiplier system | saddle-point, saddle-point-small | Caller supplies true contiguous primal split; small mode <=64 |
| Steady thermal conduction, electrostatics, diffusion | spd-amg, spd-ssor, spd | SPD after boundary conditions; explicit constant AMG basis |
| Transient thermal, diffusion, implicit dynamics | dynamic-implicit, dynamic-implicit-jacobi, dynamic-implicit-sequence, sequence-amg, sequence-symbolic | Application assembles effective tangent; confirm SPD for CG; fixed pattern only in demo |
| Thermomechanical, coupled fields, flow/advection | general, general-low-memory, sequence-recycle, indefinite-robust | General nonsymmetric baseline, no automatic field split |
| Modal vibration, free vibration | modal-lowest | Symmetric stiffness and SPD mass; zero/rigid modes may be returned |
| Shift-invert, interior eigenvalues, buckling, implicit dynamics | symmetric-indefinite, indefinite-robust, sequence-symbolic | Linear inner solve on application-supplied effective/shifted matrix only; not outer eigensolver |
| Real representation of harmonic or cyclic system | general, indefinite-robust | Real CSR only; complex native capabilities not exercised by these drivers |
| Load cases and design sensitivity | multi-rhs-spd, multi-rhs-general, sequence-recycle | Same operator for block RHS; adjoint requires supplied transposed operator |
| Memory-constrained solves | general-low-memory, general-fp32, ilutp-light | Relative memory-saving choices, not guaranteed RSS bounds |
| Explicit time integration, local updates | No dedicated global solve profile | Often no global sparse solve is required |

Changing active equations, constraints, or connectivity can invalidate
sequence reuse; the application must use a compatible matrix update,
reset sequence when numbering changes, or rebuild. Actual modal/buckling
extraction, complex analysis, nonlinear control, assembly and physical
field convergence remain application responsibilities. Profiles are
examples and not certified production settings.

### Full catalogue regression

After building both drivers, run:

```sh
python3 examples/fea_quickstart/test_profiles.py
```

This tests all 31 scalar and three typed profile names advertised by
the drivers, including nine three-step sequences, physical residual
and output contracts, a nonidentity SPD mass pencil with known
eigenvalues, sorted and unsorted symbolic input, unsupported sparse
patterns, and invalid input rejection. Tests run with one OpenMP
thread, report independent failures, and are part of FEA quickstart CI.
These manufactured fixtures validate example integration, not
application-specific production settings or full FE analysis.


## Optional native extensions (separate experimental library branches)

The existing legacy profiles remain the supported baseline of this quickstart.
The optional `fea_next.c` driver demonstrates additional, separately
developed native APIs; it is **not** a requirement for building LIS or
running the baseline catalogue. The corresponding core changes are not
included in this PR. Enable a feature only after its API is available in
the LIS headers and linked library. With no flags the driver lists no
experimental profiles and rejects all solve requests; there is no silent
substitution or emulation.

| Build flag | Optional command | Suitable application |
|---|---|---|
| FEA_NEXT_SPLIT | split-import | Application-owned split sparse arrays and repeated numeric import |
| FEA_NEXT_STRUCTURAL | sequence-structural | Related systems with changing connectivity, same equation numbering |
| FEA_NEXT_AFFINE | parametric-csr | Effective tangents, mass/damping combinations, shifted pencils |
| FEA_NEXT_RUIZ | ruiz-general, ruiz-spd | Poorly scaled general or confirmed SPD operators |
| FEA_NEXT_FALLBACK | fallback-native | Bounded in-process numerical escalation |
| FEA_NEXT_GROUPED | vector-amg-grouped | Explicit DOF groups and multivector interpolation candidates |

Example, when the corresponding affine API is available:

```sh
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g \
  -DFEA_NEXT_AFFINE examples/fea_quickstart/fea_next.c src/liblis.la -lm \
  -o examples/fea_quickstart/fea_next
examples/fea_quickstart/fea_next --list
examples/fea_quickstart/fea_next parametric-csr 10000000 K.mtx M.mtx C.mtx 1 4 2 1 8 3
```

The other optional commands, compiled with the corresponding flag(s):

```sh
fea_next split-import
fea_next sequence-structural 10000000 A0.mtx A1.mtx A2.mtx A3.mtx
fea_next ruiz-general A.mtx
fea_next ruiz-spd K.mtx
fea_next fallback-native A.mtx 401 1
fea_next vector-amg-grouped K.mtx groups-basis.txt
```

Use the actual binary path if it is not on PATH. The split example uses a
small manufactured one-based lower-column topology, independent lower and
upper coefficients, and three numerical updates. Structural reuse reads
separate Matrix Market snapshots in caller-supplied order and requires
unchanged physical equation numbering and dimensions; it uses a bounded
stale Jacobi snapshot, not an unchanged union pattern. The affine example
takes three distinct operands and successive coefficient triples. The
first numeric argument in the structural/affine commands is a CSR entry
cap, not an RSS cap. The driver uses a fresh or native Jacobi-refresh
sequence solver as appropriate. The Ruiz SPD choice is an explicit caller
assumption, never inferred from Matrix Market symmetry. Fallback arguments
are the total iteration reservation and first-stage reservation. Native
fallback does not replace the process-isolated launcher for hard time or
virtual-memory budgets.

The grouped AMG input format is whitespace-separated: header
`n group_count mode_count`, then one zero-based group label and
`mode_count` finite interpolation-candidate values for each equation, in
matrix order. Labels are dense, with 1..16 rows per group; 2..8 modes are
accepted by this example. Groups need not be contiguous. The application
must provide meaningful candidates (e.g. translations/rotations for
elasticity or field-wise constants for a suitable vector diffusion
problem). The separately developed grouped AMG API uses variable-width block smoothing
when the complete vector MFAMG extension is available. The example does not
claim production-ready performance. It does not
infer a mesh, constraints, or physical fields.

All optional commands target non-MPI real-double int32 CSR and report a
separate CSV schema with independent physical relative residual,
manufactured forward error and elapsed time. The action column is
profile-specific: split/affine 0 setup or 1 update; structural 0 rebuild,
1 retain or 2 retry; Ruiz sweep count; fallback zero-based accepted stage;
grouped AMG 0. Failed certificates give nonzero exit; a successful
manufactured linear solve is not an FE equilibrium certificate.
Timings include different setup/update work and are not directly
comparable across profiles. No speedup or production readiness is claimed.

### Optional API integration in CI

The quickstart workflow independently detects advertised API declarations in the headers, compiles all available optional features and checks the exact profile set with `test_next.py`. A declared API that fails to compile or link is a hard failure. This runs on pull requests and pushes affecting the native extensions, including after they merge into develop. The no-feature build remains a separate regression. On a fully integrated branch, run `FEA_NEXT_REQUIRE_ALL=1 bash examples/fea_quickstart/test_next_features.sh` (add `-fopenmp` for an OpenMP build). The expected all-seven check fails if any extension is missing.

The drivers retain their documented native stopping policies: base scalar profiles require native SUCCESS plus the physical certificate; optional Ruiz/fallback accept the native API's independent certificate even after numerical stopping statuses, while structural/grouped and other optional native solves check solver status. The application driver independently checks physical residual at 1e-8; forward error is reported and the manufactured regression imposes a separate 1e-6 threshold. Do not equate example-level certificates with native stopping criteria or production FE equilibrium.

After the three core extensions merge (CSR operators, robust solves, then vector MFAMG), quickstart CI on `develop` requires all seven optional profiles. Standalone PR and feature-branch builds continue to test the independently detected subset; missing declarations on `develop` are then a hard failure.

## Advanced analysis workflows (experimental)

See [ADVANCED.md](ADVANCED.md) for the application-side profile registry,
stateful solve sessions, time integration, nonlinear and contact fixtures,
grouped/adaptive elasticity, block and recycled loads, and explicit
memory/iteration policies. The 11 C workflows and one Python policy
require the integrated native extensions (#295–297) and are tested
separately from the existing 26 + 7 quickstart catalogue.

### Contact snapshot qualification

The optional `fea_contact` driver adds six explicit A/b profiles, described
in [CONTACT.md](CONTACT.md). The experimental `contact-bounded-low-memory` profile uses bounded native
ILUTP and lazy GMRES (opt-in CPU OpenMP). The earlier catalogue of 59
profiles/procedures gains this additional experimental profile. Symbolic LU is opt-in and limited by a caller-set fill cap;
limited-fill failures do not imply failure of complete-fill symbolic LU.


## Multiphysics workflows (experimental)

See [MULTIPHYSICS.md](MULTIPHYSICS.md) for eight explicit field-split,
Schur, harmonic, spectral and sensitivity procedures. The application-side
driver requires the integrated native APIs and the shared P1 Q1 fixture.

## Arc-length continuation (experimental)

See [ARC_LENGTH.md](ARC_LENGTH.md) for spherical and plane pseudo-arclength
continuation, exact-fold tests and guided truss arrays with approximate
bordered Schur preconditioning. This independent application-side driver
is a qualification example, not a production nonlinear FE solver.

### Bounded contact block congruence (experimental)

See [CONTACT_BLOCK_CONGRUENCE.md](CONTACT_BLOCK_CONGRUENCE.md) for Gram and
absolute-value block transformations using the USER matrix interface with MINRES.
They preserve the original contact equations and require independent physical
residual certification. No defaults or core preconditioner IDs are changed.

### Continuous congruence MINRES (experimental)

See [MINRES_CONTINUE.md](MINRES_CONTINUE.md) for a standalone application-owned
short recurrence with complete checkpoint/restore and original residual audit.
No change to the native LIS solver or ABI.

### Bounded signed Schur reduction (experimental)

See [SIGNED_REDUCTION.md](SIGNED_REDUCTION.md) for application-owned partial
signed elimination, native FGCRO-DR on the retained operator and original-system
residual certification. No global direct solver or core default is changed.

### Signed Schur normal CA-MFAMG (experimental)

See [SIGNED_CA_NORMAL.md](SIGNED_CA_NORMAL.md) for a bounded normal operator
used solely inside an application-linked CA-MFAMG preconditioner for native
FGCRO-DR on the signed retained matrix. Physical equations and defaults remain unchanged.

See [CONTACT_EXTENSIONS.md](CONTACT_EXTENSIONS.md) for shared contracts,
qualification scope and the review order.

### Experimental sparse terminal SPAI for CA-MFAMG

See [TERMINAL_SPAI.md](TERMINAL_SPAI.md) for the opt-in FGMRES terminal
correction, its per-solver option, compatibility and validation limits.
