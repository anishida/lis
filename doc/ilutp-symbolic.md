# Opt-in symbolic complete-fill LU

This proposal extracts the recovered RC32 scalar symbolic factorization,
exact minimum-degree ordering, direct permuted CSR assembly and numerical
refresh. It does not import the historical benchmark archive or GLI patches.

Configuration (all options shown below default to 0; `-ilutp_symbolic`
accepts 0/1, `-ilutp_md` accepts 0/1/2 and `-ilutp_reuse` accepts 0/1/2/3/4):

    -i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0
    -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1

Symbolic factors require a sorted, duplicate-free, structurally symmetric
CSR matrix in a non-MPI real-double int32 build, no scaling, half storage,
RAS, Schur, or additive Schwarz. Numerical factorization uses the original
scalar row kernel and does not dynamically pivot: symbolic mode requires
zero column-pivot threshold. Dynamic column-pivot permutations are not
cached or refreshed by this path. A zero or unusable numeric pivot fails
rather than altering the symbolic graph. Explicit symbolic
selection rejects unsupported inputs instead of silently selecting a
different factorization. OpenMP outer Krylov operations may use threads;
triangular substitutions remain serial unless reuse mode 3 or 4 is selected. Minimum degree is optional;
reuse requires minimum degree and frozen-pattern sequence refresh policy.

The cache belongs to the preconditioner, not application user_data.
A factor validity flag is set only on successful construction/refresh;
failed refresh invalidates the factor and the sequence caller destroys it
before rebuilding. Solver sequence configuration snapshots include all new
options. No environment variable controls the symbolic path.

The new fields are appended to the public solver/preconditioner structs:
existing field offsets are preserved but sizeof changes. This requires
ABI review and rebuilding clients, not a claim of binary compatibility.

The grouped 2/3/4/8 kernels, DOT4, RUNS and other historical parallel
numerical variants remain in the RC32 branch and are not included here.
No performance claim for the private CCX fixture is made.
The focused CI compares known solutions, fresh factors and sequence
solutions, checks state and user-data isolation, and exercises failure
recovery. Broader structural patterns and independent performance validation are still
needed before production acceptance.

## Synthetic grid scaling (informational)

The focused test generates sorted, structurally symmetric five-point CSR
grids with nonsymmetric, strictly diagonally dominant values. Six systems
per mode have the same pattern, slightly changing values and known
solutions. All four modes use FGMRES, threshold zero, the same fill cap
per grid size, a zero initial guess and tolerance 1e-12. The test checks
physical relative residual < 1e-11, relative forward error < 1e-10 and
actual factor creation/refresh counts.

Example optimized serial runner results (commit `5fce708`,
[CI log](https://github.com/3rav/lis/actions/runs/46005530008/job/140527601101)):

| DOF | Mode | First solve (ms) | Mean next 5 (ms) | L+U off-diagonal entries |
| ---: | --- | ---: | ---: | ---: |
| 1600 | Legacy | 7.881 | 6.810 | 124878 |
| 1600 | Symbolic | 2.843 | 3.080 | 124878 |
| 1600 | Symbolic MD | 2.791 | 2.861 | 39808 |
| 1600 | Symbolic MD reuse | 2.769 | 0.482 | 39808 |
| 6400 | Legacy | 104.017 | 97.504 | 1011358 |
| 6400 | Symbolic | 31.871 | 32.308 | 1011358 |
| 6400 | Symbolic MD | 15.192 | 15.592 | 242400 |
| 6400 | Symbolic MD reuse | 15.309 | 4.674 | 242400 |
| 25600 | Legacy | 1671.699 | 1642.695 | 8141118 |
| 25600 | Symbolic | 600.311 | 578.190 | 8141118 |
| 25600 | Symbolic MD | 140.821 | 138.145 | 1429828 |
| 25600 | Symbolic MD reuse | 139.902 | 81.290 | 1429828 |

At 25600 DOF the reuse mode took about 0.546 s for six solves vs
9.885 s for legacy (18.09x); factor entry count fell by 82.44%.
All tested cases passed; maximum relative residual and forward error
were below 1.46e-13. Reuse performed one creation and five numerical
refreshes; the other modes performed six creations.

These are single-run illustrative timings, not stable performance
estimates. For example, two optimized CI runs at 6400 DOF yielded
20.86x and 39.28x for mean subsequent solves. No performance threshold
is used in CI. Entry counts are not peak process memory; do not
extrapolate these synthetic results to CCX or general indefinite systems.

After building the focused test as in the CI workflow, measure each
case in a fresh process (mode 0 = legacy, 1 = symbolic, 2 = symbolic
MD, 3 = symbolic MD reuse; width 40, 80 or 160):

```sh
for rep in 0 1 2; do
  for offset in 0 1 2 3; do
    mode=$(( (rep + offset) % 4 ))
    OMP_NUM_THREADS=1 /usr/bin/time -f 'elapsed_s=%e peak_rss_kib=%M' \
      ./sequence-audit --benchmark 160 "$mode"
  done
done
```

### Repeated process measurements (25600 DOF)

Three independent processes per mode, rotating the mode order, completed
on the same optimized serial CI runner at commit `becf65a`
([CI log](https://github.com/3rav/lis/actions/runs/46006096251/job/140529509005)).
The table reports medians; brackets give observed min/max values.

| Mode | Sum of six solve times (s) | Mean next five (ms) | Process wall time (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| Legacy | 7.762 | 1284.143 | 7.78 [7.75, 7.79] | 115548 [115408, 115756] |
| Symbolic | 2.019 | 331.354 | 2.03 [2.02, 2.05] | 115272 [115256, 115272] |
| Symbolic MD | 0.520 | 85.861 | 0.53 [0.53, 0.56] | 36148 [36076, 36176] |
| Symbolic MD reuse | 0.296 | 40.752 | 0.30 [0.30, 0.32] | 35460 [35392, 35480] |

Ratios of medians (legacy / MD reuse): 26.25x for the sum of solve
times, 31.51x for the mean of the five subsequent solves, and 25.93x
for process wall time (rounded to 0.01 s by GNU time). Median peak
RSS decreased by 69.31%, from 112.84 to 34.63 MiB. The maximum
physical relative residual and forward error in all twelve processes
were below 1.46e-13. Each reuse process performed one creation and
five refreshes; each other process performed six creations.

These measurements share a single CI runner; they do not quantify
between-machine variability or establish performance on CCX. The
runner CPU model was not explicitly recorded in this historical log.
Use an optimized non-sanitized serial build, record the CPU and compiler,
and report medians/ranges across repeated processes. Peak RSS includes
all process allocations, not just LU factors. The private CCX fixture
and ABI acceptance remain outstanding.

## Release distribution

The internal ILUTP, minimum-degree and refactor includes are listed in
`src/precon/Makefile.am` and its tracked `Makefile.in`. The focused test
and this document are also in the top-level distribution manifest. The
serial CI checks archive membership and runs `make distcheck` with the
non-MPI real-double test configuration; no new installed header or
Fortran option index is needed for these internal includes.

## ABI migration gate

The serial CI compiles a matching client and a client using the pinned
upstream baseline headers, both linked to the proposed library. Only the
fixed-width ABI query is called by the baseline client; no old-layout
solver/preconditioner object is passed to the new library. The gate requires
rejection of the old layout, acceptance of the matching layout and unchanged
selected existing member offsets. This is a migration screening test, not
proof of binary compatibility or a substitute for maintainer ABI policy.
Clients must rebuild. The option remains opt-in; changing public structure
sizes still requires an explicit release/ABI decision.


## Streaming CSR structural union

`lis_matrix_csr_union_step(old,current,limit,&replacement,&added)` maintains an
accumulated sparsity pattern using only the currently available system. It
does not manage preconditioners or a solver.

Inputs must be assembled, nonempty, finite, sorted, duplicate-free,
unscaled and unsplit real-double int32 CSR in a non-MPI build, without
derived L/U/D/WD state. Both matrices must have the same square dimension
and the application must guarantee identical equation numbering and
exclusive access. The retained matrix must own its CSR storage; a
read-only external current matrix is permitted if its buffers do not
overlap the retained matrix. Supply separate output variables, not the
input handle variables. Both output pointers are required. On entry
with valid output pointers, replacement is cleared and added is set to zero.

- First call: pass NULL for old. A new owned matrix is returned.
- Pattern growth: return a new owned union and the number of new entries;
  old and current are unchanged. Reset the solver sequence before destroying
  old and adopting replacement.
- Subset: replacement remains NULL and added is zero. Update the old
  values in place, writing explicit zero at every absent position, and
  increment the value generation once. The structure generation is unchanged.
- Limit: the positive limit bounds stored union entries, not bytes or
  factor fill. Exceeding it returns LIS_OUT_OF_MEMORY before any change.
- Invalid input or exhausted value generation returns LIS_ERR_ILL_ARG.
  Unsupported precision, index width or MPI/complex build returns
  LIS_ERR_NOT_IMPLEMENTED. A failed allocation leaves old and current unchanged.
  No solver state is modified on any path.

For example, the caller can combine it with AUTO and
LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN, checking every return code:

```c
LIS_MATRIX replacement = NULL;
LIS_INT added = 0;
LIS_INT rc = lis_matrix_csr_union_step(retained, current, limit,
                                      &replacement, &added);
if (rc == LIS_SUCCESS && replacement) {
    rc = lis_solver_reset_sequence(solver);
    if (rc == LIS_SUCCESS) {
        if (retained) lis_matrix_destroy(retained);
        retained = replacement;
        replacement = NULL;
    }
}
if (replacement) lis_matrix_destroy(replacement);
/* On success, solve with retained and the current right-hand side. */
```

The union grows monotonically, and its values represent the current
operator, not a sum of previous numerical matrices. Explicit zeros must
remain stored for symbolic reuse. The helper does not guarantee symmetric
structure or successful factorization; the existing ILUTP requirements
still apply. No compaction, physical DOF inference, memory-budget policy,
or parallel assembly is provided. The standard testmatrixgeneration
regression checks ownership, generation, cap rejection, invalid input,
overlapping external storage and the original-operator residual after an
AUTO numeric refresh. No application datasets are required.

## Adaptive AUTO reuse of symbolic ILUTP

For AUTO sequences with FGMRES and complete-fill symbolic MD ILUTP,
the optional adaptive refresh policy may retain numerical factors for
a bounded number of solves after a value-generation change. Enable with:

```c
lis_solver_set_sequence_policy(solver, LIS_SEQUENCE_POLICY_AUTO);
lis_solver_set_sequence_precon_refresh_policy(
    solver, LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP);
lis_solver_set_sequence_precon_max_age(solver, 3);
```

Check all return codes and solver status. Use `-i fgmres -p ilut
-ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1
-ilutp_md 1 -ilutp_reuse 1 -scale none`, a finite positive tolerance,
and a normal iteration budget. The maximum age must be positive;
updating its setting does not reset the current age in adaptive mode.
Age counts stale solve attempts, including distinct right-hand sides at the
same changed value generation; it does not count distinct matrix updates.
Changing the sequence policy while adaptive ILUTP is selected, or entering
or leaving the adaptive refresh policy, retires the cached preconditioner.
The next solve rebuilds it. Reapplying an identical policy is a no-op.
The same compatible CSR matrix and structure generation are required.
A different structure or preconditioner configuration follows the
existing rebuild path.

A retained factor is used for a bounded-age pilot. If residual reduction
between iterations 4 and 8 is insufficient (r8 > 0.25*r4, or the ratio
is invalid), the pilot stops; otherwise it may continue up to the configured
iteration limit. These fixed constants are a conservative implementation
heuristic, not a proven optimal threshold or an unconditional iteration cap.
The standard regression includes an identity preconditioner followed by a
24-entry diagonal spectrum spanning three decades. The stale solve without
the pilot converges within the ordinary iteration budget but has r8/r4 > 0.25;
the adaptive solve must instead retry with refreshed factors and certify
its solution. Disabling the callback makes this regression fail. The age and
iteration limits are not elapsed-time limits. Accept a numerical solve
only when the independently evaluated original residual satisfies
`||b-Ax||/||b|| <= tol` (absolute norm for zero RHS).
If the stale attempt does not satisfy this criterion, one eager numeric
refresh/rebuild and one retry from zero are allowed. A hard API error or
non-numerical solver error is not converted into success or retried.
A failed numeric refresh invalidates the factors and uses the existing
rebuild/cleanup path. No unbounded retries are introduced.

Supported scope: real-double int32 non-MPI, unscaled unsplit serial CSR
with the same solve and preconditioner matrix, standalone FP64 symbolic
full ILUTP, default callbacks and no exact or near-nullspace projection,
no RAS, Schur, additive Schwarz, compressed factors or adaptive MFAMG.
Other configurations return LIS_ERR_NOT_IMPLEMENTED.
The ordinary SAFE, FROZEN_PATTERN and JACOBI_NUMERIC policies are
unchanged. No public structure layout change is introduced.

The standard testsequence regression checks age preservation, stale
success, eager refresh at the age cap, one failed stale attempt and
numeric recovery, invalid tolerance, unsupported solver selection,
policy changes, singular refresh cleanup and zero RHS certification.
This is not a universal performance guarantee; rejected pilot work must
be included in any benchmark.


## Optional cached OpenMP numeric refresh

Use `-ilutp_reuse 2` in place of `-ilutp_reuse 1` to opt in to a
cached dependency-level schedule during fixed-pattern numeric refresh.
Mode 0 still disables reuse, and mode 1 retains the original serial
numeric refresh. The existing configuration snapshot includes the reuse
mode, so changing it invalidates a sequence factor cache. This change
adds no public structure fields or new external dependencies.

The strict lower factor pattern defines the dependency graph. Levels are
constructed lazily on the first parallel refresh and cached in the
owning preconditioner session. Each worker writes only its own factor
row and uses a private dense scratch row. Wider levels execute with
OpenMP worksharing; consecutive narrow levels are processed by one
worker. Barriers separate dependency groups and synchronize errors.
An optional schedule or parallel scratch allocation failure before numeric
work falls back to the serial kernel. Mandatory allocation failures and
numerical failures still invalidate the factors and use the existing
recovery path. After a failed row, that worker skips further rows in the
current group because its scratch may contain partial results. The reported
error is an observed error from the first failed group, not necessarily
the first error in serial index order. The schedule is freed with its session.

Supported scope is unchanged: real-double int32 non-MPI CSR, full
symbolic ILUTP with minimum-degree or guarded native nested dissection
ordering, with no scaling or compressed factors.
Without OpenMP, with one configured thread, or with more than 64
configured threads, mode 2 uses the serial refresh kernel. Initial
symbolic ordering, initial numeric setup and triangular application
are unchanged. LIS's initialized thread capacity still applies;
changes in thread count within that capacity are supported. The parallel scratch payload is bounded by an internal 64 MiB limit:
reduce the requested team size to fit the budget, or use the serial kernel
when fewer than two dense scratch rows fit. If no cached level is wide
enough for worksharing at the selected team size, use the serial kernel
without allocating a multi-row scratch buffer. The schedule remains cached;
scratch is released after each refresh. The limit covers parallel scratch
only, not the serial scratch row, schedule, factors or process RSS. The
fill cap is not a process memory cap. No universal speedup or scaling
guarantee is made. The width threshold and dynamic chunk size remain
implementation heuristics.

The focused symbolic regression compares mode 2 against fresh serial
reference factors on nonsymmetric and indefinite grids and disconnected
blocks, verifies repeated refresh, mode changes, thread-count changes
within the initialized capacity, and recovery after a failed pivot.
The separate GNU linker fault-injection test
`test/testilutp_level_alloc.c` discovers the allocation count and injects each failure, checks serial
fallback and mandatory scratch failure, verifies no repeated schedule
allocations and no parallel scratch for a narrow path graph. Additional
mixed block/grid cases compare serial and scheduled refresh L/U/D
bit for bit over repeated updates, varying thread counts within the
initialized capacity, and exercise failures in narrow and wide groups.
CI exercises the OpenMP path with 1, 2, 4 and 8 threads
and runs the allocation test with 4 threads, including an OpenMP
ASan/UBSan build. ThreadSanitizer qualification is not claimed.

## Optional native nested dissection

Set `-ilutp_md 2` instead of `-ilutp_md 1` to select the native
guarded separator ordering. Mode 0 remains natural, mode 1 retains the
existing minimum-degree ordering. The feature is opt-in. The existing
configuration snapshot includes the ordering value; changing it
invalidates a retained sequence cache. No new public fields, external
libraries or build dependencies are introduced.

The implementation verifies sorted, duplicate-free symmetric CSR
structure, compresses adjacent vertices with exactly equal closed
neighborhoods into weighted groups (a hash only filters candidates),
and orders the quotient by recursive connected-component separation
and twelve deterministic BFS separator trials. Separators are placed
after their children. Unnecessary separator vertices can be reassigned
without a cross edge. Small leaves use a weighted local degree
heuristic with explicit induced fill and a static boundary penalty.
If no suitable balanced BFS cut exists, try deferring a small set of
high-degree hubs to the end of the component and recurse on the remainder.
The hub heuristic considers vertices adjacent to at least half the quotient
component and accepts at most one eighth of its vertices; this additional
recursion is allowed only below depth 32. Otherwise order the component
by static weighted degree with a deterministic vertex-ID tie break.
These paths avoid eliminating high-degree hubs first on star, highly
unbalanced bipartite, and hub-dominated grid graphs, without allocating
an additional fill graph. The original matrix values, pattern and numbering are
not changed by the ordering; the existing symmetric permutation and
symbolic full LU implementation handle the numerical factorization.

Before allocating the permuted matrix and factor rows, validate the
original CSR, reject an entry cap smaller than the original off-diagonal
count, and try exact fill-free shortcuts. Sparse forests are ordered by
leaf removal; a nonempty cyclic core discards that candidate. A bounded
reach traversal also tests whether natural order introduces no fill.
Either successful shortcut attains the structural lower bound.

Otherwise, compute the ND candidate and preflight its off-diagonal
factor count using O(n) auxiliary reach workspace. If ND exceeds the
existing full-fill entry limit or its workspace cannot be allocated,
try the existing MD implementation with the user's original cap. If ND
fits, try MD with a cap two entries below the ND count, choosing MD only
if it succeeds. This retains ND on ties. An optional MD allocation or
cap failure leaves a valid ND candidate available; hard errors are
propagated. Structurally nonsymmetric CSR returns LIS_ERR_NOT_IMPLEMENTED,
as in MD; malformed CSR returns LIS_ERR_ILL_ARG.

The raw ND heuristic can produce orders much worse than MD, notably on
trees, nearly tree-like graphs, bands and graphs with partial hubs.
The guarded mode selects no more fill than either successfully evaluated
candidate, but a true workspace allocation failure can prevent comparison.
The guard does not guarantee global optimality, numerical stability or
lower setup time. Evaluating both candidates may add significant setup
cost. The fill cap does not bound total process memory or ordering
workspace; the quotient graph uses O(n + nnz) temporary storage and
is freed before numerical setup.

With `-ilutp_full_limit 0`, the default entry cap is 20 times the input
CSR nnz, clamped to INT32_MAX and then raised to at least 4*n. Larger
3D grids can exceed this cap even with ND: reduced fill relative to MD
does not imply that either ordering fits. Set a positive explicit
`-ilutp_full_limit` (in combined L/U off-diagonal entries) when the
default is insufficient, subject to index limits and available memory.
For example, a 7-point 24^3 grid has 93,312 input entries and a default
cap of 1,866,240; the fill may exceed this even with ND. Estimate the
required entries and memory before increasing the cap. There is no numerical pivoting guarantee. The supported scope remains
real-double int32 non-MPI, structurally symmetric sorted CSR and
the existing complete-fill symbolic ILUTP requirements.

Standalone C graph tests cover separator invariants, true-twin
compression, deterministic permutations, malformed CSR and exact
fill counts against independent explicit clique elimination. Six additional
star and unbalanced bipartite graph cases verify the exact fill count and
prevent a regression to input-order elimination of high-degree hubs.
Two shuffled grids with a universal hub verify that the hub is deferred
and that the fill stays within a feasible reference ordering bound.
Integration tests compare predicted counts with actual factors,
certify original residual and known solution error, exercise numeric
refresh, cap rejection and mode changes. A portable fault-injection test
replaces only the private ordering
allocation calls, checks every allocation failure in compressed and
uncompressed paths, and verifies cleanup and subsequent recovery.
The symbolic LU CI exercises these C tests without new dependencies.
The guarded-ordering regression adds paths, bands, trees (including
shuffled numbering), near-trees, cycles with isolated vertices, 40%
hubs, and 7- and 27-point 3D grids, comparing the original MD and raw ND
counts with the guarded choice under the default and exact entry limits.
A separate portable allocation regression injects every first-use
selector allocation, including optional MD comparison, and checks
successful recovery and zero live temporary buffers. The numerical
integration test now also runs through standard make check (testsequence),
including tree and partial-hub solves and consistent asymmetric-input
errors. A seven-point 12^3 grid requires a strict ND fill advantage over
MD, checks the selected permutation against raw ND, certifies the initial
solve and three numerical refreshes, and verifies that the exact ND entry
cap admits ND but rejects MD. No new external dependency is required.
The ordering is not an eigensolver or parallel initial factorization.

## Fortran sequence refresh interface

The generated `lisf.h` defines all four C refresh-policy constants,
including `LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP` (3).
Use the Fortran subroutines `lis_solver_set_sequence_precon_refresh_policy`,
`lis_solver_get_sequence_precon_refresh_policy`,
`lis_solver_set_sequence_precon_max_age` and
`lis_solver_get_sequence_precon_max_age` with integer arguments and a
final `ierr`. The C implementation and its restrictions are unchanged.

A newly created solver uses SAFE (0) and maximum age 0. The setter
accepts a nonnegative maximum age, but ADAPTIVE_ILUTP requires a
strictly positive limit when solving. Reapplying the maximum age
while ADAPTIVE_ILUTP is selected preserves the current factor age;
it does not grant stale factors a new reuse budget. The maximum-age
getter returns the configured limit, not the current factor age.

## Optional direct packed FP32 symbolic cold start

Select the existing mixed-precision ILUTP storage mode in combination
with complete symbolic LU:

    -i fgmres -p ilut -ilutp 2 -ilutp_full 1 -ilutp_threshold 0
    -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 0 -scale none

Natural ordering (md 0) and guarded native nested dissection (md 2)
are also supported. The existing structural entry limit is unchanged. With int32 indices, the combined off-diagonal
factor payload is 8 rather than 12 bytes per entry (index plus value).
This is a payload calculation, not a process memory guarantee.

The symbolic L/U index rows are constructed exactly as for FP64.
The numeric kernel writes binary32 coefficients directly to existing
packed storage, avoiding temporary complete FP64 numerical rows and
the subsequent conversion pass. The work row, inverse diagonal,
outer solver and triangular substitution arithmetic remain FP64.
Elimination uses the stored, rounded lower multipliers and previously
rounded upper coefficients; this is not bitwise equivalent to
factoring in FP64 and then packing. Nonfinite pivots, zero pivots,
nonfinite or zero inverse diagonals, and off-diagonal coefficients
outside binary32 range are rejected. Tiny off-diagonal coefficients
may round to zero. No pivoting or diagonal perturbation is added.

This is an opt-in cold-start path for real-double int32 non-MPI CSR
with structurally symmetric sorted unique entries. Existing FP64 and
non-symbolic FP32 behavior is unchanged. Numeric reuse (all nonzero modes),
nonzero pivot threshold, scaling and other unsupported symbolic
combinations are rejected. The layout is the same row-major L/U layout
as `lis_ilutp_pack_fp32`, with unscaled U coefficients and FP64 reciprocal
pivots. The existing ordinary and adjoint packed apply paths are reused;
numeric setup and substitution remain serial,
including with an OpenMP outer solver. No public fields or new
dependencies. There is no guarantee of lower setup time or improved
convergence. The mixed-precision preconditioner approximates the
original operator; certify the original FP64 residual.

Focused tests cover original residual, known solution, ordinary and
adjoint applies, signed diagonals and nonsymmetric coefficients,
underflow, overflow, zero pivot, exact entry-limit rejection and
unsupported option combinations, an exact packed-layout reference,
shifted diffusion, empty triangular factors and injected
failures of all three new allocations followed by successful recovery.
Independent processes compare setup,
solve time, FGMRES iterations and peak RSS for natural and MD orderings
on 12^3 and 20^3 grids and MD on a 30^3 grid. The same structural
entry cap is intentionally retained for both precisions. No private FEA
data are included.

### Reproducible measurements

Qualification run [47499678443](https://github.com/3rav/lis/actions/runs/47499678443),
commit `7fabd06` (library and focused test identical to the qualification
branch). Ubuntu 24.04 hosted runner, serial -O2, independent processes,
three repetitions per configuration, synthetic 7-point 3D grid with
strictly diagonally dominant nonsymmetric coefficients. Median RSS
and setup/solve times; no private data. Both modes use the same
structural entry cap and have identical L/U entry counts.

| Grid | Ordering | L/U entries | RSS FP64 / FP32 (MiB) | RSS reduction | Setup FP64 / FP32 (s) | Solve FP64 / FP32 (ms) | FGMRES iterations FP64 / FP32 |
|---|---|---:|---:|---:|---:|---:|---:|
| 12^3 | Natural | 459,382 | 9.12 / 7.41 | 18.8% | 0.0221 / 0.0305 | 1.080 / 1.004 | 1 / 2 |
| 12^3 | MD | 155,578 | 5.70 / 5.00 | 12.3% | 0.0098 / 0.0123 | 0.433 / 0.532 | 1 / 2 |
| 20^3 | Natural | 6,095,238 | 78.57 / 54.81 | 30.2% | 0.671 / 0.862 | 10.371 / 14.321 | 1 / 2 |
| 20^3 | MD | 1,935,338 | 30.75 / 23.30 | 24.2% | 0.267 / 0.326 | 3.941 / 4.822 | 1 / 2 |
| 30^3 | MD | 12,161,234 | 162.38 / 115.51 | 28.9% | 5.856 / 2.928 | 19.291 / 26.975 | 1 / 2 |

All 30 processes passed; maximum original relative residual was
3.591e-14 and maximum known-solution relative error 3.586e-14.
Timings vary with runner and problem; the mixed results do not
establish a setup or end-to-end speedup. Peak RSS includes indices,
pointer arrays, temporary ordering, matrix and solver storage.
No fixed RSS threshold is imposed on hosted runners. The focused
regression also exercises guarded native ND (md 2), including shifted
diffusion, allocation failure recovery and a four-thread outer solver.
These are correctness checks, not a measured ND memory or speed claim.

The standard `make check` testilutp regression also compares all
20 packed coefficients across multiple rows, including their indices
and reciprocal diagonal, byte for byte with the actual existing
non-symbolic FP64-then-pack path on an exactly representable dyadic
5-by-5 fixture. This establishes layout compatibility for that fixture,
not general bitwise equivalence of numerical factorization.

## Optional OpenMP dependency-level triangular apply

Set `-ilutp_reuse 3` for full FP64 symbolic ILUTP with MD or native
nested-dissection ordering. Mode 3 retains mode 2's parallel numeric
refresh and additionally schedules forward L and backward U substitution
using row-dependency levels. Modes 0–2 are unchanged. The schedules are
owned by the existing reuse session, constructed lazily, and retained
across fixed-pattern numerical refreshes. Each row is computed in its
original coefficient order. Rows in the same level are independent;
barriers separate dependency groups. Consecutive narrow levels execute
on one worker, and an entirely narrow factor uses the serial kernel.
No per-thread n-vector scratch is required for application. Additional
cached storage for the upper factor is O(n) indices (offsets and rows).

The ordinary forward apply may use 2–64 OpenMP threads; the adjoint
retains serial scatter substitution to avoid races. A non-OpenMP build,
one thread, nested parallel region, unavailable optional schedule memory,
or both schedules too narrow uses serial substitution. FP32 packed
factors, dynamic pivoting, MPI, and RAS are not supported by this mode.
The same preconditioner instance must not be used concurrently.
No public layout change or dependency is added. The existing sequence
configuration compares the reuse mode and retires a changed cache.

The focused OpenMP regression uses wide disconnected nonsymmetric
blocks and a narrow chain, compares results bit-for-bit to one-thread
application on the same factors, exercises in-place apply and adjoint,
and repeats after two numeric refreshes. An instrumented build additionally
checks actual team sizes inside the parallel regions, not merely the
requested team size. It checks mode 3's wide path, mode 4's small-workload
serial path and mode 4's parallel path on 196608 rows of independent
nonsymmetric 2-by-2 blocks using the unchanged production heuristic.
All thread counts from 2 through the available cap (at most 8) are tested,
including 3. A one-thread environment returns skip status 77. The private
LIS_TEST_ILUTP_TRI instrumentation is absent from ordinary builds. Correctness is not a speed guarantee: dense barriers, narrow
levels, poor row load balance and memory bandwidth can limit speedup.
Measure setup, refresh, apply, total solve and peak RSS on representative
large FE problems before changing production defaults.

## Guarded work-based triangular scheduling (mode 4)

The first public structural matrix benchmark (run 47688849667)
completed all 108 runs successfully. Median warm apply times in ms for
mode 3 were:

| Matrix | 1 thread | 2 threads | 4 threads | 8 threads |
|---|---:|---:|---:|---:|
| bcsstk14 | 0.182 | 0.280 | 0.258 | 0.851 |
| bcsstk24 | 0.528 | 0.588 | 0.597 | 3.692 |
| bcsstk25 | 4.768 | 5.176 | 5.356 | 13.167 |

This is a negative performance result, not evidence for enabling mode 3
by default. See https://github.com/3rav/lis/actions/runs/47688849667.
The maximum sequence residual was 6.89e-15 and maximum relative forward
error 1.21e-11. Hosted runners may be oversubscribed at eight threads.

Mode 4 preserves mode 2's refresh behavior but chooses separate
forward L and U apply teams from 1, 2, 4, 8, 16, 32, 64, bounded by
the configured team, OpenMP processor count and thread limit.
The work model counts rows plus strict triangular coefficients, assumes
the longest row and average per-worker work bound the parallel group
cost, charges 8192 coefficient-equivalents per barrier group and 32768
per team startup, and requires predicted savings above 20% of serial
work. These are conservative uncalibrated heuristics, not measured
latencies or a speed guarantee. Narrow consecutive groups are charged
as one barrier. The decision is cached for the last effective thread
cap and survives same-pattern numerical refresh. If both factors
choose one thread, the ordinary serial substitution is used and no
subsequent schedule scan is required at that cap. The first call still
includes schedule construction and policy cost. Adjoint stays serial;
modes 0–3 are unchanged. Thread affinity and CPU quota can differ from
OpenMP processor count. The mode remains opt-in.

### Retained mode-4 measurements (2026-12-06)

The second benchmark campaign (144 successful processes, three independent
repetitions per mode/thread/matrix) used commit
`ca6e3fe346140ab1a601d15dd9c16631fffd3509`, Ubuntu 26.04 hosted runners,
Linux 7.0.0-1020-azure, glibc 2.43, GCC 15.2.0
(Ubuntu 15.2.0-16ubuntu1), -O3 -g, requested ND=2,
50 warm applications per process and 3 manufactured sequence solves.
The original metadata records 4 logical/affinity CPUs (2 cores with
2 threads/core). bcsstk14 ran on AMD EPYC 7763; bcsstk24 and bcsstk25
on AMD EPYC 9V45. Thus 8 requested threads were oversubscribed.
Measurements on different VMs are not directly comparable.

All 48 original summary rows, including ranges, setup, refresh, sequence
time, RSS and residual/error certificates, are retained in
[ilutp-level-bench-20261206.csv](ilutp-level-bench-20261206.csv).
Median warm triangular apply times (ms):

| Matrix | Requested threads | Mode 1 | Mode 3 | Mode 4 |
|---|---:|---:|---:|---:|
| bcsstk14 | 1 | 0.212 | 0.213 | 0.212 |
| bcsstk14 | 2 | 0.212 | 0.294 | 0.213 |
| bcsstk14 | 4 | 0.239 | 0.282 | 0.240 |
| bcsstk14 | 8 | 0.213 | 0.904 | 0.212 |
| bcsstk24 | 1 | 0.293 | 0.326 | 0.309 |
| bcsstk24 | 2 | 0.253 | 0.433 | 0.259 |
| bcsstk24 | 4 | 0.324 | 0.492 | 0.275 |
| bcsstk24 | 8 | 0.289 | 4.094 | 0.282 |
| bcsstk25 | 1 | 3.561 | 3.525 | 4.019 |
| bcsstk25 | 2 | 3.601 | 4.138 | 3.495 |
| bcsstk25 | 4 | 3.535 | 4.750 | 3.802 |
| bcsstk25 | 8 | 4.157 | 11.622 | 4.080 |

Mode 4 avoids much of the overhead of mode 3, particularly when
oversubscribed. This campaign does not establish a speedup over the
best serial configuration or over mode 2 end-to-end. Nor do the
timings establish that mode 4 actually selected parallel teams:
the separate instrumented regression is designed to establish that.
These matrices have only 1806, 3562 and 15439 equations; they are
small structural examples, not evidence for large FE performance.
The mode remains experimental and opt-in.

The new workflow checks SHA256 of decompressed Matrix Market inputs
against the following observed hashes, and pins its Actions revisions:

| Matrix | SHA256 |
|---|---|
| bcsstk14 | 68e263d540c7be28aa9345387118e47201a6b935d3443fb98d0a8cac7731efaa |
| bcsstk24 | 42b02ae84daa7318517c4db031577657883251a82ed85a0ba20f428946643023 |
| bcsstk25 | 3ad3d85c01436ed2e44a4be67491123089575d984f47f163c1aa8e0afb6e707d |

A deterministic 196608-row wide-pair synthetic benchmark is also
included, explicitly not a physical FE matrix. It isolates broad
dependencies rather than claiming realistic mesh performance. The
workflow normally requests only 1, 2, 3 and 4 threads that fit the
visible CPU count; eight is a separate manual stress option. Use
larger, application-supplied sorted structurally symmetric Matrix
Market inputs on dedicated hardware with the same Python launcher
for practical scaling studies. The full-factor entry limit is not
a bound on total memory. Linux RLIMIT_AS also counts virtual mappings
and thread stacks; a failed trial may reflect virtual address
reservation rather than physical RAM exhaustion. The benchmark
records such failures rather than silently excluding them.

### Wide dependency benchmark and verified parallel path

The expanded campaign at commit `072b1067ec770d08d7bc6a86281111b88968461e`
completed 192 certified processes (four matrices, four modes, 1–4
requested threads, three repetitions). The 64 complete summary groups
are retained in [CSV](ilutp-level-bench-wide-20261206.csv) with
[hardware, compiler and settings metadata](ilutp-level-bench-wide-20261206.json).
The wide-pair fixture (196608 rows, independent 2-by-2 blocks) ran on
an AMD EPYC 9V45 hosted VM, 4 logical CPUs, GCC 15.2.0, -O3 -g.
Instrumented regression independently observed actual mode-4 teams
of 2/2, 2/2 and 4/4 for requested counts 2, 3 and 4; both factor
widths were 98304. Bitwise serial agreement, alias, transpose,
two refreshes, the one-thread skip and invalid configurations passed.

Median warm apply (ms), wide-pair fixture:

| Requested threads | Mode 1 | Mode 2 | Mode 3 | Mode 4 |
|---:|---:|---:|---:|---:|
| 1 | 0.853 | 0.887 | 0.894 | 0.904 |
| 2 | 1.002 | 0.855 | 0.662 | 0.662 |
| 3 | 0.868 | 0.924 | 0.712 | 0.618 |
| 4 | 0.886 | 0.881 | 0.709 | 0.661 |

The best mode-4 warm apply is 1.38x faster than the best mode-1
warm apply on this synthetic fixture. The best full sequence time
among mode 4 runs was 0.05905 s versus 0.05552 s for mode 1:
no end-to-end benefit over the best serial-factor baseline is established.
This disconnected graph is deliberately favorable to level scheduling,
not representative of a large FE mesh. The mode remains experimental.
Expensive external-input benchmarking is manual (workflow_dispatch);
only correctness runs automatically.
