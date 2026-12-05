# Opt-in symbolic complete-fill LU

This proposal extracts the recovered RC32 scalar symbolic factorization,
exact minimum-degree ordering, direct permuted CSR assembly and numerical
refresh. It does not import the historical benchmark archive or GLI patches.

Configuration (all options shown below default to 0; `-ilutp_symbolic`
accepts 0/1, `-ilutp_md` and `-ilutp_reuse` accept 0/1/2):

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
triangular substitutions remain serial. Minimum degree is optional;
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
