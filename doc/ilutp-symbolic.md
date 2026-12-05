# Opt-in symbolic complete-fill LU

This proposal extracts the recovered RC32 scalar symbolic factorization,
exact minimum-degree ordering, direct permuted CSR assembly and numerical
refresh. It does not import the historical benchmark archive or GLI patches.

Configuration (all options shown below default to 0; `-ilutp_symbolic`
and `-ilutp_md` accept 0/1, `-ilutp_reuse` accepts 0/1/2):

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
symbolic minimum-degree ILUTP with no scaling or compressed factors.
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

## Optional direct packed FP32 symbolic cold start

Select the existing mixed-precision ILUTP storage mode in combination
with complete symbolic LU:

    -i fgmres -p ilut -ilutp 2 -ilutp_full 1 -ilutp_threshold 0
    -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 0 -scale none

The natural ordering (md 0) also works. The existing structural entry
limit is unchanged. With int32 indices, the combined off-diagonal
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
non-symbolic FP32 behavior is unchanged. Numeric reuse (both modes),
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
No fixed RSS threshold is imposed on hosted runners.

The standard `make check` testilutp regression also compares all
20 packed coefficients across multiple rows, including their indices
and reciprocal diagonal, byte for byte with the actual existing
non-symbolic FP64-then-pack path on an exactly representable dyadic
5-by-5 fixture. This establishes layout compatibility for that fixture,
not general bitwise equivalence of numerical factorization.
