# FEA embedding integration target (experimental)

The managed embedding integration adds sparse sessions, geometry/partition helpers, build feature flags, and a standalone consumer example.

## Minimal split-storage call path

```c
LIS_SPLIT_AUTO_SESSION s = NULL;
LIS_AUTO_CERTIFIED_REPORT report;
LIS_INT rc = lis_split_auto_session_create(&s);
if (!rc) rc = lis_split_auto_session_configure_class(
    s, LIS_AUTO_CLASS_SPD, 1e-10, 1000, 40);
if (!rc) rc = lis_split_auto_session_bind_i32(
    s, n, nnz, ptr, index, 1, diag, lower, upper);
if (!rc) rc = lis_split_auto_session_solve_certified(
    s, rhs, rhs, n, 1e-9, 0, NULL, 0, &report);
/* On a numeric update with the same pattern: */
if (!rc) rc = lis_split_auto_session_update(s, diag, lower, upper);
/* Check rc and restore physical state on failed nonlinear trials. */
lis_split_auto_session_destroy(s);
```

All external matrix values remain borrowed; the session owns topology, view, matrix, solver and work vectors. Rebind on sparsity/numbering changes; use update for numeric changes even when pointers remain equal. Use the i64 variant for 64-bit application indices. Clear and rebuild equation-dependent metadata before renumbering. The generic `LIS_SPARSE_AUTO_SESSION` accepts CSR/CSC/COO/split descriptors. Reset dependent affine and spectral sessions before rebinding their borrowed matrices. No concurrent use.

For FEA, use the geometry and partition helpers to configure AMG interpolation modes and contact labels; do not treat them as physical constraints or infer SPD from symmetry. Trial rollback retires numerical solver state, retaining a valid single-source CSR cache for generation-checked reuse; it does not restore physical matrix state. The independent physical solve certificate is a residual check, not a forward-error or nonlinear convergence proof. Certified multiple-RHS calls perform that check for each column and commit only the successful prefix. Fallback has its own reserved iteration budget, separate from the primary solver's limit. The workspace limit covers two owned vectors; the process-local tracked payload limit excludes raw allocations, device memory and allocator overhead.

## Spectral workflows

The typed native symmetric Krylov configuration supports B-metric shift-invert (SPD or explicitly PSD B) and A-metric buckling (SPD A, potentially indefinite B, nonzero shift). Use explicit sign and shift conventions from the application. Use the metric export API to check the original-pencil residual and pairwise metric orthogonality and optionally normalize modes (B for frequency, A for A-metric buckling). This does not prove complete coverage of repeated/clustered modes. General nonsymmetric/complex spectral algorithms are not added.

## Build and regression

See `examples/fea_embedding/README.md` for the installed-library consumer example. Call the ABI and feature-mask queries before creating typed objects. Initial managed real64 support is non-MPI, real-double, default precision, unscaled. Native fallback has additional int32 and CSR restrictions. Use existing FEA profiles if desired; upstream PR #323 is intentionally not duplicated. No autonomous optimizer, complete RSS limit or distributed implementation is claimed.

Run the configured suite, especially testmatrixautosession, testsplitviewreal64, testsplitviewi64, testgesolvepair, testmatrixgeneration, testnullspacecandidates and testabi; enable OOM tests separately. Validate actual CCX workloads (static, nonlinear contact, implicit dynamics, frequency, buckling, multi-RHS, both index widths, allocation errors) separately. No successful full integration run is asserted by this draft.


## Managed certified A/P sessions (experimental follow-up)

The separate opt-in A/P wrapper builds on the existing paired AUTO GMRES/FGMRES path.
It owns the two generic sparse views, an immutable CSR snapshot of the
preconditioning source, a current CSR materialization for exact drift checks,
and the existing sequence solver. With a NULL P descriptor, the current A
provides values for P; an explicit descriptor allows a separate approximate
operator. Application numerical arrays remain borrowed. Always notify numerical
updates, even when the addresses do not change. Both descriptors must be
rebound for topology changes, after clearing metadata if numbering changes.
The feature mask bit LIS_ABI_FEATURE_MANAGED_FEA_AP indicates the compiled path,
not that every solver configuration qualifies. This report is the first
unreleased experimental version (1); earlier draft revisions are not ABI
compatible. Rebuild consumers against matching installed headers and library.
The report's struct_size and version are output metadata, not a caller buffer
size negotiation. No released report layout is superseded by this change.

Example (after ABI/feature preflight, initialization and application setup):

    LIS_FEA_AP_SESSION s = NULL;
    LIS_SOLVER solver = NULL;
    LIS_FEA_AP_REPORT report;
    char options[] = "-i fgmres -p jacobi -scale none -restart 40 -maxiter 1000 -tol 1e-10";
    LIS_INT rc = lis_fea_ap_session_create(&s);
    if (!rc) rc = lis_fea_ap_session_get_solver(s, &solver);
    if (!rc) rc = lis_solver_set_option_replace(options, solver);
    if (!rc) rc = lis_fea_ap_session_check_config(s);
    if (!rc) rc = lis_fea_ap_session_bind(s, &physical_desc, NULL);
    if (!rc) rc = lis_fea_ap_session_set_reuse_policy(s, 4, 0.05, 100);
    if (!rc) {
        rc = lis_fea_ap_session_begin_trial(s);
        if (!rc) {
            rc = lis_fea_ap_session_solve_certified(s, rhs, NULL, x, n, 1e-9, &report);
            /* Application decides nonlinear acceptance; rollback does not restore x. */
            if (!rc && nonlinear_accepted) rc = lis_fea_ap_session_commit_trial(s);
            else {
                LIS_INT rollback_rc = lis_fea_ap_session_rollback_trial(s);
                if (rollback_rc) rc = rollback_rc;
                /* Restore application data and publish updates before retry. */
            }
        }
    }
    lis_fea_ap_session_destroy(s);

Reuse is disabled by default (max_reuses=0). With reuse enabled, the wrapper
compares the complete CSR row/column pattern and the relative Frobenius value
drift against the **last rebuilt snapshot**, not the previous Newton step.
It enforces a successful-reuse count and an optional next-call iteration guard.
A MAXITER/BREAKDOWN status on a reused or numerically refreshed snapshot,
including the same statuses returned by independent physical certification,
permits one full-rebuild retry from zero. Other API and allocation errors do not retry. The underlying native sequence recovery
remains independently bounded; this is not a two-kernel total iteration cap.
The report distinguishes the wrapper action from actual native factor rebuilds
and reports the last attempt's solver diagnostics, drift and physical residual.
Both diagnostic records are zeroed if their joint availability flag is false.
The first/last certificate checked/status fields distinguish rejection by
the independent physical certificate from native solver nonconvergence.
first_status is meaningful when attempts > 0; each certificate status is
meaningful only when its corresponding checked flag is true.
A warm start is caller-supplied (or NULL for zero), and the native AUTO policy
rejects an inferior guess. Only an independently certified solution of current
A is exported; failed calls leave the caller's solution unchanged. This check
is not a forward-error or nonlinear convergence proof.

For explicit P the drift source is P, not A; with implicit P it is A.
Successful updates to that source mark the current CSR for an exact refresh,
including in-place value edits. A rebind always retires the snapshot, even
if the old and new patterns happen to match. INITIAL means no retained
snapshot, including after rebind, rollback or explicit invalidation, not
necessarily the first call in the session lifetime. The exact pattern check is a
defensive additional guard, not an invitation to mutate borrowed topology.
Both cache and snapshot use the same CSR builder. Explicit zero entries are
part of the stored pattern.

The snapshot is never modified while a native factor may reference it. Rebind,
explicit geometry/partition changes and rollback invalidate numerical state.
Begin only marks a non-nesting trial. Commit clears that marker and keeps
the snapshot, factors, reuse age and iteration guard. Destroy during an active
trial frees owned resources without committing or restoring application state.
Rollback preserves owned sparse topology but does not restore application
values, output arrays or solver configuration. Restore application state and
notify updates before retry. Neither bind nor layout changes are permitted
inside an active trial. The native solver may independently rebuild factors
because of option changes, age or recovery. A REUSE report therefore describes
P snapshot reuse, not a claim that factor construction was skipped; use
the sequence diagnostic rebuild count to measure the latter.

Initial support is non-MPI, real-double, unscaled, default precision with the
existing paired GMRES/FGMRES restrictions. Call
lis_fea_ap_session_check_config after setting options, preferably before
bind for simple Jacobi/ILUT configurations. For geometry-dependent MFAMG
configurations, bind and install the required basis first, then preflight.
Preflight before bind cannot inspect matrix-dependent eligibility, and a
successful check is not a guarantee of convergence or acceptance. The solve
repeats preflight, validates the bound layout and applies native restrictions.
A solver already prepared by a separate standalone setup is rejected because
the wrapper owns its sequence lifecycle. The native ILUT/MFAMG paths keep
their existing eligibility rules (including the explicit MFAMG interpolation
basis); this follow-up does not add FGCRO-DR A/P,
distributed ownership, GPU residency, a new AMG hierarchy or automatic contact
classification. Current CSR materialization plus snapshot and three temporary
vectors cost additional memory; during a transactional rebuild both the old
and replacement snapshots coexist, in addition to the current cache, the
three vectors and any retained native factors. Global tracked payload
accounting is not a process RSS or device-memory cap. No wall-time speedup is asserted. Measure
setup time, iteration time, actual factor rebuilds, wrapper retry counts and
independent residuals on identical physical matrix/RHS sequences before
selecting drift or age thresholds for a production FEM adapter.


### Optional bounded scalar MFAMG hierarchy refresh

The feature bit LIS_ABI_FEATURE_FEA_MFAMG_REFRESH advertises the compiled
managed path. It does not imply eligibility of a particular hierarchy.
After selecting FGMRES/MFAMG, installing an explicit single interpolation
basis vector and enabling ordinary bounded snapshot reuse, applications may
optionally call:

    lis_fea_ap_session_set_mfamg_refresh_policy(s, 2, 0.15);

For example, with ordinary reuse drift threshold 0.05, a change beyond 0.05
but at most 0.15 may refresh numerical data without computing new aggregation.
At most two such refreshes are permitted before the next wrapper full rebuild.
Both thresholds are application choices, not recommended universal values.
At a reuse-age expiry with nonzero moderate drift the same refresh is eligible.
Zero max_refreshes disables the extension; default behavior is unchanged.
The step drift is measured against the most recent snapshot. The same
max_drift additionally caps an accumulated relative drift estimate from the
last wrapper full rebuild. If B is the previous estimate and d is the step
drift, the triangle inequality gives B_next = B + (1+B)*d in exact arithmetic.
The implementation uses extended intermediates and upward rounding of the
stored estimate; it is a conservative numerical policy estimate, not a
certified floating-point error bound. Nonfinite estimates reject refresh.
This bounds the cumulative drift without retaining a third CSR; reversals
can overestimate net drift and conservatively cause an earlier rebuild.
A full rebuild resets the count and accumulated estimate; rollback or layout
changes invalidate both. At an age expiry with exactly zero drift, the
wrapper deliberately rebuilds (rather than spending a refresh on unchanged
data). Changing the policy does not reset history; new thresholds apply
to subsequent refresh decisions.
Configuration or basis changes still use the existing native invalidation.
The policy setter cannot be called inside a trial.

The wrapper allocates a new immutable CSR snapshot, verifies exact pattern and
native sequence identity/configuration/generations, and invokes the existing
serial scalar numeric refresh kernel. This kernel retains the aggregate maps,
recomputes numerical prolongation and smoother data, sparse Galerkin coarse
operators and the dense terminal factorization. It is not incremental
reaggregation, localized contact updating or a new numerical algorithm.
Only non-MPI real-double ordinary FGMRES/MFAMG with a single interpolation
vector, no contact partition/CA, no half storage, and a conventional
multilevel hierarchy with dense terminal qualifies. Grouped, star, sparse
terminal, multivector and otherwise ineligible cases take a full rebuild.
Iteration deterioration takes a full rebuild rather than trying refresh.

After successful transfer, the old snapshot is freed only after both native
and managed sequence identities refer to the new snapshot. If an attempted
numeric refresh errors, the partially updated hierarchy is retired before
either matrix can be destroyed; the solve fails without exporting output.
No OOM/API retry is added. A subsequent call starts from a full rebuild.
After a successful refresh, the ordinary solve and independent certification
of current physical A are still mandatory. MAXITER/BREAKDOWN permits one
full-rebuild wrapper retry from zero, as for stale snapshot reuse.

The existing report's first_action/final_action can now be LIS_FEA_AP_REFRESH.
This means the existing hierarchy was numerically refreshed before the
corresponding solve, not that no native recovery/rebuild happened inside that
solve. Check native sequence diagnostics for recovery. The optional
lis_fea_ap_session_get_mfamg_refresh_info returns the count since the last
wrapper full rebuild/invalidation and wall time in the native refresh helper
for the last preflight-valid solve (including a declined/failed helper call).
This time is separate from the solver report. The additional
lis_fea_ap_session_get_mfamg_refresh_diagnostics getter reports the first
refresh decision of the last preflight-valid solve (even after a later
full-rebuild retry), the current retained accumulated estimate, and the
candidate estimate used by the cumulative gate (infinity if not evaluated).
The LIS_FEA_MFAMG_REFRESH_* decision codes distinguish disabled policy,
non-refresh rebuild triggers, count/zero/step/cumulative drift limits,
solver kind, managed/sequence state, configuration, generation, hierarchy,
pattern, and refresh errors. The wrapper report still records the first
and final solve actions. The retained estimate resets on full rebuild or
invalidation; the last-decision diagnostics remain available until the
next preflight-valid solve. These separate getters leave the report
structure layout unchanged. There is no claim of a speedup without measurements on
representative FEM sequences; multivector/CA refresh remains future work.
