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
