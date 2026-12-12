# Integration progress — V4 + PR 314

- Stable V4: `1c6998fa` (standalone qualification: [10/10](https://github.com/3rav/lis/actions/runs/48970369011)). Keep unchanged.
- Upstream develop: `9191db1c`.
- JAD workspace ownership fix: `56155589`, verified [3/3](https://github.com/3rav/lis/actions/runs/48972235780).
- Initial V4 + PR314: `745e7cad`, [5/10](https://github.com/3rav/lis/actions/runs/48972409889); all five failed profiles reported testilupivot.
- Shared arena and logical blocks: `d9a69ff2`, [qualification](https://github.com/3rav/lis/actions/runs/48974461115). At the time of writing, all nine correctness jobs passed; benchmark still running. Sanitizer 154 passed, 1 skipped, 0 failed/errored; explicit OOM sweeps 22 ILUT and 33 ILUTRAS tracked allocations, both passed.
- This follow-up retains the original fill-cap truncation from PR314, adds direct QUAD team-size and duplicate-entry tests, and documents the compatibility change. Fresh qualification is required for this exact revision.

## Next integration groups

- #316 already contains #315 (ancestor verified). Merge the combined SELL stack once.
- #317 and #318 are separate branches from develop; keep both distribution and nonfinite-result safeguards.
- #319 is separate from #320; merge block Krylov and SELL SpMM explicitly.
- #322 contains #321, which contains #320 (ancestor verified). Integrate their cumulative stack once, resolving overlapping OpenCL and RAS export changes with V4.
- #323 and #324 diverge from develop and require separate integration. #324 modifies the tracked allocator and public headers: retest OOM, ABI and ownership.
- Physical GPU, large SuiteSparse runs, MFAMG numeric-refresh benchmark and independent final review remain open.

No upstream PR has been opened or merged. Keep one cumulative upstream submission; integration branches are validation-only.
