# Optional FP32 ILUTP storage

Select `-p ilut -ilutp 2` to build an ordinary column-pivoted ILUTP
factorization in double precision, then store the strictly triangular
L and U coefficients in IEEE binary32. The inverse diagonal, original
index pattern, scaling and permutations remain unchanged. Forward and
transpose triangular substitutions accumulate in double precision.

Example:

```text
-i fgmres -p ilut -ilutp 2 -ilutp_threshold 0.5 -ilut_drop 0.02 -ilut_rate 1.1 -scale none -omp_num_threads 1 -tol 1e-10
```

The existing modes `-ilutp 0` (disabled) and `-ilutp 1` (normal
FP64 factors) are unchanged. Mode changes participate in the existing
sequence-preconditioner configuration comparison.

After successful conversion, the original numerical L/U rows are
freed, not retained as a fallback. The factor coefficient payload is
4 bytes rather than 8 bytes per stored strictly triangular entry,
apart from a sentinel for an empty factor. Index arrays, row tables,
inverse diagonal and work vectors are additional storage. Setup
temporarily needs both representations; peak memory is not halved.
No speedup or convergence equivalence is guaranteed for ill-conditioned
systems. Out-of-range, nonfinite or nonzero-to-zero conversions fail
with a solver error; use mode 1 if FP32 storage is unsuitable.

The initial implementation supports non-MPI, real-double CSR and
one active OpenMP thread, ordinary incomplete and full-fill ILUTP,
including RCM and row/column scaling. Symbolic full-LU refactorization,
RAS, additive Schwarz, hybrid and MFAMG composite modes are not
supported in FP32 mode. Extended-precision vector applications are
rejected. The preconditioner structure grows by two pointers; rebuild
LIS and dependent applications together.

The native regression checks the actual released FP64 rows, both
triangular action directions, the sequence cache mode switch and
physical residual on an incomplete factor.
