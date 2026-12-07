# Direct split-triangular CSR import (experimental)

The existing immutable split-triangular topology is a reusable mapping from strict-lower column storage (0- or 1-based, with native or signed-64-bit index input) to sorted full CSR. The new real64 functions in `lis_matrix_split_view.h` use that mapping directly, without USER row callbacks or generic CSR materialization.

```c
LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology = NULL;
LIS_MATRIX A = NULL;
/* Check every return code in production. */
lis_matrix_create_split_triangular_topology_i64(n, nz, ptr, index, 1, &topology);
lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD, topology,
    diagonal, lower, upper, &A);
/* After a fixed-pattern numerical update, between solver calls: */
lis_matrix_split_triangular_csr_set_values_real64(topology,
    diagonal_next, lower_next, upper_next, A);
/* Retire solver state before destroying A. */
lis_matrix_destroy(A);
lis_matrix_split_triangular_topology_destroy(topology);
```

The CSR matrix owns its independent native arrays. The caller retains topology for subsequent refresh, not for matrix lifetime. Numerical arrays must not overlap CSR storage and must remain stable during each call. A NULL upper array mirrors lower values, without conjugation. Update verifies the exact CSR structure and finite real64 inputs before any writes; it does not allocate, change CSR addresses or advance structure generation. The value generation is advanced exactly once. Large fills use OpenMP when available. Derived split/diagonal caches, scaling and external CSR storage are rejected; callers must manage solver lifetime and incompatible cached factors. This initial API is non-MPI only. No distributed or Fortran wrapper is added.

The existing shared USER view is still preferable for zero-copy matrix-vector operations. The direct CSR path is for native CSR preconditioners and solver sequences. It trades a native value copy and independent CSR structure for bypassing generic row callbacks. There is no measured speedup claim yet; the exact pattern and finite-input checks remain O(n+nnz).

Regression: existing `testsplitviewreal64` covers direct import, one-based i64 structure, general/symmetric values, diagonal-only cases, pointer and generation stability, validation failures and ownership.

Refresh rejects exhausted value generations and overlapping source/CSR storage before reading values or mutating the matrix. The regression also exercises 98,305 entries, beyond the production parallel fill threshold.
