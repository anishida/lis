# Read-only singularity diagnostics (v1)

The API in lis_matrix_graph.h provides inexpensive algebraic
preflight diagnostics before solving a finite element system.
It does not modify the matrix, set solver options, bind nullspace
vectors, or attempt to repair singularity.

```c
LIS_MATRIX_SINGULARITY_REPORT_V1 report;
/* Allocate n entries for each array, with disjoint storage. */
LIS_INT rc = lis_matrix_diagnose_singularity_v1(
    A, 0.0, 1e-12, 1e-7, 1e-10,
    labels, flags, components, &report);
```

All arrays are application-owned. labels and flags have n entries;
components has capacity n, and only its first component_count
entries are written. Outputs are published only on success.
The v1 result layouts are fixed. Empty matrices need only report.

## DOF diagnostics

The flag bits are independent and may be combined:

- ZERO_ROW / ZERO_COLUMN: algebraically zero row or column.
- MISSING_DIAG: no stored diagonal entry.
- ZERO_DIAG: missing or algebraically zero diagonal.
- SMALL_ROW: nonzero row 1-norm divided by the matrix infinity
  norm is at most small_tol.
- SMALL_DIAG: nonzero absolute diagonal divided by its row
  1-norm is at most small_tol.

Duplicate CSR columns are summed before magnitudes or tests.
A missing or zero diagonal alone does not imply singularity.
For example, invertible saddle-point matrices can have zero diagonals.
An algebraically zero row or column of a nonempty square operator
does imply singularity, subject to floating-point arithmetic.

## Component indicators

The weak graph contains an edge for every combined off-diagonal
entry of magnitude greater than graph_drop (absolute tolerance).
For each component C, compute the scaled defect of its constant
indicator vector:

    ||A 1_C||_2 / (sqrt(|C|) ||A||_inf).

The full operator contributes, including graph-dropped couplings
and rows outside C. The zero operator has zero indicator defects.
An indicator is classified EXACT if defect <= exact_tol, NEAR
if exact_tol < defect <= near_tol, and OTHER otherwise. EXACT is
a tolerance-based label, not a proof of an exact mathematical kernel.
Counts of indicators, zero rows and zero columns must not be added
to infer nullity. The norm is an algebraic row-sum infinity norm.
All tolerances must be finite and nonnegative; near_tol >= exact_tol
and small_tol < 1.

This test detects only constant component indicators, not all
rigid translations, rotations, mechanisms, redundant constraints
or ill-conditioned modes. For elasticity, supply physical candidate
vectors to the existing component nullspace classifier. A clean
report is not a rank or conditioning certificate.

## Scope and cost

Non-MPI, real-double, assembled unscaled unsplit CSR only.
The matrix must remain fixed during the query. Duplicate aggregation
uses row markers, connectivity uses union-find, and all component
defects are accumulated in a second pass. O(n + nnz) work apart
from inverse-Ackermann union-find factors, O(n) scratch storage.
Nonfinite coefficients or overflow of accumulated sums cause
LIS_BREAKDOWN. Invalid inputs and OOM use the standard LIS codes.
No existing ABI layout, solver dispatch or dependency is changed.

The native graph regression checks the new API against independent
physical matvecs, including duplicate cancellation, graph-dropped
couplings, nonzero tiny diagonals, nonsymmetric zero rows/columns,
a numeric update to the zero operator, nonfinite input and
allocation failure cleanup.

## Fortran interface

The `lis_matrix_diagnose_singularity_v1` Fortran binding uses
homogeneous arrays rather than C structures. Pass explicit capacity
at least n, then labels, flags, component_size, component_defect,
component_class, counts(10), operator_scale and ierr after the four
tolerances. Counts follow the C report integer fields in declaration
order. Labels remain zero-based; add one for Fortran array indexing.
Only the first counts(2) component entries are written. Use the
LIS_SINGULAR_* constants in lisf.h. Outputs are disjoint and committed
only on success. See the .3f manual for the complete signature.

Both INT32 and INT64 index builds are supported. The adapter uses the
LIS allocator for its temporary component records. Output array capacity
must be provided by the caller; the legacy Fortran interface cannot
infer actual array extents. All four scalar tolerances are required.
