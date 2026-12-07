# Persistent affine CSR combinations (experimental)

A native assembled CSR for a fixed union of sparse patterns can represent A = sum(alpha[k] * A[k]), for example stiffness, mass and damping, without rebuilding the structure when coefficients change. This is complementary to the existing matrix-free two-operand operator. It supports one to eight terms with distinct sparsity patterns and the same physical equation order.

```c
LIS_MATRIX terms[3] = {K, M, C};
LIS_SCALAR alpha[3] = {1, a0, a1};
LIS_CSR_AFFINE plan = NULL;
LIS_MATRIX A = NULL;
/* Check every return code. */
lis_csr_affine_create(3, terms, alpha, entry_limit, &plan, &A);
/* After a parameter change or numerical update of operands: */
alpha[1] = next_a0; alpha[2] = next_a1;
lis_csr_affine_update(plan, alpha);
/* Use A with native CSR solvers. Reset/destroy dependent solver state first. */
lis_csr_affine_destroy(plan);
```

The plan owns A, the input-entry-to-union-entry maps and one numerical scratch buffer; A is borrowed and must not be destroyed separately. The operand matrix objects and their arrays are borrowed and must remain alive until plan destruction; coefficients are read only for the duration of a call. Operand values may change, but a structural-generation change or incompatible pattern requires a new plan. The caller must preserve equation numbering and publish operand changes normally. Do not modify the output pattern, replace its storage or use concurrent calls. Use unscaled, unsplit matrices; if a solver creates derived split/diagonal storage, retire it or rebuild the plan before an update.

Creation uses a bounded sorted k-way union, with zero coefficients retaining their structural entries. Each update verifies the source patterns and target and accumulates into preallocated scratch. Nonfinite input or intermediate overflow, pattern mismatch and generation exhaustion fail before publishing new values. The output structure and array addresses remain unchanged; successful updates advance only its value generation. The limit caps union entries, not total memory: maps cost one LIS_INT per source entry, scratch one LIS_SCALAR per union entry. The initial implementation is real-double, int32, non-MPI, sorted assembled CSR, no Fortran bindings. Large per-term accumulation is OpenMP parallel; no measured performance claim yet.

The regression in testmatrixgeneration checks three terms, two different patterns, exact union cap, coefficient changes including all-zero, operand numeric changes, comparison against independent matvecs, stable allocations and generations, and atomic rejection of bad inputs.
