# Optional symmetric pair-block Jacobi USERDEF example

This application-linked example uses normalized symmetric 2x2 inverse
arithmetic. It is block Jacobi with disjoint 1x1/2x2 principal blocks,
not LDLT, a contact algorithm, or a built-in solver. No new installed API,
external dependency or default is introduced.

Include `fea_pair_jacobi.h`, register once with `fea_pair_register()`
after `lis_initialize()`, and select:

    -i fgmres -p pairjacobi -scale none

GMRES is supported as well. Use assembled, unscaled, unsplit, sorted,
duplicate-free real-double non-MPI CSR with exact mirrored entries.
Missing diagonal entries are treated as zero. The deterministic greedy
pairing is not a maximum matching algorithm. Zero-zero pairs are attempted
before zero-nonzero pairs. For two nonzero diagonals both rows must be weak
relative to their complete off-diagonal row maxima; the shared edge must
be at least half of both maxima. A candidate block must have a finite
representable inverse and reciprocal infinity-norm condition estimate
of at least sqrt(DBL_EPSILON).

For two nonzero diagonals, compare the local inverse amplification:

    min(abs(a), abs(c)) * norm_inf(inv([[a,b],[b,c]])) <= 1

with a small roundoff allowance. This compares the inverse norms of
the paired block and the scalar diagonal block, not their condition
numbers. Two equally small nonzero diagonals can have condition number
one while their inverses amplify enormously. The comparison scales
individual terms before summation. It is only a local heuristic and does
not imply convergence, improved global conditioning or a stable matching
for every matrix. An unmatched zero diagonal fails setup.

The inverse uses binary64 arithmetic, fma, frexp and scalbn. Unsafe
intermediates are rejected conservatively. Setup has O(n) auxiliary memory
and binary searches for symmetry checks. Apply has O(n) work and no
allocation, commits output only on success, and checks matrix generations.
Rebuild after marking matrix changes. Shared contexts are not concurrently
callable. CG and preconditioned MINRES are not supported because the
inverse can be indefinite.

## Public regression

In a configured real-double non-MPI LIS tree:

    ./libtool --tag=CC --mode=link cc -std=c99 -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_pair_jacobi.c src/liblis.la -lm -o /tmp/test_pair_jacobi
    /tmp/test_pair_jacobi

The 4096-equation public coupled-pair model has zero diagonals.
A local FP64 run gave scalar Jacobi BREAKDOWN and pair Jacobi SUCCESS
in 5 FGMRES iterations with independent relative residual 6.00e-13.
Tests also exercise positive pairing of two nonzero weak diagonals,
rejection of a non-mutually-weak candidate, preference for zero-zero
pairs, extreme scales, singular and near-singular local blocks,
nonfinite values, invalid options, alias-safe application, stale matrix
generations and independent residual checks. No exact iteration count
is promised across platforms.

Standalone pair Jacobi has not demonstrated general contact convergence.
The test is a reproducible algebraic example, not a physical contact
benchmark or a performance claim. See [BLOCK_ILDL.md](BLOCK_ILDL.md)
for bounded incomplete factorization and local pivot arithmetic.
