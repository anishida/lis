# Bounded symmetric incomplete LDLT and local pivot kernels

These application-linked experimental examples use small symmetric 1x1/2x2
pivots without a global direct solver, multifrontal assembly, supernodes,
global dynamic pivoting, external dependencies or installed API changes.
They require real-double non-MPI, assembled, unscaled, unsplit, sorted
symmetric CSR with exact mirrored entries. They are not contact laws
or qualified contact profiles. CG and preconditioned MINRES are excluded
because the preconditioner can be indefinite.

## Threshold block ILDL

Include `fea_block_ildl.h`, register once with `fea_ildl_register()`, and use

    -i fgmres -p blockildl -scale none

GMRES is supported. Static disjoint 1x1/2x2 blocks are selected by the
pair-Jacobi heuristic. An optional caller permutation or reverse order
is supported. A left-looking sparse elimination performs Schur updates
from retained columns, threshold dropping and a per-column cap on
off-diagonal retained blocks, followed by L, block D inverse and L-transpose
substitutions. This is not dynamic sparse Bunch-Kaufman elimination.

The implementation separates grouping, column scatter, Schur update,
pivot/selection and factor storage into independent functions. Column and
incidence indices are needed only during setup and are freed afterwards.
On a typical int32/binary64 ABI the retained entry occupies 16 bytes
rather than the 24 bytes needed when both incidence indices are retained.
Blocks touching pairs store up to three additional doubles in a packed
array. This is a retained entry-size comparison, not a total RSS claim.

Explicit options include per-column and total retained block limits,
block-update count, relative pivot floor, growth bound, drop and ordering.
The registered example uses cap 64, total 4,000,000 blocks, 600,000,000
block updates, drop 1e-4, relative pivot floor 1e-3 and growth limit 1e10.
Signed pivot shifts affect only the preconditioner. The growth estimate
is local, not a global stability or conditioning certificate. The block
and update budgets are **not a wall-clock, flop or total process RSS
limit**; temporary workspace, allocator overhead and reallocation peaks
also consume memory. Actual malloc/realloc failure returns
LIS_OUT_OF_MEMORY; invalid inputs/options return LIS_ERR_ILL_ARG;
a numerical or resource refusal to construct an admissible bounded
factor returns LIS_BREAKDOWN. This does not distinguish numerical from
budget breakdown via the standard LIS status code.

Explicit counters record dropped candidates and candidates truncated by
the column cap. These counts describe the actual elimination; different
dropping decisions can change subsequent candidate graphs.

`fea_ildl_refactor` requires the same matrix object and unchanged
structure generation. It preserves grouping, permutation and retained
factor graph, recomputes numerical factors, and only publishes a
successful candidate. Ordering and dropping options are ignored for
fixed-graph refactor; pivot and resource guards apply. On failure the
previous context is preserved, but remains stale against a changed
values generation. `fea_ildl_rebuild` chooses a new factor graph.
These functions do not automatically refresh USERDEF state.
Shared contexts are not concurrently callable.

## Local pivot kernel

`fea_local_bk.h` provides a reference dense principal-patch kernel
of at most 128 equations. It selects dynamic 1x1/2x2 Bunch-Kaufman
pivots on the trailing local Schur matrix, with symmetric swaps,
packed lower factor arithmetic, growth and multiplier checks.
It rejects singular local blocks and does not change A.
The allocation-free solve commits only successful output.
It is exercised as a standalone numerical kernel by the regression,
not installed or registered as a separate Schwarz preconditioner.

## Reproducible incomplete-factor regression

In a configured real-double non-MPI LIS tree:

    ./libtool --tag=CC --mode=link cc -std=c99 -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_block_ildl.c src/liblis.la -lm -o /tmp/test_block_ildl
    /tmp/test_block_ildl

The public test uses 2048 equations on a 32x32 grid of coupled indefinite
pairs. It checks an actual reduction in retained factor blocks, a positive
threshold-drop count, a positive cap-truncation count, and a nonzero
residual from a single application of the tightly bounded factor.
Local one-thread FP64 measurements:

| Column cap | Drop | Retained blocks | FGMRES iterations | Independent residual |
|---:|---:|---:|---:|---:|
| 64 | 0 | 31775 | 1 | 5.52e-16 |
| 64 | 1e-4 | 16687 | 3 | 4.64e-11 |
| 8 | 1e-4 | 7832 | 7 | 2.16e-11 |

The cap-8 run removed 2308 candidates specifically due to the column cap.
It retains 24.6% of the blocks in the no-drop reference and is explicitly
not an exact factorization. Pair Jacobi required 71 iterations on this
model. Counts are not cross-platform performance guarantees or a
comparison against all established preconditioners.

Tests include local dynamic 1x1/2x2 pivots, deterministic indefinite
dense cases, finite values, singularity, pivot growth, ordering,
transactional rebuild/refactor, frozen graph, actual budget refusals
derived from measured factor counts, aliasing and stale generations.
The public test is the reproducible acceptance test.

## Contact limitations

A private pilot on 15 symmetric CalculiX matrices with 60,265 equations
each, five external symmetric Ruiz scaling sweeps, FGMRES restart 80,
200 iterations and independent physical residual tolerance 1e-8
compared the revised ILDL and limited-fill ILUTP. Both obtained 4/15
successful solver statuses with certified physical residual (the four
repeated-matrix snapshots). One additional ILUTP result met the physical
tolerance but ended in MAXITER and was not counted as success. Peak
process RSS was about 214 MiB for ILDL and 368 MiB for that ILUTP
configuration. These are pilot runs with partially concurrent execution,
different factor budgets and the separate FGMRES diagnostic fix
in the test library; the example regression above was also run
against the unmodified solver core. The pilot does not establish a
controlled performance or equal-memory advantage. Private matrices
are not distributed. ILDL did not solve snapshot 3 and no contact
robustness improvement is claimed. Full symbolic ILUTP remains the
successful stronger historical reference on all 15 snapshots.

Do not replace established ILUTP or direct fallback by default.
