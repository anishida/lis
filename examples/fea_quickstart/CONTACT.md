# Contact snapshot profiles

These application-side examples solve **explicit caller-supplied linearized
contact systems**. They neither assemble a contact tangent nor certify a
complete nonlinear contact analysis. Keep the existing penalty and KKT
examples for contact-law/active-set demonstrations. The new driver exposes
five additional profiles rather than replacing those examples.

| Profile | Configuration / policy |
|---|---|
| `contact-symbolic` | Fresh complete-fill symbolic LU, ND ordering, FGMRES |
| `contact-symbolic-reuse` | Same CSR identity on identical pattern; frozen-pattern numeric refresh after coefficient change |
| `contact-symbolic-adaptive` | Bounded stale numerical factors (age 2), native adaptive ILUTP refresh/retry |
| `contact-robust` | Symbolic LU on eligible pattern; fresh complete-fill dynamic pivoting after numerical rejection, or directly on ineligible pattern |
| `contact-low-memory` | Limited-fill ILUTP (drop .005, rate 8, RCM, row scaling), no guarantee of convergence or hard memory bound |

All profiles explicitly set one native solver thread. Symbolic requires
sorted, unique CSR, diagonal positions and symmetric sparsity (not numeric
symmetry, not SPD). A changed pattern or dimension destroys the prior solver
before replacing the matrix. Equal coefficients preserve generation; changed
coefficients mark values changed before copying. Reuse applies to adjacent
snapshots only, not a global cache. Independent original-system residual
must be <= 1e-8 (absolute residual for zero RHS); no output is accepted on
failure. The robust policy escalates only after a numerical stop or rejected
certificate, not invalid input, allocation failure or unsupported API.
Its two stages receive split iteration requests, not a strict total-work
bound: native sequence retries can add work. No memory or time guarantee
is implied by `--fill-limit` (default 60,000,000 complete-fill entries).
Limited fill does not use this full-factor cap. Use an external process
address-space/time cap when needed. No automatic class inference or SPD
assumptions. All native options are deliberately fixed, except the explicit
fill limit and requested per-stage iteration limit.

## Build and input

Real-double int32, non-MPI, little-endian only. The optional offline converter
requires NumPy/SciPy and accepts Matrix Market A and explicit column b.
It sums duplicates, removes explicit zero entries and sorts CSR. The binary
format is two little-endian int32 (n, nnz), n+1 int32 row pointers, nnz int32
zero-based columns, nnz float64 coefficients; RHS is exactly n float64 values.
The C driver checks sizes, ordering, finiteness and trailing bytes.

```sh
python3 examples/fea_quickstart/prepare_contact.py A.mtx b.mtx snap01
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/fea_contact.c src/liblis.la -lm -o examples/fea_quickstart/fea_contact
examples/fea_quickstart/fea_contact contact-symbolic-reuse snap01.csr snap01.rhs snap02.csr snap02.rhs
python3 examples/fea_quickstart/test_contact.py
```

CSV contains input change classification, selected final stage (0 symbolic,
1 pivoted, 2 limited), final API/numerical status, sum of final reported
iterations, native sequence attempt and rebuild diagnostics, factor age,
independent residual and solve time. Native sequence diagnostics do not
count every internal setup; rebuild count can be zero on an initial factor
build. `session_id` counts application matrix/session replacements (not
internal rebuilds). `matrix_value_generation` and `factor_value_generation`
report the matrix and native cached preconditioner snapshot generations;
`symbolic_valid` indicates a live symbolic factor. These read-only native
internals are example diagnostics, not a stable public ABI or proof that
an eager refresh performed no internal rebuild. On adaptive reuse, stale
generations and ages 1,2 followed by a current generation and age 0 prove
the bounded retention contract. When no live symbolic factor is available,
`symbolic_valid=0`; factor generation is not an acceptance criterion. Native
library messages are routed to stderr so stdout is strictly CSV. With
`--maxiter 1`, eligible symbolic inputs do not receive a pivot fallback
stage (the entire budget is assigned to symbolic LU); ineligible patterns
can still go directly to pivoting. `solve_s` excludes file reads, validation and solver configuration;
it includes independent residual evaluation. Exit 0 all supplied systems
certified; 10 numerical rejection (stop at first failure); 2 hard error;
77 unsupported build. No displacement output or restart state is written.

On the private CalculiX contact dataset (60,265 equations, 15 snapshots,
12 unique matrices), the earlier single-snapshot complete-fill symbolic
LU + ND qualification certified 15/15 in one iteration, worst residual
1.54e-11, whereas limited-fill ILUTP certified 4/15 at the tested budget.
This supports a symbolic option, **not** a universal contact default.
The data are not included in this repository. Large fill and numerical
pivot sensitivity remain application-specific. Full pivoting is a distinct
fallback; do not conflate it with symbolic LU without dynamic pivoting.
