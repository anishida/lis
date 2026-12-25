# Contact snapshot profiles

These application-side examples solve **explicit caller-supplied linearized
contact systems**. They neither assemble a contact tangent nor certify a
complete nonlinear contact analysis. Keep the existing penalty and KKT
examples for contact-law/active-set demonstrations. The new driver exposes
six additional profiles rather than replacing those examples.

| Profile | Configuration / policy |
|---|---|
| `contact-symbolic` | Fresh complete-fill symbolic LU, ND ordering, FGMRES |
| `contact-symbolic-reuse` | Same CSR identity on identical pattern; frozen-pattern numeric refresh after coefficient change |
| `contact-symbolic-adaptive` | Bounded stale numerical factors (age 2), native adaptive ILUTP refresh/retry |
| `contact-robust` | Symbolic LU on eligible pattern; fresh complete-fill dynamic pivoting after numerical rejection, or directly on ineligible pattern |
| `contact-low-memory` | Limited-fill ILUTP (drop .005, rate 8, RCM, row scaling), no guarantee of convergence or hard memory bound |
| `contact-bounded-low-memory` | Experimental bounded ILUTP + lazy GMRES, symmetric graph ordering and diagonal congruence, physical residual gate |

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
The legacy limited-fill profile does not use this full-factor cap. The
new bounded profile interprets it as a cap on L+U+D slots (see below).
Use an external process
address-space/time cap when needed. No automatic class inference or SPD
assumptions. All native options are deliberately fixed, except the explicit
fill limit, requested per-stage iteration limit and bounded setup team size.

## Build and input

Real-double int32, non-MPI, little-endian only. The optional offline converter
requires NumPy/SciPy and accepts Matrix Market A and explicit column b.
It sums duplicates, removes explicit zero entries and sorts CSR. The binary
format is two little-endian int32 (n, nnz), n+1 int32 row pointers, nnz int32
zero-based columns, nnz float64 coefficients; RHS is exactly n float64 values.
The C driver checks sizes, ordering, finiteness and trailing bytes.

```sh
python3 examples/fea_quickstart/prepare_contact.py A.mtx b.mtx snap01
./libtool --tag=CC --mode=link cc -fopenmp -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/fea_contact.c src/liblis.la -lm -o examples/fea_quickstart/fea_contact
examples/fea_quickstart/fea_contact contact-symbolic-reuse snap01.csr snap01.rhs snap02.csr snap02.rhs
python3 examples/fea_quickstart/test_contact.py
```

CSV contains input change classification, selected final stage (0 symbolic,
1 pivoted, 2 limited, 3 bounded), final API/numerical status, sum of final reported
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

## Experimental bounded low-memory profile

Build LIS from the experimental branch with CPU OpenMP enabled and compile
the driver with `-fopenmp` as shown above. The other five profiles are
unchanged; the bounded profile returns 77 on unsupported builds (Linux
GNU-compatible or native Win64 MinGW-w64/GCC-compatible, real FP64,
int32, non-MPI, non-OpenCL only). On Windows, use an OpenMP-enabled
native MinGW-w64 build (CI uses MSYS2 UCRT64); link the application and
LIS with the same CRT. The queue uses Windows condition variables.
MSVC and 32-bit Windows are not enabled.

```sh
examples/fea_quickstart/fea_contact contact-bounded-low-memory \
  snap01.csr snap01.rhs snap02.csr snap02.rhs
# Optional controls:
examples/fea_quickstart/fea_contact contact-bounded-low-memory \
  --fill-limit 11000000 --setup-threads 4 --maxiter 300 snap01.csr snap01.rhs
```

No manually exported experimental environment variables are needed. This is
a **standalone application-side FEA profile**, not a new
`lis_fea_select_profile` decision. The CLI uses the experimental per-solver
options in `lis_solver_set_option` (including `-ilutp_budget`,
`-ilutp_threads`, split-drop options and `-krylov_lazy`) and no longer
changes process-wide environment variables. See
[experimental memory options](../../doc/ilutp-low-memory-experimental.md).
The CLI still owns its OpenMP settings; this is not a promise of general
concurrent use of the LIS library.

The profile validates sorted, unique CSR with symmetric sparsity, nonzero
diagonal entries and at most 262144 equations. It selects a graph ordering
using native ND/MD with a separate symbolic ordering bound of 6 times input
nnz; this may reject an unsupported or too-expensive ordering. It builds
the symmetrically permuted, diagonally scaled operator using inverse square
roots of absolute diagonal values (no SPD assumption). With fixed bounded
ILUTP factors it uses ordinary lazy GMRES (restart 80), one solver thread
and four setup workers by default (2–8 via `--setup-threads`).

The hard numerical factor slot limit is
`min(3*nnz, --fill-limit)`, counting L+U+D. It is not a process memory
limit: original A is retained for certification, the transformed CSR,
ordering and worker scratch, arena slack and Krylov work are additional.
The profile does not implement the earlier prototype's disk release/reload
lifecycle and is not a claim of the same RSS or elapsed time.

A finite, input-name-independent schedule tries these lower/upper thresholds
in order: (.001,.003), (.0006,.0006), (.001,.001),
(.000697137,.000697137), with lower storage threshold zero. These
experimental thresholds were selected from earlier contact research and
are not a universal optimal policy. The first attempt has at most
min(80, requested maxiter) iterations; later attempts have the requested
maxiter (default 300) **per attempt**, not a total-work limit. Numerical
rejection may trigger the next candidate. An explicit retained-slot rejection (`LIS_ERR_ILUTP_BUDGET`) from the
second candidate can trigger the tighter third candidate; all other budget
rejections, actual allocation failures (`LIS_OUT_OF_MEMORY`) and
invalid/unsupported inputs stop. The budget is never raised, all trial
factors are destroyed before another trial, and there is no silent
complete-fill fallback. Only native success **and** an independently
computed original-system relative residual <= 1e-8 (absolute for zero
RHS) certify a snapshot. Failure stops the sequence.

The CLI also queries the linked library's private capability before using
the bounded profile, even if the example was compiled with OpenMP. It
returns 77 with a diagnostic if the linked build lacks support. A factor
requiring dynamic column swaps is outside this fixed-order profile and
returns `LIS_ERR_NOT_IMPLEMENTED`; it is never accepted as a bounded
candidate. An observed retained-slot invariant violation is a terminal
`LIS_BREAKDOWN` with a diagnostic, not a reason to retry.

The CLI owns the process: it sets one caller OpenMP thread and disables
dynamic teams for this profile, with separate setup workers. If the
OpenMP thread limit is too low, it exits 77 with a diagnostic. The
in-tree adapter calls private native ordering helper declarations in
`lis_precon.h` rather than compiling the library implementation again;
this is not solely a public-API example.

The bounded profile appends `factor_slots`, `slot_budget`, `drop_l` and
`drop_u` to its CSV. The legacy schema is unchanged. For stage 3,
`iterations` is the sum of reported iterations across attempts,
`attempts` counts attempted setups and `rebuilds` counts completed
factor builds; there is no sequence factor reuse. The reported slots and
thresholds refer to the final attempt, not a sum; `solve_s` includes
ordering, scaling, failed attempts and original-system certification.
An unavailable residual is emitted as `inf` on an uncertified row.
Use `fea_contact --status-codes` to obtain the named native status codes.

Local qualification against the same 15 private Contact snapshots
certified 15/15 with all retained factor counts within the 3*nnz cap.
This is a regression on previously studied systems, not out-of-sample
statistical evidence. The generated public regressions also exercise
2/4 setup threads and residual parity, numerical retry and explicit budget
retry on a two-equation weak-coupling example, impossible-budget rejection,
unsupported sparsity and snapshot sequence changes. Full upstream CI remains required.

On the private CalculiX contact dataset (60,265 equations, 15 snapshots,
12 unique matrices), the earlier single-snapshot complete-fill symbolic
LU + ND qualification certified 15/15 in one iteration, worst residual
1.54e-11, whereas limited-fill ILUTP certified 4/15 at the tested budget.
This supports a symbolic option, **not** a universal contact default.
The data are not included in this repository. Large fill and numerical
pivot sensitivity remain application-specific. Full pivoting is a distinct
fallback; do not conflate it with symbolic LU without dynamic pivoting.
