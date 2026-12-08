# Advanced FEA workflows — P1 foundation

This experimental application-side driver is a separate layer above LIS.
It does not change library ABI, default solver options, or dependencies.
It requires the native affine and structural reuse APIs from #295–297.
Until those PRs merge, build on the integrated development branch only.

## Design

Inspired by PETSc's persistent KSP context and explicit preconditioner
reuse, Belos' solver manager/recycling approach, and composable stopping
criteria in Ginkgo, each preset describes operator, Krylov method,
preconditioner and reuse policy separately. This first layer exposes
`--describe`, `--reuse fresh|PROFILE_DEFAULT`, `--size` and
`--maxiter`. The latter bounds each native attempt, not total work,
wall time or memory; sequence policy can retry. No automatic SPD
classification or arbitrary option passthrough is implemented.

| Profile | Discrete workflow | Default reuse |
|---|---|---|
| thermal-transient | Backward Euler, variable dt, K+M/dt | affine CSR + Jacobi numeric refresh |
| dynamic-newmark | Average acceleration (beta=1/4, gamma=1/2), variable dt, K+a0*M+a1*C | affine CSR + Jacobi numeric refresh |
| nonlinear-inexact | Cubic internal force, exact tangent, safeguarded forcing rule and backtracking | Jacobi numeric refresh |
| contact-adaptive | Unilateral penalty between two nonadjacent equations, active edge enters/leaves CSR | bounded structural reuse |
| multi-load-recycle | Four related loads on one fixed operator | FGCRO-DR recycle state |
| nonlinear-structural | Staged spring activation between load steps, cubic material response | Structural snapshot reuse |
| elasticity-grouped | Structured Q1 2D/3D, explicit nodal groups and geometry-derived RBM | Retain unchanged grouped preconditioner |
| elasticity-adaptive | Q1 elasticity with changing diagonal foundation | Native MFAMG adaptive policy |
| elasticity-robust | SPD congruence D*K*D, recover physical displacement | Symmetric Ruiz + CG/Jacobi |
| multi-load-block | Four independent loads, block PCG and scalar comparison | Shared block Krylov recurrence |
| fea-auto-native | Mild/severe row scaling, select Ruiz or bounded fallback | Reserved total iteration budget |

All models are deterministic, small manufactured discrete fixtures.
The time integration examples use known linear/quadratic trajectories and
evaluate discrete equilibrium independently from affine CSR. The Newton
and penalty-contact cases evaluate the nonlinear internal force directly,
reassemble/update its derivative, and verify outer equilibrium and state
error, not merely a manufactured linear RHS. This is not a production
FE assembler, contact implementation, or nonlinear convergence policy.
The forcing rule is a simple safeguarded residual-ratio heuristic, not
a reproduction of the Eisenstat–Walker algorithm.

`--reuse fresh` resets the native sequence before every linear solve,
providing a cold comparison with the same operator and method, except
for the block profile, whose fresh reference uses four independent scalar
PCG solves. All linear initial guesses are zero, so the sequence experiments
do not conflate preconditioner/recycle reuse with previous-solution guesses.
Reported sequence rebuild/attempt counts are LIS diagnostics for the most
recent sequence call (structural retry may involve another call). Grouped
MFAMG reports actual application-side setup counts. The precon_age column
is native snapshot age where the sequence supports it. Recycle_before and
recycle_dim record the recycle dimension before and after the call; action
is the native recycle diagnostic. The iterations column is the final
native solve iteration count, not the sum across all retries, except
the portfolio, which sums reported iterations of its wrapper attempts.
State errors and nonlinear/time equilibrium use norm / max(1, reference norm);
Newmark checks displacement, velocity and acceleration. Wall time includes
the solve and independent linear certificate; time and Newton examples
additionally include matrix update and state/load construction (and line
search for Newton). Do not compare them as equivalent kernel timings.
No speedup is claimed.

## Build and run

```sh
./configure --enable-test --disable-mpi --disable-fortran --disable-f90 --disable-saamg
make -j2
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra -Werror examples/fea_quickstart/fea_advanced.c src/liblis.la -lm -o examples/fea_quickstart/fea_advanced
examples/fea_quickstart/fea_advanced --describe
examples/fea_quickstart/fea_advanced dynamic-newmark --size 128
examples/fea_quickstart/fea_advanced contact-adaptive --reuse fresh
python3 examples/fea_quickstart/test_advanced.py
```

Exit 0 = success, 10 = numerical failure, 2 = invalid input or hard
API failure, 77 = unsupported scalar/index/MPI configuration.
Initial scope: non-MPI, real-double, int32 CSR.

## References and next steps

- PETSc KSP context and separate operator/preconditioner:
  https://petsc.org/release/manualpages/KSP/KSPSetOperators/
- PETSc preconditioner reuse:
  https://petsc.org/release/manualpages/KSP/KSPSetReusePreconditioner/
- PETSc inexact Newton forcing (reference concept):
  https://petsc.org/release/manualpages/SNES/SNESKSPSetUseEW/
- Trilinos Belos: https://trilinos.github.io/belos.html
- Ginkgo stopping criteria: https://ginkgo-project.github.io/ginkgo-generated-documentation/doc/main/namespacegko_1_1stop.html

For elasticity profiles use `--dim 2|3 --side 4..20`, not `--size`.
The shared Q1 fixture uses exact Gauss integration and a homogeneous
Dirichlet face. The RBM helper receives explicit coordinates and constrained
equation mapping. Grouped preconditioner reuse is limited to the identical
operator; no grouped numerical refresh is attempted. For the robust
profile the known SPD model is transformed by positive diagonal congruence;
both the transformed residual and recovered physical equilibrium are checked.
The staged-spring profile changes connectivity at load boundaries, unlike
the unilateral active-set contact profile. Block PCG repeats shared block
iterations/wall time on each RHS row (do not sum them); scalar rescue
iterations are separate. The portfolio switches by row-norm ratio >1e6,
not by assuming SPD. Action 10 = Ruiz, 20 = fallback, 21 = fallback after
numerical Ruiz failure, 30 = block PCG; structural action 0/1/2 is native
rebuild/retain/retry. Reserved iterations are populated for the portfolio
and standalone Ruiz. Only the portfolio interprets maxiter as a total
reservation. The Jacobi-first fallback is intentionally limited to one
iteration to exercise escalation; this is a demonstrator, not tuned defaults.

## Process-isolated memory policy

The twelfth P1 workflow is `fea-memory-budget`, a policy in the existing
Python launcher, not another native C solver. It accepts actual Matrix Market
input and requires an explicit algebraic operator class:

```sh
python3 examples/fea_quickstart/fea_auto.py A.mtx \
  --policy fea-memory-budget --operator general --memory-mib 512 \
  --timeout 120 --max-attempts 4
```

For general systems the order is low-memory BiCGSTAB/Jacobi, FGMRES/Jacobi,
packed FP32 ILUTP, then ordinary ILUTP tiers. For caller-confirmed SPD
systems it starts with CG/Jacobi, CG/SSOR, scalar AMG, optionally elasticity
when a genuine geometry map is supplied. These are heuristic choices, not
monotonic memory bounds. Each attempt is a fresh one-thread child and
shares a cumulative time budget; only numerical failure can escalate.
Allocation/unsupported/crash failures stop rather than trigger another
attempt. Linux RLIMIT_AS caps child virtual address space, not RSS; it is
not an aggregate physical-memory guarantee. Existing launcher defaults
and exit codes are unchanged.

## Repeatable workflow baseline

Run `python3 examples/fea_quickstart/benchmark_advanced.py --out results`
after compiling the driver. This records raw CSV, three process-isolated
repetitions per profile/variant, host/compiler/git metadata, exact commands
and per-process wall time, without performance thresholds. The fixture
sizes are modest; results are correctness/diagnostic baselines, not
large-scale performance evidence. The block call's shared work is repeated
in each RHS row; use the process-level summary rather than summing its rows.

Next: real FE matrix sequences. Compare with PETSc/hypre/Belos on identical
operators, RHS and tolerances in a separate validation layer. No
external solver comparison has yet been performed.

## Review qualification limits

The portfolio escalates after a numerical status from Ruiz or an independent
application-certificate rejection, provided there is a remaining reserved
budget. A test-only fault corrupts a successful Ruiz candidate and verifies
that the fallback is invoked and independently certified. Row-norm ratio
handles zero minimum and all-zero norms explicitly; the regression checks a
zero RHS, not a general singular/zero-row application policy. The original
time examples use exactly representable manufactured trajectories. A separate
refinement test exercises the same integrator with a sinusoidal trajectory,
alternating 0.8/1.2 relative time steps and 8, 16, 32 steps to the same final
time. It requires observed displacement order near 1 for Backward Euler
and 2 for Newmark, in addition to the discrete-equilibrium certificate.

## Explicit contact snapshots

See [CONTACT.md](CONTACT.md) for the five additional opt-in profiles using
real application A/b pairs, symbolic LU, bounded-age numeric reuse and
pivoted fallback. They complement (do not replace) the manufactured
`contact-adaptive` and `contact-kkt` demonstrations.
