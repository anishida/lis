# Smoothed-aggregation MFAMG (opt-in)

```text
-i cg -p mfamg -mfamg_block_size 3 -mfamg_smoothed_aggregation 2
```

`-mfamg_smoothed_aggregation` is `0` (default, the existing hierarchy) or the
degree, 1 to 4, of a fourth-kind Chebyshev smoother. It replaces the MFAMG
hierarchy with smoothed aggregation:

- `mfamg_block_size` gives the unknowns of one mesh node, 3 for solids. If it
  does not divide the matrix size, single unknowns are used.
- `lis_solver_set_mfamg_node_map(solver, n, node)` names the mesh node of every
  equation. Use it when constraints removed unknowns from some nodes or when
  the equations of a node are not consecutive; without it such a system is
  still solved, but blocks cut across nodes or fall back to single unknowns.
  Missing unknowns are padded inside the preconditioner only.
- `lis_solver_prepare_amg_rigid_body_basis` builds the six rigid body modes
  from coordinates and sets the node map from the same arguments.
- The near-nullspace (or AMG basis) vectors are the interpolation basis. For
  elasticity pass the six rigid body modes; three translations also work but
  converge more slowly.
- Nodes are aggregated over strong couplings, the piecewise basis is smoothed
  with one block-Jacobi step, and coarse operators are Galerkin products. A
  row without neighbours is left to the smoother.
- The smoother has equal pre- and post-smoothing, so the cycle is symmetric
  and may be used with CG.
- The last level (at most 600 unknowns, 2000 if coarsening stops early) is
  solved with an explicit inverse.

Limits: serial real FP64 CSR matrices with 32-bit indices, no contact
partition, explicit groups or half storage. The matrix has to act as positive
definite; an indefinite one is refused at setup. `vcycle_smooth_steps`,
`fine_agg_factor` and `deep_sibling_merge` have no effect.

`lis_fea_select_profile` returns these options for a solid without contact or
with frictionless contact when `LIS_FEA_PROFILE_AUTO_V3` is requested.
`LIS_FEA_PROFILE_AUTO_V4` also accepts 7 to 16 modes, measures the residual
relative to b (`-conv_cond nrm2_b`) and, without contact, refreshes the
hierarchy locally (`-mfamg_sa_refresh 2`).

No further option is needed. On the CPU the cycle runs in binary32 where that
is safe. With an OpenCL build, the environment variable `LIS_OPENCL=1` alone
moves CG or FGMRES with this preconditioner to the device, with the binary32
cycle, and keeps the hierarchy there during `lis_solve_sequence`. A small
device can be slower than the CPU: compare both once.

## Stiff contact springs

Penalty contact adds stiff springs between nodes. The block diagonal alone
smooths the motion along the contact slowly, and the iteration count grew with
the penalty. The nodes joined by such springs are now found from the matrix and
smoothed together, with a sparse block factorization of their submatrix, on the
finest level only. No labels or options are needed, and a matrix without such
springs is treated as before. The zone is found and factored again for new
values. If it cannot be kept below a quarter of the nodes, or its factor would
exceed the matrix, the block diagonal is used alone.

Two hex8 blocks, n=105840, 520 frictionless node-to-four-node springs on an
inclined normal, 2 threads, relative residual 1e-8, setup included. The
stiffness is relative to the diagonal of the material.

| spring stiffness | CA-MFAMG profile | smoothed, before | smoothed, now |
|---|---|---|---|
| 1 | 150 it, 4.4 s | 22 it, 1.2 s | 22 it, 1.0 s |
| 100 | 350 it, 10.6 s | 64 it, 3.3 s | 37 it, 1.8 s |
| 10000 | not converged in 3000 | 350 it, 20.3 s | 42 it, 2.6 s |

The device does not have this smoother: such a system is solved on the CPU.
Real contact models have not been measured.

## Thin walls

Nodes through a thin wall are coupled to each other far more than to the rest,
and the block diagonal alone smooths their common motion slowly. Nodes that
share a coupling above half of their diagonal entries are now joined, strongest
first and at most 8, and smoothed as one block with an explicit inverse, on the
finest level only. No labels or options are needed. A matrix without such
couplings, and one with a block size of 1, is treated as before. Nodes joined by
stiff contact springs stay in their own zone.

CG, degree 2, six rigid body modes, node map, `-projected_maxiter 0`, 2 threads,
relative residual 1e-8, median of three runs, setup included:

| model | before | now |
|---|---|---|
| pipe, quadratic bricks, radius/thickness 33, n=68040 | 390 it, 15.3 s | 146 it, 6.1 s |
| plate, two hex8 through the thickness, 5:1 elements, n=44326 | 138 it, 1.5 s (1) | 113 it, 1.6 s (1) |
| two quadratic brick blocks, penalty contact, n=33684, four cases | 44-66 it, 1.1-1.5 s | 32-57 it, 0.9-1.4 s |
| hex8 block, n=151959 (no groups) | 32 it, 2.0 s | 32 it, 2.1 s |

(1) Stopped at 1.2e-8 and 1.1e-8 by the check of the true residual.

The iteration still needs more steps than for a solid. The device smooths the
same groups; there they are stored as a sparse block matrix.

## Walls of one linear element

The two nodes through a wall of one linear element have the same neighbours.
Treated as one node with six unknowns they are also coarsened together.
`lis_matrix_find_node_groups` (`lis_matrix_graph.h`) joins such nodes. It is not
called by default.

```c
/* node[i]: mesh node of equation i; group: A->n entries */
LIS_INT size, err;
char option[40];

err = lis_matrix_find_node_groups(A, 3, node, 12, group, &size);
if (!err) err = lis_solver_set_mfamg_node_map(solver, A->n, group);
if (!err) {
    sprintf(option, "-mfamg_block_size %d", (int)size);
    err = lis_solver_set_option(option, solver);
}
```

`node` is the map described above. After static condensation,
`lis_sc_lis_labels` takes the labels to the remaining equations. `NULL` stands for
three consecutive unknowns per node and is right only if no unknown was removed;
the call fails if the matrix size is not a multiple of three, but cannot detect
every other case.

Nodes are joined only if at most 10 % of padding results. Otherwise, as for
solids, quadratic elements and models with few such walls, the given nodes are
returned with their own size. Nodes that touch a contact spring on one side are not
joined. Eliminate unknowns inside elements first. The groups depend on the pattern
only and remain valid for new values. For the same reason they do not guarantee
fewer iterations.

The size argument is an upper limit. The size chosen is always that of a complete
set of nodes with the same neighbours: with a limit of 6, the four nodes in a section
of a row of single elements stay apart. Joining them in pairs did not help in tests,
joining all four did.

A block of 1 and no labels finds the nodes themselves. If `size` is then smaller
than the number of unknowns per node, the pattern did not show them, as with
springs along one axis: do not use the result.

CG, degree 2, six rigid body modes, 2 threads, relative residual 1e-6, median of
seven runs. The setup is included; it took 0.07 to 0.14 s for both sizes. Finding the
groups took 0.01 s.

| model | size 3 | size 6 |
|---|---|---|
| curved shell, one hex8 through the thickness, n=32940 | 107 it, 0.53 s | 43 it, 0.31 s |
| buckling shell, hex8, n=60544, elastic | 58 it, 0.70 s | 32 it, 0.44 s |
| the same, hardest of five steps with plasticity | 732 it, 5.9 s | 357 it, 4.1 s |
| the same, the other four | 106-266 it, 1.0-2.4 s | 75-156 it, 0.9-1.5 s |

## New matrix values

`lis_solve_sequence` keeps the hierarchy between solves. After a change of
values in an unchanged pattern (`lis_matrix_mark_values_changed`) the
aggregates, their local modes and all sparsity patterns stay, and the smoothed
interpolation, the level operators, the smoothers and the coarse inverse are
recomputed. The hierarchy is built anew when

- a node lost its strong couplings inside its aggregate, as when a contact
  closes or a region softens abruptly,
- the last solve took over 1.5 times, plus 3, the iterations of the first one,
- the basis vectors, the node map or the options changed, or
- the sparsity pattern changed.

`-mfamg_sa_refresh 0` always builds anew. `lis_solve` does so in any case, and
so do the managed A/P sessions. Setting new rigid body modes after every
geometry update prevents the refresh.

A refresh estimates the largest eigenvalue of every level with 5 Lanczos steps
from the vector of the previous estimate instead of 15 from a random one. When
the result is more than 2 % below or 5 % above that of the last full run, the
full run is repeated. The preconditioner after a refresh therefore differs
slightly from a new one for the same values.

Setup alone, hex8 cantilever, n=571320, 2 threads: new hierarchy 1.7 s,
refresh 1.3 s. (Both use block kernels of fixed size for 3 unknowns per node
and 3 or 6 modes; without them a new hierarchy took 3.2 s.)

## Adaptive sequences on the CPU

These optional helpers target serial real FP64 CSR systems with 32-bit
indices and no scaling. The default setup and refresh settings are unchanged.
For a dedicated solver use CG, GMRES, FGMRES or GCRO-DR, standalone MFAMG and
smoothed aggregation. Recycled modes need GCRO-DR. Use a fixed equation layout throughout a sequence.

### Curved solid shells

For a displacement-only shell provide xyz and consistently oriented normals
as interleaved triples per physical node. Give each node its signed distance
from the midsurface along the normalized normal. Use TX, TY, TZ or EXCLUDED
for the row classes. The paired-face node map is independent of the physical
node indices and remains installed.

```c
err = lis_solver_prepare_amg_curved_shell_basis(A, solver, nn, xyz,
    equation_node, dof_class, normals, offsets, centre, 1e-9, &diag);
if (err) return err;
```

With local normal n and offset z, let p = xyz - centre - z n. The six
rigid candidates come first. For each of the six quadratic fields
w = p_i p_j with i <= j the displacement is w n - z (I - n n^T) grad(w).
Rank filtering removes dependent columns. Supply a centre near the patch.
These are approximate interpolation fields for bending. They do not model
independent rotational unknowns. Keep the basis while the geometry is
representative, and regenerate it after a substantial geometry change.

### Local stiffness changes

Set `-mfamg_sa_refresh 2` and call `lis_matrix_mark_values_changed(A)`
after updating the CSR values. This still reads all input values. When at
most a quarter of the fine block rows differ, keep the first transfer P
fixed, update changed diagonal inverses and recompute only the rows of
R A P affected by those changes. The product includes unchanged neighbouring
rows of A P. Spectra, contact corrections and deeper levels still refresh.
Every eighth refresh, widespread changes or lack of scratch space select
the full numeric path. Existing rebuild checks still apply. The method uses
matrix changes and requires no plasticity flags.

### Calibrating repeated solves

Use two representative assembled matrices with identical ordered CSR
patterns and a nonzero load. Start from an explicit basis. Keep at least
the rigid modes required by the model. For example, with six independent
rigid modes and optional shell columns, use

```c
LIS_INT modes, degree, refresh;
err = lis_solver_tune_mfamg(A0, A1, b, solver, 6, 3, &modes, &degree, &refresh);
if (err) return err;
```

Private probes time setup and both solves from zero. The full basis with the
degree and refresh policy of the solver is the reference. The mandatory prefix
and the full basis at degrees 1 through the requested maximum (at most 4)
follow, then the refresh policies 0 (rebuild), 1 (full numeric) and 2 (local)
for the winner. Another setup is adopted only if it takes at least 20 % less
time than the reference, so that timing noise rarely changes the result. For
results that must be reproducible, tune once and store the three numbers.
A chosen prefix truncates the basis. Save the original candidates to restore
them later.

The search costs up to 20 linear solves. On small plates (7350 to 16206
unknowns) it took 1.3 to 4 s, while eight solves took 0.5 to 2.4 s and gained
between nothing and a quarter. Use it only for long sequences. Avoid custom callbacks,
nullspace projection and stale reuse.

### Initial guesses and Krylov recycling

Before a solve, compare guesses using the new tangent and RHS. Keep
the previous two accepted corrections in separate vectors with the same
layout. Discard history after a remesh or equation renumbering.

```c
LIS_INT choice, status, added;
err = lis_solver_predict_newton(A, b, x, previous, older, &choice);
if (err) return err;
err = lis_solve_sequence(A, b, x, solver);
if (err) return err;
err = lis_solver_get_status(solver, &status);
if (err || status) return err ? err : status;
```

The predictor spends three matrix-vector products to compare the true
residual of the current guess (0), zero (1), previous (2) and twice previous
minus older (3). It only changes x. The usual sequence warm-start rules apply.

Set `-conv_cond nrm2_b`. The default `nrm2_r` measures the residual
relative to that of the initial guess, so a better guess tightens the target
instead of saving iterations. On a 48 by 24 by 0.25 plate with six rigid modes the
iterations per solve fell from 42 to 30 with `nrm2_b`, and not at all with
`nrm2_r`. GMRES, FGMRES, GCRO-DR and FGCRO-DR support it as well.

For GCRO-DR configure a nonzero recycle dimension below the restart length.
After a slow certified solve and before changing A, optionally promote
physical corrections from the recycle space into the multilevel basis.

```c
err = lis_solver_recycle_mfamg_basis(A, solver, 14, 1e-8, &added);
if (err) return err;
```

The cap includes all existing columns and cannot exceed 16. Independent
preconditioned directions are added after two orthogonalization passes.
This retires the hierarchy only when the basis grows. GCRO-DR checks its
outer space against the new preconditioner on the next solve.

### Cylindrical HEX8 benchmark

Compile `test/benchmfamgcylinder.c` like `testmfamgsmoothed.c`. A clamped
32 by 16 by 1 panel (3366 unknowns) has radius 48, thickness 0.25 and one
changing transverse spring. CG, degree 2, paired nodes, tolerance 1e-5.
Median serial CPU time of five four-solve sequences, including hierarchy
setup and three value changes, excluding mesh assembly and basis preparation.

| modes | refresh | iterations per solve | total |
|---|---|---|---|
| 6 rigid | full | 19 | 287 ms |
| 6 rigid | local | 19 | 283 ms |
| 12 curved | full | 11 | 190 ms |
| 12 curved | local | 11 | 123 ms |

All 80 solves met the true residual target. This linear example isolates
the shell basis and local refresh. It does not time calibration, prediction,
GCRO-DR recycling or a nonlinear plasticity solve.

## Single precision cycle

The V-cycle on the CPU runs with binary32 copies of the matrix values. Setup,
refresh, the outer CG, its residual and the stopping test stay in FP64. The
default, `-mfamg_sa_fp32 -1`, makes the copies when the CPU runs its first
cycle, so not for a solve on the device; `1` makes them at once, and `0` keeps
the cycle in FP64. The copies come on top of the FP64 values, so they save time
but no memory. The cycle stays in FP64 when
stiff contact springs were found, when values are far outside the range of
binary32, or when there is no memory for the copies. The device has its own
settings, described below.

Hex8, 2 threads, relative residual 1e-8, setup included, one machine, median of
three runs. The iteration counts are the same in both precisions.

| matrix | FP64 | binary32 | peak memory |
|---|---|---|---|
| cantilever, n=90000 | 14 it, 0.51 s | 0.47 s | +4 % |
| cantilever, n=571320 | 14 it, 3.51 s | 3.21 s | +6 % |
| stiffness jumps, distorted, n=90000 | 19 it, 1.06 s | 0.99 s | +16 % |
| thin plate, n=121200 (ends at 1.0e-7) | 121 it, 4.51 s | 3.69 s | +6 % |

## Keeping the hierarchy on the device

The last hierarchy stays on the OpenCL device between the solves of
`lis_solve_sequence`. The next solve with the same host hierarchy uses it as it is
when the matrix is unchanged, and writes only the values into the existing
layout after a refresh. After a new setup it is replaced. `lis_solve` builds a
new hierarchy every time, which is not kept. The OpenCL context is kept with
the hierarchy, unless `LIS_OPENCL_CONTEXT_CACHE` is set. The device memory stays
in use until the solver is destroyed, another solve on the device needs no such
hierarchy or a different one, or `lis_finalize`. `LIS_OPENCL_MFAMG_CACHE=0`
switches this off, `1` keeps every hierarchy.

When the finest level equals the system matrix, which excludes a node map that
reorders the equations, the outer CG uses that level and the CSR form is no
longer uploaded, with or without the option. With binary32 coefficients the
finest level then has FP64 values, too.

Hex8 cantilever, n=571320, new values in every step, 13 iterations, whole step
including the refresh on the host. PoCL on 2 CPU cores, so the ratio on a GPU
differs; no GPU has been measured.

| storage | before | no option | `LIS_OPENCL_MFAMG_CACHE=1` |
|---|---|---|---|
| fp64 | 6.0 s | 5.4 s | 4.9 s |
| fp32 | 6.3 s | 4.8 s | 4.5 s |

## Single precision cycle on the device

The whole V-cycle on the device runs in binary32, vectors included.
`LIS_OPENCL_MFAMG_CYCLE=fp64` keeps it in FP64. `LIS_OPENCL_MFAMG_STORAGE=fp32`
stores only the coefficients in binary32 and computes in FP64; when this
variable is set, the cycle is in binary32 only on request, with
`LIS_OPENCL_MFAMG_CYCLE=fp32`. The outer CG, its residual, the stopping test and
the final check on the host stay in FP64. The right-hand side of the cycle is
scaled by the norm of `b`. When coefficients leave the range 1e-15 to 1e15,
only the storage is binary32. The kernels are plain
OpenCL C; the device still needs FP64 for the outer iteration.

NVIDIA Quadro K1100M, driver 470, `LIS_OPENCL_MFAMG_CACHE=1`, new values in
every step. Time per iteration, and per step including the refresh on 4
threads of a Core i7-4800MQ. The iteration counts are the same.

| matrix | fp64 | fp32 storage | fp32 cycle | CPU, `-mfamg_sa_fp32 1` |
|---|---|---|---|---|
| cantilever, n=90000 | 20.9 ms, 0.56 s | 19.4 ms, 0.54 s | 14.5 ms, 0.51 s | 0.46 s |
| stiffness jumps, distorted, n=90000 | 32.7 ms, 1.14 s | 29.7 ms, 1.08 s | 24.7 ms, 1.00 s | 0.93 s |
| thin plate, n=121200, 1e-6 | 30.4 ms, 3.56 s | 28.7 ms, 3.42 s | 21.8 ms, 2.74 s | 3.39 s |

## Slow convergence

`-projected_maxiter N` ends CG early when the iteration count projected from
the mean residual reduction so far stays above `N` for ten iterations in a
row, at the earliest at iteration 29. The status is `LIS_MAXITER`, on the CPU
and on the device, so a caller can switch to a direct solver. `0` switches it
off. The default, `-1`, uses 300 with smoothed aggregation and is off for
every other preconditioner. The other solvers ignore the option.

A solve given up on the device leaves the initial guess in `x`.

## Measurements

CPU, 2 threads, relative residual 1e-8, setup included, one machine:

| matrix | CG+Jacobi | MFAMG | smoothed, degree 2 |
|---|---|---|---|
| hex8 cantilever, n=139656 | 453 it, 3.65 s | 116 it, 7.04 s | 14 it, 1.01 s |
| 2D Poisson, n=160000 | 734 it, 0.45 s | 73 it, 0.28 s | 10 it, 0.26 s |
| 3D 3-dof grid, n=81000 | 113 it, 0.06 s | 33 it, 0.39 s | 8 it, 0.31 s |

Unstructured quadratic tetrahedra, n=125855, 7269 nodes with removed unknowns,
six rigid body modes, 2 threads, CPU, relative residual 1e-8:

| equation order | without node map | with node map |
|---|---|---|
| by node | 25 it, 9.1 s | 23 it, 3.0 s |
| by component | 24 it, 8.8 s | 22 it, 2.1 s |
| random | 22 it, 9.1 s | 21 it, 2.3 s |

Thin shells need far more iterations: a pipe of quadratic bricks, radius to
thickness 50, n=72k, took 934, and is now given up after 48.

The first table shows regular meshes. Nonlinear contact and distorted meshes have not been
measured. A well-conditioned system, like the last one, is still faster with
Jacobi.
