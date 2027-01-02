# Structural tangents by several methods in turn

`lis_fea_select_profile` names one method for a matrix. If it fails, the application has
to choose another one. The example function `fea_session_solve` tries the methods
below in order and returns the first solution accepted for the original system.

| step | needs | method |
|---|---|---|
| `CONDENSED_MFAMG` | geometry, element-internal unknowns | elimination, then smoothed aggregation with CG for SPD systems and FGMRES otherwise |
| `MFAMG` | geometry, skipped if the step above ran | smoothed aggregation on A |
| `CONDENSED_CG` | `spd`, geometry, element-internal unknowns | CG with Jacobi on the condensed matrix |
| `CG` | `spd` | CG with Jacobi |
| `ILUTP` | supported build | `lis_solve_bounded_ilutp` |

## Build the example

Compile [fea_solve.c](fea_solve.c) alongside your application and include
[fea_solve.h](fea_solve.h). Both files belong to this example. The example uses
the public headers of a serial FP64 LIS build with 32-bit indices. Enable OpenMP
for the optional ILUTP fallback.

From the repository root, after building LIS, run the regression with

```sh
make -C test testfeasolve
OMP_NUM_THREADS=2 ./test/testfeasolve
```

## Use

```c
#include "fea_solve.h"

FEA_SESSION s = NULL;
FEA_SOLVE_CONTROL control;
FEA_SOLVE_REPORT report;

err = fea_session_create(&s);
if (!err) err = fea_session_set_geometry(s, A->n, nodes, xyz, equation_node, dof_class);
if (!err) err = fea_solve_defaults(1, &control);   /* symmetric positive definite */
/* for every system: */
if (!err) err = fea_session_solve(s, A, b, x, &control, &report);
if (!err && report.status == LIS_SUCCESS) { /* x is the solution */ }
fea_session_destroy(s);                             /* before A */
```

- `control.maxiter[step] = 0` leaves a step out, for instance one that failed for the last
  matrix of a Newton iteration. `report.attempt[]` tells what was tried, with iterations,
  residual and time. The session itself does not remember failures.
- Use `accept_tolerance` to allow a looser residual threshold at the iteration limit.
  Bounded ILUTP returns a vector only on success. If its final residual meets
  the relaxed limit, the example retries with that tolerance and counts the
  iterations of both calls. This can repeat the factorization.
- A session keeps the hierarchy, the list of internal unknowns, and the fact that a
  pattern has none. It recognizes a pattern by a hash of the CSR arrays.
- Call `fea_session_reset` before a matrix that was solved is destroyed or gets
  another pattern. New values need no call.
- Check for free rigid body motions before using this example. The example assumes
  that the structure has sufficient supports.

The application supplies the geometry and sets `spd` only for a symmetric positive
definite tangent. Replacing the geometry invalidates the cached hierarchy.

See [the regression test](../../test/testfeasolve.c) for complete examples,
including how to verify the residual and handle a failed solve.
