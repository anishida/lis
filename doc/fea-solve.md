# Structural tangents by several methods in turn

`lis_fea_select_profile` names one method for a matrix. If it fails, the application has
to choose another one. `lis_fea_session_solve` does that: it tries the methods below in
turn and returns the first solution that the original system confirms.

| step | needs | method |
|---|---|---|
| `CONDENSED_MFAMG` | geometry, element-internal unknowns | elimination, then smoothed aggregation: CG, or FGMRES without `spd` |
| `MFAMG` | geometry; skipped if the step above ran | smoothed aggregation on A |
| `CONDENSED_CG` | `spd`, geometry, element-internal unknowns | CG with Jacobi on the condensed matrix |
| `CG` | `spd` | CG with Jacobi |
| `ILUTP` | supported build | `lis_solve_bounded_ilutp` |

## Use

```c
#include "lis_fea_solve.h"

LIS_FEA_SESSION s = NULL;
LIS_FEA_SOLVE_CONTROL control;
LIS_FEA_SOLVE_REPORT report;

err = lis_fea_session_create(&s);
if (!err) err = lis_fea_session_set_geometry(s, A->n, nodes, xyz, equation_node, dof_class);
if (!err) err = lis_fea_solve_defaults(1, &control);   /* symmetric positive definite */
/* for every system: */
if (!err) err = lis_fea_session_solve(s, A, b, x, &control, &report);
if (!err && report.status == LIS_SUCCESS) { /* x is the solution */ }
lis_fea_session_destroy(s);                             /* before A */
```

- `control.maxiter[step] = 0` leaves a step out, for instance one that failed for the last
  matrix of a Newton iteration. `report.attempt[]` tells what was tried, with iterations,
  residual and time. The session itself does not remember failures.
- `accept_tolerance`: a looser limit for a step that ends at its iteration limit, for a
  nonlinear iteration that would otherwise repeat an almost finished solve.
- A session keeps the hierarchy, the list of internal unknowns, and the fact that a
  pattern has none. It recognizes a pattern by a hash of the CSR arrays.
- Call `lis_fea_session_reset` before a matrix that was solved is destroyed or gets
  another pattern. New values need no call.
- Free rigid body motions are not handled. Test with
  `lis_solver_bind_rigid_body_nullspace` if parts may float.

The function decides nothing about the model: `spd` and the geometry come from the
application.

Requirements: serial real FP64, 32-bit indices. Other builds return
`LIS_ERR_NOT_IMPLEMENTED`.

Regression: `test/testfeasolve.c`.
