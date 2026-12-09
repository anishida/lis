# Experimental resident Krylov baseline

This stacked change adds native FP64 vector updates and reductions and
CG, BiCGSTAB, restarted GMRES and FGMRES for serial CSR with identity
or fixed Jacobi preconditioning. Enable explicitly using LIS_OPENCL=1
and LIS_OPENCL_CG=1, LIS_OPENCL_BICGSTAB=1 or LIS_OPENCL_GMRES=1.
The original native initial residual and independent CPU residual
certification remain authoritative. Failed trials leave the original
iterate intact and fall back to CPU; LIS_OPENCL_TRIAL_MAXITER limits
speculative iterations (default 256, 0 permits the full native budget).
Unsupported preconditioners, precision modes, user convergence hooks,
nullspaces and MPI remain native CPU. No extra numerical library or SDK.
This extracts the historical identity/Jacobi baseline; ILU/MFAMG,
MPI, fused kernels and more recent optional acceleration policies remain
in the full integration branch for later stacked changes.

This review branch is based on PR #301 (`opencl-upstream-v2.1.27-spmv`)
and LIS 2.1.27. It is intentionally limited to the resident FP64
Krylov baseline; FP32, additional preconditioners, MPI and advanced
performance paths remain in independent integration branches.

The reviewed stack retains the scalar stage's bounded idle context/program cache, event-checked host-staged SpMV and exact CSR validation. Resident solvers do not require LIS_OPENCL_GENERIC_SPMV. The only extra loader symbol needed for this stage is clGetKernelWorkGroupInfo, for the resident reduction kernel. No command-buffer or SPIR-V extension code is introduced.
