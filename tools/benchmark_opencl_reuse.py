#!/usr/bin/env python3
"""Compare cold and warm resident solves in one process (no extra packages)."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys

from benchmark_opencl import digest, read_result
from qualify_opencl import gpu_only


def samples(stdout, stderr, solver, precon, tol, count, returncode, precision="fp64", require_gpu=True):
    lines = stdout.splitlines()
    headers = [i for i, line in enumerate(lines) if line.startswith("requested,solver,precon,rows,nnz,")]
    certs = re.findall(r"^LIS OpenCL: resident (CG|BiCGSTAB|GMRES|FGMRES) certified in (\d+) iterations(?: \((FP32|mixed)\))?$", stderr, re.M)
    if len(headers) != count or len(certs) != count or returncode or (require_gpu and not gpu_only(stderr)):
        raise ValueError("missing certified repeated solves or failed process")
    if precision == "fp64" and stderr.count("LIS OpenCL: profile status=accepted") != count:
        raise ValueError("missing accepted profiling records")
    out = []
    label={"fp64":"","fp32":"FP32","mixed":"mixed"}[precision]
    for i, (start, (method, iterations, actual_precision)) in enumerate(zip(headers, certs)):
        if start + 1 >= len(lines) or int(iterations) <= 0 or actual_precision != label:
            raise ValueError("incomplete CSV or certification")
        row = read_result("\n".join(lines[start:start+2]),
                          f"LIS OpenCL: resident {method} certified in {iterations} iterations",
                          "opencl", solver, tol, returncode)
        if not row["valid"] or row["precon"] != precon or int(row["iterations"]) != int(iterations):
            raise ValueError("invalid resident sample")
        out.append(row)
    if len({(r["rows"], r["nnz"]) for r in out}) != 1:
        raise ValueError("matrix dimensions changed")
    return out


def cpu_samples(stdout, stderr, solver, precon, tol, count, returncode):
    lines=stdout.splitlines()
    headers=[i for i,line in enumerate(lines) if line.startswith("requested,solver,precon,rows,nnz,")]
    if len(headers)!=count or returncode or re.search(r"^LIS OpenCL: resident .* certified",stderr,re.M):
        raise ValueError("invalid CPU repeated solve sequence")
    rows=[read_result("\n".join(lines[i:i+2]),stderr,"cpu",solver,tol,returncode) for i in headers]
    if any(not row["valid"] or row["precon"]!=precon for row in rows) or len({(row["rows"],row["nnz"]) for row in rows})!=1:
        raise ValueError("invalid CPU sample")
    return rows

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("matrix", type=Path)
    p.add_argument("--solver", choices=("cg", "bicgstab", "gmres", "fgmres"), default="cg")
    p.add_argument("--precon", choices=("none", "jacobi", "ilu", "ilut", "mfamg"), default="jacobi")
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--precision", choices=("fp64","fp32","mixed"), default="fp64")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--compare-cpu", action="store_true")
    p.add_argument("--allow-software", action="store_true", help="CI only: allow CPU OpenCL runtime")
    p.add_argument("--timeout", type=float, default=600)
    p.add_argument("--tune", action="store_true", help="enable measured CG SpMV selection and its cache in cache-on process")
    p.add_argument("--out", type=Path, default=Path("opencl-reuse"))
    a = p.parse_args()
    if not 2 <= a.repeats <= 1000 or a.threads<1 or not math.isfinite(a.tol) or a.tol <= 0 or not math.isfinite(a.timeout) or a.timeout <= 0:
        p.error("invalid repeats, tolerance or timeout")
    if not a.binary.is_file() or not a.matrix.is_file():
        p.error("missing executable or matrix")
    if a.tune and a.solver != "cg":
        p.error("--tune requires CG")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    env = os.environ.copy()
    for key in ("LIS_OPENCL_DEVICES", "LIS_OPENCL_SPIRV", "LIS_OPENCL_FP32_SPIRV", "LIS_OPENCL_ADAPTIVE",
                "LIS_OPENCL_MPI_CG", "LIS_OPENCL_MPI_BICGSTAB", "LIS_OPENCL_MPI_GMRES"):
        env.pop(key, None)
    env.update(LIS_OPENCL="1", LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1", LIS_OPENCL_GMRES="1",
               LIS_OPENCL_VERBOSE="1", LIS_OPENCL_PROFILE="1", LIS_OPENCL_TRIAL_MAXITER="0",
               LIS_OPENCL_SPMV="auto", LIS_OPENCL_CG_SPMV_TUNE="1" if a.tune else "0",
               LIS_OPENCL_PRECISION=a.precision, LIS_OPENCL_FP32_SPMV="tune" if a.tune and a.precision!="fp64" else "scalar",
               LIS_OPENCL_BENCH_REUSE_REPEATS=str(a.repeats), OMP_NUM_THREADS=str(a.threads))
    if a.tune:
        env.setdefault("LIS_OPENCL_CG_FUSED_SPMV", "1")
    cmd = [str(a.binary.resolve()), str(a.matrix.resolve()), "known", a.solver, a.precon, format(a.tol, ".17g")]
    summary = dict(binary_sha256=digest(a.binary), matrix_sha256=digest(a.matrix), command=cmd,
                   settings={k: v for k, v in env.items() if k.startswith(("LIS_OPENCL", "LIS_MFAMG")) or k == "OMP_NUM_THREADS"},
                   errors=[], cases={}, precision=a.precision, software_allowed=a.allow_software)
    for enabled in (0, 1, -1) if a.compare_cpu else (0, 1):
        name = "cpu" if enabled<0 else f"cache-{enabled}"
        csv_path, log_path = a.out / (name+".csv"), a.out / (name+".log")
        try:
            with csv_path.open("wb") as out, log_path.open("wb") as log:
                proc = subprocess.run(cmd, stdout=out, stderr=log, timeout=a.timeout,
                                      env=dict(env, LIS_OPENCL="0" if enabled<0 else "1", LIS_OPENCL_CONTEXT_CACHE=str(max(0,enabled)),
                                               LIS_OPENCL_TUNE_CACHE=str(max(0,enabled)), LIS_OPENCL_FP32_CSR_CACHE=str(max(0,enabled)),
                                               LIS_OPENCL_FP32_WORK_CACHE=str(max(0,enabled))))
            log = log_path.read_text(errors="replace")
            output=csv_path.read_text(errors="replace")
            rows=cpu_samples(output,log,a.solver,a.precon,a.tol,a.repeats,proc.returncode) if enabled<0 else samples(output,log,a.solver,a.precon,a.tol,a.repeats,proc.returncode,a.precision,not a.allow_software)
            hits=log.count("LIS OpenCL: context cache hit" if a.precision=="fp64" else "LIS OpenCL: FP32 context cache hit")
            if hits != max(0,enabled)*(a.repeats-1):
                raise ValueError(f"unexpected context cache hits: {hits}")
            times = [float(r["wall_s"]) for r in rows]
            summary["cases"][name] = dict(cold_s=times[0], warm_median_s=statistics.median(times[1:]),
                                          context_hits=hits, tune_hits=log.count("CG SpMV tune reused selected="),
                                          zero_csr_upload_solves=log.count("FP32 CSR uploads=0"),
                                          zero_work_allocation_solves=len(re.findall(r"FP32 work allocations=0 reuses=[1-9]",log)), samples=rows)
        except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
            summary["errors"].append(f"{name}: {exc}")
    if not summary["errors"]:
        summary["warm_speedup"] = summary["cases"]["cache-0"]["warm_median_s"] / summary["cases"]["cache-1"]["warm_median_s"]
        if a.compare_cpu:
            summary["cpu_to_gpu_warm_speedup"]=summary["cases"]["cpu"]["warm_median_s"]/summary["cases"]["cache-1"]["warm_median_s"]
            summary["cpu_to_gpu_cold_speedup"]=summary["cases"]["cpu"]["cold_s"]/summary["cases"]["cache-1"]["cold_s"]
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, allow_nan=False))
    return int(bool(summary["errors"]))


if __name__ == "__main__":
    sys.exit(main())
