#!/usr/bin/env python3
"""Repeatable CPU/OpenCL benchmark for exported CalculiX Matrix Market files.

Uses only the Python standard library (optional tool, not a LIS dependency).
A GPU timing is accepted only if the solver reports resident certification.
Fallback runs are retained in the raw CSV but never used for speedup.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_result(stdout, stderr, requested, method, tol, returncode):
    # Native MFAMG can emit informational stdout before its CSV header.
    lines = stdout.splitlines()
    starts = [i for i, line in enumerate(lines)
              if line.startswith("requested,solver,precon,rows,nnz,")]
    if len(starts) != 1:
        raise ValueError("missing or duplicate CSV header")
    rows = list(csv.DictReader(io.StringIO("\n".join(lines[starts[0]:]))))
    if len(rows) != 1:
        raise ValueError("benchmark must print one CSV record")
    row = rows[0]
    if row["requested"] != requested or row["solver"] != method:
        raise ValueError("unexpected solver or requested mode")
    wall = float(row["wall_s"])
    residual = float(row["relative_residual"])
    independent = float(row["independent_relative_residual"])
    valid = (returncode == 0 and int(row["status"]) == 0 and
             math.isfinite(wall) and wall > 0 and
             math.isfinite(residual) and 0 <= residual <= tol and
             math.isfinite(independent) and 0 <= independent <= tol)
    label = {"cg": "CG", "bicgstab": "BiCGSTAB", "gmres": "GMRES", "fgmres": "FGMRES"}[method]
    resident = bool(re.search(r"LIS OpenCL: resident " + label +
                             r" certified in [0-9]+ iterations", stderr))
    row["actual"] = ("resident-opencl" if resident else "fallback-or-unconfirmed") if requested == "opencl" else "cpu"
    row["valid"] = valid and "LIS OpenCL: adaptive baseline recovered" not in stderr and (requested == "cpu" or resident)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("matrix", type=Path)
    p.add_argument("rhs", help="Matrix Market vector or known")
    p.add_argument("--solver", choices=("cg", "bicgstab", "gmres", "fgmres"), default="cg")
    p.add_argument("--precon", choices=("none", "jacobi", "ilu", "ilut", "mfamg"), default="jacobi")
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--precision", choices=("fp64","fp32","mixed","auto"), default="fp64")
    p.add_argument("--require-gpu", action="store_true", help="reject runtime devices not reporting GPU type")
    p.add_argument("--devices", help="explicit FP32/mixed multi-device ordinal list")
    p.add_argument("--weights", help="comma-separated positive weights or auto; requires --devices")
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--timeout", type=float, default=600)
    p.add_argument("--out", type=Path, default=Path("opencl-benchmark"))
    args = p.parse_args()
    if args.repeats < 1 or args.threads < 1 or not math.isfinite(args.tol) or args.tol <= 0 or not math.isfinite(args.timeout) or args.timeout <= 0:
        p.error("invalid repeats, threads, tolerance or timeout")
    if (args.weights and not args.devices) or (args.devices and args.precision=="fp64"):
        p.error("multi-device benchmark requires fp32/mixed/auto; weights require devices")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        p.error("output directory must be empty")
    env = os.environ.copy()
    # Do not let a previous multi-GPU or MPI experiment change this
    # single-rank resident benchmark. Other optional GPU knobs are kept
    # and recorded, so configurations can be reproduced.
    for key in ("LIS_OPENCL_DEVICES", "LIS_OPENCL_FP32_MULTI_WEIGHTS", "LIS_OPENCL_BENCH_REUSE_REPEATS", "LIS_OPENCL_MPI_CG", "LIS_OPENCL_MPI_BICGSTAB",
                "LIS_OPENCL_MPI_GMRES", "LIS_OPENCL_MPI_OVERLAP"):
        env.pop(key, None)
    env.update(OMP_NUM_THREADS=str(args.threads), LIS_OPENCL_VERBOSE="1",
               LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1", LIS_OPENCL_GMRES="1", LIS_OPENCL_PRECISION=args.precision)
    if args.devices: env["LIS_OPENCL_DEVICES"]=args.devices
    if args.weights: env["LIS_OPENCL_FP32_MULTI_WEIGHTS"]=args.weights
    cmd = [str(args.binary.resolve()), str(args.matrix.resolve()),
           args.rhs if args.rhs == "known" else str(Path(args.rhs).resolve()),
           args.solver, args.precon, format(args.tol, ".17g")]
    metadata = dict(platform=platform.platform(), python=sys.version,
                    command=cmd, matrix_sha256=digest(args.matrix),
                    rhs_sha256=None if args.rhs == "known" else digest(args.rhs),
                    binary_sha256=digest(args.binary),
                    settings={k: v for k, v in env.items()
                              if k.startswith(("LIS_OPENCL", "LIS_MFAMG")) or k == "OMP_NUM_THREADS"},
                    repeats=args.repeats, timeout_s=args.timeout)
    rows, errors = [], []
    for repeat in range(args.repeats):
        # Alternate order to reduce systematic first-run bias.
        for mode in (("cpu", "opencl") if repeat % 2 == 0 else ("opencl", "cpu")):
            prefix = args.out / f"{repeat+1:03d}-{mode}"
            try:
                # Stream directly to files: keep partial diagnostics even if
                # the child is killed on timeout (including on Windows).
                stdout_path = prefix.with_suffix(".csv")
                stderr_path = prefix.with_suffix(".log")
                with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
                    run = subprocess.run(cmd, env=dict(env, LIS_OPENCL="1" if mode == "opencl" else "0"),
                                         stdout=stdout, stderr=stderr, timeout=args.timeout)
                row = read_result(stdout_path.read_text(errors="replace"),
                                  stderr_path.read_text(errors="replace"),
                                  mode, args.solver, args.tol, run.returncode)
                if mode=="opencl" and args.require_gpu:
                    types=re.findall(r"^LIS OpenCL: device type=(\w+) ",stderr_path.read_text(errors="replace"),re.M)
                    if not types or any(t!="GPU" for t in types):
                        row["valid"]=False
                if mode=="opencl" and args.devices and "FP32 multi-device CSR SpMV completed" not in stderr_path.read_text(errors="replace"):
                    row["valid"]=False
                if row["precon"] != args.precon:
                    raise ValueError("unexpected preconditioner")
                row["repeat"] = repeat + 1
                rows.append(row)
                if not row["valid"]:
                    errors.append(f"{repeat+1}:{mode}: invalid or unconfirmed execution")
            except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
                errors.append(f"{repeat+1}:{mode}: {exc}")
    if rows:
        with (args.out / "samples.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    dimensions = {(row["rows"], row["nnz"]) for row in rows}
    if len(dimensions) != 1:
        errors.append("inconsistent or missing matrix dimensions")
    summary = dict(metadata=metadata, errors=errors, speedup=None)
    if not errors and len(rows) == 2 * args.repeats:
        cpu = statistics.median(float(row["wall_s"]) for row in rows if row["actual"] == "cpu")
        gpu = statistics.median(float(row["wall_s"]) for row in rows if row["actual"] == "resident-opencl")
        summary.update(cpu_median_s=cpu, opencl_median_s=gpu, speedup=cpu/gpu)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2, allow_nan=False))
    return 0 if summary["speedup"] is not None else 1


if __name__ == "__main__":
    raise SystemExit(main())
