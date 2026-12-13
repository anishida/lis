#!/usr/bin/env python3
"""Compare heuristic AUTO and measured AUTO (complete certified CG time).
Run from LIS root; uses only the Python standard library and benchmark_opencl.py.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

TUNE = re.compile(r"CG SpMV tune baseline=(\d+) selected=(\d+) probes=(\d+) scalar_s=(\S+) group_s=(\S+) fused_s=(\S+)(?: vector_s=(\S+))? overhead_s=(\S+)")
SPMV = re.compile(r"SpMV launches scalar=(\d+) group=(\d+) local=(\d+)")
CERT = re.compile(r"resident CG certified in (\d+) iterations")
FUSED = re.compile(r"CG fused SpMV/DOT launches=(\d+)")
VECTOR = re.compile(r"SpMV vector launches=(\d+) local=(\d+) lanes=(\d+)")
NAMES = ("scalar", "group", "fused", "vector")


def matrix(path, n, width):
    k = (width - 1) // 2
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write("%%MatrixMarket matrix coordinate real general\n")
        f.write(f"{n} {n} {n * width}\n")
        for i in range(n):
            diag = 2*k + 0.25 + (i % 17) / 32
            f.write(f"{i+1} {i+1} {diag:.8f}\n")
            f.writelines(f"{i+1} {(i+d)%n+1} -1\n" for d in range(-k, k+1) if d)


def parse_log(text, enabled):
    cert, sp, fu, tune = CERT.findall(text), SPMV.findall(text), FUSED.findall(text), TUNE.findall(text)
    if len(cert) != 1 or len(sp) > 1 or len(fu) > 1 or len(tune) != int(enabled):
        raise ValueError("missing or ambiguous certification/launch/tune log")
    vec = VECTOR.findall(text)
    if len(vec) > 1 or (not sp and not vec):
        raise ValueError("missing or ambiguous SpMV counters")
    it = int(cert[0]); sc, group, _ = map(int, sp[0]) if sp else (0, 0, 0)
    fused = int(fu[0]) if fu else 0
    vector = int(vec[0][0]) if vec else 0
    if (it < 1 or sc + group + vector != it or fused not in (0, it)
            or sum(v > 0 for v in (sc, group, vector)) != 1 or (fused and not sc)):
        raise ValueError("unexpected CG counters")
    selected = 3 if vector else 1 if group else 2 if fused else 0
    overhead = 0.0
    if enabled:
        baseline, chosen, probes = map(int, tune[0][:3])
        overhead = float(tune[0][-1])
        if (baseline not in range(4) or chosen != selected or not 0 <= probes <= 16
                or not math.isfinite(overhead) or overhead < 0):
            raise ValueError("invalid tuning result or counter mismatch")
    return it, NAMES[selected], overhead


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", type=Path, default=Path("bench_opencl_native.exe"))
    p.add_argument("--out", type=Path, default=Path("bench-spmv-tune"))
    p.add_argument("--rows", type=int, default=32768)
    p.add_argument("--widths", type=int, nargs="+", default=[5, 17, 33, 63, 65, 129])
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--poisson", type=Path, help="optional additional MatrixMarket input, e.g. poisson-1000000.mtx")
    a = p.parse_args()
    benchmark = Path("tools/benchmark_opencl.py")
    if not benchmark.is_file() or not a.binary.is_file() or (a.poisson and not a.poisson.is_file()):
        p.error("run from LIS root with compiled benchmark and existing input")
    if a.repeats < 1 or len(set(a.widths)) != len(a.widths) or any(w < 3 or w % 2 != 1 or w >= a.rows for w in a.widths):
        p.error("invalid rows, widths or repeats")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty; choose another --out")
    env = dict(os.environ, LIS_OPENCL_CG_FUSED="1", LIS_OPENCL_CG_FUSED_JACOBI="1",
               LIS_OPENCL_CG_FAST_NRM2="1", LIS_OPENCL_CG_FUSED_SPMV="1", LIS_OPENCL_SPMV="auto",
               LIS_OPENCL_VERBOSE="1", LIS_OPENCL_TRIAL_MAXITER="0", OMP_NUM_THREADS="1")
    cases = [(f"band-{w}", a.out / f"band-{w}.mtx", w) for w in a.widths]
    if a.poisson:
        cases.append(("poisson", a.poisson, None))
    fields = ["matrix", "tune", "gpu_s", "cpu_s", "speedup", "iterations", "selected", "overhead_s", "status"]
    failures = 0
    with (a.out / "tune.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields); writer.writeheader()
        for i, (name, mat, width) in enumerate(cases):
            if width is not None:
                matrix(mat, a.rows, width)
            for enabled in ((0, 1) if i % 2 == 0 else (1, 0)):
                dest = a.out / f"{name}-tune-{enabled}"
                print(f"=== {name} tune={enabled} ===", flush=True)
                cmd = [sys.executable, str(benchmark), str(a.binary), str(mat), "known", "--solver", "cg",
                       "--precon", "jacobi", "--threads", "1", "--repeats", str(a.repeats), "--out", str(dest)]
                run = subprocess.run(cmd, env=dict(env, LIS_OPENCL_CG_SPMV_TUNE=str(enabled)))
                row = dict(matrix=name, tune=enabled, status="FAIL")
                try:
                    summary = json.loads((dest / "summary.json").read_text())
                    if run.returncode or summary["errors"] or summary["speedup"] is None:
                        raise ValueError("uncertified benchmark")
                    results = [parse_log(log.read_text(), enabled) for log in sorted(dest.glob("*-opencl.log"))]
                    if len(results) != a.repeats:
                        raise ValueError("unexpected number of logs")
                    row.update(gpu_s=summary["opencl_median_s"], cpu_s=summary["cpu_median_s"], speedup=summary["speedup"],
                               iterations="/".join(str(r[0]) for r in results), selected="/".join(r[1] for r in results),
                               overhead_s="/".join(f"{r[2]:.9g}" for r in results), status="PASS")
                except (OSError, ValueError, KeyError) as exc:
                    failures += 1
                    print(f"FAIL: {exc}; see {dest}", file=sys.stderr, flush=True)
                writer.writerow(row); f.flush()
            if width is not None:
                mat.unlink()
    print(f"Results: {a.out / 'tune.csv'}; failed configurations: {failures}")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
