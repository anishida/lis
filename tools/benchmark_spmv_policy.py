#!/usr/bin/env python3
"""Measure the existing LIS SpMV policies on controlled SPD band matrices.
Run from the LIS project root. Python standard library only.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

WIDTHS = (5, 17, 33, 63, 65, 129)
MODES = (("scalar-fused", "scalar", "1"),
         ("group", "group", "1"),
         ("auto", "auto", "1"),
         ("scalar-unfused", "scalar", "0"))


def matrix(path, n, width):
    if width < 3 or width % 2 != 1 or width >= n:
        raise ValueError("width must be odd and smaller than n")
    k = (width - 1) // 2
    # A = graph Laplacian + positive, varying diagonal. Symmetric, SPD,
    # exact width per row; known RHS (A*ones) is not constant.
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write("%%MatrixMarket matrix coordinate real general\n")
        f.write(f"{n} {n} {n * width}\n")
        for i in range(n):
            diag = 2*k + 0.25 + (i % 17) / 32
            lines = [f"{i+1} {i+1} {diag:.8f}\n"]
            lines.extend(f"{i+1} {(i+d)%n+1} -1\n"
                         for d in range(-k, k+1) if d)
            f.writelines(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", type=Path, default=Path("bench_opencl_native.exe"))
    p.add_argument("--out", type=Path, default=Path("bench-spmv-policy"))
    p.add_argument("--rows", type=int, default=32768)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--widths", type=int, nargs="+", default=WIDTHS)
    args = p.parse_args()
    benchmark = Path("tools/benchmark_opencl.py")
    if not benchmark.is_file() or not args.binary.is_file():
        p.error("run from LIS root with compiled bench_opencl_native.exe")
    if (args.repeats < 1 or len(set(args.widths)) != len(args.widths)
            or any(w < 3 or w % 2 != 1 or w >= args.rows for w in args.widths)):
        p.error("invalid rows, repeats or widths")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        p.error("output directory must be empty; choose another --out")
    env = dict(os.environ, LIS_OPENCL_CG_FUSED="1",
               LIS_OPENCL_CG_FUSED_JACOBI="1", LIS_OPENCL_CG_FAST_NRM2="1",
               LIS_OPENCL_VERBOSE="1", LIS_OPENCL_TRIAL_MAXITER="0",
               OMP_NUM_THREADS="1")
    fields = ["rows", "nnz_per_row", "mode", "gpu_s", "cpu_s", "speedup",
              "gpu_iterations", "scalar_launches", "group_launches", "local_launches", "fused_launches", "status"]
    failures = 0
    import re
    with (args.out / "policy.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for wi, width in enumerate(args.widths):
            mat = args.out / f"band-{width}.mtx"
            matrix(mat, args.rows, width)
            # Rotate mode order by width, preserving raw timing and logs.
            order = MODES[wi % len(MODES):] + MODES[:wi % len(MODES)]
            for label, policy, fusion in order:
                dest = args.out / f"w{width}-{label}"
                print(f"=== width={width} mode={label} ===", flush=True)
                cmd = [sys.executable, str(benchmark), str(args.binary), str(mat), "known",
                       "--solver", "cg", "--precon", "jacobi", "--threads", "1",
                       "--repeats", str(args.repeats), "--out", str(dest)]
                run = subprocess.run(cmd, env=dict(env, LIS_OPENCL_SPMV=policy,
                                                    LIS_OPENCL_CG_FUSED_SPMV=fusion))
                row = dict(rows=args.rows, nnz_per_row=width, mode=label, status="FAIL")
                try:
                    summary = json.loads((dest / "summary.json").read_text())
                    if run.returncode or summary["errors"] or summary["speedup"] is None:
                        raise ValueError("uncertified benchmark")
                    counts = []
                    for log in sorted(dest.glob("*-opencl.log")):
                        text = log.read_text()
                        c = re.findall(r"resident CG certified in (\d+) iterations", text)
                        sp = re.findall(r"SpMV launches scalar=(\d+) group=(\d+) local=(\d+)", text)
                        fu = re.findall(r"CG fused SpMV/DOT launches=(\d+)", text)
                        if len(c) != 1 or len(sp) != 1 or len(fu) > 1:
                            raise ValueError("missing or ambiguous launch counters")
                        counts.append((int(c[0]), *map(int, sp[0]), int(fu[0]) if fu else 0))
                    if len(counts) != args.repeats:
                        raise ValueError("unexpected number of GPU logs")
                    for name, vals in zip(fields[6:11], zip(*counts)):
                        row[name] = "/".join(map(str, vals))
                    if any((policy == "group" and (g == 0 or fu != 0)) or
                           (policy == "scalar" and (g != 0 or sc == 0 or (fusion == "1" and fu == 0) or (fusion == "0" and fu != 0))) or
                           (policy == "auto" and width < 64 and (g != 0 or fu == 0))
                           for _, sc, g, lo, fu in counts):
                        raise ValueError("unexpected kernel selection")
                    row.update(gpu_s=summary["opencl_median_s"], cpu_s=summary["cpu_median_s"],
                               speedup=summary["speedup"], status="PASS")
                except (OSError, ValueError, KeyError) as exc:
                    failures += 1
                    print(f"FAIL: {exc}; see {dest}", file=sys.stderr, flush=True)
                writer.writerow(row)
                f.flush()
            mat.unlink()  # input can be reproduced exactly with matrix()
    print(f"Results: {args.out / 'policy.csv'}; failed configurations: {failures}")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
