#!/usr/bin/env python3
"""Run hardware qualification against an already-built, real-GPU LIS.

No installs, network access, build changes or extra Python packages.
A CPU test device, fallback, failed native case or missing required
optional capability cannot qualify as a GPU pass.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def gpu_only(log):
    types = re.findall(r"^LIS OpenCL: device type=(\w+) ", log, re.M)
    return bool(types) and all(t == "GPU" for t in types)


def structure_cache_ok(log):
    """Require the actual ordered miss/hit/miss sequence, not just a hit count."""
    parts = re.split(r"^structure-cache case=([012])$", log, flags=re.M)
    if len(parts) != 7 or parts[1::2] != ["0", "1", "2"]:
        return False
    for i, part in enumerate(parts[2::2]):
        if (len(re.findall(r"^LIS OpenCL: resident CG certified in [1-9]\d* iterations$", part, re.M)) != 1
                or part.count("LIS OpenCL: profile status=accepted") != 1
                or part.count("LIS OpenCL: context cache hit") != int(i > 0)
                or part.count("LIS OpenCL: CG SpMV tune reused selected=") != int(i == 1)
                or part.count("LIS OpenCL: CG SpMV tune baseline=") != int(i != 1)):
            return False
    return "PASS: changed-value and changed-pattern CSR solutions" in log


def executable(directory, name):
    for suffix in ("", ".exe"):
        path = (directory / (name + suffix)).resolve()
        if path.is_file():
            return path
    return (directory / name).resolve()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--test-dir", type=Path, default=Path("test"))
    p.add_argument("--out", type=Path, default=Path("opencl-qualification"))
    p.add_argument("--device", default="0")
    p.add_argument("--half", action="store_true", help="expect --enable-half build (23 instead of 20 cases)")
    p.add_argument("--optimized", action="store_true", help="exercise optional resident paths and require context reuse and profiling")
    p.add_argument("--require-cl31", action="store_true")
    p.add_argument("--require-subgroups", action="store_true")
    p.add_argument("--require-command-buffer", action="store_true")
    p.add_argument("--require-multigpu", action="store_true")
    p.add_argument("--spirv", type=Path, help="trusted generated module; require actual IL selection")
    p.add_argument("--timeout", type=int, default=600)
    args = p.parse_args()
    if args.timeout <= 0:
        p.error("timeout must be positive")
    if args.spirv and not args.spirv.is_file():
        p.error("missing SPIR-V module")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        p.error("output directory must be empty")
    csr = executable(args.test_dir, "test_opencl_csr")
    native = executable(args.test_dir, "test_opencl_cg")
    for binary in (csr, native):
        if not binary.is_file():
            p.error(f"missing executable: {binary}")
    env = os.environ.copy()
    # Do not let unrelated runtime flags or injected failures change
    # qualification. Only the explicit configuration below is used.
    for key in list(env):
        if key.startswith("LIS_OPENCL"):
            del env[key]
    env.update(LIS_OPENCL="1", LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1",
               LIS_OPENCL_GMRES="1", LIS_OPENCL_DEVICE=args.device,
               LIS_OPENCL_VERBOSE="1", OMP_NUM_THREADS="1")
    if args.require_cl31:
        env["LIS_OPENCL_MIN_VERSION"] = "3.1"
    if args.spirv:
        env["LIS_OPENCL_SPIRV"] = str(args.spirv.resolve())
    results = []
    errors = []

    def run(name, binary, more=(), settings=None, expect_gpu=False):
        actual = dict(env, **(settings or {}))
        record = dict(name=name, binary=str(binary), args=list(more), settings=settings or {})
        try:
            proc = subprocess.run([str(binary), *more], env=actual, text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  timeout=args.timeout)
            log = proc.stdout
            record["returncode"] = proc.returncode
            (args.out / (name + ".log")).write_text(log, encoding="utf-8")
            if proc.returncode != 0:
                errors.append(f"{name}: exit {proc.returncode} (77 means unsupported/skip)")
            if expect_gpu and not gpu_only(log):
                errors.append(f"{name}: real GPU device diagnostics missing or CPU test device")
            if expect_gpu and args.spirv and ("trusted offline SPIR-V module selected" not in log or
                                               "SPIR-V unavailable or rejected" in log):
                errors.append(f"{name}: requested SPIR-V not selected")
        except (OSError, subprocess.TimeoutExpired) as exc:
            log = ""
            errors.append(f"{name}: {exc}")
            record["returncode"] = None
        results.append(record)
        return log

    run("policy", csr, ("--policy-only",), {"LIS_OPENCL": "0"})
    run("native-cpu", native, settings={"LIS_OPENCL": "0"})
    primitive = run("device-primitives", csr, expect_gpu=True)
    markers = (
        (args.require_cl31, "compiler -cl-std=CL3.1", "OpenCL C 3.1"),
        (args.require_subgroups, "PASS: actual subgroup DOT and paired DOT", "subgroups"),
        (args.require_command_buffer, "PASS: actual MFAMG command-buffer replay", "MFAMG command buffer"),
        (args.require_command_buffer, "PASS: actual ILU command-buffer replay in 6/6", "all six ILU command buffers"),
        (args.require_multigpu, "PASS: actual two-device CSR row partition", "multi-device CSR"),
    )
    for required, marker, name in markers:
        if required and marker not in primitive:
            errors.append(f"required capability not exercised: {name}")
    count = 7 if args.half else 6
    expected = {"CG": 2, "BiCGSTAB": count, "GMRES": count, "FGMRES": count}
    def resident(mode, settings, prefix="native-"):
        log = run(prefix + mode, native, more=("--require-resident",), settings=dict(settings, LIS_OPENCL_SPMV=mode), expect_gpu=True)
        for method, cases in expected.items():
            found = len(re.findall(r"^LIS OpenCL: resident " + method + r" certified in \d+ iterations", log, re.M))
            if found != cases:
                errors.append(f"{mode}/{method}: certified {found}, required {cases}")
        if mode == "group":
            used = len(re.findall(r"SpMV launches scalar=0 group=[1-9]\d*", log))
            if used != sum(expected.values()):
                errors.append(f"group SpMV: actual group use {used}, required {sum(expected.values())}")
        for fmt, cases in (("fp32", 3), ("fp16", 3 if args.half else 0)):
            if log.count("ILU storage " + fmt) != cases:
                errors.append(f"{prefix}{mode}: unexpected actual {fmt} storage count")
        return log

    for mode in ("scalar", "group"):
        resident(mode, {})
    if args.optimized:
        flags = {"LIS_OPENCL_" + name: "1" for name in (
            "CG_FUSED", "CG_FUSED_JACOBI", "CG_FUSED_SPMV", "CG_FAST_NRM2",
            "BICGSTAB_FUSED_RHO", "BICGSTAB_FUSED_JACOBI", "BICGSTAB_FUSED_SPMV",
            "GMRES_FUSED_NORM", "GMRES_CGS2", "GMRES_BATCH_UPDATE", "GMRES_REUSE_NORM",
            "MFAMG_FUSED_SMOOTH", "MFAMG_FUSED_RESTRICT", "ILU_COOPERATIVE",
            "PROFILE", "CONTEXT_CACHE", "TUNE_CACHE")}
        flags.update(LIS_OPENCL_COMMAND_BUFFER="0", LIS_OPENCL_TRIAL_MAXITER="0")
        optimized_primitive = run("device-primitives-optimized", csr, settings=flags, expect_gpu=True)
        if "PASS: cooperative ILU FP64/FP32/FP16 and measured dispatch counter isolation" not in optimized_primitive:
            errors.append("cooperative ILU primitive not exercised")
        for mode in ("scalar", "group", "auto", "vector"):
            settings = dict(flags, LIS_OPENCL_ILU_BATCH_LEVELS="auto",
                            LIS_OPENCL_CG_SPMV_TUNE="1" if mode == "auto" else "0")
            log = resident(mode, settings, "optimized-")
            if log.count("profile status=accepted") != sum(expected.values()):
                errors.append(f"optimized-{mode}: missing accepted profile records")
            if not args.spirv and "context cache hit" not in log:
                errors.append(f"optimized-{mode}: context cache not exercised")
            if mode == "vector" and not re.search(r"SpMV vector launches=[1-9]\d*", log):
                errors.append("optimized-vector: vector kernel not exercised")
        if not args.spirv:
            structural = run("structure-cache", native, more=("--require-resident", "--structure-cache"),
                             settings=dict(flags, LIS_OPENCL_SPMV="auto", LIS_OPENCL_CG_SPMV_TUNE="1",
                                           LIS_OPENCL_TUNE_CACHE="structure"), expect_gpu=True)
            if not structure_cache_ok(structural):
                errors.append("structure-cache: expected certified tune miss/hit/miss with changed CSR values/pattern")
    summary = dict(passed=not errors, errors=errors,
                   binary_sha256={str(csr): digest(csr), str(native): digest(native)},
                   settings={k: v for k, v in env.items() if k.startswith("LIS_OPENCL") or k == "OMP_NUM_THREADS"},
                   spirv_sha256=digest(args.spirv) if args.spirv else None,
                   required=dict(cl31=args.require_cl31, subgroups=args.require_subgroups,
                                 command_buffer=args.require_command_buffer, multigpu=args.require_multigpu,
                                 spirv=bool(args.spirv), half=args.half, optimized=args.optimized),
                   results=results)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0 if summary["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
