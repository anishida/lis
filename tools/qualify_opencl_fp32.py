#!/usr/bin/env python3
"""Qualify real-GPU FP32/mixed LIS builds; no installs or extra packages.

A passing software runtime, absent optional capability or CPU fallback is
not proof of physical GPU qualification. Store raw logs and binary hashes.
"""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from qualify_opencl import digest, executable, gpu_only

def certifications(log, methods, precision, count):
    label = {"fp32": "FP32", "mixed": "mixed"}[precision]
    return all(len(re.findall(r"^LIS OpenCL: resident " + method +
               r" certified in [1-9]\d* iterations \(" + label + r"\)$", log, re.M)) == count
               for method in methods)

def positive(log, field):
    return any(int(x) > 0 for x in re.findall(re.escape(field) + r"=(\d+)", log))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--test-dir", type=Path, default=Path("test"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--device", default="0")
    p.add_argument("--devices", help="explicit multi-device list; require actual partitioned SpMV")
    p.add_argument("--require-subgroups", action="store_true")
    p.add_argument("--require-command-buffer", action="store_true")
    p.add_argument("--spirv", type=Path, help="trusted generated FP32 module; require actual IL selection")
    p.add_argument("--timeout", type=int, default=600)
    a = p.parse_args()
    if a.timeout <= 0 or (a.spirv and not a.spirv.is_file()):
        p.error("invalid timeout or missing IL")
    binaries = {name: executable(a.test_dir, name) for name in
                ("test_opencl_fp32", "test_opencl_fp32_krylov_native", "test_opencl_fp32_precon_native")}
    for path in binaries.values():
        if not path.is_file():
            p.error(f"missing executable: {path}")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    env = {k:v for k,v in os.environ.items() if not k.startswith("LIS_OPENCL")}
    env.update(LIS_OPENCL="1", LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1",
               LIS_OPENCL_GMRES="1", LIS_OPENCL_DEVICE=a.device,
               LIS_OPENCL_VERBOSE="1", OMP_NUM_THREADS="1")
    if a.spirv:
        env["LIS_OPENCL_FP32_SPIRV"] = str(a.spirv.resolve())
    errors, records = [], []
    def run(name, binary, more=(), settings=None, expect_gpu=True):
        settings = settings or {}
        log_path = a.out / (name+".log")
        status = None
        try:
            with log_path.open("wb") as stream:
                proc = subprocess.run([str(binaries[binary]), *more], env=dict(env, **settings),
                                      stdout=stream, stderr=subprocess.STDOUT, timeout=a.timeout)
            status = proc.returncode
        except (OSError, subprocess.TimeoutExpired) as exc:
            errors.append(f"{name}: {exc}")
        log = log_path.read_text(encoding="utf-8", errors="replace") if log_path.is_file() else ""
        if status != 0:
            errors.append(f"{name}: exit {status}")
        if expect_gpu and not gpu_only(log):
            errors.append(f"{name}: GPU type diagnostics missing or non-GPU device")
        if expect_gpu and a.spirv and ("FP32 trusted offline SPIR-V selected" not in log or
                                     "FP32 SPIR-V unavailable or rejected" in log):
            errors.append(f"{name}: actual FP32 IL selection not confirmed")
        records.append(dict(name=name, binary=binary, arguments=list(more), settings=settings, returncode=status))
        return log
    primitive, native, precon = binaries
    run("cpu", native, settings={"LIS_OPENCL":"0"}, expect_gpu=False)
    for mode in ("scalar", "group", "tune"):
        run("primitive-"+mode, primitive, ("--require-device",), {"LIS_OPENCL_FP32_SPMV":mode})
    for precision in ("fp32", "mixed"):
        log = run(precision, native, ("--require-resident",), {"LIS_OPENCL_PRECISION":precision})
        if not certifications(log, ("CG","BiCGSTAB","GMRES","FGMRES"), precision, 2):
            errors.append(f"{precision}: missing 8 mode-specific certifications")
    log = run("mixed-preconditioners", precon, ("--require-resident",), {"LIS_OPENCL_PRECISION":"mixed"})
    if not certifications(log, ("BiCGSTAB","GMRES","FGMRES"), "mixed", 4):
        errors.append("mixed-preconditioners: missing 12 mode-specific certifications")
    log = run("missing-device", native, settings={"LIS_OPENCL_PRECISION":"mixed","LIS_OPENCL_DEVICE":"999999"}, expect_gpu=False)
    if re.search(r"^LIS OpenCL: resident .* certified",log,re.M):
        errors.append("missing-device: unexpected certification")
    if a.require_subgroups:
        log=run("subgroups",primitive,("--require-device",),{"LIS_OPENCL_FP32_REDUCE":"subgroup"})
        if not positive(log,"FP32 subgroup calls"):
            errors.append("required subgroup kernels not exercised")
    if a.require_command_buffer:
        log=run("command-buffer",primitive,("--require-device",),{"LIS_OPENCL_FP32_COMMAND_BUFFER":"1"})
        if not positive(log,"FP32 command records") or not positive(log,"replays"):
            errors.append("required command-buffer replay not exercised")
    if a.devices:
        log=run("multi-device",native,("--require-resident",),{"LIS_OPENCL_PRECISION":"mixed","LIS_OPENCL_DEVICES":a.devices})
        if not certifications(log,("CG","BiCGSTAB","GMRES","FGMRES"),"mixed",2) or "FP32 multi-device CSR SpMV completed" not in log:
            errors.append("required multi-device kernels not exercised")
    summary=dict(passed=not errors,errors=errors,records=records,
                 binary_sha256={k:digest(v) for k,v in binaries.items()},
                 settings={k:v for k,v in env.items() if k.startswith("LIS_OPENCL") or k=="OMP_NUM_THREADS"},
                 spirv_sha256=digest(a.spirv) if a.spirv else None,
                 required=dict(subgroups=a.require_subgroups,command_buffer=a.require_command_buffer,devices=a.devices))
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary,indent=2))
    return 0 if summary["passed"] else 1

if __name__=="__main__":
    sys.exit(main())
