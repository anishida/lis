#!/usr/bin/env python3
"""Qualify actual GPU recycling paths in an already-built LIS checkout.

No installs, builds, remote actions or benchmark claims. A skipped case,
software device, missing certificate, or silent CPU fallback cannot qualify.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

from qualify_opencl import digest, executable, gpu_only

SERIAL_CERT = re.compile(
    r"LIS OpenCL: resident (GCRO-DR|FGCRO-DR) certified in \d+ iterations recycle=\d+ updates=\d+")
MPI_CERT = re.compile(
    r"LIS OpenCL: MPI resident (GCRO-DR|FGCRO-DR) certified rank=(\d+) iterations=\d+([^\r\n]*)")
METHODS = ("GCRO-DR", "FGCRO-DR")


def partition_errors(log, precision, devices):
    """Require completed partitioned SpMV of the requested arithmetic type.

    This evidence check is also used by software-device CI; only audit()
    additionally requires physical GPU diagnostics and solve certificates.
    Mixed recycling uses the FP32 partitioned inner operator.
    """
    if precision not in ("fp64", "fp32", "mixed") or devices < 2:
        return ["invalid partition qualification request"]
    prefix = "" if precision == "fp64" else "FP32 "
    counts = re.findall(r"^LIS OpenCL: " + prefix +
                        r"multi-device CSR SpMV completed devices=(\d+) rows=[1-9]\d*$", log, re.M)
    if not counts or any(int(n) != devices for n in counts):
        return ["actual requested multi-device partition not witnessed"]
    return []


def audit(log, status, expected, precision="fp64", mpi=False, devices=0, cache=False, cpu=False):
    """Return all evidence failures; never infer GPU success from exit code."""
    errors = []
    if status != 0:
        errors.append(f"process exit {status}")
    serial = SERIAL_CERT.findall(log)
    ranks = MPI_CERT.findall(log)
    if cpu:
        if serial or ranks:
            errors.append("unexpected GPU certificate in CPU reference")
        return errors
    if not gpu_only(log):
        errors.append("physical GPU type diagnostics missing or non-GPU device")
    if mpi:
        got = Counter((method, int(rank)) for method, rank, _ in ranks)
        want = Counter({(method, rank): count // 2 for method, count in expected.items()
                        for rank in (0, 1)})
        if got != want or serial:
            errors.append(f"unexpected MPI certificates: {dict(got)}")
        for _, _, suffix in ranks:
            if precision == "fp64":
                if "(FP32)" in suffix or "(mixed)" in suffix:
                    errors.append("unexpected reduced precision in FP64 run")
                    break
            elif ("(FP32)" if precision == "fp32" else "(mixed)") not in suffix:
                errors.append("wrong or missing MPI precision witness")
                break
    else:
        if Counter(serial) != Counter(expected) or ranks:
            errors.append(f"unexpected serial certificates: {dict(Counter(serial))}")
        if precision != "fp64" and log.count("LIS OpenCL: FP32 recycle correction ") < sum(expected.values()):
            errors.append("missing binary32 inner-correction witnesses")
    if devices:
        errors.extend(partition_errors(log, precision, devices))
    if cache and log.count("LIS OpenCL: exact recycle cache hit count=") != 2:
        errors.append("expected two exact cache hits in the four-solve sequence")
    return errors


def self_test():
    gpu = "LIS OpenCL: device type=GPU vendor=test name=card driver=1\n"
    s = "LIS OpenCL: resident GCRO-DR certified in 3 iterations recycle=1 updates=1\n"
    f = s.replace("GCRO-DR", "FGCRO-DR")
    expected = {"GCRO-DR": 1, "FGCRO-DR": 1}
    cases = [
        (not audit(gpu+s+f, 0, expected), "serial witness"),
        (bool(audit(gpu+s, 0, expected)), "missing certification rejected"),
        (bool(audit((gpu+s+f).replace("type=GPU", "type=CPU"), 0, expected)), "software rejected"),
        (bool(audit(gpu+s+f, 0, expected, precision="mixed")), "missing precision evidence rejected"),
        (bool(audit(gpu+s+f, 0, expected, devices=2)), "missing partition evidence rejected"),
        (not audit(gpu+s+f+"LIS OpenCL: multi-device CSR SpMV completed devices=2 rows=12\n",
                   0, expected, devices=2), "partition witnessed"),
        (bool(audit(gpu+s+f, 1, expected)), "failed process rejected"),
        (bool(audit(gpu+s, 0, {}, cpu=True)), "CPU reference certificate rejected"),
    ]
    mpi = gpu + "".join(
        f"LIS OpenCL: MPI resident {m} certified rank={r} iterations=3 (mixed) halo=2 local_devices=1\n"
        for m in METHODS for r in (0, 1))
    exp = {m: 2 for m in METHODS}
    cases += [(not audit(mpi, 0, exp, precision="mixed", mpi=True), "MPI two-rank witness"),
              (bool(audit(mpi.replace("rank=1", "rank=0"), 0, exp, precision="mixed", mpi=True)),
               "missing rank rejected")]
    for precision in ("fp64", "fp32", "mixed"):
        prefix = "" if precision == "fp64" else "FP32 "
        marker = f"LIS OpenCL: {prefix}multi-device CSR SpMV completed devices=2 rows=12\n"
        cases += [(not partition_errors(marker, precision, 2), f"{precision} partition witnessed"),
                  (bool(partition_errors("", precision, 2)), f"{precision} missing partition rejected"),
                  (bool(partition_errors(marker.replace("devices=2", "devices=1"), precision, 2)),
                   f"{precision} single device rejected"),
                  (bool(partition_errors(marker + marker.replace("devices=2", "devices=3"), precision, 2)),
                   f"{precision} inconsistent partition rejected"),
                  (bool(partition_errors(marker.replace("FP32 ", "") if prefix else
                                         marker.replace("LIS OpenCL: ", "LIS OpenCL: FP32 "), precision, 2)),
                   f"{precision} wrong precision partition rejected")]
    for ok, label in cases:
        print(("PASS" if ok else "FAIL")+": "+label)
    return 0 if all(ok for ok, _ in cases) else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--test-dir", type=Path, default=Path("test"), help="serial test binaries")
    p.add_argument("--mpi-test-dir", type=Path, help="separate MPI build containing test_opencl_mpi")
    p.add_argument("--mpirun", default="mpirun")
    p.add_argument("--mpi-device", default="local-rank", help="0 permits two ranks on one GPU")
    p.add_argument("--device", default="0")
    p.add_argument("--devices", help="require actual serial partitioned SpMV on distinct ordinals, e.g. 0,1")
    p.add_argument("--out", type=Path)
    p.add_argument("--timeout", type=int, default=600)
    p.add_argument("--self-test", action="store_true", help="exercise the evidence parser without hardware")
    a = p.parse_args()
    if a.self_test:
        return self_test()
    if a.timeout <= 0 or a.out is None:
        p.error("--out and a positive timeout are required")
    if a.devices:
        if not re.fullmatch(r"\d+(,\d+)+", a.devices):
            p.error("--devices must contain at least two comma-separated ordinals")
        ordinals = [int(x) for x in a.devices.split(",")]
        if len(set(ordinals)) != len(ordinals) or len(ordinals) > 16:
            p.error("device ordinals must be distinct; maximum 16")
    else:
        ordinals = []
    serial = executable(a.test_dir, "test_opencl_cg")
    mpi = executable(a.mpi_test_dir, "test_opencl_mpi") if a.mpi_test_dir else None
    for binary in (serial, mpi):
        if binary is not None and not binary.is_file():
            p.error(f"missing executable: {binary}")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    env = {k: v for k, v in os.environ.items() if not k.startswith("LIS_OPENCL")}
    env.update(LIS_OPENCL="1", LIS_OPENCL_RECYCLE="1", LIS_OPENCL_VERBOSE="1",
               LIS_OPENCL_DEVICE=a.device, OMP_NUM_THREADS="1")
    records = []

    def run(name, binary, flag, expected, precision="fp64", settings=None,
            is_mpi=False, count=0, cache=False, cpu=False):
        settings = dict(settings or {})
        settings["LIS_OPENCL_PRECISION"] = precision
        if is_mpi:
            settings.update(LIS_OPENCL_MPI_RECYCLE="1", LIS_OPENCL_DEVICE=a.mpi_device)
            cmd = [a.mpirun, "-n", "2", str(binary), flag]
        else:
            cmd = [str(binary), flag] + ([] if cpu else ["--require-resident"])
        if cpu:
            settings["LIS_OPENCL"] = "0"
        path = a.out / (name+".log")
        status = None
        problem = None
        started = time.monotonic()
        try:
            with path.open("wb") as stream:
                status = subprocess.run(cmd, env=dict(env, **settings), stdout=stream,
                                        stderr=subprocess.STDOUT, timeout=a.timeout).returncode
        except (OSError, subprocess.TimeoutExpired) as exc:
            problem = str(exc)
        log = path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""
        errors = audit(log, status, expected, precision, is_mpi, count, cache, cpu)
        if problem:
            errors.append(problem)
        records.append(dict(name=name, command=cmd, settings=settings, expected=expected,
                            exit_code=status, elapsed_s=time.monotonic()-started,
                            log=path.name, log_sha256=digest(path) if path.is_file() else None,
                            errors=errors, passed=not errors))
        print(("PASS" if not errors else "FAIL")+": "+name, flush=True)

    both = {m: 4 for m in METHODS}
    run("serial-fp64", serial, "--recycle", {"GCRO-DR": 4, "FGCRO-DR": 6})
    run("serial-factors", serial, "--recycle-factors", both)
    run("serial-mfamg", serial, "--recycle-mfamg", both)
    run("serial-cache", serial, "--recycle-cache", {"FGCRO-DR": 4}, cache=True,
        settings={"LIS_OPENCL_RECYCLE_CACHE": "1", "LIS_OPENCL_CONTEXT_CACHE": "1"})
    for precision in ("fp32", "mixed"):
        run("serial-"+precision, serial, "--recycle-"+precision, both, precision)
    run("serial-cpu-reference", serial, "--recycle", {}, cpu=True)
    if ordinals:
        for precision in ("fp64", "fp32", "mixed"):
            flag = "--recycle" if precision == "fp64" else "--recycle-"+precision
            expected = {"GCRO-DR": 4, "FGCRO-DR": 6} if precision == "fp64" else both
            run("multi-"+precision, serial, flag, expected, precision, count=len(ordinals),
                settings={"LIS_OPENCL_DEVICES": a.devices, "LIS_OPENCL_DEVICE": str(ordinals[0])})
    if mpi:
        for precision in ("fp64", "fp32", "mixed"):
            flag = "--recycle" if precision == "fp64" else "--recycle-"+precision
            run("mpi-"+precision, mpi, flag, {m: 8 for m in METHODS}, precision, is_mpi=True)
        run("mpi-cpu-reference", mpi, "--recycle", {}, is_mpi=True, cpu=True)
    summary = dict(passed=all(r["passed"] for r in records), device=a.device,
                   multi_devices=ordinals, mpi_device=a.mpi_device if mpi else None,
                   binaries={str(b): digest(b) for b in (serial, mpi) if b is not None},
                   cases=records, untested=[x for x, present in
                    (("physical serial multi-device", ordinals), ("physical MPI", mpi)) if not present])
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    print("Qualification of requested cases: "+("PASS" if summary["passed"] else "FAIL"))
    return 0 if summary["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
