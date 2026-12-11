#!/usr/bin/env python3
"""Qualify actual GPU recycling paths in an already-built LIS checkout.

No installs, builds, remote actions or benchmark claims. A skipped case,
software device, missing certificate, or silent CPU fallback cannot qualify.
"""
import argparse
from collections import Counter
import json
import math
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
        prefix = "" if precision == "fp64" else "FP32 "
        counts = re.findall(r"LIS OpenCL: " + prefix + r"multi-device CSR SpMV completed devices=(\d+) ", log)
        if not counts or any(int(n) != devices for n in counts):
            errors.append("actual requested multi-device partition not witnessed")
    if cache and log.count("LIS OpenCL: exact recycle cache hit count=") != 2:
        errors.append("expected two exact cache hits in the four-solve sequence")
    return errors


def bounded_number(token, limit):
    try:
        value=float(token)
        return math.isfinite(value) and 0<=value<=limit
    except (ValueError,TypeError):
        return False


def audit_native(log, status, kind, storage="fp64", lanes=1):
    """Strict physical-GPU qualification of native experimental fixtures."""
    errors=[]
    if status != 0:errors.append(f"process exit {status}")
    if not gpu_only(log):errors.append("physical GPU evidence missing")
    if kind in ("packed","refresh"):
        count=12 if kind=="packed" else 10
        rows=re.findall(r"^NATIVE_ISAI rows=(\d+) scaled=(\d+) rhs=(\d+) iterations=(\d+) residual=(\S+) certification=(\d+)$",log,re.M)
        if len(rows)!=count or any(int(n)<=0 or scaled not in ("0","1") or
            int(rhs)>2 or int(it)<=0 or cert!="1" or not bounded_number(res,1e-8)
            for n,scaled,rhs,it,res,cert in rows):
            errors.append("invalid independent physical residual or solve witness")
    if kind=="packed":
        if len(re.findall(r"^NATIVE_ISAI ",log,re.M))!=12 or log.count("resident FGMRES certified")!=12:
            errors.append("missing native solve certificates")
        if log.count(f"native ISAI storage={storage} lanes={lanes} ")!=12:
            errors.append("wrong storage or lanes")
        counters=re.findall(r"native ISAI applications=(\d+) spmv_launches=(\d+)",log)
        if len(counters)!=12 or any(int(a)<=0 or int(b)!=2*int(a) for a,b in counters):
            errors.append("missing inverse application witnesses")
        if "trial rejected" in log:errors.append("unexpected fallback")
    elif kind=="refresh":
        required={"resident FGMRES certified":10,"exact ISAI cache hit":3,
                  "ISAI numeric refresh accepted":2,"ISAI numeric refresh rejected; rebuilding":2}
        if storage=="fp64":required["ISAI device refresh accepted; inverse values resident"]=2
        else:required["ISAI device refresh accepted; inverse values resident"]=0
        if len(re.findall(r"^NATIVE_ISAI ",log,re.M))!=10 or any(log.count(k)!=v for k,v in required.items()):
            errors.append("missing refresh or certification evidence")
        counters=re.findall(r"native ISAI applications=(\d+) spmv_launches=(\d+)",log)
        if log.count(f"native ISAI storage={storage} lanes={lanes} ")!=10 or len(counters)!=10 or any(
            int(a)<=0 or int(b)!=2*int(a) for a,b in counters):
            errors.append("missing refresh inverse application or storage witness")
        if "trial rejected" in log:errors.append("unexpected refresh fallback")
    elif kind=="recycle":
        required={"resident FGCRO-DR certified":8,"resident GCRO-DR certified":0,
                  "FGCRO-DR trial rejected":1,"exact ISAI cache hit":3,
                  "combined ISAI/recycle cache candidate":7,"exact recycle cache hit count=":6}
        if len(re.findall(r"^RECYCLE_ISAI ",log,re.M))!=9 or any(log.count(k)!=v for k,v in required.items()):
            errors.append("missing combined recycling or expected rejection evidence")
        if log.count(f"native ISAI storage={storage} lanes=1 ")!=4 or log.count("native ISAI storage=fp16 lanes=4 ")!=4:
            errors.append("missing recycling storage change evidence")
        rows=re.findall(r"^RECYCLE_ISAI step=(\d+) certification=(\d+) recycle_hits=(\d+) residual=(\S+) orth=(\S+) relation=(\S+)$",log,re.M)
        hits=[0,1,0,1,1,1,1,0,0]
        if len(rows)!=9 or any(int(step)!=i or int(cert)!=int(i!=7) or int(hit)!=hits[i] or
            not bounded_number(res,1e-10) or not bounded_number(orth,1e-8) or not bounded_number(rel,1e-8)
            for i,(step,cert,hit,res,orth,rel) in enumerate(rows)):
            errors.append("invalid recycling residual, orthogonality, relation or expected fallback")
        counters=re.findall(r"native ISAI applications=(\d+) spmv_launches=(\d+)",log)
        if len(counters)!=8 or any(int(a)<=0 or int(b)!=2*int(a) for a,b in counters):
            errors.append("missing combined inverse application witnesses")
        if log.count("ISAI device refresh accepted; inverse values resident")!=int(storage=="fp64") or log.count("ISAI numeric refresh accepted")!=1:
            errors.append("missing combined refresh evidence")
    elif kind=="block":
        if log.count("block SpMM completed rows=7")!=7 or len(re.findall(r"^BLOCK_SPMM .* PASS$",log,re.M))!=8:
            errors.append("missing actual block products or alias fallback")
        widths=re.findall(r"^BLOCK_SPMM rhs=(\d+) PASS$",log,re.M)
        if list(map(int,widths))!=[2,3,4,5,16,32,5] or log.count("BLOCK_SPMM alias fallback PASS")!=1:
            errors.append("wrong block width sequence or alias fallback")
    elif kind=="pencil":
        if log.count("block SpMM completed rows=6 rhs=6")!=4 or any(
            not re.search(r"^BLOCK_PENCIL kind="+k+r" positive="+n+r" .* PASS$",log,re.M)
            for k,n in (("frequency","6"),("buckling","4"))):
            errors.append("missing original-pencil certificates")
        rows=re.findall(r"^BLOCK_PENCIL kind=(frequency|buckling) positive=(\d+) residual=(\S+) orth=(\S+) PASS$",log,re.M)
        if [(k,n) for k,n,_,_ in rows]!=[("frequency","6"),("buckling","4")] or any(
            not bounded_number(r,1e-11) or not bounded_number(o,1e-11) for _,_,r,o in rows):
            errors.append("invalid physical pencil residual or metric orthogonality")
    else:errors.append("unknown native qualification case")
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
    packed=gpu+("NATIVE_ISAI rows=12 scaled=0 rhs=0 iterations=3 residual=1e-10 certification=1\n"
                "LIS OpenCL: resident FGMRES certified in 3 iterations\n"
                "LIS OpenCL: native ISAI storage=bf16 lanes=4 local=4\n"
                "LIS OpenCL: native ISAI applications=3 spmv_launches=6\n")*12
    cases += [(not audit_native(packed,0,"packed","bf16",4),"BF16 native witness"),
              (bool(audit_native(packed.replace("type=GPU","type=CPU"),0,"packed","bf16",4)),"native software rejected"),
              (bool(audit_native(packed,0,"packed","fp16",4)),"wrong storage rejected"),
              (bool(audit_native(packed.replace("launches=6","launches=5"),0,"packed","bf16",4)),"wrong inverse launches rejected"),
              (bool(audit_native(packed,1,"packed","bf16",4)),"native exit failure rejected"),
              (bool(audit_native(packed.replace("residual=1e-10","residual=nan"),0,"packed","bf16",4)),"nonfinite residual rejected"),
              (bool(audit_native(packed.replace("residual=1e-10","residual=1e-3"),0,"packed","bf16",4)),"large residual rejected"),
              (bool(audit_native(packed.replace("certification=1","certification=0"),0,"packed","bf16",4)),"false solve witness rejected"),
              (bool(audit_native(gpu,0,"pencil")),"missing pencil evidence rejected")]
    for ok, label in cases:
        print(("PASS" if ok else "FAIL")+": "+label)
    return 0 if all(ok for ok, _ in cases) else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--test-dir", type=Path, default=Path("test"), help="serial test binaries")
    p.add_argument("--native-isai",type=Path,help="optional compiled test_opencl_native_isai executable")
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
    native=a.native_isai.resolve() if a.native_isai else None
    for binary in (serial, mpi, native):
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
    if native:
        def run_native(name,kind,flag,settings,storage="fp64",lanes=1):
            cmd=[str(native)]+([flag] if flag else [])
            settings=dict(settings,LIS_OPENCL_PRECISION="fp64",LIS_OPENCL_GMRES="1",
                          LIS_OPENCL_ADAPTIVE="0",LIS_OPENCL_TRIAL_MAXITER="0",
                          LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=storage,
                          LIS_OPENCL_ILU_NATIVE_ISAI_LANES=str(lanes),OMP_DYNAMIC="FALSE")
            path=a.out/(name+".log")
            status=None;problem=None;started=time.monotonic()
            try:
                with path.open("wb") as stream:
                    status=subprocess.run(cmd,env=dict(env,**settings),stdout=stream,
                                          stderr=subprocess.STDOUT,timeout=a.timeout).returncode
            except (OSError,subprocess.TimeoutExpired) as exc:problem=str(exc)
            log=path.read_text(encoding="utf-8",errors="replace") if path.is_file() else ""
            errors=audit_native(log,status,kind,storage,lanes)
            if problem:errors.append(problem)
            records.append(dict(name=name,command=cmd,settings=settings,exit_code=status,
                                elapsed_s=time.monotonic()-started,log=path.name,
                                log_sha256=digest(path) if path.is_file() else None,
                                errors=errors,passed=not errors))
            print(("PASS" if not errors else "FAIL")+": "+name,flush=True)
        for storage in ("fp64","fp32","fp16","bf16"):
            for lanes in (1,4,16):
                run_native(f"native-{storage}-{lanes}","packed","",
                           {"LIS_OPENCL_ILU_NATIVE_ISAI":"1"},storage,lanes)
            run_native("refresh-"+storage,"refresh","--refresh",
                       {"LIS_OPENCL_ILU_NATIVE_ISAI":"1","LIS_OPENCL_ISAI_CACHE":"1",
                        "LIS_OPENCL_CONTEXT_CACHE":"1","LIS_OPENCL_ISAI_REFRESH":"1",
                        "LIS_OPENCL_ISAI_REFRESH_DEVICE":"1","LIS_OPENCL_ISAI_BUILD_THREADS":"2"},storage,4)
        for storage in ("fp64","bf16"):
            run_native("combined-"+storage,"recycle","--recycle-isai",
                       {"LIS_OPENCL_ILU_NATIVE_ISAI":"1","LIS_OPENCL_ISAI_CACHE":"1",
                        "LIS_OPENCL_RECYCLE_ISAI":"1","LIS_OPENCL_RECYCLE_CACHE":"1",
                        "LIS_OPENCL_CONTEXT_CACHE":"1","LIS_OPENCL_ISAI_REFRESH":"1",
                        "LIS_OPENCL_ISAI_REFRESH_MAX_PCT":"100","LIS_OPENCL_ISAI_REFRESH_DEVICE":"1",
                        "LIS_OPENCL_ISAI_BUILD_THREADS":"2"},storage,1)
        for kind,flag in (("block","--block-spmm"),("pencil","--pencil")):
            run_native("native-"+kind,kind,flag,{"LIS_OPENCL_BLOCK_SPMM":"1","LIS_OPENCL_GENERIC_SPMV":"0"})
    summary = dict(passed=all(r["passed"] for r in records), device=a.device,
                   multi_devices=ordinals, mpi_device=a.mpi_device if mpi else None,
                   binaries={str(b): digest(b) for b in (serial, mpi, native) if b is not None},
                   cases=records, untested=[x for x, present in
                    (("physical serial multi-device", ordinals), ("physical MPI", mpi), ("native ISAI and block fixtures",native)) if not present])
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    print("Qualification of requested cases: "+("PASS" if summary["passed"] else "FAIL"))
    return 0 if summary["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
