#!/usr/bin/env python3
"""Run separate-process, randomized-order ILUTP mode comparisons on Linux."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import random
import resource
import statistics
import subprocess
import sys
import time

FIELDS = ["matrix", "sha256", "rep", "md", "mode", "threads", "rc",
          "process_s", "peak_rss_kib", "n", "nnz", "fill", "setup_s",
          "first_apply_s", "warm_apply_s", "refresh_s", "sequence_s",
          "max_residual", "max_forward_error"]
METRICS = ["process_s", "peak_rss_kib", "setup_s", "first_apply_s",
           "warm_apply_s", "refresh_s", "sequence_s"]

def limit_memory(mib):
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    cap = min([mib*1024**2] + [v for v in (soft, hard) if v != resource.RLIM_INFINITY])
    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))

def hash_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

def one(args, matrix, digest, rep, mode, threads, out):
    row = dict(matrix=matrix.name, sha256=digest, rep=rep, md=args.md,
               mode=mode, threads=threads, rc="timeout")
    stem = f"{matrix.stem}-r{rep}-m{mode}-t{threads}"
    log = out / (stem + ".log")
    rss = out / (stem + ".rss")
    cmd = ["/usr/bin/time", "-f", "%M", "-o", str(rss), str(args.bench.resolve()),
           str(matrix.resolve()), str(mode), str(args.md),
           str(args.applies), str(args.fill_limit)]
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               OMP_PROC_BIND="close", OMP_PLACES="cores")
    start = time.monotonic()
    with log.open("w") as f:
        try:
            # GNU time launches the benchmark; kill the whole process group
            # on deadline, not just the timing wrapper.
            with subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT,
                                  env=env, start_new_session=True,
                                  preexec_fn=lambda: limit_memory(args.memory_mib)) as p:
                try:
                    row["rc"] = p.wait(timeout=args.timeout)
                except subprocess.TimeoutExpired:
                    import signal
                    try:
                        os.killpg(p.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    p.wait()
        except (OSError, subprocess.SubprocessError) as err:
            row["rc"] = "launch_error"
            f.write(str(err)+"\n")
    row["process_s"] = time.monotonic()-start
    if rss.exists():
        try:
            row["peak_rss_kib"] = int(rss.read_text().splitlines()[-1])
        except (ValueError, IndexError):
            pass
    if row["rc"] == 0:
        try:
            lines = log.read_text().splitlines()
            b = [v.split(",") for v in lines if v.startswith("BENCH,")]
            seq = [v.split(",") for v in lines if v.startswith("SEQ,")]
            if len(b)!=1 or len(seq)!=3 or len(b[0])!=12:
                raise ValueError("missing benchmark records")
            if list(map(int,b[0][1:4])) != [args.md,mode,threads]:
                raise ValueError("configuration mismatch")
            if any(len(s)!=9 or list(map(int,s[1:4])) != [args.md,mode,threads]
                   for s in seq) or sorted(int(s[4]) for s in seq)!=[0,1,2]:
                raise ValueError("invalid sequence records")
            row.update(zip(["n","nnz","fill"],map(int,b[0][4:7])))
            row.update(zip(["setup_s","first_apply_s","warm_apply_s","refresh_s",
                            "sequence_s"],map(float,b[0][7:12])))
            row["max_residual"]=max(float(s[7]) for s in seq)
            row["max_forward_error"]=max(float(s[8]) for s in seq)
            if any(not math.isfinite(float(row[k])) or float(row[k])<0
                   for k in METRICS+["max_residual","max_forward_error"]):
                raise ValueError("nonfinite or missing metric")
            if row["max_residual"]>1e-8:
                raise ValueError("failed physical residual")
        except (ValueError, KeyError, IndexError) as err:
            row["rc"]="invalid_output"
            print(stem,err,flush=True)
    print(f"{stem}: rc={row['rc']} wall={row['process_s']:.3f}s",flush=True)
    return row

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrices",nargs="+",type=Path)
    p.add_argument("--bench",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--threads",nargs="+",type=int,default=[1,2,4,8])
    p.add_argument("--modes",nargs="+",type=int,choices=[1,2,3,4],default=[1,2,3,4])
    p.add_argument("--md",type=int,choices=[1,2],default=2)
    p.add_argument("--reps",type=int,default=3)
    p.add_argument("--applies",type=int,default=50)
    p.add_argument("--fill-limit",type=int,default=10000000)
    p.add_argument("--memory-mib",type=int,default=4096)
    p.add_argument("--timeout",type=float,default=90)
    args=p.parse_args()
    if not sys.platform.startswith("linux") or not args.bench.is_file():
        p.error("Linux and existing benchmark executable required")
    if (not 1<=args.reps<=10 or not 1<=args.applies<=10000
        or not 1<=args.fill_limit<=2147483647 or not 16<=args.memory_mib<=sys.maxsize//1024**2
        or not math.isfinite(args.timeout) or args.timeout<=0
        or any(t<1 or t>64 for t in args.threads) or len(set(args.threads))!=len(args.threads) or len(set(args.modes))!=len(args.modes)
        or any(not m.is_file() for m in args.matrices)
        or len({m.stem for m in args.matrices})!=len(args.matrices)):
        p.error("invalid limits, duplicate matrix names or missing files")
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    meta={"platform":platform.platform(),"logical_cpus":os.cpu_count(),
          "affinity_cpus":len(os.sched_getaffinity(0)),"settings":vars(args)}
    for label,cmd in [("cpu",["lscpu"]),("compiler",["cc","--version"]),
                      ("git_sha",["git","rev-parse","HEAD"])]:
        try:
            meta[label]=subprocess.check_output(cmd,text=True,stderr=subprocess.STDOUT)
        except (OSError,subprocess.CalledProcessError):
            meta[label]="unavailable"
    (out/"metadata.json").write_text(json.dumps(meta,default=str,indent=2))
    rows=[]
    with (out/"raw.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=FIELDS)
        writer.writeheader()
        for matrix in args.matrices:
            digest=hash_file(matrix)
            for rep in range(1,args.reps+1):
                configs=list(itertools.product(args.modes,args.threads))
                random.Random(20261206+rep).shuffle(configs)
                for mode,threads in configs:
                    row=one(args,matrix,digest,rep,mode,threads,out)
                    writer.writerow(row);f.flush();rows.append(row)
    summary=[]
    for matrix,mode,threads in itertools.product(args.matrices,args.modes,args.threads):
        group=[r for r in rows if r["matrix"]==matrix.name and r["mode"]==mode and r["threads"]==threads]
        ok=[r for r in group if r["rc"]==0]
        record=dict(matrix=matrix.name,mode=mode,threads=threads,successes=len(ok),attempts=len(group))
        # Do not publish a success-only median for incomplete groups.
        if len(ok)==args.reps:
            for k in METRICS:
                v=[r[k] for r in ok]
                record.update({k+"_median":statistics.median(v),k+"_min":min(v),k+"_max":max(v)})
            record["max_residual"]=max(r["max_residual"] for r in ok)
            record["max_forward_error"]=max(r["max_forward_error"] for r in ok)
        summary.append(record)
    fields=["matrix","mode","threads","successes","attempts"]+[k+"_"+s for k in METRICS for s in ("median","min","max")]+["max_residual","max_forward_error"]
    with (out/"summary.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(summary)
    print((out/"summary.csv").read_text(),flush=True)
    return 0 if all(r["rc"]==0 for r in rows) else 1

if __name__=="__main__":
    sys.exit(main())
