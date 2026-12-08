"""Repeatable small workflow baseline; not a speedup test."""
import argparse
import csv
import io
import json
import os
import pathlib
import platform
import random
import statistics
import subprocess
import time

root = pathlib.Path(__file__).parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=pathlib.Path, required=True)
parser.add_argument("--reps", type=int, default=3)
parser.add_argument("--threads", type=int, default=1)
args = parser.parse_args()
if not 1 <= args.reps <= 10 or not 1 <= args.threads <= 32:
    parser.error("invalid repetitions or threads")
args.out.mkdir(parents=True, exist_ok=True)
env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE")
binary = root/"fea_advanced"
names = subprocess.check_output([str(binary), "--list"], text=True).splitlines()
tasks = []
for name in names:
    variants = ["default"] if name in ("fea-auto-native", "elasticity-robust") else ["default","fresh"]
    sizes = [("2d", ["--dim", "2", "--side", "16"]), ("3d", ["--dim", "3", "--side", "7"])] if name.startswith("elasticity-") else [("chain512", ["--size","512"])]
    for case, opts in sizes:
        for variant in variants:
            for rep in range(args.reps):
                cmd = [str(binary),name,*opts,"--maxiter","1000"]
                if variant == "fresh":
                    cmd += ["--reuse","fresh"]
                tasks.append((name,case,variant,rep,cmd))
random.Random(20261207).shuffle(tasks)
def output(*cmd):
    try:
        return subprocess.check_output(cmd,text=True,stderr=subprocess.STDOUT).strip()
    except (OSError,subprocess.CalledProcessError) as err:
        return str(err)
meta = {"git_sha": output("git","rev-parse","HEAD"), "host":platform.platform(),
        "cpu":output("lscpu"), "compiler":output("cc","--version"),
        "threads":args.threads,"repetitions":args.reps,
        "cflags":os.environ.get("CFLAGS","unknown"),"seed":20261207}
(args.out/"metadata.json").write_text(json.dumps(meta,indent=2)+"\n")
raw = []
runs = []
for name,case,variant,rep,cmd in tasks:
    start=time.monotonic()
    p=subprocess.run(cmd,env=env,text=True,capture_output=True,timeout=120)
    wall=time.monotonic()-start
    label=f"{name}-{case}-{variant}-{rep}"
    (args.out/(label+".stderr")).write_text(p.stderr)
    (args.out/(label+".csv")).write_text(p.stdout)
    if p.returncode:
        raise RuntimeError((cmd,p.returncode,p.stderr))
    rows=list(csv.DictReader(io.StringIO(p.stdout)))
    if not rows:
        raise RuntimeError(("missing data",cmd))
    final=[r for i,r in enumerate(rows) if i+1==len(rows) or rows[i+1]["step"]!=r["step"]]
    record={"profile":name,"case":case,"variant":variant,"rep":rep,"process_wall_s":wall,
            "max_final_state_error":max(float(r["state_error"]) for r in final),
            "max_final_equilibrium":max(float(r["equilibrium"]) for r in final),
            "commands":json.dumps(cmd)}
    runs.append(record)
    raw.extend({"case":case,"variant":variant,"rep":rep,**r} for r in rows)
def write(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
write(args.out/"raw.csv",raw)
write(args.out/"runs.csv",runs)
summary=[]
for key in sorted({(r["profile"],r["case"],r["variant"]) for r in runs}):
    group=[r for r in runs if (r["profile"],r["case"],r["variant"])==key]
    wall=[r["process_wall_s"] for r in group]
    summary.append(dict(profile=key[0],case=key[1],variant=key[2],
                        runs=len(group),wall_median_s=statistics.median(wall),
                        wall_min_s=min(wall),wall_max_s=max(wall),
                        max_final_equilibrium=max(r["max_final_equilibrium"] for r in group),
                        max_final_state_error=max(r["max_final_state_error"] for r in group)))
write(args.out/"summary.csv",summary)
print(f"FEA_ADVANCED_BASELINE runs={len(runs)} configurations={len(summary)} PASS")
