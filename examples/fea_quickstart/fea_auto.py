#!/usr/bin/env python3
"""Bounded, opt-in fallback for fea_bench (Linux, standard library only).

Each attempt runs in a fresh process. RLIMIT_AS limits virtual address
space, not RSS. It does not impose a cgroup-wide memory limit.
"""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

RETRY = 10  # numerical breakdown, maxiter or failed independent residual
EXHAUSTED = 10
LIMIT = 11
FATAL = 12

def plan(geometry, policy="default", operator=None):
    if policy == "fea-memory-budget":
        # Explicit algebraic assumption, not inference from input metadata.
        # Tiers are heuristic; actual virtual/RSS costs depend on the matrix.
        if operator == "spd":
            return ("spd", "spd-ssor", "spd-amg") + (("elasticity",) if geometry else ())
        if operator == "general":
            return ("general-low-memory", "general", "general-fp32", "ilutp-light", "ilutp")
        raise ValueError("memory policy requires explicit operator class")
    # No SPD inference. MFAMG is opt-in via a supplied geometry map.
    first = ("elasticity", "contact-penalty") if geometry else ("general",)
    return first + ("ilutp-light", "ilutp", "ilutp-strong", "ilutp-max")

def memory_limit(nbytes):
    # Do not raise a limit inherited from the shell/container.
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    bounds = [nbytes] + [v for v in (soft, hard) if v != resource.RLIM_INFINITY]
    cap = min(bounds)
    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))

def emit(**event):
    print(json.dumps(event, sort_keys=True), file=sys.stderr, flush=True)

def run(args):
    deadline = time.monotonic() + args.timeout
    stages = plan(args.geometry, getattr(args, "policy", "default"),
                  getattr(args, "operator", None))[:args.max_attempts]
    for number, stage in enumerate(stages, 1):
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            emit(event="timeout", attempt=number, profile=stage)
            return LIMIT
        cmd = [str(args.bench.resolve()), str(args.matrix), stage]
        if stage in ("elasticity", "contact-penalty"):
            cmd.append(str(args.geometry))
        env = dict(os.environ, OMP_NUM_THREADS="1")
        start = time.monotonic()
        try:
            # preexec_fn is safe here: this launcher is single-threaded.
            result = subprocess.run(
                cmd, env=env, text=True, capture_output=True,
                errors="replace", timeout=remaining, check=False,
                preexec_fn=lambda: memory_limit(args.memory_mib * 1024**2),
            )
        except subprocess.TimeoutExpired:
            emit(event="timeout", attempt=number, profile=stage)
            return LIMIT
        except (OSError, ValueError, subprocess.SubprocessError) as err:
            emit(event="launch_error", attempt=number, profile=stage, error=str(err))
            return FATAL
        elapsed = time.monotonic() - start
        emit(event="attempt", attempt=number, profile=stage,
             seconds=elapsed, returncode=result.returncode)
        if result.stderr:
            sys.stderr.write(result.stderr)
        if result.returncode == 0:
            sys.stdout.write(result.stdout)
            return 0
        # Keep diagnostics from failed attempts separate from final CSV.
        if result.stdout:
            sys.stderr.write(result.stdout)
        if result.returncode != RETRY:
            # OOM, illegal args, unsupported combinations, crash, I/O:
            # stop, never escalate after an unknown/fatal failure.
            emit(event="fatal", attempt=number, profile=stage,
                 returncode=result.returncode)
            return FATAL
    emit(event="exhausted", attempts=len(stages))
    return EXHAUSTED

def main(argv=None):
    if not sys.platform.startswith("linux"):
        print("fea_auto requires Linux RLIMIT_AS", file=sys.stderr)
        return FATAL
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrix", type=Path)
    p.add_argument("--geometry", type=Path)
    p.add_argument("--policy", choices=("default", "fea-memory-budget"), default="default")
    p.add_argument("--operator", choices=("spd", "general"),
                   help="caller-confirmed operator class; required for fea-memory-budget")
    p.add_argument("--bench", type=Path,
                   default=Path(__file__).with_name("fea_bench"))
    p.add_argument("--memory-mib", type=int, default=2048)
    p.add_argument("--timeout", type=float, default=120.0,
                   help="total time budget in seconds, all attempts")
    p.add_argument("--max-attempts", type=int, default=6)
    args = p.parse_args(argv)
    if args.policy == "fea-memory-budget" and not args.operator:
        p.error("--policy fea-memory-budget requires --operator spd|general")
    if args.policy == "default" and args.operator:
        p.error("--operator is only used by fea-memory-budget")
    if not 16 <= args.memory_mib <= sys.maxsize // (1024**2):
        p.error("invalid --memory-mib (minimum 16)")
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        p.error("--timeout must be positive and finite")
    if not 1 <= args.max_attempts <= 6:
        p.error("--max-attempts must be between 1 and 6")
    if not args.matrix.is_file() or (args.geometry and not args.geometry.is_file()):
        p.error("matrix/geometry file does not exist")
    return run(args)

if __name__ == "__main__":
    sys.exit(main())
