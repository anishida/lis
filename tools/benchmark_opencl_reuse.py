#!/usr/bin/env python3
"""Compare cold and warm resident solves in one process (no extra packages)."""
import argparse
import json
import math
import os
import platform
from pathlib import Path
import re
import statistics
import subprocess
import sys

from benchmark_opencl import digest, read_result
from qualify_opencl import gpu_only


def samples(stdout, stderr, solver, precon, tol, count, returncode, precision="fp64", require_gpu=True):
    lines = stdout.splitlines()
    headers = [i for i, line in enumerate(lines) if line.startswith("requested,solver,precon,rows,nnz,")]
    certs = re.findall(r"^LIS OpenCL: resident (CG|BiCGSTAB|GMRES|FGMRES) certified in (\d+) iterations(?: \((FP32|mixed)\))?$", stderr, re.M)
    if len(headers) != count or len(certs) != count or returncode or "LIS OpenCL: adaptive baseline recovered" in stderr or (require_gpu and not gpu_only(stderr)):
        raise ValueError("missing certified repeated solves or failed process")
    if precision == "fp64" and stderr.count("LIS OpenCL: profile status=accepted") != count:
        raise ValueError("missing accepted profiling records")
    out = []
    label={"fp64":"","fp32":"FP32","mixed":"mixed"}[precision]
    for i, (start, (method, iterations, actual_precision)) in enumerate(zip(headers, certs)):
        if start + 1 >= len(lines) or int(iterations) <= 0 or actual_precision != label:
            raise ValueError("incomplete CSV or certification")
        row = read_result("\n".join(lines[start:start+2]),
                          f"LIS OpenCL: resident {method} certified in {iterations} iterations",
                          "opencl", solver, tol, returncode)
        if not row["valid"] or row["precon"] != precon or int(row["iterations"]) != int(iterations):
            raise ValueError("invalid resident sample")
        out.append(row)
    if len({(r["rows"], r["nnz"]) for r in out}) != 1:
        raise ValueError("matrix dimensions changed")
    return out


def cpu_samples(stdout, stderr, solver, precon, tol, count, returncode):
    lines=stdout.splitlines()
    headers=[i for i,line in enumerate(lines) if line.startswith("requested,solver,precon,rows,nnz,")]
    if len(headers)!=count or returncode or "LIS OpenCL: adaptive baseline recovered" in stderr or re.search(r"^LIS OpenCL: resident .* certified",stderr,re.M):
        raise ValueError("invalid CPU repeated solve sequence")
    rows=[read_result("\n".join(lines[i:i+2]),stderr,"cpu",solver,tol,returncode) for i in headers]
    if any(not row["valid"] or row["precon"]!=precon for row in rows) or len({(row["rows"],row["nnz"]) for row in rows})!=1:
        raise ValueError("invalid CPU sample")
    return rows

def isai_cache_evidence(log, count, enabled, storage, lanes):
    """Require ordered builder/hit and real application witnesses for every solve."""
    events = re.findall(r"^LIS OpenCL: (?:exact ISAI cache (hit|miss)|native ISAI factor upper=([01]).* status=(ok|rejected)|resident (FGMRES) certified in [1-9]\d* iterations|native ISAI applications=(\d+) spmv_launches=(\d+))$", log, re.M)
    observed = []
    for hit, upper, status, cert, applications, launches in events:
        if hit:
            observed.append(hit)
        elif upper:
            if status != "ok":
                raise ValueError("rejected inverse build")
            observed.append("build"+upper)
        elif cert:
            observed.append("cert")
        else:
            if int(applications) <= 0 or int(launches) != 2*int(applications):
                raise ValueError("missing actual inverse applications")
            observed.append("apply")
    expected = []
    for i in range(count):
        if enabled:
            expected += ["miss","build0","build1"] if i == 0 else ["hit"]
        else:
            expected += ["build0","build1"]
        expected += ["cert","apply"]
    if observed != expected:
        raise ValueError(f"unexpected ordered inverse cache events: {observed}")
    if log.count(f"native ISAI storage={storage} lanes={lanes} ") != count:
        raise ValueError("missing requested inverse format/lane witnesses")
    if log.count("ISAI cache candidate") != (count if enabled else 0):
        raise ValueError("unexpected retained inverse snapshots")
    if "trial rejected" in log:
        raise ValueError("rejected resident trial")
    devices = sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
    if len(devices) != 1 or devices[0].split()[0] not in ("GPU","CPU"):
        raise ValueError("missing or inconsistent runtime device identity")
    return dict(inverse_hits=count-1 if enabled else 0,
                inverse_builds=2*(1 if enabled else count), device=devices[0])


def factor_evidence(log, count, kind, value, selected):
    """Check actual requested factor applications, not just solver success."""
    if kind not in ("tns","fsai") or count<1 or "trial rejected" in log:
        raise ValueError("invalid factor trial")
    devices=sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
    if len(devices)!=1 or devices[0].split()[0] not in ("GPU","CPU"):
        raise ValueError("missing or inconsistent runtime device identity")
    tns=re.findall(r"^LIS OpenCL: native TNS degree=(\d+) applications=(\d+) launches=(\d+)$",log,re.M)
    fsai=re.findall(r"^LIS OpenCL: native FSAI applications=(\d+) spmv_launches=(\d+)$",log,re.M)
    nt=re.findall(r"^LIS OpenCL: native TNS selected degree=(\d+)$",log,re.M)
    # Older evidence lacks sorted_copy; upstream reports the private CSR sorting flag.
    nf=re.findall(r"^LIS OpenCL: native FSAI selected cap=(\d+) nnz=(\d+) work=(\d+)(?: sorted_copy=[01])?$",log,re.M)
    if len(nf)!=len(re.findall(r"^LIS OpenCL: native FSAI selected\b",log,re.M)):
        raise ValueError("malformed FSAI selection evidence")
    if "native ISAI" in log or "resident FGMRES certified" not in log:
        raise ValueError("unexpected ISAI or missing resident witness")
    if not selected:
        if tns or fsai or nt or nf:
            raise ValueError("approximate factor used in baseline")
        if kind=="tns":
            direct=re.findall(r"^LIS OpenCL: ILU schedule .* direct_applies=(\d+) direct_level_launches=(\d+)$",log,re.M)
            if len(direct)!=count or any(int(a)<=0 or int(k)<=0 for a,k in direct):
                raise ValueError("missing exact triangular baseline")
        return dict(device=devices[0],factor="exact-ilut" if kind=="tns" else "jacobi")
    if kind=="tns":
        if fsai or nf or nt!=[str(value)]*count or len(tns)!=count or any(
            int(d)!=value or int(a)<=0 or int(k)!=2*(value+1)*int(a) for d,a,k in tns):
            raise ValueError("invalid TNS application evidence")
        pairs=[(int(a),int(k)) for _,a,k in tns]
    else:
        if tns or nt or len(nf)!=count or any(int(c)!=value or int(n)<=0 or int(w)<=0 for c,n,w in nf) or len(fsai)!=count or any(
            int(a)<=0 or int(k)!=2*int(a) for a,k in fsai):
            raise ValueError("invalid FSAI application evidence")
        pairs=[(int(a),int(k)) for a,k in fsai]
    # Per-solve ordering prevents a repeated or trailing witness from
    # satisfying another solve's missing evidence.
    label="TNS" if kind=="tns" else "FSAI"
    events=re.findall(r"^LIS OpenCL: (native "+label+r" selected .+|resident FGMRES certified in [1-9]\d* iterations|native "+label+r" (?:degree=\d+ )?applications=\d+ (?:spmv_)?launches=\d+)$",log,re.M)
    order=["select" if " selected " in e else "cert" if " certified " in e else "apply" for e in events]
    if order!=["select","cert","apply"]*count:
        raise ValueError("invalid ordered factor witnesses")
    return dict(device=devices[0],factor=kind,value=value,
                applications=[a for a,_ in pairs],factor_launches=[k for _,k in pairs])


def context_comparison(summary, compare_cpu):
    """Publish ratios only for a valid same-device comparison."""
    off,on=(summary["cases"][f"cache-{i}"] for i in (0,1))
    if off["device"]!=on["device"]:
        summary["errors"].append("different devices in context comparison")
        return
    summary["device_type"]=on["device"].split()[0]
    summary["physical_gpu"]=summary["device_type"]=="GPU"
    summary["warm_speedup"]=off["warm_median_s"]/on["warm_median_s"]
    if compare_cpu:
        summary["cpu_to_gpu_warm_speedup"]=summary["cases"]["cpu"]["warm_median_s"]/on["warm_median_s"]
        summary["cpu_to_gpu_cold_speedup"]=summary["cases"]["cpu"]["cold_s"]/on["cold_s"]


def adaptive_evidence(log, count, policy, selected):
    """Require real certified applications, ordered decisions and finite pilot times."""
    if policy not in ("tns","tns-guarded","tns-cache","tns-revalidate") or count<1 or "trial rejected" in log:
        raise ValueError("invalid adaptive trial")
    if not selected:
        if "adaptive precon" in log:
            raise ValueError("adaptive policy used in exact baseline")
        return factor_evidence(log,count,"tns",4,False)
    devices=sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
    if len(devices)!=1 or devices[0].split()[0] not in ("GPU","CPU"):
        raise ValueError("missing or inconsistent runtime device identity")
    parts=re.split(r"^LIS OpenCL: adaptive precon certified selected=(tns|exact) applications=([1-9]\d*)$",log,flags=re.M)
    certs=re.findall(r"^LIS OpenCL: resident FGMRES certified in ([1-9]\d*) iterations$",log,re.M)
    if len(parts)!=1+3*count or len(certs)!=count or "adaptive precon" in parts[-1]:
        raise ValueError("missing or trailing adaptive certification")
    choices=[];applications=[];full=hits=guards=fresh=skipped=0;pilots=[]
    for i in range(count):
        block,choice,n=parts[3*i:3*i+3]
        if n!=certs[i]:
            raise ValueError("adaptive applications do not match iterations")
        measured=re.findall(r"^LIS OpenCL: adaptive precon selected=(tns|exact) degree=4 .*expected=\d+$",block,re.M)
        hit=re.findall(r"^LIS OpenCL: adaptive precon cache hit selected=(tns|exact) prior_iterations=[1-9]\d*$",block,re.M)
        guard=re.findall(r"^LIS OpenCL: adaptive precon short guard selected=(exact) .*",block,re.M)
        q=re.findall(r"^LIS OpenCL: adaptive precon fresh RHS selected=(tns|exact) exact_q0=(\S+) tns_q0=(\S+)$",block,re.M)
        skip=re.findall(r"^LIS OpenCL: adaptive precon skipped bounds; selected=(exact)$",block,re.M)
        rejected=[a for a,e,b in q if a=="exact"]
        evidence=measured+hit+guard+rejected+skip
        if evidence!=[choice] or len(q)>1 or (hit and policy not in ("tns-cache","tns-revalidate")) or (guard and policy!="tns-guarded"):
            raise ValueError("missing or inconsistent adaptive decision")
        if q:
            if policy!="tns-revalidate" or (q[0][0]=="tns" and hit!=["tns"]):
                raise ValueError("unexpected fresh RHS witness")
            a,e,b=q[0];e,b=float(e),float(b)
            if a=="tns" and not (math.isfinite(e) and math.isfinite(b) and 0<=e and 0<=b<=.9 and b<=1.1*e+.001):
                raise ValueError("invalid fresh RHS action quality")
        times=re.findall(r"^LIS OpenCL: adaptive precon pilot_s=(\S+) status=(completed|rejected)$",block,re.M)
        need_time=bool(measured or guard or q)
        if len(times)!=int(need_time) or any(status!="completed" or not math.isfinite(float(v)) or float(v)<0 for v,status in times):
            raise ValueError("missing or invalid adaptive pilot timing")
        pilots.append(sum(float(v) for v,status in times))
        full+=len(measured);hits+=len(hit);guards+=len(guard);fresh+=len(q);skipped+=len(skip)
        choices.append(choice);applications.append(int(n))
    if full+hits+guards+fresh==0:
        raise ValueError("all adaptive trials skipped; no measured adaptive evidence")
    return dict(device=devices[0],factor="adaptive",value=policy,choices=choices,applications=applications,
                full_pilots=full,decision_hits=hits,short_guards=guards,fresh_checks=fresh,
                bounds_skips=skipped,pilot_seconds=pilots)


def block_evidence(log, count, policy, selected, rows):
    """Match each complete device solve with its own block setup and action."""
    m=re.fullmatch(r"block([36])(-local|-lu|-ilu0)?",policy)
    if not m or count<1 or rows<1 or "trial rejected" in log:
        raise ValueError("invalid block trial")
    bs=int(m[1]);mode=m[2] or ""
    if rows%bs:
        raise ValueError("incomplete contiguous block")
    devices=sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
    if len(devices)!=1 or devices[0].split()[0] not in ("GPU","CPU"):
        raise ValueError("missing or inconsistent runtime device identity")
    events=re.findall(r"^LIS OpenCL: (native block [^\r\n]+|native FSAI (?:selected |applications=)[^\r\n]+|resident FGMRES certified in [1-9]\d* iterations)$",log,re.M)
    if "native ISAI" in log or "exact FSAI cache hit" in log or "native TNS" in log:
        raise ValueError("conflicting factor or cache")
    if not selected:
        if len(events)!=count or any(not e.startswith("resident FGMRES certified") for e in events):
            raise ValueError("unexpected block factor in baseline")
        return dict(device=devices[0],factor="jacobi")
    pos=0;applications=[];launches=[];levels=[];nnzb=[]
    def take(pattern):
        nonlocal pos
        if pos>=len(events):
            raise ValueError("missing ordered block evidence")
        match=re.fullmatch(pattern,events[pos]);pos+=1
        if not match:
            raise ValueError("unexpected block evidence")
        return tuple(map(int,match.groups()))
    for _ in range(count):
        if mode=="-local":
            # The local extraction trace is emitted after the underlying
            # block Jacobi setup succeeds.
            pass
        if mode=="-ilu0":
            b,n,nb,l,u,d,p=take(r"native block ILU0 selected dof=(\d+) blocks=(\d+) nnzb=(\d+) levels_L=(\d+) levels_U=(\d+) dropped=(\d+) pivot_swaps=(\d+)")
            if not (b==bs and n==rows//bs and n<=nb<=1048576//(bs*bs) and 1<=l<=512 and 1<=u<=512):
                raise ValueError("invalid block ILU0 shape or levels")
            b,i,a,k=take(r"native block ILU0 certified dof=(\d+) iterations=(\d+) applications=(\d+) level_launches=(\d+)")
            if k!=a*(l+u):
                raise ValueError("wrong level launches")
            levels.append([l,u]);nnzb.append(nb)
        elif mode=="-lu":
            b,n,nz,p=take(r"native block LU selected dof=(\d+) blocks=(\d+) inverse_nnz=(\d+) pivot_swaps=(\d+)")
            if b!=bs or n!=rows//bs or nz!=rows*bs:
                raise ValueError("invalid block inverse shape")
            b,i,a,k=take(r"native block LU certified dof=(\d+) iterations=(\d+) applications=(\d+) spmv_launches=(\d+)")
            if k!=a:
                raise ValueError("wrong single-SpMV count")
        else:
            b,n,nz,w=take(r"native block Jacobi selected dof=(\d+) blocks=(\d+) factor_nnz=(\d+) work=(\d+)")
            if b!=bs or n!=rows//bs or nz!=rows*(bs+1)//2 or w<=0:
                raise ValueError("invalid block SPD shape")
            if mode=="-local":
                b,nz,orig=take(r"native block Jacobi local-only dof=(\d+) block_csr_nnz=(\d+) original_nnz=(\d+)")
                if b!=bs or not rows<=nz<=min(orig,rows*bs):
                    raise ValueError("invalid local extraction")
            b,i,a=take(r"native block Jacobi certified dof=(\d+) iterations=(\d+) applications=(\d+)")
            k=2*a
        (it,)=take(r"resident FGMRES certified in ([1-9]\d*) iterations")
        if b!=bs or not i==a==it or a<1:
            raise ValueError("wrong block applications")
        if mode!="-ilu0":
            ca,ck=take(r"native FSAI applications=(\d+) spmv_launches=(\d+)")
            if (ca,ck)!=(a,k):
                raise ValueError("inconsistent actual block counters")
        applications.append(a);launches.append(k)
    if pos!=len(events):
        raise ValueError("unexpected trailing block evidence")
    return dict(device=devices[0],factor="block",value=policy,
                applications=applications,factor_launches=launches,
                launch_kind="level" if mode=="-ilu0" else "spmv",
                block_levels=levels,block_nnz=nnzb)


def sell_cache_evidence(log, count, enabled, precision, c=32, sigma=256):
    """Require actual SELL kernel launches and exact retained mirror reuse."""
    if count < 2 or precision not in ("fp64","fp32","mixed") or "trial rejected" in log:
        raise ValueError("invalid SELL trial")
    devices = sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
    if len(devices)!=1 or devices[0].split()[0] not in ("GPU","CPU"):
        raise ValueError("missing or inconsistent runtime device identity")
    if precision=="fp64":
        pattern=(r"^LIS OpenCL: SELL launches=(\d+) builds=(\d+) refreshes=(\d+) fallback=(\d+)"
                 r" C=(\d+) sigma=(\d+) slots=(\d+) cache_hits=(\d+)$")
        matches=re.findall(pattern,log,re.M)
        if any(int(cc)!=c or int(ss)!=sigma or int(slots)<=0 for _,_,_,_,cc,ss,slots,_ in matches):
            raise ValueError("wrong SELL layout")
        rows=[(a,b,r,f,h) for a,b,r,f,_,_,_,h in matches]
        candidates=log.count("LIS OpenCL: SELL cache candidate")
    else:
        rows=re.findall(r"^LIS OpenCL: FP32 SELL launches=(\d+) builds=(\d+) refreshes=(\d+) fallback=(\d+) cache_hits=(\d+)$",log,re.M)
        candidates=log.count("LIS OpenCL: FP32 SELL cache candidate")
    if len(rows)!=count or candidates!=(count if enabled else 0):
        raise ValueError("missing SELL launches or cache publication")
    for i,(launches,builds,refreshes,fallback,hits) in enumerate(rows):
        if int(launches)<=0 or int(refreshes) or int(fallback) or \
           int(builds)!=int(not enabled or i==0) or int(hits)!=int(enabled and i>0):
            raise ValueError("unexpected SELL warm/cache transition")
    return dict(device=devices[0],sell_builds=1 if enabled else count,
                sell_hits=count-1 if enabled else 0,sell_launches=[int(r[0]) for r in rows])


def select_preconditioner(reports, count, margin=.15):
    """Conservative advisory across controlled reports from one measurement group.
    No unmeasured runtime policy or automatic environment mutation."""
    if type(count) is not int or not 1<=count<=1000000 or not math.isfinite(margin) or not .1<=margin<.5:
        raise ValueError("invalid sequence length or margin")
    if not reports or len(reports)>64:
        raise ValueError("provide 1..64 controlled reports")
    identity=None;device=None;shape=None;candidates=[];cpu=[]
    for index,s in enumerate(reports):
        if s.get("errors")!=[] or s.get("comparison") not in ("native-factor","inverse-cache","sell-cache","context-cache"):
            raise ValueError("unqualified report")
        group=s.get("measurement_group")
        if not isinstance(group,str) or not group or len(group)>128:
            raise ValueError("missing measurement group; re-run controlled benchmarks")
        hashes=[s.get("binary_sha256"),s.get("matrix_sha256"),s.get("rhs_sha256")]
        if any(not isinstance(h,str) or not re.fullmatch(r"[a-f0-9]{64}",h) for h in hashes[:2]) or \
           (hashes[2] is not None and (not isinstance(hashes[2],str) or not re.fullmatch(r"[a-f0-9]{64}",hashes[2]))):
            raise ValueError("missing content identity")
        cmd=s["command"];settings=s["settings"]
        solver,precon=cmd[-3:-1];tol=float(cmd[-1])
        precision=s["precision"]
        if solver not in ("cg","bicgstab","gmres","fgmres") or precon not in ("none","jacobi","ilu","ilut","mfamg") or \
           precision not in ("fp64","fp32","mixed") or not math.isfinite(tol) or tol<=0:
            raise ValueError("invalid controlled solver settings")
        if not s.get("platform") or not s.get("cpu_identity"):
            raise ValueError("missing platform identity")
        key=(group,*hashes,s["platform"],s["cpu_identity"],solver,precision,tol,
             int(settings["OMP_NUM_THREADS"]))
        if identity is None:identity=key
        if key!=identity:raise ValueError("incomparable measurement group, matrix, RHS, solver, precision or hardware")
        cases=s["cases"]
        if "cpu" not in cases:raise ValueError("each report requires CPU reference")
        names={"native-factor":("factor-baseline","factor-selected"),
               "inverse-cache":("inverse-cache-0","inverse-cache-1"),
               "sell-cache":("sell-cache-0","sell-cache-1"),
               "context-cache":("cache-0","cache-1")}[s["comparison"]]
        for name in ("cpu",*names):
            case=cases[name];rows=case["samples"]
            if len(rows)<3:raise ValueError("at least three certified samples required")
            times=[]
            for row in rows:
                dims=(int(row["rows"]),int(row["nnz"]))
                if shape is None:shape=dims
                if dims!=shape or min(dims)<=0 or row.get("valid") is not True or row.get("solver")!=solver or \
                   row.get("precon")!=precon or row.get("actual")!=("cpu" if name=="cpu" else "resident-opencl") or int(row["status"])!=0:
                    raise ValueError("invalid certified sample")
                vals=[float(row[k]) for k in ("relative_residual","independent_relative_residual")]
                if any(not math.isfinite(v) or not 0<=v<=tol for v in vals):raise ValueError("uncertified original residual")
                v=float(row["wall_s"])
                if not math.isfinite(v) or v<=0:raise ValueError("invalid timing")
                times.append(v)
            cost=times[0]+(count-1)*statistics.median(times[1:])
            upper=times[0]+(count-1)*max(times[1:])
            if not math.isfinite(cost) or not math.isfinite(upper):raise ValueError("nonfinite cost")
            physical=False
            if name!="cpu":
                actual=case.get("device")
                if not isinstance(actual,str) or actual.split()[0:1] not in (["GPU"],["CPU"]):
                    raise ValueError("missing runtime device identity")
                if device is None:device=actual
                if device!=actual:raise ValueError("different OpenCL devices")
                physical=actual.startswith("GPU ") and s.get("physical_gpu") is True and s.get("software_allowed") is False
            item=dict(report=index,case=name,precon=precon,comparison=s["comparison"],
                      factor=case.get("factor"),value=case.get("value"),
                      estimated_seconds=cost,conservative_seconds=upper,physical_gpu=physical)
            candidates.append(item)
            if name=="cpu":cpu.append(item)
    # Choose the best certified CPU reference. Only prefer a physical GPU
    # when even its slowest observed warm sample clears the margin.
    base=min(cpu,key=lambda c:(c["estimated_seconds"],c["report"]))
    eligible=[c for c in candidates if c["physical_gpu"] and
              c["conservative_seconds"]<=(1-margin)*base["estimated_seconds"]]
    selected=min(eligible,key=lambda c:(c["conservative_seconds"],c["estimated_seconds"],c["report"],c["case"])) if eligible else base
    return dict(solves=count,required_margin=margin,selected=selected,cpu_reference=base,
                candidates=candidates,measurement_group=identity[0],
                scope="identical inputs; evidence-based advisory only, no automatic dispatch")


def selection_main(argv):
    p=argparse.ArgumentParser(description="Select among controlled preconditioner benchmark summaries")
    p.add_argument("--solves",type=int,required=True)
    p.add_argument("--margin",type=float,default=.15)
    p.add_argument("summaries",type=Path,nargs="+")
    a=p.parse_args(argv)
    try:
        reports=[json.loads(path.read_text(encoding="utf-8")) for path in a.summaries]
        result=select_preconditioner(reports,a.solves,a.margin)
    except (OSError,ValueError,KeyError,TypeError,IndexError) as exc:
        p.error(str(exc))
    result["reports"]=[str(x) for x in a.summaries]
    print(json.dumps(result,indent=2,allow_nan=False))
    return 0


def sequence_choice(summary, count):
    """Advisory cold + warm model for identical-matrix solves, not runtime dispatch."""
    if type(count) is not int or not 1 <= count <= 1000000:
        raise ValueError("invalid sequence length")
    if summary.get("errors") or summary.get("comparison") != "inverse-cache":
        raise ValueError("missing controlled inverse-cache comparison")
    cases=summary["cases"]
    names=("cpu","inverse-cache-0","inverse-cache-1")
    costs={}
    shape=None
    for name in names:
        case=cases[name]
        rows=case["samples"]
        if len(rows)<2 or any(not row["valid"] for row in rows):
            raise ValueError("missing certified samples")
        for row in rows:
            key=(row["rows"],row["nnz"])
            if shape is None:shape=key
            if key!=shape:raise ValueError("inconsistent matrix dimensions")
        times=[float(row["wall_s"]) for row in rows]
        if any(not math.isfinite(t) or t<=0 for t in times):
            raise ValueError("invalid timing sample")
        costs[name]=times[0]+(count-1)*statistics.median(times[1:])
    if any(not math.isfinite(v) for v in costs.values()):
        raise ValueError("invalid sequence estimate")
    # CPU-only OpenCL evidence may inform experiments, never recommend GPU.
    physical=summary.get("physical_gpu") is True
    best=min(names,key=lambda name:costs[name])
    eligible=names if physical else ("cpu",)
    selected=min(eligible,key=lambda name:costs[name])
    return dict(solves=count,estimated_seconds=costs,lowest_measured_model=best,
                recommended_candidate=selected,physical_gpu=physical,
                scope="identical matrix; advisory only; no automatic dispatch")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("matrix", type=Path)
    p.add_argument("--solver", choices=("cg", "bicgstab", "gmres", "fgmres"), default="cg")
    p.add_argument("--precon", choices=("none", "jacobi", "ilu", "ilut", "mfamg"), default="jacobi")
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--precision", choices=("fp64","fp32","mixed"), default="fp64")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--compare-cpu", action="store_true")
    p.add_argument("--allow-software", action="store_true", help="CI only: allow CPU OpenCL runtime")
    p.add_argument("--timeout", type=float, default=600)
    p.add_argument("--tune", action="store_true", help="enable measured CG SpMV selection and its cache in cache-on process")
    p.add_argument("--isai-cache", action="store_true", help="compare inverse cache off/on with context reuse enabled in both processes")
    p.add_argument("--sell-cache",action="store_true",help="compare actual SELL mirror cache off/on (requires persistent SELL support from preceding changes)")
    p.add_argument("--measurement-group",help="explicit same-session identifier for cross-report advisory")
    factor=p.add_mutually_exclusive_group()
    factor.add_argument("--tns-degree",type=int,choices=range(17),help="compare native exact ILUT and TNS with equal context reuse")
    factor.add_argument("--fsai-cap",type=int,choices=range(1,33),help="compare Jacobi and FSAI with equal context reuse")
    factor.add_argument("--adaptive-precon",choices=("tns","tns-guarded","tns-cache","tns-revalidate"),help="compare exact ILUT and an explicit adaptive policy with equal context reuse")
    factor.add_argument("--block-precon",choices=tuple(f"block{b}{s}" for b in (3,6) for s in ("","-local","-lu","-ilu0")),help="compare Jacobi and explicit contiguous-node block factor with equal context reuse")
    p.add_argument("--isai-storage", choices=("fp64","fp32","fp16","bf16"), default="fp64")
    p.add_argument("--isai-lanes", type=int, choices=(1,2,4,8,16,32,64), default=1)
    p.add_argument("--isai-build-threads", type=int, choices=range(1,17), default=1)
    p.add_argument("--rhs",type=Path,help="local LIS-readable RHS vector; default generated known solution")
    p.add_argument("--out", type=Path, default=Path("opencl-reuse"))
    p.add_argument("--sequence-solves",type=int,help="advisory identical-matrix cost model; requires --isai-cache --compare-cpu")
    a = p.parse_args()
    factor_kind="tns" if a.tns_degree is not None else "fsai" if a.fsai_cap is not None else "adaptive" if a.adaptive_precon is not None else "block" if a.block_precon is not None else None
    factor_value=a.tns_degree if factor_kind=="tns" else a.fsai_cap if factor_kind=="fsai" else a.block_precon if factor_kind=="block" else a.adaptive_precon
    if a.sell_cache and (a.isai_cache or factor_kind or a.tune):
        p.error("--sell-cache is a separate controlled comparison")
    if a.measurement_group is not None and (not a.measurement_group.strip() or len(a.measurement_group)>128):
        p.error("invalid measurement group")
    if factor_kind and (a.isai_cache or a.tune or a.solver!="fgmres" or a.precision!="fp64" or
                        a.threads!=1 or a.precon!=("jacobi" if factor_kind in ("fsai","block") else "ilut")):
        p.error("factor comparison requires FP64 FGMRES, one thread and matching ILUT/Jacobi baseline; no ISAI or tuning")
    if a.sequence_solves is not None and (not 1<=a.sequence_solves<=1000000 or not a.isai_cache or not a.compare_cpu):
        p.error("--sequence-solves requires --isai-cache --compare-cpu and 1..1000000 solves")
    if not 2 <= a.repeats <= 1000 or a.threads<1 or not math.isfinite(a.tol) or a.tol <= 0 or not math.isfinite(a.timeout) or a.timeout <= 0:
        p.error("invalid repeats, tolerance or timeout")
    if not a.binary.is_file() or not a.matrix.is_file() or (a.rhs is not None and not a.rhs.is_file()):
        p.error("missing executable, matrix or RHS")
    if a.tune and a.solver != "cg":
        p.error("--tune requires CG")
    if a.isai_cache and (a.solver!="fgmres" or a.precon!="ilut" or a.precision!="fp64" or a.threads!=1 or a.tune):
        p.error("--isai-cache requires FGMRES, ILUT, FP64 solver arithmetic and one native factorization thread")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    env = os.environ.copy()
    if a.isai_cache or factor_kind or a.sell_cache:
        # Keep only explicit device selection from inherited OpenCL settings.
        # Neither unrelated tuning nor prior refresh/recycling flags may
        # change the controlled inverse-cache comparison.
        env = {k:v for k,v in env.items() if not k.startswith("LIS_OPENCL") or k=="LIS_OPENCL_DEVICE"}
    for key in ("LIS_OPENCL_DEVICES", "LIS_OPENCL_SPIRV", "LIS_OPENCL_FP32_SPIRV", "LIS_OPENCL_ADAPTIVE",
                "LIS_OPENCL_MPI_CG", "LIS_OPENCL_MPI_BICGSTAB", "LIS_OPENCL_MPI_GMRES"):
        env.pop(key, None)
    env.update(LIS_OPENCL="1", LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1", LIS_OPENCL_GMRES="1",
               LIS_OPENCL_VERBOSE="1", LIS_OPENCL_PROFILE="1", LIS_OPENCL_TRIAL_MAXITER="0",
               LIS_OPENCL_SPMV="auto", LIS_OPENCL_CG_SPMV_TUNE="1" if a.tune else "0",
               LIS_OPENCL_PRECISION=a.precision, LIS_OPENCL_FP32_SPMV="tune" if a.tune and a.precision!="fp64" else "scalar",
               LIS_OPENCL_BENCH_REUSE_REPEATS=str(a.repeats), OMP_NUM_THREADS=str(a.threads))
    if a.sell_cache:
        env.update(LIS_OPENCL_SPMV="sell",LIS_OPENCL_FP32_SPMV="sell",LIS_OPENCL_SELL_C="32",
                   LIS_OPENCL_SELL_SIGMA="256",LIS_OPENCL_ADAPTIVE="0",LIS_OPENCL_CG_FUSED_SPMV="0")
    if a.tune:
        env.setdefault("LIS_OPENCL_CG_FUSED_SPMV", "1")
    if a.isai_cache:
        env.update(LIS_OPENCL_ADAPTIVE="0", LIS_OPENCL_COMMAND_BUFFER="0",
                   LIS_OPENCL_ILU_NATIVE_ISAI="1", LIS_OPENCL_ISAI_REFRESH="0",
                   LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=a.isai_storage,
                   LIS_OPENCL_ILU_NATIVE_ISAI_LANES=str(a.isai_lanes),
                   LIS_OPENCL_ISAI_BUILD_THREADS=str(a.isai_build_threads), OMP_DYNAMIC="FALSE")
    if factor_kind:
        env.update(LIS_OPENCL_ADAPTIVE="0",LIS_OPENCL_COMMAND_BUFFER="0",
                   LIS_OPENCL_ILU_NATIVE_ISAI="0",LIS_OPENCL_ILU_BATCH_LEVELS="0",OMP_DYNAMIC="FALSE")
        if factor_kind=="block":
            # Keep block comparisons compatible with pre- and post-review gates.
            for k in ("LIS_OPENCL_COMMAND_BUFFER","LIS_OPENCL_ILU_BATCH_LEVELS"):
                env.pop(k,None)
    cmd = [str(a.binary.resolve()), str(a.matrix.resolve()), str(a.rhs.resolve()) if a.rhs is not None else "known", a.solver, a.precon, format(a.tol, ".17g")]
    summary = dict(binary_sha256=digest(a.binary), matrix_sha256=digest(a.matrix),
                   rhs_sha256=digest(a.rhs) if a.rhs is not None else None, command=cmd,
                   settings={k: v for k, v in env.items() if k.startswith(("LIS_OPENCL", "LIS_MFAMG")) or k == "OMP_NUM_THREADS"},
                   errors=[], cases={}, precision=a.precision, software_allowed=a.allow_software,
                   measurement_group=a.measurement_group,platform=platform.platform(),
                   cpu_identity=platform.processor() or platform.machine(),
                   comparison="native-factor" if factor_kind else "inverse-cache" if a.isai_cache else "sell-cache" if a.sell_cache else "context-cache")
    if factor_kind:summary["factor_policy"]=dict(kind=factor_kind,value=factor_value)
    for enabled in (0, 1, -1) if a.compare_cpu else (0, 1):
        name = "cpu" if enabled<0 else f"cache-{enabled}"
        if a.isai_cache and enabled>=0:
            name=f"inverse-cache-{enabled}"
        if factor_kind and enabled>=0:
            name="factor-selected" if enabled else "factor-baseline"
        if a.sell_cache and enabled>=0:name=f"sell-cache-{enabled}"
        csv_path, log_path = a.out / (name+".csv"), a.out / (name+".log")
        try:
            settings=dict(env, LIS_OPENCL="0" if enabled<0 else "1", LIS_OPENCL_CONTEXT_CACHE=str(max(0,enabled)),
                          LIS_OPENCL_TUNE_CACHE=str(max(0,enabled)), LIS_OPENCL_FP32_CSR_CACHE=str(max(0,enabled)),
                          LIS_OPENCL_FP32_WORK_CACHE=str(max(0,enabled)))
            if a.isai_cache:
                settings.update(LIS_OPENCL_CONTEXT_CACHE="1" if enabled>=0 else "0",
                                LIS_OPENCL_TUNE_CACHE="0", LIS_OPENCL_ISAI_CACHE="1" if enabled==1 else "0",
                                LIS_OPENCL_ILU_NATIVE_ISAI="1" if enabled>=0 else "0")
            if a.sell_cache:
                settings.update(LIS_OPENCL_CONTEXT_CACHE="1" if enabled>=0 else "0",
                                LIS_OPENCL_SELL_CACHE=str(max(0,enabled)),LIS_OPENCL_TUNE_CACHE="0",
                                LIS_OPENCL_FP32_CSR_CACHE="1" if enabled>=0 else "0",
                                LIS_OPENCL_FP32_WORK_CACHE="1" if enabled>=0 else "0")
            if factor_kind:
                settings.update(LIS_OPENCL_CONTEXT_CACHE="1" if enabled>=0 else "0",LIS_OPENCL_TUNE_CACHE="0")
                if enabled==1:
                    settings[{"tns":"LIS_OPENCL_ILU_TNS_DEGREE","fsai":"LIS_OPENCL_FSAI_CAP","adaptive":"LIS_OPENCL_PRECON_AUTO","block":"LIS_OPENCL_PRECON_AUTO"}[factor_kind]]=str(factor_value)
            with csv_path.open("wb") as out, log_path.open("wb") as log:
                proc = subprocess.run(cmd, stdout=out, stderr=log, timeout=a.timeout, env=settings)
            log = log_path.read_text(errors="replace")
            output=csv_path.read_text(errors="replace")
            rows=cpu_samples(output,log,a.solver,a.precon,a.tol,a.repeats,proc.returncode) if enabled<0 else samples(output,log,a.solver,a.precon,a.tol,a.repeats,proc.returncode,a.precision,not a.allow_software)
            hits=log.count("LIS OpenCL: context cache hit" if a.precision=="fp64" else "LIS OpenCL: FP32 context cache hit")
            expected_context = int(enabled>=0) if a.isai_cache or factor_kind or a.sell_cache else max(0,enabled)
            if hits != expected_context*(a.repeats-1):
                raise ValueError(f"unexpected context cache hits: {hits}")
            evidence = isai_cache_evidence(log,a.repeats,enabled,a.isai_storage,a.isai_lanes) if a.isai_cache and enabled>=0 else {}
            if factor_kind and enabled>=0:
                if factor_kind=="block":
                    evidence=block_evidence(log,a.repeats,factor_value,bool(enabled),int(rows[0]["rows"]))
                else:
                    evidence=adaptive_evidence(log,a.repeats,factor_value,bool(enabled)) if factor_kind=="adaptive" else factor_evidence(log,a.repeats,factor_kind,factor_value,bool(enabled))
            if a.sell_cache and enabled>=0:evidence=sell_cache_evidence(log,a.repeats,bool(enabled),a.precision)
            if enabled>=0 and "device" not in evidence:
                devices=sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
                if len(devices)!=1:raise ValueError("missing or inconsistent runtime device identity")
                evidence["device"]=devices[0]
            times = [float(r["wall_s"]) for r in rows]
            summary["cases"][name] = dict(cold_s=times[0], warm_median_s=statistics.median(times[1:]),
                                          context_hits=hits, tune_hits=log.count("CG SpMV tune reused selected="),
                                          zero_csr_upload_solves=log.count("FP32 CSR uploads=0"),
                                          zero_work_allocation_solves=len(re.findall(r"FP32 work allocations=0 reuses=[1-9]",log)), samples=rows,
                                          **evidence)
        except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
            summary["errors"].append(f"{name}: {exc}")
    if not summary["errors"] and factor_kind:
        baseline,selected=(summary["cases"][name] for name in ("factor-baseline","factor-selected"))
        shapes={(row["rows"],row["nnz"]) for case in summary["cases"].values() for row in case["samples"]}
        if baseline["device"]!=selected["device"] or len(shapes)!=1:
            summary["errors"].append("different devices or matrix dimensions in factor comparison")
        else:
            summary["device_type"]=selected["device"].split()[0]
            summary["physical_gpu"]=summary["device_type"]=="GPU"
            summary["factor_warm_ratio"]=baseline["warm_median_s"]/selected["warm_median_s"]
            summary["factor_cold_ratio"]=baseline["cold_s"]/selected["cold_s"]
            if factor_kind in ("adaptive","block"):
                totals={name:sum(float(row["wall_s"]) for row in case["samples"]) for name,case in summary["cases"].items()}
                summary["measured_sequence_seconds"]=totals
                summary["factor_sequence_ratio"]=totals["factor-baseline"]/totals["factor-selected"]
            if a.compare_cpu:
                summary["cpu_to_opencl_selected_warm_ratio"]=summary["cases"]["cpu"]["warm_median_s"]/selected["warm_median_s"]
    elif not summary["errors"] and a.isai_cache:
        off,on=(summary["cases"][f"inverse-cache-{i}"] for i in (0,1))
        if off["device"]!=on["device"]:
            summary["errors"].append("different devices in inverse-cache comparison")
        elif [int(x["iterations"]) for x in off["samples"]]!=[int(x["iterations"]) for x in on["samples"]]:
            summary["errors"].append("inverse-cache comparison changed iteration counts")
        else:
            summary["device_type"]=on["device"].split()[0]
            summary["physical_gpu"]=summary["device_type"]=="GPU"
            summary["inverse_cache_warm_speedup"]=off["warm_median_s"]/on["warm_median_s"]
            if a.compare_cpu:
                summary["cpu_exact_ilut_to_opencl_isai_warm_ratio"]=summary["cases"]["cpu"]["warm_median_s"]/on["warm_median_s"]
    elif not summary["errors"] and a.sell_cache:
        off,on=(summary["cases"][f"sell-cache-{i}"] for i in (0,1))
        if off["device"]!=on["device"] or [int(x["iterations"]) for x in off["samples"]]!=[int(x["iterations"]) for x in on["samples"]]:
            summary["errors"].append("different devices or iteration counts in SELL cache comparison")
        else:
            summary["device_type"]=on["device"].split()[0]
            summary["physical_gpu"]=summary["device_type"]=="GPU"
            summary["sell_cache_warm_ratio"]=off["warm_median_s"]/on["warm_median_s"]
    elif not summary["errors"]:
        context_comparison(summary,a.compare_cpu)
    if a.sequence_solves is not None and not summary["errors"]:
        try:
            summary["sequence_choice"]=sequence_choice(summary,a.sequence_solves)
        except (ValueError, KeyError, TypeError) as exc:
            summary["errors"].append(f"sequence model: {exc}")
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, allow_nan=False))
    return int(bool(summary["errors"]))


if __name__ == "__main__":
    sys.exit(selection_main(sys.argv[2:]) if sys.argv[1:2]==["select"] else main())
