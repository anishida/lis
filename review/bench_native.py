#!/usr/bin/env python3
"""Native LIS A/B benchmark; keep all raw logs, never infer success from timing."""
import os, pathlib, subprocess, sys, json, statistics, re
base, head, output = map(pathlib.Path, sys.argv[1:4])
output=output.resolve(); output.mkdir(parents=True,exist_ok=True)
g=int(os.getenv("LIS_BENCH_GRID","400")); n=g*g
matrix=output/"convection_diffusion.mtx"
with matrix.open("w") as f:
    f.write("%%MatrixMarket matrix coordinate real general\n")
    f.write(f"{n} {n} {5*n-4*g}\n")
    for i in range(n):
        f.write(f"{i+1} {i+1} 5.2\n")
        for j,v in ((i-g,-1.),(i-1,-1.1),(i+1,-0.9),(i+g,-1.)):
            if j<0 or j>=n or (j==i-1 and i%g==0) or (j==i+1 and i%g==g-1): continue
            f.write(f"{i+1} {j+1} {v}\n")
cases=[]
for t in (1,2,4):
    cases += [("iluk",t,["-p","ilu","-fill","1"]),("iluc",t,["-p","iluc","-iluc_drop","0.01","-iluc_rate","2"])]
cases += [("ilutp",1,["-p","ilut","-ilutp","1","-ilutp_threshold","1","-ilut_drop","0.001","-ilut_rate","4"])]
for t in (1,2,4):
    for d in (4,16):
        for overlap in (0,1):
            cases.append((f"ras_d{d}_o{overlap}",t,["-p","ilut","-ilutp","1","-ilutp_threshold","1","-ilut_drop","0.001","-ilut_rate","4","-ilut_ras_domains",str(d),"-ilut_ras_overlap",str(overlap)]))
results=[]
for name,t,opts in cases:
    variants=[("base",base,[]),("v2",head,[])]
    if name.startswith("ras"): variants.append(("v2_view",head,["-ilut_ras_view","1"]))
    for rep in range(5):
        for variant,root,extra in (variants if rep%2==0 else list(reversed(variants))):
            tag=f"{name}_t{t}_{variant}_r{rep}"
            cmd=["/usr/bin/time","-v",str((root/"test/test1").resolve()),str(matrix),"2",str(output/"solution.mtx"),str(output/"history.txt"),"-i","fgmres","-scale","none","-tol","1e-8","-maxiter","1000","-print","none",*opts,*extra]
            env=dict(os.environ,OMP_NUM_THREADS=str(t),OMP_DYNAMIC="FALSE")
            run=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=300)
            (output/(tag+".log")).write_text(run.stdout)
            row={"case":name,"threads":t,"variant":variant,"repeat":rep,"returncode":run.returncode}
            for key,pattern in {"setup_s":r"matrix creation\s*=\s*([\d.eE+-]+)","precon_total_s":r"preconditioner\s*=\s*([\d.eE+-]+)","total_s":r"elapsed time\s*=\s*([\d.eE+-]+)","iterations":r"number of iterations\s*=\s*(\d+)","residual":r"relative residual\s*=\s*([\d.eE+-]+)","rss_kib":r"Maximum resident set size \(kbytes\):\s*(\d+)"}.items():
                m=re.search(pattern,run.stdout,re.I)
                if m: row[key]=float(m.group(1))
            results.append(row)
            (output/"results.json").write_text(json.dumps(results,indent=2))
summary=[]
for name,t,_ in cases:
    for variant in ("base","v2","v2_view"):
        subset=[r for r in results if r["case"]==name and r["threads"]==t and r["variant"]==variant]
        if not subset: continue
        row={"case":name,"threads":t,"variant":variant,"runs":len(subset),"returncodes":[r["returncode"] for r in subset]}
        for key in ("setup_s","precon_total_s","total_s","iterations","residual","rss_kib"):
            values=[r[key] for r in subset if r["returncode"]==0 and key in r]
            if len(values)==len(subset): row[key+"_median"]=statistics.median(values)
        summary.append(row)
(output/"summary.json").write_text(json.dumps(summary,indent=2))
if any(r["returncode"] or not all(k in r for k in ("setup_s","iterations","rss_kib","residual","total_s")) or r.get("residual",1)>1e-8 for r in results):
    sys.exit("Incomplete benchmark; inspect raw logs")
