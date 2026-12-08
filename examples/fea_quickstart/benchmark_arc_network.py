"""Ordinary (not prefix-replay) continuation timing on identical networks."""
import argparse
import csv
import io
import json
import math
import os
import pathlib
import platform
import random
import statistics
import subprocess
import time

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--exe',type=pathlib.Path,default=pathlib.Path(__file__).with_name('fea_arc_length'))
p.add_argument('--out',type=pathlib.Path,required=True)
p.add_argument('--reps',type=int,default=5)
p.add_argument('--threads',type=int,default=1)
a=p.parse_args()
if not 1<=a.reps<=20 or not 1<=a.threads<=32:p.error('invalid reps/threads')
a.out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OMP_NUM_THREADS=str(a.threads),OMP_DYNAMIC='FALSE')
tasks=[(n,rep,pc) for n in (64,8192) for rep in range(a.reps) for pc in ('none','arrowhead')]
random.Random(295297).shuffle(tasks)
paths={};runs=[]
for n,rep,pc in tasks:
    cmd=[str(a.exe.resolve()),'arc-length','--model','truss-array-network','--precon',pc,
         '--size',str(n),'--steps','24','--ds','0.06','--max-ds','0.08']
    start=time.monotonic()
    r=subprocess.run(cmd,capture_output=True,text=True,timeout=120,env=env)
    process_wall=time.monotonic()-start
    tag=f'{n+1}-{pc}-{rep}'
    (a.out/(tag+'.csv')).write_text(r.stdout)
    (a.out/(tag+'.log')).write_text(r.stderr)
    assert r.returncode==0,(cmd,r.returncode,r.stderr)
    assert 'ARC_PREFIX,' not in r.stderr
    rows=list(csv.DictReader(io.StringIO(r.stdout)))
    assert len(rows)==24 and all(int(x['step'])==j for j,x in enumerate(rows)),rows
    for x in rows:
        for key,limit in [('equilibrium',1e-10),('constraint_error',1e-10),('element_residual',1e-8),('max_linear_residual',1e-10),('tangent_fd',1e-7)]:
            value=float(x[key]);assert math.isfinite(value) and 0<=value<=limit,x
    path=[(float(x['displacement']),float(x['load_factor']),float(x['ds'])) for x in rows]
    if n in paths:
        assert max(abs(u-v) for x,y in zip(path,paths[n]) for u,v in zip(x,y))<=1e-8
    else:paths[n]=path
    runs.append(dict(dof=n+1,rep=rep,precon=pc,process_wall_s=process_wall,
                     sum_step_wall_s=sum(float(x['wall_s']) for x in rows),
                     pc_setup_s=sum(float(x['pc_setup_s']) for x in rows),
                     directions=sum(int(x['linear_iterations']) for x in rows),
                     calls=sum(int(x['linear_calls']) for x in rows),
                     applications=sum(int(x['pc_applications']) for x in rows),
                     max_equilibrium=max(float(x['equilibrium']) for x in rows),
                     max_linear_residual=max(float(x['max_linear_residual']) for x in rows),
                     command=json.dumps(cmd)))
    print(tag,'PASS',flush=True)
summary=[]
for n in (65,8193):
    for pc in ('none','arrowhead'):
        rs=[x for x in runs if x['dof']==n and x['precon']==pc]
        d=dict(dof=n,precon=pc,reps=len(rs))
        for key in ('process_wall_s','sum_step_wall_s','pc_setup_s','directions','calls','applications'):
            vals=[r[key] for r in rs];d[key+'_median']=statistics.median(vals);d[key+'_min']=min(vals);d[key+'_max']=max(vals)
        summary.append(d)
for name,rows in [('runs.csv',runs),('summary.csv',summary)]:
    with (a.out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(a.out/'metadata.json').write_text(json.dumps(dict(platform=platform.platform(),threads=a.threads,reps=a.reps,seed=295297,method='ordinary continuation; no diagnostic prefixes'),indent=2)+'\n')
