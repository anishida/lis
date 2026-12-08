"""Independent field, constraint and spectral acceptance."""
import argparse
import csv
import io
import math
import os
import pathlib
import subprocess
root=pathlib.Path(__file__).parent
exe=root/"fea_multiphysics"
profiles={
    "thermomechanical-block": ("split","monolithic"),
    "incompressible-elasticity": ("dense","lower"),
    "mixed-pressure-displacement": ("lower","dense"),
    "contact-kkt": ("dense","lower"),
    "harmonic-real": ("ilutp","numeric","near-resonance"),
    "modal-shift-invert": ("retained","fresh"),
    "buckling-inner": ("fresh",),
    "sensitivity-adjoint": ("fresh",),
}
parser=argparse.ArgumentParser()
parser.add_argument("--out",type=pathlib.Path)
args=parser.parse_args()
if args.out:
    args.out.mkdir(parents=True,exist_ok=True)
def run(*cmd, expected=0):
    p=subprocess.run([str(exe),*cmd],capture_output=True,text=True,timeout=120,env=os.environ.copy())
    assert p.returncode==expected,(cmd,p.returncode,p.stdout,p.stderr)
    return p
assert set(run("--list").stdout.splitlines())==set(profiles)
assert len(run("--describe").stdout.splitlines())==len(profiles)
for profile,variants in profiles.items():
    for variant in variants:
        opts=["--side","8"] if profile in ("incompressible-elasticity","mixed-pressure-displacement") else ["--size","64"]
        p=run(profile,*opts,"--variant",variant)
        rows=list(csv.DictReader(io.StringIO(p.stdout)))
        assert len(rows)==(1 if profile in ("modal-shift-invert","sensitivity-adjoint") else 4),(profile,rows)
        for i,r in enumerate(rows):
            assert r["profile"]==profile and r["variant"]==variant and int(r["step"])==i,r
            assert int(r["linear_solves"])>=1 and int(r["iterations"])>=1,r
            for key,limit in (("linear_residual",1e-9),("state_error",1e-7),("equilibrium",1e-8),("field0_residual",1e-8),("field1_residual",1e-8)):
                assert math.isfinite(float(r[key])) and 0<=float(r[key])<=limit,r
        if profile=="thermomechanical-block":
            assert {int(r["linear_solves"]) for r in rows}==({2} if variant=="split" else {1})
        if profile=="incompressible-elasticity":
            assert all(float(r["quantity"])==0 and int(r["active_constraints"])==12 for r in rows)
        if profile=="mixed-pressure-displacement":
            assert all(float(r["quantity"])==0.2 and int(r["active_constraints"])==12 for r in rows)
        if profile=="contact-kkt":
            assert [int(float(r["quantity"])) for r in rows]==[5,10,5,10]
            assert all(int(r["active_constraints"])==2 and int(r["outer_iterations"])>=2 for r in rows)
        if profile=="harmonic-real":
            if variant=="near-resonance":
                lam=3-2*math.cos(math.pi*(64//3)/65)
                for r,shift in zip(rows,(-1e-3,-1e-5,0,1e-3)):
                    assert abs(float(r["quantity"])**2-lam-shift)<1e-12,r
                assert any(int(r["iterations"])>1 for r in rows),rows
            else:
                assert [float(r["quantity"]) for r in rows]==[0.5,1.1,1.4,1.65]
            assert len({r["nnz"] for r in rows})==1
        if profile=="modal-shift-invert":
            r=rows[0];target=3-2*math.cos(math.pi*(64//3)/65)
            assert abs(float(r["quantity"])-target)<1e-8,r
            assert int(r["outer_iterations"])>=2 and int(r["linear_solves"])==int(r["outer_iterations"]),r
        if profile=="buckling-inner":
            critical=3-2*math.cos(math.pi/65)
            assert all(abs(float(r["reference"])-critical)<1e-12 for r in rows)
            assert [float(r["quantity"])<critical for r in rows]==[True,True,False,False]
        if profile=="sensitivity-adjoint":
            r=rows[0]
            assert abs(float(r["quantity"]))>0.01 and abs(float(r["quantity"])-float(r["reference"]))<1e-6,r
            assert int(r["linear_solves"])==6,r
        if args.out:
            (args.out/f"{profile}-{variant}.csv").write_text(p.stdout)
        print(f"MULTIPHYSICS {profile} {variant} PASS")
run("unknown",expected=2)
run("contact-kkt","--variant","jacobi",expected=2)
run("incompressible-elasticity","--size","32",expected=2)
run("harmonic-real","--variant","numeric","--maxiter","1",expected=10)
print("MULTIPHYSICS failure and input contracts PASS")
