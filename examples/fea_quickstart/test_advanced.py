"""Independent workflow acceptance, including cold baselines and failures."""
import csv
import io
import math
import os
import pathlib
import re
import subprocess
import sys

binary = pathlib.Path(__file__).with_name("fea_advanced")
profiles = {"thermal-transient", "dynamic-newmark", "nonlinear-inexact",
            "contact-adaptive", "multi-load-recycle", "nonlinear-structural",
            "elasticity-grouped", "elasticity-adaptive", "elasticity-robust",
            "multi-load-block", "fea-auto-native"}

def run(*args, expected=0):
    p = subprocess.run([str(binary), *args], text=True, capture_output=True,
                       timeout=90, env=os.environ.copy())
    if p.returncode != expected:
        raise AssertionError((args, p.returncode, p.stdout, p.stderr))
    return p

def rows(p):
    data = list(csv.DictReader(io.StringIO(p.stdout)))
    assert data, p.stdout
    for r in data:
        for key in ("linear_tol", "linear_residual", "state_error", "equilibrium", "wall_s"):
            assert math.isfinite(float(r[key])) and float(r[key]) >= 0, r
        assert float(r["linear_residual"]) <= 1.011 * float(r["linear_tol"]), r
        assert int(r["attempts"]) >= 1, r
    return data

assert set(run("--list").stdout.splitlines()) == profiles
assert len(run("--describe").stdout.splitlines()) == len(profiles)
for profile in sorted(profiles):
    for reuse in ((None,) if profile in ("fea-auto-native", "elasticity-robust") else (None, "fresh")):
        args = [profile, "--dim", "2", "--side", "8"] if profile.startswith("elasticity-") else [profile, "--size", "64"]
        if reuse:
            args += ["--reuse", reuse]
        p = run(*args)
        data = rows(p)
        assert {int(r["step"]) for r in data} == set(range(4))
        for step in range(4):
            last = [r for r in data if int(r["step"]) == step][-1]
            assert float(last["state_error"]) <= (1e-7 if profile.startswith("elasticity-") else 1e-8), last
            assert float(last["equilibrium"]) <= 1e-8, last
        if profile in ("nonlinear-inexact", "contact-adaptive", "nonlinear-structural"):
            assert len(re.findall(r"^FEA_STEP .* PASS$", p.stderr, re.M)) == 4, p.stderr
            if profile == "nonlinear-inexact":
                assert len({r["linear_tol"] for r in data}) > 1
            if profile in ("contact-adaptive", "nonlinear-structural"):
                assert re.findall(r"active=(\d) PASS", p.stderr) == ["0","1","0","1"]
                assert {int(r["nnz"]) for r in data} == {190,192}
                if reuse is None:
                    assert {"0","1"} <= {r["action"] for r in data}
        if profile == "multi-load-recycle":
            assert max(int(r["recycle_dim"]) for r in data) > 0, data
            if reuse is None:
                assert int(data[0]["recycle_before"]) == 0
                assert max(int(r["recycle_before"]) for r in data[1:]) > 0, data
            else:
                assert all(int(r["recycle_before"]) == 0 for r in data), data
        if profile == "elasticity-adaptive":
            ages = [int(r["precon_age"]) for r in data]
            assert all(0 <= age <= 2 for age in ages), data
            assert (max(ages) == 0 if reuse else max(ages) > 0), data
        if profile == "elasticity-grouped":
            assert [int(r["rebuilds"]) for r in data] == ([1,1,1,1] if reuse else [1,0,0,0])
        if profile == "fea-auto-native":
            assert [int(r["action"]) for r in data] == [20,10,20,10], data
            assert all(1 <= int(r["reserved_iterations"]) <= 300 for r in data)
            assert all(int(r["attempts"]) >= 2 for r in data[::2])
        if profile == "multi-load-block" and reuse is None:
            assert {r["action"] for r in data} == {"30"}
            assert len({r["iterations"] for r in data}) == 1
        print(f"ADVANCED {profile} {reuse or 'default'} PASS")
for profile in ("elasticity-grouped", "elasticity-adaptive", "elasticity-robust"):
    data = rows(run(profile, "--dim", "3", "--side", "5"))
    assert len(data) == 4 and max(float(r["state_error"]) for r in data) <= 1e-7
    print(f"ADVANCED {profile} 3D PASS")
run("unknown", expected=2)
run("thermal-transient", "--size", "3", expected=2)
run("contact-adaptive", "--reuse", "numeric", expected=2)
run("dynamic-newmark", "--maxiter", "1", expected=10)
print("ADVANCED invalid arguments and exhausted solve PASS")
