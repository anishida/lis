"""Real LIS process-isolation smoke test, no external matrix downloads."""
import csv
import io
import pathlib
import subprocess
import sys
import tempfile

root = pathlib.Path(__file__).parent
with tempfile.TemporaryDirectory() as work:
    path = pathlib.Path(work) / "fixture.mtx"
    n = 64
    lines = ["%%MatrixMarket matrix coordinate real general", f"{n} {n} {3*n-2}"]
    for i in range(1, n+1):
        if i > 1:
            lines.append(f"{i} {i-1} -1")
        lines.append(f"{i} {i} 3")
        if i < n:
            lines.append(f"{i} {i+1} -1")
    path.write_text("\n".join(lines)+"\n")
    for operator, first in (("general", "general-low-memory"), ("spd", "spd")):
        p = subprocess.run([sys.executable, str(root/"fea_auto.py"), str(path),
                            "--policy", "fea-memory-budget", "--operator", operator,
                            "--memory-mib", "256", "--timeout", "30"],
                           capture_output=True, text=True, timeout=40)
        assert p.returncode == 0, (p.returncode, p.stdout, p.stderr)
        assert f'"profile": "{first}"' in p.stderr, p.stderr
        lines = [line for line in p.stdout.splitlines()
                 if line and not __import__("re").fullmatch(r"matrix size = \d+ x \d+ \(\d+ nonzero entries\)", line)]
        data = list(csv.DictReader(io.StringIO("\n".join(lines))))
        assert len(data) == 1 and data[0]["profile"] == first, data
        assert data[0]["certified"] == "1" and float(data[0]["relative_residual"]) <= 1e-8, data
        print(f"ADVANCED fea-memory-budget {operator} PASS")
