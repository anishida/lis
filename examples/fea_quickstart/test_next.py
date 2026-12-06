"""Regression for the opt-in native example driver; no external dependencies."""
import csv
import io
import os
import re
from pathlib import Path
import subprocess
import tempfile
import unittest

BIN = Path(__file__).with_name("fea_next")
def invoke(*args):
    return subprocess.run([str(BIN), *map(str,args)], text=True,
                          capture_output=True, timeout=60, check=False)

def matrix(path,n,entries):
    path.write_text("%%MatrixMarket matrix coordinate real general\n"
                    + f"{n} {n} {len(entries)}\n"
                    + "".join(f"{i+1} {j+1} {v}\n" for i,j,v in entries))
    return path

class NativeExamples(unittest.TestCase):
    def test_examples(self):
        listed=invoke("--list")
        self.assertEqual(listed.returncode,0,listed.stderr)
        enabled=set(listed.stdout.splitlines())
        expected=set(os.environ.get("FEA_NEXT_EXPECT","").split())
        self.assertEqual(enabled,expected)
        self.assertNotEqual(invoke("not-a-profile").returncode,0)
        if not enabled:
            self.assertNotEqual(invoke("split-import").returncode,0)
            return
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            d=matrix(p/"D.mtx",4,[(i,i,i+4) for i in range(4)])
            e=[(i,i,i+4) for i in range(4)]+[(i,i+1,-1) for i in range(3)]+[(i+1,i,-1) for i in range(3)]
            a=matrix(p/"A.mtx",4,e)
            c=matrix(p/"C.mtx",4,[(i,i,1) for i in range(4)]+[(0,3,0.2),(3,0,0.2)])
            badscale=matrix(p/"S.mtx",4,[(i,i,10.0**(i*6-9)) for i in range(4)])
            n=256; nodes=n//2
            entries=[]
            for i in range(n):
                j=i%nodes
                entries.extend([(i,i,4 if i<nodes else 3.5),(i,(i+nodes)%n,0.35)])
                if j: entries.append((i,i-1,-1))
                if j+1<nodes: entries.append((i,i+1,-1))
            vec=matrix(p/"V.mtx",n,entries)
            groups=p/"groups.txt"
            groups.write_text(f"{n} {nodes} 2\n"+"".join(
                f"{i%nodes} {int(i<nodes)} {int(i>=nodes)}\n" for i in range(n)))
            cases={
                "split-import": ([],3,[0,1,1]),
                "sequence-structural": ([32,d,a,a,d],4,[0,1,1,0]),
                "parametric-csr": ([32,a,d,c,1,2,0,1,4,1],2,[0,1]),
                "ruiz-general": ([a],1,None),
                "ruiz-spd": ([badscale],1,None),
                "fallback-native": ([a,401,1],1,None),
                "vector-amg-grouped": ([vec,groups],1,[0]),
            }
            for name in sorted(enabled):
                with self.subTest(profile=name):
                    args,count,actions=cases[name]
                    result=invoke(name,*args)
                    self.assertEqual(result.returncode,0,result.stderr+result.stdout)
                    # LIS Matrix Market input emits a size diagnostic on stdout.
                    # Remove only that known diagnostic, not arbitrary malformed CSV.
                    lines=[line for line in result.stdout.splitlines()
                           if line.strip() and not re.fullmatch(
                               r"matrix size = \d+ x \d+ \(\d+ nonzero entries\)",line)]
                    self.assertTrue(lines,result.stdout)
                    self.assertEqual(lines[0],
                        "profile,step,nnz,action,iterations,physical_residual,forward_error,wall_s,certified")
                    rows=list(csv.DictReader(io.StringIO("\n".join(lines))))
                    self.assertEqual(len(rows),count)
                    for i,row in enumerate(rows):
                        self.assertEqual(row["profile"],name)
                        self.assertEqual(int(row["step"]),i)
                        self.assertEqual(row["certified"],"1")
                        self.assertLessEqual(float(row["physical_residual"]),1e-8)
                        self.assertLess(float(row["forward_error"]),1e-6)
                    if actions is not None:
                        self.assertEqual([int(r["action"]) for r in rows],actions)
                    if name=="sequence-structural":
                        self.assertNotEqual(rows[0]["nnz"],rows[1]["nnz"])
                    if name=="parametric-csr":
                        self.assertEqual(rows[0]["nnz"],rows[1]["nnz"])
                        self.assertNotEqual(invoke(name,1,a,d,c,1,1,1).returncode,0)
                    if name=="fallback-native":
                        self.assertGreater(int(rows[0]["action"]),0)
                        self.assertNotEqual(invoke(name,a,1,1).returncode,0)
if __name__=="__main__":
    unittest.main()
