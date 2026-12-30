#!/usr/bin/env python3
"""Exercise every advertised scalar and typed profile, including output contracts.

Synthetic fixtures verify the example drivers, not production FE performance.
Run after building fea_bench and fea_typed against the same LIS.
"""
import csv
import io
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE", LIS_OPENCL="0")

def matrix(path, n, entries, symmetric=True):
    kind = "symmetric" if symmetric else "general"
    with path.open("w") as f:
        f.write(f"%%MatrixMarket matrix coordinate real {kind}\n")
        f.write(f"{n} {n} {len(entries)}\n")
        for i,j,v in entries:
            f.write(f"{i+1} {j+1} {v:.17g}\n")
    return str(path)

class Profiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        p = Path(cls.temp.name)
        cls.chain = matrix(p/"chain.mtx",32,[(i,i,4) for i in range(32)]+
                           [(i,i-1,-1) for i in range(1,32)])
        cls.geo = str(p/"geo.txt")
        (p/"geo.txt").write_text("2 16\n"+"".join(f"{i} 0 {2*i} {2*i+1}\n" for i in range(16)))
        # Strictly diagonally dominant symmetric tangents with explicit
        # geometry and a two-part label map. These are manufactured linear
        # sequences, not a physical nonlinear/contact simulation.
        n = 64
        cls.nonlinear = matrix(p/"nonlinear.mtx",n,[(i,i,4) for i in range(n)]+
                               [(i,i-1,-1) for i in range(1,n)])
        cls.nonlinear_geo = str(p/"nonlinear_geo.txt")
        (p/"nonlinear_geo.txt").write_text("2 32\n"+"".join(
            f"{i} 0 {2*i} {2*i+1}\n" for i in range(n//2)))
        cls.partition = str(p/"partition.txt")
        (p/"partition.txt").write_text("\n".join(str(i//32) for i in range(n))+"\n")
        cls.kkt = matrix(p/"kkt.mtx",4,[(0,0,4),(1,1,5),(1,0,-1),
                         (2,0,1),(2,1,-1),(2,2,-0.5),(3,1,1),(3,3,-0.4)])
        cls.primal_geo = str(p/"primal_geo.txt")
        (p/"primal_geo.txt").write_text("2 1\n0 0 0 1\n")
        cls.general = matrix(p/"general.mtx",4,[(0,0,4),(0,1,-0.5),(1,0,-1),
                             (1,1,5),(2,2,6),(2,3,0.3),(3,2,-0.8),(3,3,7)],False)
        cls.stiffness = matrix(p/"stiffness.mtx",4,[(i,i,d) for i,d in enumerate([4,10,18,28])])
        cls.mass = matrix(p/"mass.mtx",4,[(i,i,d) for i,d in enumerate([1,2,3,4])])
        # General numerical values, symmetric sparsity. Reverse coordinate
        # order to force unsorted rows in the Matrix Market CSR reader.
        entries = [(i,i,5+i/32) for i in range(32)]+[(i,i-1,-1.2) for i in range(1,32)]+[(i-1,i,-0.6) for i in range(1,32)]
        cls.unsorted = matrix(p/"unsorted.mtx",32,sorted(entries,reverse=True),False)
        cls.sorted = matrix(p/"sorted.mtx",32,sorted(entries),False)
        cls.duplicate = matrix(p/"duplicate.mtx",2,[(0,0,4),(1,1,5),(0,1,-1),(0,1,-2),(1,0,-1)],False)
        cls.asymmetric_pattern = matrix(p/"asym_pattern.mtx",2,[(0,0,4),(1,1,5),(0,1,-1)],False)

    def invoke(self, tool, *args, expected=0, env=None, diagnostic=None):
        child_env = dict(ENV)
        if env is not None:
            for key, value in env.items():
                if value is None:
                    child_env.pop(key,None)
                else:
                    child_env[key] = value
        result = subprocess.run([str(HERE/tool),*map(str,args)],
                                capture_output=True,text=True,env=child_env,timeout=45)
        if expected is None:
            self.assertNotEqual(result.returncode,0,result.stdout+result.stderr)
        else:
            self.assertEqual(result.returncode,expected,result.stdout+result.stderr)
        if diagnostic is not None:
            self.assertIn(diagnostic,result.stderr,result.stdout+result.stderr)
        return result.stdout

    def records(self, output, header, profile, count):
        # LIS may print matrix-size diagnostics before the CSV header.
        rows = output.splitlines()
        heads = [i for i,line in enumerate(rows) if line.startswith(header)]
        self.assertEqual(len(heads),1,output)
        data = list(csv.DictReader(io.StringIO("\n".join(
            [rows[heads[0]]]+[line for line in rows[heads[0]+1:] if line.startswith(profile+",")]))))
        self.assertEqual(len(data),count,output)
        self.assertTrue(all(None not in row and None not in row.values() for row in data),output)
        return data

    def test_all_scalar(self):
        cases = {}
        for profile in ("spd","spd-ssor","spd-amg","dynamic-implicit","dynamic-implicit-jacobi"):
            cases[profile] = (self.chain,(),1)
        for profile in ("general","ilutp","ilutp-light","ilutp-strong","ilutp-max",
                        "general-low-memory","general-fp32"):
            cases[profile] = (self.general,(),1)
        for profile in ("elasticity","balanced","contact-penalty"):
            cases[profile] = (self.chain,(self.geo,),1)
        for profile in ("symmetric-indefinite","indefinite-robust","contrast-robust"):
            cases[profile] = (self.kkt,(),1)
        for profile in ("saddle-point","saddle-point-small"):
            cases[profile] = (self.kkt,("2",),1)
        cases["saddle-point-amg"] = (self.kkt,("2",self.primal_geo),1)
        cases["saddle-point-amg-sequence"] = (self.kkt,("2",self.primal_geo),3)
        for profile in ("sequence-jacobi","dynamic-implicit-sequence","sequence-recycle","sequence-amg",
                        "sequence-symbolic","sequence-symbolic-adaptive"):
            cases[profile] = (self.chain,(),3)
        cases["sequence"] = (self.chain,(self.geo,),3)
        cases["sequence-mfamg-recycle"] = (self.nonlinear,(self.nonlinear_geo,),3)
        cases["contact-camfamg"] = (self.nonlinear,(self.nonlinear_geo,self.partition),3)
        names = [l.split("\t")[0] for l in self.invoke("fea_bench","--list").splitlines()]
        self.assertCountEqual(names,cases)
        for profile,(path,extra,count) in cases.items():
            with self.subTest(profile=profile):
                rows = self.records(self.invoke("fea_bench",path,profile,*extra),
                                    "profile,n,nnz,",profile,count)
                for row in rows:
                    self.assertEqual(row["certified"],"1")
                    self.assertEqual(row["status"],"0")
                    self.assertLessEqual(float(row["relative_residual"]),1e-8)
                    self.assertTrue(math.isfinite(float(row["relative_forward_error"])))
                    if profile in ("spd-amg","sequence-amg"):
                        self.assertEqual(row["rank"],"1")
                print(f"PROFILE PASS {profile} rows={count}",flush=True)

    def test_kkt_amg_profile_guards(self):
        for profile in ("saddle-point-amg","saddle-point-amg-sequence"):
            self.invoke("fea_bench",self.kkt,profile,"2",expected=2)
            self.invoke("fea_bench",self.kkt,profile,"4",self.primal_geo,expected=2)
            self.invoke("fea_bench",self.kkt,profile,"2",self.geo,expected=2)
            self.invoke("fea_bench",self.kkt,profile,"2",self.primal_geo,
                        env={"LIS_OPENCL":"auto"},expected=2,
                        diagnostic="backend-or-layout")
            self.invoke("fea_bench",self.general,profile,"2",self.primal_geo,
                        expected=None)

    def test_all_typed(self):
        names = self.invoke("fea_typed","--list").splitlines()
        self.assertCountEqual(names,["multi-rhs-spd","multi-rhs-general","modal-lowest"])
        for profile,path in (("multi-rhs-spd",self.chain),("multi-rhs-general",self.general)):
            with self.subTest(profile=profile):
                rows = self.records(self.invoke("fea_typed",profile,path,2),"profile,rhs,",profile,2)
                for j,row in enumerate(rows):
                    self.assertEqual(int(row["rhs"]),j)
                    self.assertLessEqual(float(row["relative_residual"]),1e-8)
                    self.assertLess(float(row["relative_forward_error"]),1e-6)
                print(f"PROFILE PASS {profile} rows=2",flush=True)
        rows = self.records(self.invoke("fea_typed","modal-lowest",self.stiffness,self.mass,2),
                            "profile,mode,","modal-lowest",2)
        for j,(row,want) in enumerate(zip(rows,[4.0,5.0])):
            self.assertEqual(int(row["mode"]),j)
            self.assertAlmostEqual(float(row["eigenvalue"]),want,places=7)
            self.assertLessEqual(float(row["normwise_residual"]),1e-10)
            self.assertTrue(math.isfinite(float(row["action_relative_residual"])))
        print("PROFILE PASS modal-lowest eigenvalues=4,5",flush=True)

    def test_symbolic_input_order(self):
        for profile in ("sequence-symbolic","sequence-symbolic-adaptive"):
            for path in (self.sorted,self.unsorted):
                with self.subTest(profile=profile,path=path):
                    rows = self.records(self.invoke("fea_bench",path,profile),
                                        "profile,n,nnz,",profile,3)
                    for row in rows:
                        self.assertEqual(row["certified"],"1")
                        self.assertLessEqual(float(row["relative_residual"]),1e-8)
                        self.assertLess(float(row["relative_forward_error"]),1e-6)
            for path in (self.duplicate,self.asymmetric_pattern):
                with self.subTest(profile=profile,rejected=path):
                    self.invoke("fea_bench",path,profile,expected=None)

    def test_mass_dominated_contract(self):
        # SPD effective tangent K + s*I, not an arbitrary dynamic tangent.
        n, shift = 48, 10000.0
        entries = [(i,i,4.0+shift) for i in range(n*n)]
        entries += [(i,i-1,-1.0) for i in range(n*n) if i % n]
        entries += [(i,i-n,-1.0) for i in range(n,n*n)]
        path = matrix(Path(self.temp.name)/"mass_dominated.mtx",n*n,entries)
        for profile,count in (("spd-ssor",1),("dynamic-implicit",1),
                              ("dynamic-implicit-jacobi",1),("sequence-jacobi",3),
                              ("dynamic-implicit-sequence",3)):
            with self.subTest(profile=profile):
                rows = self.records(self.invoke("fea_bench",path,profile),
                                    "profile,n,nnz,",profile,count)
                for row in rows:
                    self.assertEqual(row["certified"],"1")
                    self.assertEqual(row["status"],"0")
                    self.assertLessEqual(float(row["relative_residual"]),1e-8)
                    self.assertLess(float(row["relative_forward_error"]),1e-6)

        # For this strongly diagonally dominant tangent, algebraic
        # aggregation can stall at the fine dimension (2304 > dense
        # terminal limit). The generic profile must not silently enable
        # an experimental terminal smoother or allocate an oversized
        # dense factor. Exercise both sides of the existing policy.
        for profile,count in (("spd-amg",1),("sequence-amg",3)):
            with self.subTest(profile=profile,sparse_terminal="disabled"):
                self.invoke("fea_bench",path,profile,expected=1,
                            env={"LIS_MFAMG_SPARSE_TERMINAL":"0"},
                            diagnostic="MFAMG HIERARCHY STALLED:")
            with self.subTest(profile=profile,sparse_terminal="enabled"):
                rows = self.records(self.invoke("fea_bench",path,profile,
                                    env={"LIS_MFAMG_SPARSE_TERMINAL":"1",
                                         "LIS_MFAMG_SPARSE_TERMINAL_PASSES":"8"},
                                    diagnostic="MFAMG SPARSE TERMINAL:"),
                                    "profile,n,nnz,",profile,count)
                for row in rows:
                    self.assertEqual(row["rank"],"1")
                    self.assertEqual(row["certified"],"1")
                    self.assertEqual(row["status"],"0")
                    self.assertLessEqual(float(row["relative_residual"]),1e-8)
                    self.assertLess(float(row["relative_forward_error"]),1e-6)
                print(f"MASS AMG PASS {profile} rows={count} sparse terminal opt-in",flush=True)

    def test_contrast_robust_contract(self):
        # Manufactured positive definite, strongly varying coefficient chain.
        n = 64
        diag = [1.0]*n
        entries = []
        for i in range(1,n):
            w = 1.0 if i < n//2 else 1e6
            diag[i-1] += w
            diag[i] += w
            entries.append((i,i-1,-w))
        entries += [(i,i,d) for i,d in enumerate(diag)]
        path = matrix(Path(self.temp.name)/"contrast.mtx",n,entries)
        for fixture in (path,self.general,self.kkt):
            with self.subTest(fixture=fixture):
                rows = self.records(self.invoke("fea_bench",fixture,"contrast-robust"),
                                    "profile,n,nnz,","contrast-robust",1)
                row = rows[0]
                self.assertEqual(row["certified"],"1")
                self.assertEqual(row["status"],"0")
                self.assertLessEqual(float(row["relative_residual"]),1e-8)
                self.assertTrue(math.isfinite(float(row["relative_forward_error"])))

    def test_contrast_2d_contract(self):
        # Shifted weighted graph Laplacian: genuinely 2D fill, 1e6 edge
        # contrast, SPD with lambda_min >= shift and lambda_max <= shift+8e6.
        side, shift = 12, 100.0
        n = side*side
        diag = [shift]*n
        entries = []
        for i in range(n):
            for j in (i-1 if i%side else -1, i-side if i>=side else -1):
                if j<0:
                    continue
                w = 1e6 if i%side>=side//2 and j%side>=side//2 else 1.0
                diag[i] += w
                diag[j] += w
                entries.append((i,j,-w))
        entries += [(i,i,d) for i,d in enumerate(diag)]
        path = matrix(Path(self.temp.name)/"contrast_2d.mtx",n,entries)
        rows = self.records(self.invoke("fea_bench",path,"contrast-robust"),
                            "profile,n,nnz,","contrast-robust",1)
        row = rows[0]
        self.assertEqual(row["certified"],"1")
        self.assertEqual(row["status"],"0")
        self.assertLessEqual(float(row["relative_residual"]),1e-8)
        # Bound from kappa_2(A)*relative residual, plus roundoff margin.
        self.assertLess(float(row["relative_forward_error"]),1e-3)

    def test_native_fea_metadata(self):
        path = self.nonlinear
        geo = self.nonlinear_geo
        self.invoke("fea_bench",path,"contact-camfamg",geo,expected=2)
        self.invoke("fea_bench",path,"sequence-mfamg-recycle",geo,self.partition,expected=2)
        self.invoke("fea_bench",self.chain,"sequence-mfamg-recycle",self.geo,
                    expected=2,diagnostic="native FEA profile unavailable: dimension")
        for value in (None,"","1","auto"):
            with self.subTest(opencl=value):
                self.invoke("fea_bench",path,"contact-camfamg",geo,self.partition,
                            expected=2,env={"LIS_OPENCL":value},
                            diagnostic="native FEA profile unavailable: backend-or-layout")
        # A long run of leading zeros is one valid decimal label, not
        # several width-limited tokens. Preserve the same two partitions.
        leading = Path(self.temp.name)/"leading_zero_partition.txt"
        leading.write_text(" ".join(["0"*128]+["0"]*31+["1"]*32))
        rows = self.records(self.invoke("fea_bench",path,"contact-camfamg",geo,leading),
                            "profile,n,nnz,","contact-camfamg",3)
        for row in rows:
            self.assertEqual(row["certified"],"1")
            self.assertLessEqual(float(row["relative_residual"]),1e-8)
        for i,labels in enumerate(([0]*63,[0]*65,[-1]+[0]*63,
                                   [64]+[0]*63,["invalid"]+[0]*63,
                                   ["+0"]+[0]*63,["0\x00x"]+[0]*63,
                                   ["9"*200]+[0]*63)):
            bad = Path(self.temp.name)/f"bad_partition_{i}.txt"
            bad.write_text(" ".join(map(str,labels)))
            self.invoke("fea_bench",path,"contact-camfamg",geo,bad,
                        expected=2,diagnostic="invalid contact partition labels")

    def test_invalid_args(self):
        for profile,extra in (("balanced",()),("saddle-point",()),
                              ("saddle-point",("0",)),("saddle-point",("4",)),
                              ("saddle-point",("2x",)),("general",("unexpected",)),
                              ("unknown",())):
            with self.subTest(profile=profile,extra=extra):
                self.invoke("fea_bench",self.kkt,profile,*extra,expected=2)
        for args in (("modal-lowest",self.stiffness,self.mass,9),
                     ("multi-rhs-spd",self.chain,17),
                     ("multi-rhs-general",self.general,0)):
            self.invoke("fea_typed",*args,expected=2)
        self.invoke("fea_typed","modal-lowest",self.stiffness,self.chain,2,expected=None)

if __name__=="__main__":
    unittest.main(verbosity=2)
