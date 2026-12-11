"""Dependency-free tests of the optional offline tools; no GPU required."""
import importlib.util
from pathlib import Path
import tempfile
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / (name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


spv = load("build_opencl_spirv")
ccx = load("calculix_matrixstorage_to_mtx")
bench = load("benchmark_opencl")
qualify = load("qualify_opencl")
tune = load("benchmark_spmv_tune")
sys.path.insert(0, str(ROOT / "tools"))
reuse = load("benchmark_opencl_reuse")


class OfflineTools(unittest.TestCase):
    def test_extract(self):
        source = spv.extract(spv.HEADER.read_text(encoding="utf-8"))
        self.assertIn(b"__kernel void lis_halo_spmv(", source)
        fp32=spv.extract(spv.HEADER.with_name("lis_opencl_fp32.h").read_text(encoding="utf-8"),"fp32")
        self.assertIn(b"__kernel void csr_spmv_group32(",fp32)
        self.assertIn(b"__kernel void lis_amg_block32(",fp32)
        self.assertIn(b"__kernel void lis_ilu_batch32(",fp32)
        self.assertNotIn(b"double",fp32)
        self.assertNotEqual(spv.fingerprint(fp32),spv.fingerprint(source))
        self.assertNotIn(b"lis_dot_subgroup(", source)
        self.assertEqual(spv.fingerprint(b"hello"), 0x4f9f2cab)
        self.assertNotEqual(spv.fingerprint(source), spv.fingerprint(source + b"\n"))

    def test_calculix(self):
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "model.sti", Path(d) / "K.mtx"
            src.write_text("1 1 4.0D+00\n1 2 -1\n2 2 3\n2 3 -2\n3 3 5\n")
            self.assertEqual(ccx.convert(src, dst), (3, 5))
            self.assertEqual(dst.read_text(), "%%MatrixMarket matrix coordinate real symmetric\n"
                             "3 3 5\n1 1 4\n2 1 -1\n2 2 3\n3 2 -2\n3 3 5\n")
            original = dst.read_bytes()
            for bad in ("1 1 4\n1 1 4\n", "2 1 1\n", "1 1 NaN\n",
                        "1 1 3\n1 3 2\n3 3 4\n", ""):
                src.write_text(bad)
                with self.assertRaises(ValueError):
                    ccx.convert(src, dst)
                self.assertEqual(dst.read_bytes(), original)

    def test_hardware_device_diagnostics(self):
        gpu = "LIS OpenCL: device type=GPU vendor=test name=GPU driver=test\n"
        cpu = "LIS OpenCL: device type=CPU vendor=test name=CPU driver=test\n"
        self.assertTrue(qualify.gpu_only(gpu))
        self.assertTrue(qualify.gpu_only(gpu + gpu))
        self.assertFalse(qualify.gpu_only(""))
        self.assertFalse(qualify.gpu_only(cpu))
        self.assertFalse(qualify.gpu_only(gpu + cpu))
        self.assertFalse(qualify.gpu_only("prefix " + gpu))

    def test_tuning_vector_and_budget(self):
        cert = "LIS OpenCL: resident CG certified in 12 iterations\n"
        vector = "LIS OpenCL: SpMV vector launches=12 local=128 lanes=8\n"
        measured = "LIS OpenCL: CG SpMV tune baseline=2 selected=3 probes=16 scalar_s=0.2 group_s=0.2 fused_s=0.2 vector_s=0.1 overhead_s=0.3\n"
        self.assertEqual(tune.parse_log(cert + vector + measured, True), (12, "vector", 0.3))
        scalar = "LIS OpenCL: SpMV launches scalar=12 group=0 local=0\n"
        fused = "LIS OpenCL: CG fused SpMV/DOT launches=12\n"
        old = "LIS OpenCL: CG SpMV tune baseline=2 selected=2 probes=8 scalar_s=0.2 group_s=-1 fused_s=0.1 overhead_s=0.3\n"
        self.assertEqual(tune.parse_log(cert + scalar + fused + old, True), (12, "fused", 0.3))
        self.assertEqual(tune.parse_log(cert + scalar + fused + old.replace("probes=8", "probes=0"), True), (12, "fused", 0.3))
        with self.assertRaises(ValueError):
            tune.parse_log(cert + vector + measured.replace("selected=3", "selected=0"), True)
        with self.assertRaises(ValueError):
            tune.parse_log(cert + vector.replace("launches=12", "launches=11") + measured, True)

    def test_repeated_certifications_and_windows_executable(self):
        header = "requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s\n"
        data = "opencl,cg,jacobi,3,7,0,3,1e-14,2e-14,0.2\n"
        log = "LIS OpenCL: device type=GPU vendor=test name=GPU driver=test\nLIS OpenCL: resident CG certified in 3 iterations\nLIS OpenCL: profile status=accepted total_s=0.1\n"
        self.assertEqual(len(reuse.samples((header+data)*3,log*3,"cg","jacobi",1e-12,3,0)),3)
        with self.assertRaises(ValueError):
            reuse.samples((header+data)*3,log*2,"cg","jacobi",1e-12,3,0)
        with self.assertRaises(ValueError):
            reuse.samples((header+data)*3,log.replace("3 iterations", "2 iterations")*3,"cg","jacobi",1e-12,3,0)
        mixed=log.replace("3 iterations\n","3 iterations (mixed)\n").replace("LIS OpenCL: profile status=accepted total_s=0.1\n","")
        self.assertEqual(len(reuse.samples((header+data)*3,mixed*3,"cg","jacobi",1e-12,3,0,"mixed")),3)
        with self.assertRaises(ValueError):
            reuse.samples((header+data)*3,mixed*3,"cg","jacobi",1e-12,3,0,"fp32")
        self.assertEqual(len(reuse.cpu_samples((header+data.replace("opencl","cpu"))*3,"","cg","jacobi",1e-12,3,0)),3)
        with self.assertRaises(ValueError):
            reuse.cpu_samples((header+data.replace("opencl","cpu"))*3,mixed,"cg","jacobi",1e-12,3,0)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test_opencl_csr.exe"
            path.touch()
            self.assertEqual(qualify.executable(Path(d),"test_opencl_csr"),path.resolve())

    def test_isai_cache_evidence(self):
        device="LIS OpenCL: device type=CPU vendor=test name=PoCL driver=test\n"
        build="LIS OpenCL: native ISAI factor upper=0 cap=12 nnz=3 visits=4 status=ok\nLIS OpenCL: native ISAI factor upper=1 cap=24 nnz=3 visits=4 status=ok\n"
        miss="LIS OpenCL: exact ISAI cache miss\n"
        hit="LIS OpenCL: exact ISAI cache hit\n"
        cert="LIS OpenCL: native ISAI storage=fp64 lanes=1 local=0 payload_L=12 payload_U=12\nLIS OpenCL: resident FGMRES certified in 3 iterations\n"
        apply="LIS OpenCL: native ISAI applications=3 spmv_launches=6\n"
        candidate="LIS OpenCL: ISAI cache candidate key=16 payload=24\n"
        cold=miss+build+cert+candidate+apply
        warm=hit+cert+candidate+apply
        log=device+cold+warm+warm
        self.assertEqual(reuse.isai_cache_evidence(log,3,1,"fp64",1)["inverse_hits"],2)
        self.assertEqual(reuse.isai_cache_evidence(device+(build+cert+apply)*3,3,0,"fp64",1)["inverse_builds"],6)
        for bad in (device+warm+cold+warm,log.replace("spmv_launches=6","spmv_launches=5"),
                    log.replace("status=ok","status=rejected",1),log.replace("type=CPU","type=UNKNOWN"),
                    log.replace(candidate,"",1),log.replace("storage=fp64","storage=fp16",1),
                    log+"LIS OpenCL: device type=GPU vendor=test name=other driver=test\n"):
            with self.assertRaises(ValueError):
                reuse.isai_cache_evidence(bad,3,1,"fp64",1)

    def test_sequence_choice(self):
        def case(cold,warm):
            return {"samples":[dict(valid=True,rows=12,nnz=36,wall_s=t) for t in (cold,warm,warm)]}
        summary=dict(errors=[],comparison="inverse-cache",physical_gpu=True,
                     cases={"cpu":case(.2,.2),"inverse-cache-0":case(2.,.15),
                            "inverse-cache-1":case(3.,.05)})
        self.assertEqual(reuse.sequence_choice(summary,1)["recommended_candidate"],"cpu")
        self.assertEqual(reuse.sequence_choice(summary,100)["recommended_candidate"],"inverse-cache-1")
        summary["physical_gpu"]=False
        result=reuse.sequence_choice(summary,100)
        self.assertEqual(result["recommended_candidate"],"cpu")
        self.assertEqual(result["lowest_measured_model"],"inverse-cache-1")
        for count in (0,-1,1000001,True):
            with self.assertRaises(ValueError):reuse.sequence_choice(summary,count)
        summary["cases"]["cpu"]["samples"][0]["valid"]=False
        with self.assertRaises(ValueError):reuse.sequence_choice(summary,10)
        summary["cases"]["cpu"]["samples"][0]["valid"]=True
        summary["cases"]["cpu"]["samples"][0]["wall_s"]=float("nan")
        with self.assertRaises(ValueError):reuse.sequence_choice(summary,10)

    def test_native_factor_evidence(self):
        gpu="LIS OpenCL: device type=GPU vendor=test name=card driver=1\n"
        cert="LIS OpenCL: resident FGMRES certified in 3 iterations\n"
        direct="LIS OpenCL: ILU schedule levels_L=2 levels_U=2 max_width_L=1 max_width_U=1 direct_applies=3 direct_level_launches=12\n"
        ts="LIS OpenCL: native TNS selected degree=2\n"
        ta="LIS OpenCL: native TNS degree=2 applications=3 launches=18\n"
        fs="LIS OpenCL: native FSAI selected cap=3 nnz=12 work=500\n"
        fa="LIS OpenCL: native FSAI applications=3 spmv_launches=6\n"
        self.assertEqual(reuse.factor_evidence(gpu+(cert+direct)*2,2,"tns",2,False)["factor"],"exact-ilut")
        self.assertEqual(reuse.factor_evidence(gpu+cert*2,2,"fsai",3,False)["factor"],"jacobi")
        self.assertEqual(reuse.factor_evidence(gpu+(ts+cert+ta)*2,2,"tns",2,True)["factor_launches"],[18,18])
        self.assertEqual(reuse.factor_evidence(gpu+(fs+cert+fa)*2,2,"fsai",3,True)["applications"],[3,3])
        # Accept both the historical and current FSAI selection record, but
        # reject malformed sorting flags and incorrect application counters.
        for flag in (0,1):
            updated=fs.rstrip()+f" sorted_copy={flag}\n"
            self.assertEqual(reuse.factor_evidence(gpu+(updated+cert+fa)*2,2,"fsai",3,True)["factor_launches"],[6,6])
            with self.assertRaises(ValueError):
                reuse.factor_evidence(gpu+updated+cert+fa.replace("launches=6","launches=5"),1,"fsai",3,True)
        for bad in (fs.rstrip()+" sorted_copy=2\n", fs.rstrip()+" sorted_copy=garbage\n"):
            with self.assertRaises(ValueError):
                reuse.factor_evidence(gpu+bad+cert+fa,1,"fsai",3,True)
            with self.assertRaises(ValueError):
                reuse.factor_evidence(gpu+bad+cert,1,"fsai",3,False)
        for bad in (gpu+(ts+ta+cert)*2,gpu+(ts+cert+ta)*2+ta,
                    gpu+(ts+cert+ta.replace("launches=18","launches=17"))*2,
                    gpu+(ts+cert+ta)*2+"LIS OpenCL: device type=CPU vendor=test name=other driver=1\n"):
            with self.assertRaises(ValueError):
                reuse.factor_evidence(bad,2,"tns",2,True)
        with self.assertRaises(ValueError):
            reuse.factor_evidence(gpu+(fs+cert+fa)*2,2,"fsai",4,True)
        with self.assertRaises(ValueError):
            reuse.factor_evidence(gpu+cert*2,2,"tns",2,False)

    def test_adaptive_evidence(self):
        gpu="LIS OpenCL: device type=GPU vendor=test name=card driver=1\n"
        full="LIS OpenCL: adaptive precon selected=tns degree=4 direct_s=0.1 tns_s=0.01 setup_s=0.001 exact_q0=0 exact_q1=0 tns_q0=0 tns_q1=0 expected=64\n"
        pilot="LIS OpenCL: adaptive precon pilot_s=0.01 status=completed\n"
        cert="LIS OpenCL: adaptive precon certified selected=tns applications=3\nLIS OpenCL: resident FGMRES certified in 3 iterations\n"
        hit="LIS OpenCL: adaptive precon cache hit selected=tns prior_iterations=3\n"
        fresh="LIS OpenCL: adaptive precon fresh RHS selected=tns exact_q0=0 tns_q0=0.0001\n"
        trace=gpu+full+pilot+cert+hit+cert
        result=reuse.adaptive_evidence(trace,2,"tns-cache",True)
        self.assertEqual((result["full_pilots"],result["decision_hits"],result["applications"]),(1,1,[3,3]))
        result=reuse.adaptive_evidence(gpu+full+pilot+cert+fresh+pilot+hit+cert,2,"tns-revalidate",True)
        self.assertEqual(result["fresh_checks"],1)
        for bad in (trace.replace("applications=3","applications=2"),trace+hit,
                    trace.replace("status=completed","status=rejected"),trace.replace("pilot_s=0.01","pilot_s=nan"),
                    gpu+full+cert+hit+cert,trace.replace("selected=tns prior","selected=exact prior")):
            with self.assertRaises(ValueError):reuse.adaptive_evidence(bad,2,"tns-cache",True)
        with self.assertRaises(ValueError):
            reuse.adaptive_evidence(gpu+full+pilot+cert+fresh.replace("0.0001","0.1")+pilot+hit+cert,2,"tns-revalidate",True)

    def test_block_evidence(self):
        gpu="LIS OpenCL: device type=GPU vendor=test name=card driver=1\n"
        resident="LIS OpenCL: resident FGMRES certified in 3 iterations\n"
        lu=("LIS OpenCL: native block LU selected dof=3 blocks=4 inverse_nnz=36 pivot_swaps=1\n"
            "LIS OpenCL: native block LU certified dof=3 iterations=3 applications=3 spmv_launches=3\n"+
            resident+"LIS OpenCL: native FSAI applications=3 spmv_launches=3\n")
        ilu=("LIS OpenCL: native block ILU0 selected dof=3 blocks=4 nnzb=12 levels_L=3 levels_U=3 dropped=2 pivot_swaps=1\n"
             "LIS OpenCL: native block ILU0 certified dof=3 iterations=3 applications=3 level_launches=18\n"+resident)
        spd=("LIS OpenCL: native block Jacobi selected dof=3 blocks=4 factor_nnz=24 work=123\n"
             "LIS OpenCL: native block Jacobi certified dof=3 iterations=3 applications=3\n"+
             resident+"LIS OpenCL: native FSAI applications=3 spmv_launches=6\n")
        local=spd.replace("work=123\n","work=123\nLIS OpenCL: native block Jacobi local-only dof=3 block_csr_nnz=36 original_nnz=48\n")
        for policy,trace,k in (("block3-lu",lu,3),("block3-ilu0",ilu,18),("block3",spd,6),("block3-local",local,6)):
            self.assertEqual(reuse.block_evidence(gpu+trace*2,2,policy,True,12)["factor_launches"],[k,k])
            self.assertEqual(reuse.block_evidence(gpu+resident*2,2,policy,False,12)["factor"],"jacobi")
            for bad in (gpu+trace, gpu+trace*3, gpu+trace.replace("applications=3","applications=2")*2,
                        gpu+trace*2+"LIS OpenCL: trial rejected\n"):
                with self.assertRaises(ValueError):reuse.block_evidence(bad,2,policy,True,12)
        with self.assertRaises(ValueError):reuse.block_evidence(gpu+lu*2,2,"block3",True,12)
        with self.assertRaises(ValueError):reuse.block_evidence(gpu+ilu.replace("level_launches=18","level_launches=17")*2,2,"block3-ilu0",True,12)
        with self.assertRaises(ValueError):reuse.block_evidence(gpu+lu*2,2,"block3-lu",True,13)
        with self.assertRaises(ValueError):reuse.block_evidence(gpu+lu*2,2,"block3-lu",False,12)

    def test_sell_cache_evidence(self):
        gpu="LIS OpenCL: device type=GPU vendor=test name=card driver=1\n"
        def trace(i,enabled=True):
            hit=int(enabled and i>0)
            return ("LIS OpenCL: FP32 SELL launches=10 builds=%d refreshes=0 fallback=0 cache_hits=%d\n"%(1-hit,hit)
                    +("LIS OpenCL: FP32 SELL cache candidate bytes=3340\n" if enabled else ""))
        log=gpu+"".join(trace(i) for i in range(3))
        self.assertEqual(reuse.sell_cache_evidence(log,3,True,"mixed")["sell_hits"],2)
        self.assertEqual(reuse.sell_cache_evidence(gpu+"".join(trace(i,False) for i in range(3)),3,False,"fp32")["sell_builds"],3)
        for bad in (log.replace("fallback=0","fallback=1"),log.replace("cache_hits=1","cache_hits=0"),
                    log.replace("refreshes=0","refreshes=1"),log.replace("launches=10","launches=0")):
            with self.assertRaises(ValueError):reuse.sell_cache_evidence(bad,3,True,"mixed")

    def test_select_preconditioner(self):
        import copy
        def report(precon,kind,device="GPU vendor=test name=card driver=1"):
            def case(actual,times,**kw):
                return dict(samples=[dict(valid=True,solver="fgmres",precon=precon,rows="32",nnz="128",
                     actual=actual,status="0",relative_residual="1e-12",independent_relative_residual="2e-12",
                     wall_s=str(x)) for x in times],**kw)
            return dict(errors=[],measurement_group="one-session",binary_sha256="a"*64,matrix_sha256="b"*64,
                rhs_sha256=None,platform="test",cpu_identity="test",command=["bin","A","known","fgmres",precon,"1e-10"],
                precision="fp64",settings={"OMP_NUM_THREADS":"1"},physical_gpu=device.startswith("GPU "),
                software_allowed=False,comparison="native-factor",cases={
                    "cpu":case("cpu",[1.,1.,1.]),
                    "factor-baseline":case("resident-opencl",[2.,.9,.9],device=device,factor="exact-ilut"),
                    "factor-selected":case("resident-opencl",[4.,.2,.25],device=device,factor=kind,value=2)})
        a=report("ilut","tns")
        b=report("jacobi","fsai")
        self.assertEqual(reuse.select_preconditioner([a,b],1)["selected"]["case"],"cpu")
        self.assertEqual(reuse.select_preconditioner([a,b],100)["selected"]["case"],"factor-selected")
        soft=report("ilut","tns","CPU vendor=test name=PoCL driver=1")
        self.assertEqual(reuse.select_preconditioner([soft],100)["selected"]["case"],"cpu")
        for key,value in (("measurement_group","other"),("matrix_sha256","c"*64),("cpu_identity","other")):
            wrong=copy.deepcopy(b);wrong[key]=value
            with self.assertRaises(ValueError):reuse.select_preconditioner([a,wrong],10)
        wrong=copy.deepcopy(a);wrong["cases"]["factor-selected"]["samples"][1]["independent_relative_residual"]="1"
        with self.assertRaises(ValueError):reuse.select_preconditioner([wrong],10)
        wrong=copy.deepcopy(a);wrong["software_allowed"]=True
        self.assertEqual(reuse.select_preconditioner([wrong],100)["selected"]["case"],"cpu")

    def test_structure_cache_sequence(self):
        def case(i, hit):
            return (f"structure-cache case={i}\n" + ("LIS OpenCL: context cache hit\n" if i else "")
                    + ("LIS OpenCL: CG SpMV tune reused selected=2\n" if hit else
                       "LIS OpenCL: CG SpMV tune baseline=2 selected=2 probes=12\n")
                    + "LIS OpenCL: resident CG certified in 4 iterations\n"
                    + "LIS OpenCL: profile status=accepted total_s=0.1\n")
        passed = "PASS: changed-value and changed-pattern CSR solutions\n"
        self.assertTrue(qualify.structure_cache_ok(case(0,False)+case(1,True)+case(2,False)+passed))
        self.assertFalse(qualify.structure_cache_ok(case(0,False)+case(1,False)+case(2,True)+passed))
        self.assertFalse(qualify.structure_cache_ok(case(0,False)+case(1,True)+passed))
        self.assertFalse(qualify.structure_cache_ok(case(0,False)+case(1,True)+case(2,False)))

    def test_context_device_mismatch(self):
        for compare_cpu in (False, True):
            cases={"cache-0":{"device":"GPU A","warm_median_s":4.,"cold_s":6.},
                   "cache-1":{"device":"GPU B","warm_median_s":2.,"cold_s":3.},
                   "cpu":{"warm_median_s":8.,"cold_s":9.}}
            summary={"cases":cases,"errors":[]}
            reuse.context_comparison(summary,compare_cpu)
            self.assertEqual(summary["errors"],["different devices in context comparison"])
            self.assertFalse(any(k.endswith("speedup") for k in summary))
            self.assertNotIn("physical_gpu",summary)
            cases["cache-1"]["device"]="GPU A"
            summary={"cases":cases,"errors":[]}
            reuse.context_comparison(summary,compare_cpu)
            self.assertEqual(summary["errors"],[])
            self.assertEqual(summary["warm_speedup"],2.)
            if compare_cpu:
                self.assertEqual(summary["cpu_to_gpu_warm_speedup"],4.)
                self.assertEqual(summary["cpu_to_gpu_cold_speedup"],3.)
            else:
                self.assertNotIn("cpu_to_gpu_warm_speedup",summary)

    def test_recovered_baseline_is_not_performance_evidence(self):
        header = "requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s\n"
        data = "opencl,fgmres,ilut,3,7,0,3,1e-14,2e-14,0.2\n"
        recovered = "LIS OpenCL: adaptive baseline recovered policy=multi baseline=exact iterations=3 residual=2e-14 comparison=incomplete\n"
        normal = "LIS OpenCL: resident FGMRES certified in 3 iterations\nLIS OpenCL: profile status=accepted\n"
        self.assertTrue(bench.read_result(header+data,normal,"opencl","fgmres",1e-8,0)["valid"])
        for log in (recovered,recovered+normal):
            self.assertFalse(bench.read_result(header+data,log,"opencl","fgmres",1e-8,0)["valid"])
            with self.assertRaises(ValueError):
                reuse.samples(header+data,log,"fgmres","ilut",1e-8,1,0,require_gpu=False)
        cpu = header+data.replace("opencl,","cpu,",1)
        self.assertFalse(bench.read_result(cpu,recovered,"cpu","fgmres",1e-8,0)["valid"])
        with self.assertRaises(ValueError):
            reuse.cpu_samples(cpu,recovered,"fgmres","ilut",1e-8,1,0)

    def test_benchmark(self):
        header = "requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s\n"
        data = "opencl,cg,jacobi,3,7,0,3,1e-14,2e-14,0.2\n"
        log = "LIS OpenCL: resident CG certified in 3 iterations\n"
        self.assertTrue(bench.read_result(header + data, log, "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data, "", "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data, log, "opencl", "cg", 1e-12, 1)["valid"])
        self.assertFalse(bench.read_result(header + data.replace("1e-14", "1e-3"), log,
                                           "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data.replace("2e-14", "1e-3"), log,
                                           "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data.replace(",0,3,", ",1,3,"), log,
                                           "opencl", "cg", 1e-12, 0)["valid"])
        self.assertTrue(bench.read_result(header + data.replace("opencl", "cpu"), "",
                                          "cpu", "cg", 1e-12, 0)["valid"])


if __name__ == "__main__":
    unittest.main()
