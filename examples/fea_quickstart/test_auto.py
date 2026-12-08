"""Policy regression without external datasets or LIS dependency."""
import contextlib
import io
from pathlib import Path
import subprocess
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import fea_auto as auto

class PolicyTests(unittest.TestCase):
    def execute(self, codes, geometry=None, maximum=6, policy='default', operator=None):
        args = SimpleNamespace(bench=Path("fea_bench"), matrix=Path("A.mtx"),
                               geometry=geometry, timeout=30, memory_mib=256,
                               max_attempts=maximum, policy=policy, operator=operator)
        outputs = [subprocess.CompletedProcess([], c, f"out{c}\n", "") for c in codes]
        with patch.object(auto.subprocess, "run", side_effect=outputs) as runner:
            with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()) as log:
                rc = auto.run(args)
            profiles = [call.args[0][2] for call in runner.call_args_list]
            for call in runner.call_args_list:
                self.assertEqual(call.kwargs["env"]["OMP_NUM_THREADS"], "1")
                self.assertGreater(call.kwargs["timeout"], 0)
                self.assertLessEqual(call.kwargs["timeout"], 30)
            return rc, profiles, out.getvalue(), log.getvalue()

    def test_retry_and_stop_at_success(self):
        rc, names, out, log = self.execute([10, 10, 0])
        self.assertEqual((rc, names), (0, ["general", "ilutp-light", "ilutp"]))
        self.assertEqual(out, "out0\n")
        self.assertIn("out10", log)

    def test_geometry_path(self):
        rc, names, _, _ = self.execute([10, 10, 0], Path("geo.txt"))
        self.assertEqual((rc, names), (0, ["elasticity", "contact-penalty", "ilutp-light"]))

    def test_fatal_does_not_escalate(self):
        for code in (1, 2, -9, -11):
            rc, names, out, _ = self.execute([10, code])
            self.assertEqual((rc, names, out), (auto.FATAL, ["general", "ilutp-light"], ""))

    def test_budget(self):
        rc, names, _, _ = self.execute([10, 10], maximum=2)
        self.assertEqual((rc, names), (auto.EXHAUSTED, ["general", "ilutp-light"]))

    def test_memory_general(self):
        rc, names, out, _ = self.execute([10, 10, 0], policy="fea-memory-budget", operator="general")
        self.assertEqual((rc, names, out), (0, ["general-low-memory", "general", "general-fp32"], "out0\n"))

    def test_memory_spd_requires_explicit_class(self):
        rc, names, _, _ = self.execute([10, 10, 0], policy="fea-memory-budget", operator="spd")
        self.assertEqual((rc, names), (0, ["spd", "spd-ssor", "spd-amg"]))
        with self.assertRaises(ValueError):
            auto.plan(None, "fea-memory-budget")

    def test_memory_hard_failure_does_not_escalate(self):
        rc, names, out, _ = self.execute([2], policy="fea-memory-budget", operator="general")
        self.assertEqual((rc, names, out), (auto.FATAL, ["general-low-memory"], ""))

    def test_timeout(self):
        args = SimpleNamespace(bench=Path("fea_bench"), matrix=Path("A.mtx"),
                               geometry=None, timeout=30, memory_mib=256,
                               max_attempts=6)
        with patch.object(auto.subprocess, "run", side_effect=subprocess.TimeoutExpired("bench", 30)) as runner:
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(auto.run(args), auto.LIMIT)
            self.assertEqual(runner.call_count, 1)

    def test_memory_limit_in_child(self):
        import resource
        import sys
        child = subprocess.run(
            [sys.executable, "-c", "import resource; print(resource.getrlimit(resource.RLIMIT_AS)[0])"],
            text=True, capture_output=True, check=True,
            preexec_fn=lambda: auto.memory_limit(256*1024**2))
        soft, hard = resource.getrlimit(resource.RLIMIT_AS)
        expected = min([256*1024**2] + [v for v in (soft, hard) if v != resource.RLIM_INFINITY])
        self.assertEqual(int(child.stdout), expected)

if __name__ == "__main__":
    unittest.main()
