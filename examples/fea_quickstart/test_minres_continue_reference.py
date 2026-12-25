"""Optional independent dense Krylov least-squares check (NumPy, not a LIS dependency)."""
import ctypes as c
import pathlib
import subprocess
import tempfile
import numpy as np

root = pathlib.Path(__file__).resolve().parent
P = c.POINTER(c.c_int)
D = c.POINTER(c.c_double)


class Blocks(c.Structure):
    _fields_ = [(k, c.c_int) for k in ('n', 'cap', 'groups', 'clipped')] + [
        ('offset', P), ('perm', P), ('factor', D), ('scale', D)]


def ip(x):
    return x.ctypes.data_as(P)


def dp(x):
    return x.ctypes.data_as(D)


with tempfile.TemporaryDirectory() as tmp:
    so = pathlib.Path(tmp) / 'ref.so'
    subprocess.run(['cc', '-shared', '-fPIC', '-std=c99', '-O2',
                    str(root / 'fea_contact_block.c'), str(root / 'fea_minres_continue.c'),
                    '-lm', '-o', str(so)], check=True)
    lib = c.CDLL(str(so))
    lib.fcb_build.argtypes = [c.c_int, c.c_int, P, P, D, c.c_int, c.c_int, c.POINTER(Blocks)]
    lib.fcb_apply.argtypes = [c.POINTER(Blocks), c.c_int, D, D]
    lib.fcb_free.argtypes = [c.POINTER(Blocks)]
    lib.fcb_free.restype = None
    lib.fmc_create.argtypes = [c.c_int, c.c_int, P, P, D, D, D, c.c_int, c.c_int, c.POINTER(c.c_void_p)]
    lib.fmc_advance.argtypes = [c.c_void_p, c.c_uint64]
    lib.fmc_result.argtypes = [c.c_void_p, D, c.POINTER(c.c_double), c.POINTER(c.c_uint64)]
    lib.fmc_free.argtypes = [c.c_void_p]
    lib.fmc_free.restype = None
    worst = 0.0
    for seed in range(32):
        rng = np.random.default_rng(seed)
        n = 24
        A = np.diag(np.where(np.arange(n) % 2, -1, 1) * rng.uniform(.7, 3, n))
        u = rng.uniform(-.2, .2, n - 1)
        A += np.diag(u, 1) + np.diag(u, -1)
        p = np.zeros(n + 1, dtype=np.int32)
        ri, j = np.nonzero(A)
        j = np.array(j, dtype=np.int32)
        a = np.ascontiguousarray(A[ri, j])
        p[1:] = np.cumsum(np.count_nonzero(A, axis=1))
        b = rng.normal(size=n)
        x0 = rng.normal(size=n) * .1
        for cap, mode in [(0, 0), (4, 0), (4, 1)]:
            C = np.eye(n)
            if cap:
                f = Blocks()
                assert lib.fcb_build(n, len(a), ip(p), ip(j), dp(a), cap, mode, c.byref(f)) == 0
                try:
                    for k in range(n):
                        e = np.eye(n)[k].copy()
                        z = np.zeros(n)
                        assert lib.fcb_apply(c.byref(f), 0, dp(e), dp(z)) == 0
                        C[:, k] = z
                finally:
                    lib.fcb_free(c.byref(f))
            T = C.T @ A @ C
            r = C.T @ (b - A @ x0)
            K = np.empty((n, 4))
            w = r.copy()
            for k in range(4):
                K[:, k] = w
                w = T @ w
            # Use an independently formed orthonormal Krylov basis and SVD LS.
            Q, _ = np.linalg.qr(K)
            y = Q @ np.linalg.lstsq(T @ Q, r, rcond=None)[0]
            ref = np.linalg.norm(r - T @ y)
            st = c.c_void_p()
            assert lib.fmc_create(n, len(a), ip(p), ip(j), dp(a), dp(b), dp(x0), cap, mode, c.byref(st)) == 0
            try:
                assert lib.fmc_advance(st, 4) == 0
                x = np.empty(n)
                rr, it = c.c_double(), c.c_uint64()
                assert lib.fmc_result(st, dp(x), c.byref(rr), c.byref(it)) == 0 and it.value == 4
                actual = np.linalg.norm(C.T @ (b - A @ x))
                err = abs(actual - ref) / np.linalg.norm(r)
                worst = max(worst, err)
                assert err < 1e-10, (seed, cap, mode, err)
                assert abs(rr.value - np.linalg.norm(b - A @ x) / np.linalg.norm(b)) < 1e-12
            finally:
                lib.fmc_free(st)
    print(f'MINRES_CONTINUE_REFERENCE PASS cases=96 max_normalized_norm_error={worst:.17g}')
