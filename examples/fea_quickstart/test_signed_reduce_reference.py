"""Optional independent SciPy regression; not a LIS build dependency."""
import ctypes as c
from pathlib import Path
import tempfile
import subprocess
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import gmres

class CSR(c.Structure):
    _fields_=[('n',c.c_int),('nnz',c.c_int),('p',c.POINTER(c.c_int)),('j',c.POINTER(c.c_int)),('a',c.POINTER(c.c_double))]
ip=c.POINTER(c.c_int); dp=c.POINTER(c.c_double)
with tempfile.TemporaryDirectory() as td:
    root=Path(__file__).parent
    so=Path(td)/'fsr.so'
    subprocess.run(['cc','-std=c99','-O2','-fPIC','-shared',str(root/'fea_signed_reduce.c'),'-lm','-o',str(so)],check=True)
    lib=c.CDLL(str(so));lib.fsr_build.argtypes=[c.c_int,c.c_int,ip,ip,dp,c.POINTER(c.c_void_p),c.POINTER(CSR)]
    lib.fsr_reduce.argtypes=[c.c_void_p,dp,dp,dp];lib.fsr_lift.argtypes=[c.c_void_p,dp,dp,dp]
    lib.fsr_retained.argtypes=[c.c_void_p,c.c_int];lib.fsr_pairs.argtypes=[c.c_void_p];lib.fsr_free.argtypes=[c.c_void_p];lib.fsr_csr_free.argtypes=[c.POINTER(CSR)]
    lib.fsr_free.restype=None;lib.fsr_csr_free.restype=None
    def d(x):return x.ctypes.data_as(dp)
    def run(A,b):
        n=A.shape[0];A=csr_matrix(A);A.sort_indices();s=CSR();f=c.c_void_p()
        assert lib.fsr_build(n,A.nnz,A.indptr.ctypes.data_as(ip),A.indices.ctypes.data_as(ip),d(A.data),c.byref(f),c.byref(s))==0
        try:
            retain=np.array([i for i in range(n) if lib.fsr_retained(f,i)>=0]);elim=np.setdiff1d(np.arange(n),retain)
            S=csr_matrix((np.ctypeslib.as_array(s.a,shape=(s.nnz,)).copy(),np.ctypeslib.as_array(s.j,shape=(s.nnz,)).copy(),np.ctypeslib.as_array(s.p,shape=(s.n+1,)).copy()),shape=(s.n,s.n))
            work=np.empty(n);r=np.empty(s.n);x=np.empty(n)
            assert not lib.fsr_reduce(f,d(b),d(work),d(r))
            aa=A.toarray();E=aa[np.ix_(elim,elim)];R=aa[np.ix_(retain,elim)]
            ref=aa[np.ix_(retain,retain)]-R@np.linalg.solve(E,R.T)
            rhs=b[retain]-R@np.linalg.solve(E,b[elim])
            err=max(np.linalg.norm(S.toarray()-ref)/np.linalg.norm(ref),np.linalg.norm(r-rhs)/np.linalg.norm(rhs))
            assert err<1e-11
            def solve(M,y):
                k=[0]
                def cb(_):k[0]+=1
                z,info=gmres(M,y,rtol=1e-12,atol=0,restart=24,maxiter=25,callback=cb,callback_type='pr_norm')
                return z,info,k[0]
            x0,info0,it0=solve(A,b);xc,info,it=solve(S,r)
            assert not lib.fsr_lift(f,d(work),d(xc),d(x))
            rr0=np.linalg.norm(A@x0-b)/np.linalg.norm(b);rr=np.linalg.norm(A@x-b)/np.linalg.norm(b)
            assert info==0 and rr<1e-8
            return n,s.n,lib.fsr_pairs(f),err,info0,it0,rr0,it,rr
        finally:lib.fsr_free(f);lib.fsr_csr_free(c.byref(s))
    rows=[]
    for seed in range(12):
        n=64; rng=np.random.default_rng(seed);a=np.diag(np.tile([0.,0.,3.,-2.],n//4))
        for i in range(n-1):a[i,i+1]=a[i+1,i]=(1+.1*rng.random()) if i%4==0 else .03*rng.random()
        b=np.ascontiguousarray(rng.normal(size=n));rows.append(run(a,b))
    print('reference_cases',len(rows),'max_relative_schur_rhs_error',max(z[3] for z in rows))
    n=256;a=np.diag(np.tile([0.,0.,3.,-2.],n//4))
    for i in range(n-1):a[i,i+1]=a[i+1,i]=(1+.01*(i//4)) if i%4==0 else .02
    b=np.ascontiguousarray(a@(np.sin(.1*np.arange(n))+.1));print('n,reduced,pairs,defect,full_info,full_iters,full_resid,reduced_iters,reduced_resid',run(a,b))
