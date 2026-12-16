"""Optional independent NumPy/SciPy check, not a LIS build dependency."""
import ctypes as ct
import pathlib
import subprocess
import tempfile
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import minres

class Blocks(ct.Structure):
    _fields_ = [(k, ct.c_int) for k in ('n','cap','groups','clipped')] + [
        ('offset',ct.POINTER(ct.c_int)),('perm',ct.POINTER(ct.c_int)),
        ('factor',ct.POINTER(ct.c_double)),('scale',ct.POINTER(ct.c_double))]

ip=ct.POINTER(ct.c_int); dp=ct.POINTER(ct.c_double)
def ptr(x,t): return x.ctypes.data_as(t)

def check(lib, a, cap, mode):
    A=csr_matrix(a); n=len(a); b=Blocks()
    assert lib.fcb_build(n,A.nnz,ptr(A.indptr,ip),ptr(A.indices,ip),ptr(A.data,dp),cap,mode,ct.byref(b))==0
    try:
        C=np.zeros_like(a); offs=np.ctypeslib.as_array(b.offset,shape=(b.groups+1,));perm=np.ctypeslib.as_array(b.perm,shape=(n,))
        assert np.array_equal(np.sort(perm),np.arange(n))
        norms=np.linalg.norm(a,axis=0); K=a/norms
        for i in range(b.groups):
            g=perm[offs[i]:offs[i+1]]; assert 1<=len(g)<=cap
            H=K[:,g].T@K[:,g] if mode==0 else a[np.ix_(g,g)]
            ev,Q=np.linalg.eigh(H); ev=ev if mode==0 else np.abs(ev)
            fac=(Q*np.maximum(ev,.001*max(ev))**(-.25 if mode==0 else -.5))@Q.T
            C[np.ix_(g,g)]=fac/np.sqrt(norms[g])[:,None] if mode==0 else fac
        got=np.empty_like(a); tgot=np.empty_like(a)
        for k in range(n):
            x=np.zeros(n); x[k]=1; y=np.empty(n); z=np.empty(n)
            assert not lib.fcb_apply(ct.byref(b),0,ptr(x,dp),ptr(y,dp))
            assert not lib.fcb_apply(ct.byref(b),1,ptr(x,dp),ptr(z,dp))
            got[:,k]=y;tgot[:,k]=z
        err=np.linalg.norm(got-C)/np.linalg.norm(C)
        adj=np.linalg.norm(got.T-tgot)/np.linalg.norm(got)
        assert err<2e-10 and adj<1e-14
        return err,adj,got
    finally: lib.fcb_free(ct.byref(b))

with tempfile.TemporaryDirectory() as d:
    here=pathlib.Path(__file__).resolve().parent
    libpath=pathlib.Path(d)/'kernel.so'
    subprocess.run(['cc','-std=c99','-O2','-fPIC','-shared',str(here/'fea_contact_block.c'),'-lm','-o',str(libpath)],check=True)
    lib=ct.CDLL(str(libpath));lib.fcb_build.argtypes=[ct.c_int,ct.c_int,ip,ip,dp,ct.c_int,ct.c_int,ct.POINTER(Blocks)]
    lib.fcb_apply.argtypes=[ct.POINTER(Blocks),ct.c_int,dp,dp];lib.fcb_free.argtypes=[ct.POINTER(Blocks)];lib.fcb_free.restype=None
    worst=[0.,0.];count=0
    for seed in range(24):
        rng=np.random.default_rng(seed);n=24; r=rng.normal(size=(n,n)); r=np.triu(r,1);r*=rng.random((n,n))<.25; r=r+r.T
        # Moderate signed diagonal avoids globally singular examples, while
        # scales and local correlations vary widely.
        a=r+np.diag(np.where(np.arange(n)%2==0,1,-1)*(2+rng.random(n)))
        s=10.**rng.uniform(-1,1,n);a=a*s[:,None]*s[None,:];a=(a+a.T)/2
        for cap in (1,2,8,16,32):
            for mode in (0,1):
                e,f,_=check(lib,a,cap,mode);worst=[max(worst[0],e),max(worst[1],f)];count+=1
    print('reference_cases',count,'max_relative_factor_error',worst[0],'max_relative_adjoint_error',worst[1])
    # Model: two coupled indefinite chains with varied positive scales.
    n=256; a=np.diag(np.tile([.03,-.02],n//2));
    for i in range(0,n,2):a[i,i+1]=a[i+1,i]=1
    for i in range(n-2):a[i,i+2]=a[i+2,i]=.02
    s=np.geomspace(.1,10,n);a=a*s[:,None]*s[None,:];a=(a+a.T)/2
    exact=np.sin(np.arange(n)*.1)+.1;b=a@exact
    for name,C in [('identity',np.eye(n))]+[(name,check(lib,a,32,mode)[2]) for name,mode in [('gram',0),('absolute',1)]]:
        B=C.T@a@C;rhs=C.T@b;its=[0]
        def cb(_):its[0]+=1
        y,info=minres(csr_matrix(B),rhs,rtol=1e-12,maxiter=3000,callback=cb)
        rr=np.linalg.norm(b-a@(C@y))/np.linalg.norm(b)
        print(name,'iterations',its[0],'scipy_info',info,'physical_residual',rr)
        if name!='identity':assert info==0 and rr<1e-8
