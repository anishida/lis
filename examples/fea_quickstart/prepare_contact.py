#!/usr/bin/env python3
"""Convert explicit Matrix Market A/b to canonical little-endian snapshot files.

Optional offline dependency: numpy, scipy. No LIS dependency change.
Duplicate coordinates are summed, explicit zeros removed, rows sorted.
"""
import argparse
import pathlib
import numpy as np
import scipy.io
import scipy.sparse

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('matrix',type=pathlib.Path)
p.add_argument('rhs',type=pathlib.Path)
p.add_argument('prefix',type=pathlib.Path)
a=p.parse_args()
A=scipy.io.mmread(a.matrix)
b=scipy.io.mmread(a.rhs)
if not scipy.sparse.issparse(A) or np.iscomplexobj(A):
    p.error('requires a real sparse matrix')
A=A.astype(np.float64).tocsr();A.sum_duplicates();A.eliminate_zeros();A.sort_indices()
n=A.shape[0]
b=np.asarray(b.toarray() if scipy.sparse.issparse(b) else b)
if A.shape!=(n,n) or b.shape not in ((n,), (n,1)) or np.iscomplexobj(b) or not 0<n<2**31-1 or not 0<A.nnz<2**30 or not np.isfinite(A.data).all() or not np.isfinite(b).all():
    p.error('invalid dimensions, bounds or nonfinite data')
with open(str(a.prefix)+'.csr','wb') as f:
    np.asarray([n,A.nnz],dtype='<i4').tofile(f)
    A.indptr.astype('<i4').tofile(f);A.indices.astype('<i4').tofile(f);A.data.astype('<f8').tofile(f)
b.astype('<f8').ravel().tofile(str(a.prefix)+'.rhs')
