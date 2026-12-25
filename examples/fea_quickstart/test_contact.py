#!/usr/bin/env python3
"""Contact profiles: explicit A,b, exact structure guards and native reuse."""
import csv
import io
import math
import os
import pathlib
import struct
import subprocess
import tempfile

root = pathlib.Path(__file__).resolve().parent
exe = pathlib.Path(os.environ.get('FEA_CONTACT_EXE', str(root/'fea_contact'))).resolve()
legacy_names = {'contact-symbolic','contact-symbolic-reuse','contact-symbolic-adaptive','contact-robust','contact-low-memory'}
bounded = 'contact-bounded-low-memory'
names = legacy_names | {bounded}
assert set(subprocess.check_output([str(exe),'--list'], text=True).splitlines()) == names
codes=dict(line.split('=',1) for line in subprocess.check_output(
    [str(exe),'--status-codes'],text=True).splitlines())
assert codes['LIS_ERR_ILUTP_BUDGET'] != codes['LIS_OUT_OF_MEMORY']

def run(*args, expected=0, env=None):
    p = subprocess.run([str(exe),*map(str,args)], text=True, capture_output=True, timeout=90, env=env)
    assert p.returncode == expected,(args,p.returncode,p.stdout,p.stderr)
    reader=csv.DictReader(io.StringIO(p.stdout))
    rows=list(reader)
    # Native errors must never appear as short/long CSV records.
    assert all(None not in row and all(v is not None for v in row.values()) for row in rows),(p.stdout,p.stderr)
    assert all(row['profile'] in names for row in rows),rows
    if expected == 0:
        assert rows and all(r['certified']=='1' and float(r['relative_residual'])<=1e-8 for r in rows),rows
    return rows

def write(path, n, edges, diag=4., rhs_scale=1., zero=False):
    rows = [{i:diag+0.01*i} for i in range(n)]
    for i,j,v in edges: rows[i][j]=v
    ptr=[0];idx=[];val=[];rhs=[]
    for row in rows:
        for j,v in sorted(row.items()): idx.append(j);val.append(v)
        ptr.append(len(idx));rhs.append(0. if zero else rhs_scale*sum(v*(1+0.01*j) for j,v in row.items()))
    a=path.with_suffix('.csr');b=path.with_suffix('.rhs')
    a.write_bytes(struct.pack('<2i',n,len(idx))+struct.pack(f'<{n+1}i',*ptr)+struct.pack(f'<{len(idx)}i',*idx)+struct.pack(f'<{len(val)}d',*val))
    b.write_bytes(struct.pack(f'<{n}d',*rhs));return a,b

with tempfile.TemporaryDirectory() as work:
    p=pathlib.Path(work);n=24
    edges=[(i,i-1,-1.2) for i in range(1,n)]+[(i-1,i,-0.6) for i in range(1,n)]
    a=write(p/'a',n,edges);b=write(p/'b',n,edges,rhs_scale=2.)
    c=write(p/'c',n,edges,diag=4.01);d=write(p/'d',n,edges+[(0,n-1,-.1),(n-1,0,-.2)])
    z=write(p/'zero',n,edges,zero=True)
    for name in sorted(legacy_names):
        rows=run(name,*a,*b,*c,*d,*z)
        assert [r['change'] for r in rows]==['initial','rhs','values','structure','structure'],rows
        if name in ('contact-symbolic-reuse','contact-symbolic-adaptive'):
            assert [int(r['session_id']) for r in rows]==[1,1,1,2,3],rows
        print('CONTACT',name,'PASS')
    # Real generation transitions, not a retry-rebuild count. Identical
    # coefficients, three gentle changes, structure round trip.
    c2=write(p/'c2',n,edges,diag=4.02);c3=write(p/'c3',n,edges,diag=4.03)
    pairs=[a,b,c,c2,c3,d,a]
    for name in ('contact-symbolic','contact-symbolic-reuse','contact-symbolic-adaptive'):
        rows=run(name,*[f for pair in pairs for f in pair])
        assert [r['change'] for r in rows]==['initial','rhs','values','values','values','structure','structure'],rows
        assert all(r['symbolic_valid']=='1' for r in rows),rows
        session=[int(r['session_id']) for r in rows]
        age=[int(r['precon_age']) for r in rows]
        matrix=[int(r['matrix_value_generation']) for r in rows]
        factor=[int(r['factor_value_generation']) for r in rows]
        if name=='contact-symbolic':
            assert session==list(range(1,8)) and age==[0]*7 and matrix==factor,rows
        else:
            assert session==[1,1,1,1,1,2,3],rows
            assert matrix[:5]==[matrix[0],matrix[0],matrix[0]+1,matrix[0]+2,matrix[0]+3],rows
            if name.endswith('adaptive'):
                assert age==[0,0,1,2,0,0,0],rows
                assert factor[:5]==[matrix[0]]*4+[matrix[4]],rows
            else:
                assert age==[0]*7 and matrix==factor,rows
            assert factor[-2:]==matrix[-2:],rows
        print('CONTACT',name,'session and factor generation transitions PASS')
    asym=write(p/'asym',n,[(i,i-1,-1) for i in range(1,n)])
    run('contact-symbolic',*asym,expected=2)
    rows=run('contact-robust',*asym);assert rows[0]['stage']=='1',rows
    # A numerical zero pivot in a symmetric pattern is rescued by pivoting.
    a2=p/'pivot.csr';b2=p/'pivot.rhs'
    a2.write_bytes(struct.pack('<2i3i4i4d',2,4,0,2,4,0,1,0,1,0.,1.,1.,2.))
    b2.write_bytes(struct.pack('<2d',2.,5.))
    rows=run('contact-robust',a2,b2);assert rows[0]['stage']=='1',rows
    rows=run('contact-robust','--maxiter','1',a2,b2,expected=10)
    assert len(rows)==1 and rows[0]['stage']=='0' and rows[0]['certified']=='0',rows
    # Singular inconsistent system: native ILUTP prints an error, but stdout
    # must contain only the header and the failed record; no next snapshot.
    singular=p/'singular.csr';srhs=p/'singular.rhs'
    singular.write_bytes(struct.pack('<2i3i4i4d',2,4,0,2,4,0,1,0,1,1.,1.,1.,1.))
    srhs.write_bytes(struct.pack('<2d',1.,2.))
    proc=subprocess.run([str(exe),'contact-robust',str(singular),str(srhs),*map(str,a)],text=True,capture_output=True,timeout=90)
    assert proc.returncode==10 and 'contact solve/input status' in proc.stderr and 'ILUTP found no usable pivot' in proc.stderr,proc
    rows=list(csv.DictReader(io.StringIO(proc.stdout)))
    assert len(rows)==1 and rows[0]['certified']=='0' and rows[0]['stage']=='1',proc
    assert None not in rows[0] and all(v is not None for v in rows[0].values()),proc
    print('CONTACT native error CSV isolation and bounded fallback PASS')
    invalid=p/'bad.rhs';invalid.write_bytes(struct.pack('<d',float('nan'))*n)
    run('contact-symbolic',a[0],invalid,expected=2)
    invalid.write_bytes(b'bad');run('contact-symbolic',a[0],invalid,expected=2)
    truncated=p/'bad.csr';truncated.write_bytes(a[0].read_bytes()[:-1]);run('contact-symbolic',truncated,a[1],expected=2)
    truncated.write_bytes(struct.pack('<2i',100000000,100000000))
    run('contact-symbolic',truncated,a[1],expected=2)
    run('contact-symbolic','--fill-limit','0',*a,expected=2)
    print('CONTACT pattern gate, numerical pivot fallback, zero RHS and input guards PASS')
    # The new mode is experimental only in the GNU/Linux real64 OpenMP build.
    # Older profiles remain available in non-OpenMP builds.
    probe=subprocess.run([str(exe),bounded,*map(str,a)],text=True,capture_output=True,timeout=90)
    if probe.returncode==77:
        assert os.environ.get('FEA_CONTACT_REQUIRE_BOUNDED') != '1', (probe.stdout, probe.stderr)
        print('CONTACT bounded profile SKIP (unsupported build)')
    else:
        assert probe.returncode==0,(probe.returncode,probe.stdout,probe.stderr)
        rows=run(bounded,*a,*b,*c,*d,*z)
        assert [r['change'] for r in rows]==['initial','rhs','values','structure','structure'],rows
        assert all(r['stage']=='3' and 0<int(r['factor_slots'])<=int(r['slot_budget'])==3*int(r['nnz'])
                   and int(r['attempts'])>=1 and r['drop_l'] and r['drop_u'] for r in rows),rows
        # A two-dimensional graph has nontrivial fill and exercises restart
        # rather than relying exclusively on a tridiagonal chain.
        side=12
        grid=[]
        for i in range(side*side):
            for j in (i+1 if i%side+1<side else -1,i+side if i+side<side*side else -1):
                if j>=0:grid.extend([(i,j,-1.),(j,i,-1.)])
        g=write(p/'grid',side*side,grid,diag=4.05)
        r2=run(bounded,'--setup-threads','2',*g)[0]
        r4=run(bounded,'--setup-threads','4',*g)[0]
        assert int(r2['factor_slots'])==int(r4['factor_slots']) and int(r2['iterations'])==int(r4['iterations'])
        assert math.isclose(float(r2['relative_residual']),float(r4['relative_residual']),
                            rel_tol=1e-6,abs_tol=1e-14),(r2,r4)
        # The standalone profile must ignore hostile legacy environment.
        hostile={**os.environ,'ILUTP_EXPERIMENTAL_BUDGET':'1',
                 'ILUTP_EXPERIMENTAL_FAST':'bad','LIS185_DROP_U':'bad',
                 'LIS186_LAZY_GMRES':'0','LIS183_LAZY_FGMRES':'1'}
        isolated=run(bounded,'--setup-threads','4',*a,env=hostile)[0]
        assert isolated['certified']=='1' and isolated['factor_slots']!='0',isolated
        # A known weak coupling is dropped in trial 1 but retained in trial 2.
        # With one Krylov iteration per trial, the first diagonal factors
        # cannot certify; the second candidate gives exact LU.
        retry_a=p/'retry.csr';retry_b=p/'retry.rhs'
        retry_a.write_bytes(struct.pack('<2i3i4i4d',2,4,0,2,4,0,1,0,1,1.,.0008,.0008,1.))
        retry_b.write_bytes(struct.pack('<2d',1.,2.))
        retry=run(bounded,'--maxiter','1',retry_a,retry_b)[0]
        assert retry['attempts']=='2' and retry['rebuilds']=='2' and retry['factor_slots']=='4',retry
        assert float(retry['drop_l'])==float(retry['drop_u'])==.0006,retry
        # Only the diagonal fits. Trial 1 is numerical nonconvergence,
        # trial 2 rejects the slot cap, and trial 3 is reached but also
        # rejected. No fourth attempt, no fallback, no bogus residual.
        retry=run(bounded,'--maxiter','1','--fill-limit','2',retry_a,retry_b,expected=2)[0]
        assert retry['api_status']==codes['LIS_ERR_ILUTP_BUDGET'] and retry['certified']=='0',retry
        assert retry['attempts']=='3' and retry['rebuilds']=='1' and retry['slot_budget']=='2',retry
        assert retry['factor_slots']=='0' and float(retry['drop_l'])==float(retry['drop_u'])==.001, retry
        assert math.isinf(float(retry['relative_residual'])),retry
        # Explicit impossible budget must never fall back to unbounded LU.
        rows=run(bounded,'--fill-limit','1',*a,expected=2)
        assert len(rows)==1 and rows[0]['api_status']==codes['LIS_ERR_ILUTP_BUDGET'] and rows[0]['certified']=='0'
        assert rows[0]['slot_budget']=='1' and rows[0]['factor_slots']=='0'
        rows=run(bounded,*asym,expected=2)
        assert len(rows)==1 and rows[0]['api_status']==codes['LIS_ERR_NOT_IMPLEMENTED'] and rows[0]['certified']=='0'
        run(bounded,'--setup-threads','9',*a,expected=2)
        limited=subprocess.run([str(exe),bounded,'--setup-threads','4',*map(str,a)],
            text=True,capture_output=True,timeout=90,env={**os.environ,'OMP_THREAD_LIMIT':'2'})
        assert limited.returncode==77 and 'OMP_THREAD_LIMIT' in limited.stderr,limited
        print('CONTACT bounded profile sequence, numeric and budget retries, 2/4 setup workers, hard cap and input guards PASS')

