"""Read-only audit of level 79 third-kind calculations. Run with python -B."""
import sys
from pathlib import Path
sys.dont_write_bytecode=True
if not __debug__:raise RuntimeError("assertions required")
out=Path(__file__).resolve().parents[2]
main=out/'codex_1722/main79'
sys.path.insert(0,str(main))
from part import read, m, mat, cusp, lin, po, q, c, a
import residue, review
from math import gcd
from itertools import combinations
from flint import nmod_mat
def info(*x):print(*x,flush=True)
def block():
    m.setup(cubic=True,verify_base=False)
    data=read('raw.json')
    add=['O8','O16','O64','Y55']
    data.update({k:read(k+'/raw.json') for k in add})
    for k,r in data.items(): residue.verify(k,r)
    corr=read('cartier_correction.json')
    normal={k:read(k+'/normalized.json') for k in add}
    corr.update({k:normal[k]['correction'] for k in add})
    assert set(corr)==set(data)
    assert (mat(list(corr.values()))*mat(m.A).transpose()).rank()==0
    info('residues and zero cuspidal residues of holomorphic corrections OK')
    L=[];H=[];R={}
    # Recompute NORMALIZED forms themselves from their numerators and denominators.
    # Avoid using the saved pre-normalization expansions, even for the central CM points.
    N=6*q+1
    for b in range(1,c+1):
        W=cusp(b,N)
        saved=read(f'normalized/cusp{b}.json')['jets']
        saved.update({k:normal[k]['jets'][str(b)] for k in add})
        V=[W[i].mul_low(W[j],N) for i,j in m.P]
        for k,r in data.items():
            z=po(saved[k])
            assert all(z[j]==z[q*j] for j in range(7))
            assert (int(z[0])*c+r['degree'])%q==0
            raw=z-lin(corr[k],W)
            for h,u in [('s','u'),('t','v')]:
                assert raw.mul_low(lin(r[h],W),N)==lin(r[u],V),(b,k,h)
        L+=[[int(f[i]) for f in W] for i in range(1,7)]
        H+=[[int(f[i*q]) for f in W] for i in range(1,7)]
        R[b]=m.rows(W,16*6+1)*m.C
        if b%5==0:info('cusp',b)
    T=mat(m.source('T317.json'))
    X=mat(L)*m.C
    Y=mat(H)*m.C
    assert Y==X*T and (X-Y).rank()==228
    info('39 cusps, 12 differential blocks, checked through t^1902 on both denominators',X.rank(),(X-Y).rank())
    T2=mat(m.source('T2.json'));T3=mat(m.source('T3.json'));I=T2**0
    ops={2:T2,4:T2**2-3*I,12:(T2**2-3*I)*T3,16:T2**4-7*T2**2+6*I}
    R={k:[[int(z) for z in v] for v in r.tolist()] for k,r in R.items()}
    # Full-regular-basis check of cyclic Tate branch transport.
    cnt=0
    for n,A in ops.items():
        for b in range(1,c+1):
            rows=[]
            for i in range(1,7):
                row=[0]*228
                for u in range(1,n+1):
                    if n%u:continue
                    e=n//u
                    if (i*e)%u:continue
                    j=i*e//u
                    w=(e if j%e==0 else 0)-(e//2 if gcd(u,e)>1 and 2*j%e==0 else 0)
                    if not w:continue
                    k=b*u*pow(e,-1,79)%79;k=min(k,79-k)
                    coeff=u*w*pow(e,-1,q)%q
                    row=[(a+coeff*t)%q for a,t in zip(row,R[k][j])]
                rows.append(row)
            assert mat(rows)==mat(R[b][1:7])*A
            cnt+=6*228
    info('all regular columns pass cyclic traces',cnt)
    ds=review.rank()
    assert sum(len(v) for v in ds.values())==19 and all(v for z in ds.values() for v in z.values())
    assert review.audit_series()==46800
    info('PASS 19 valid triples and 25 clear-pole identities')
if __name__=='__main__':block()

