"""Regenerate all 19,741,722 entries of the 39 cusp tables and check Phi_317 mod 317^2."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys, json
import numpy as np
from flint import nmod_poly as poly,nmod_mat
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parents[1]
k=root/'serre79_kimi'/'closure79'
p,q,nu,zz=79,317,3,10
if not __debug__:raise RuntimeError('assertions required')
def load(t):return json.loads((k/(t+'.json')).read_bytes())
def one(b):
    n=1903
    ch=load('chosen')
    T=np.fromfile(k.parent/f'third_kind79/cusps/cusp{b}.bin',dtype='<u2').reshape(266,n)
    a=[pow(zz,(b*i)%p,q) for i in range(p)]
    E={}
    for u in range(40):
        for v in (range(1,40) if not u else range(p)):
            x=[0]*n
            x[0]=(u*pow(p,-1,q)-pow(2,-1,q))%q if u else (a[v]+1)*pow(2*a[v]-2,-1,q)%q
            for r,s in ((u,-1),(-u,1)):
                for i in range(r%p or p,n,p):
                    for e in range(1,(n-1)//i+1):
                        x[e*i]+=s*a[-s*e*v%p]
            f=poly(x,q)
            E[u,v]=f
            E[-u%p,-v%p]=-f
    assert len(E)==6240
    for r in sorted({x for x,i in ch}):
        # Sum over both signs of the first input. Group by the norm up to sign.
        V=[poly([],q) for _ in range(40)]
        for (u,v),f in E.items():
            m=(v*v-nu*u*u)%p
            m=min(m,p-m)
            H=E[(r*u+v)%p,(r*v+nu*u)%p]+E[(r*u-v)%p,(r*v-nu*u)%p]
            V[m]+=f.mul_low(H,n)
        Z=np.array([[int(f[i]) for i in range(n)] for f in V[1:]],dtype=np.int64)
        # The b-cusp has its own pairing root; compare every Fourier coefficient.
        inds=[i for i,(r0,j) in enumerate(ch) if r0==r]
        A=np.asarray([[a[j*t%p]+a[-j*t%p] for t in range(1,40)] for i in inds for j in [ch[i][1]]],dtype=np.int64)
        assert np.array_equal(A@Z%q,T[inds]),(b,r)
    if b==1:
        reference=np.fromfile(k/'cusp1.bin',dtype='<u2').reshape(266,-1)
        assert reference.shape[1]>=1480 and np.array_equal(reference[:,:1480],T[:,:1480])
        assert nmod_mat(T[:,:494].tolist(),q).rank()==266
    return b
def checkphi():
    sys.path.insert(0,str(root/'serre73_wave2/logs'))
    import phi
    G,S=(poly(v,q) for v in load('phi_rat'))
    assert phi.materialize(q,G,S)==load('phi')
    phi.certify(q,G,S)
    print('Phi_317 certified',flush=True)
def main():
    checkphi()
    with ProcessPoolExecutor(max_workers=4) as ex:
        for i in ex.map(one,range(1,40)):print('cusp OK',i,flush=True)
    print('PASS',39*266*1903,'coefficients, full regenerated basis')
if __name__=='__main__':main()

