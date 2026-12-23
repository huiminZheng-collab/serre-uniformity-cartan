"""Tate-certified j on X_ns^+(73), 228 homogeneous coordinates. Finite fields only."""
from pathlib import Path
import sys,time,json,random,os
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'third_audit'))
from plans import p,q,get,po,mat,vec,aux,read,note
import numpy as np
if not __debug__:raise RuntimeError('enable assertions')
def load(f):return json.loads((here/f).read_bytes())
def save(f,z):(here/f).write_text(json.dumps(z,separators=(',',':')),encoding='ascii')
A=82
N=A+p
assert 36*A>420*7 and 36*(A-1)<420*7
rng=random.Random(7329312)
def monomials(m=2780):
    S=set()
    while len(S)<m:S.add(tuple(sorted(rng.randrange(228) for i in range(7))))
    # Shuffle to leave a random free-variable set.
    L=sorted(S)
    rng.shuffle(L)
    return L
def prod(f,v):
    a=f[v[0]]
    for j in v[1:]:a=a.mul_low(f[j],N)
    return a
def matrices(mons):
    s=len(mons)
    D=np.zeros((36,N,s),dtype=np.uint16)
    for b in range(1,37):
        f=get(b,N)
        for j,x in enumerate(mons):
            w=prod(f,x)
            D[b-1,:w.length(),j]=list(map(int,w.coeffs()))
        if b%12==0:note('jets',b)
    return D
def make():
    mons=monomials()
    D=matrices(mons)
    n=len(mons)
    E=mat(D[:,:p,:].reshape(36*p,n).tolist())
    K,d=E.nullspace()
    assert d>=120
    note('zero constraints rank',n-d,'kernel dim',d,'h0 bound',120)
    B=5
    V=mat([[rng.randrange(q) if i<d else 0 for _ in range(B)] for i in range(n)])
    dens=K*V
    assert (E*dens).rank()==0
    del K,E,V
    # j * D = z^(-73) D +744 D + O(z^146) because D starts at z^73.
    Y=mat(D[:,p:p+A,:].reshape(36*A,n).tolist())*dens
    deltmp=mat(D[:,:A,:].reshape(36*A,n).tolist())
    Y=Y+deltmp*dens*(744%q)
    assert (deltmp*dens).rank()==B
    note('denominators distinct nonzero',B)
    R,r=mat(np.hstack((D[:,:A,:].reshape(36*A,n),np.asarray(Y.tolist(),dtype=np.uint16))).tolist()).rref()
    assert r==2748,r
    note('7M rank',r)
    nums=[[0]*B for _ in range(n)]
    k=0
    for i in range(r):
        while not R[i,k]:k+=1
        assert k<n and R[i,k]==1
        nums[k]=[int(R[i,n+j]) for j in range(B)]
        k+=1
    nums=mat(nums)
    assert deltmp*nums==Y
    for i,(f,h) in enumerate(zip(nums.transpose().tolist(),dens.transpose().tolist())):
        save(f'j{i}.json',dict(monomials=mons,num=list(map(int,f)),den=list(map(int,h))))
    note('saved',B,'certificates')
def evaluate(R,r):
    """Return a j value in the coefficient field of r, or None if the chart is invalid."""
    if all(isinstance(t,(int,np.integer)) for t in r):
        from flint import nmod
        r=[nmod(int(t),q) for t in r]
    V=[]
    for ix in R['monomials']:
        t=r[ix[0]]
        for j in ix[1:]:t=t*r[j]
        V.append(t)
    def first(w):return sum((int(a)*b for a,b in zip(w,V) if a),0)
    d=first(R['den'])
    return None if d==0 else first(R['num'])/d
def check(R):
    W=R['monomials']
    assert all(len(t)==7 and min(t)>=0 and max(t)<228 for t in W)
    assert len(W)==len(R['num'])==len(R['den'])
    nz=0
    for b in range(1,37):
        f=get(b,N)
        P=[prod(f,v) for v in W]
        S=lambda z:sum((x*t for x,t in zip(z,P) if x),po([]))
        D=S(R['den']);U=S(R['num'])
        assert D.truncate(p).is_zero()
        assert all(int(U[i])==(int(D[p+i])+744*int(D[i]))%q for i in range(A))
        nz+=int(D[p]!=0)
    assert nz
    note('Tate certificate verified, first denominator terms nonzero at',nz,'cusps')
if __name__=='__main__':
    if '--check' not in sys.argv:make()
    check(load('j0.json'))
    note('PASS')
