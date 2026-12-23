"""Level p=107. Project the pair (-11,-19) from horizontal values alone."""
import json
from functools import cache
from pathlib import Path
from math import isqrt
from flint import fmpz_mat, nmod_mat

d=Path(__file__).resolve().parents[2]/'workbuddy107'/'ordinary'
p,q,g=107,643,433
def load(name): return json.loads((d/name).read_bytes())
def M(x): return nmod_mat(x,q)
def pivots(m):
    r,rank=m.rref()
    return [next(j for j in range(r.ncols()) if r[i,j]) for i in range(rank)]
lines=(d/'brandt.out').read_text().splitlines()
assert lines[-1]=='DONE'
S={l:fmpz_mat(T) for l,T in (json.loads(s[7:]) for s in lines if s.startswith('BRANDT='))}
I=fmpz_mat([[int(i==j) for i in range(10)] for j in range(10)])
for l,T in S.items():
    assert all(l%j for j in range(2,isqrt(l)+1))
    assert all(sum(T[i,j] for i in range(10))==l+1 for j in range(10))
@cache
def B(n):
    if n==1:return I
    l=next(l for l in S if n%l==0)
    m=n//l
    return S[l]*B(m)-(0*I if m%l else l*B(m//l))
def run(short):
    T=load('hecke480.json' if short else 'hecke.json')
    assert (T['p'],T['q'],T['g'])==(p,q,g)
    ns=sorted(map(int,T['rows']))
    assert all(n%p and n%q for n in ns)
    A=[T['rows'][str(n)] for n in ns]
    assert max(map(len,A))<=g
    A=[a+[0]*(g-len(a)) for a in A]
    Bs=[[int(x) for x in B(n).entries()] for n in ns]
    cols=pivots(M(Bs))
    assert len(cols)==fmpz_mat(Bs).rank()
    R=[a+[b[j] for j in cols] for a,b in zip(A,Bs,strict=True)]
    rows=pivots(M(R).transpose())
    print('short',short,'indices',len(ns),'Hecke',M(A).rank(),'Brandt',len(cols),'joint',len(rows),'intersection',M(A).rank()+len(cols)-len(rows))
    assert M(A).rank()==g and len(rows)==g+len(cols)
    block=M([R[i] for i in rows])
    print('columns',cols,'last n',ns[rows[-1]],'determinant',int(block.det()),'holdout',[n for i,n in enumerate(ns) if i not in rows])
    assert block.det()
    table='h11_19_480.out' if short else 'h11_19.out'
    h={}
    for s in (d/table).read_text().splitlines():
        n,x,y,z,w=map(int,s.split())
        assert n not in h and (x-2*y+z)%q==w
        h[n]=w
    rhs=M([[h[n]] for n in ns])
    sol=block.solve(M([[h[ns[i]]] for i in rows]))
    assert M(R)*sol==rhs
    m=[int(sol[i,0]) for i in range(g)]
    vals=[int(x) for x in (M(A)*M([[a] for a in m])).entries()]
    print('first six',vals[:6],'nonzero removed contributions',sum(val!=h[n] for n,val in zip(ns,vals)))
    idx=next(i for i in range(len(ns)) if i not in rows)
    rhs[idx,0]+=1
    assert M(R)*sol!=rhs
    P=T['charpoly']
    assert len(P)==g+1 and P[g]==1
    for i in range(g-1):
        m.append(-sum(P[j]*m[i+j] for j in range(g))%q)
    return m,dict(zip(ns,vals,strict=True))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    short,long=run(True),run(False)
    assert short[0]==long[0]
    for (m,h),name in zip((short,long),('moments_11_19.json','moments_11_19_long.json')):
        truth=load(name)
        assert m==truth['powers']
        assert h=={int(k):v for k,v in truth['h'].items()}
        assert truth['matrix']==[m[i:i+g] for i in range(g)]
    print('PASS both controls, both row sets, 865 moments and 433x433 matrix agree')

