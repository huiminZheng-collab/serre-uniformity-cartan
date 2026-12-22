"""Three separate reconstructions of the reduced height matrix at level 73.
Check every mixed value, including the unused nonsquare indices.
"""
from pathlib import Path
from functools import cache
from flint import fmpz_mat as Z,nmod_mat
from math import isqrt
import json
if not __debug__:raise RuntimeError('Enable assertions')
here=Path(__file__).resolve().parent
p,q,g=73,293,193
curve=here.parent/'curve'
def get(t):return json.loads(t.read_bytes())
def mat(y):return nmod_mat(y,q)
def row(r):return list(map(int,r.entries()))
def tab(t):return [list(map(int,v)) for v in t.tolist()]
def matI(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def phi(r):return (pow(r,q-1,q*q)-1)//q
q73=phi(p)
assert q73==138
lines=(here/'brandt.out').read_text().splitlines()
assert lines[-1]=='DONE' and lines[1]=='E=[1, 1, 1, 1, 1, 1]'
B={n:Z(m) for n,m in (json.loads(t.split('=')[1]) for t in lines if t.startswith('BRANDT='))}
for l,x in B.items():
    assert x==x.transpose() and all(sum(r)==l+1 for r in tab(x))
    assert x*B[2]==B[2]*x
Id=Z(matI(6))
@cache
def brandt(m):
    if m==1:return Id
    if m in B:return B[m]
    l=next(i for i in B if m%i==0)
    n=m//l
    return B[l]*brandt(n)-(0*Id if n%l else l*brandt(n//l))
cm={-a:Z([u]).transpose() for a,u in (json.loads(t.split('=')[1]) for t in lines if t.startswith('CM='))}
v={a:((q+1)*Id-B[q])*x for a,x in cm.items()}
I=Z([[12]*6 for _ in range(6)])-72*Id
assert abs(int(Z([r[1:] for r in tab(I)[1:]]).det()))==72**5//6
for t in v.values():assert sum(row(t))==0 and I*t==-72*t
def vertical(a,b,n):return int((v[a].transpose()*brandt(n)*v[b])[0,0])*pow(72,-1,q)%q
T=mat(get(curve/'T5.json'))
P=T.charpoly()
assert P.degree()==g and P.gcd(P.derivative())==1
I0=mat(matI(g))
s=get(here.parent.parent/'serre73_wave1'/'rank'/'span73.json')
ns=[n for n in range(2,230) if n%p and isqrt(n)**2!=n]
pick=s['selected']
assert len(pick)==g and set(pick)<=set(ns)
def coords(L):return mat([s['T'][str(n)] for n in L])
A=coords(pick);allrows=coords(ns)
assert A.det()
def kry(x):
    r=mat([x]);rr=[]
    for _ in range(g):
        rr.append(row(r));r=r*T
    return mat(rr)
V={-int(a):kry(z) for a,z in get(here.parent/'logs'/'sums.json').items()}
invs={a:t.inv() for a,t in V.items()}
def main():
    print('indices',len(ns),'extra',sorted(set(ns)-set(pick)),'det',A.det(),flush=True)
    beta=[];raw={}
    for a,b in [(43,31),(43,83),(31,83)]:
        hor={}
        for s0 in (here/f'h{a}_{b}.out').read_text().splitlines():
            n,x,y,z,r=map(int,s0.split())
            assert n not in hor and r==(x-2*y+z)%q
            hor[n]=r
        assert list(hor)==ns
        h={n:(hor[n]+q73*vertical(a,b,n))%q for n in ns}
        m=A.solve(mat([[h[n]] for n in pick]))
        test=row(allrows*m)
        errs=[(n,h[n],t) for n,t in zip(ns,test) if h[n]!=t]
        print('pair',a,b,'extra mismatches',errs,flush=True)
        assert not errs
        f=row(m)
        for _ in range(g-1):
            f.append(-sum(int(P[j])*y for j,y in enumerate(f[-g:]))%q)
        H=mat([f[i:i+g] for i in range(g)])
        U=invs[a]*H*invs[b].transpose()
        assert V[a]*U*V[b].transpose()==H
        assert U==U.transpose() and T*U==U*T.transpose()
        print('rank H,rank beta,det beta,initial',H.rank(),U.rank(),U.det(),tab(U)[0][:6],flush=True)
        raw[f'{a}_{b}']={'h':h,'powers':f}
        beta.append(U)
    assert all(x==beta[0] for x in beta)
    for l in (2,3,5,293):
        Y=mat(get(curve/f'T{l}.json'))
        assert Y*beta[0]==beta[0]*Y.transpose()
    (here/'moments.json').write_text(json.dumps(raw,separators=(',',':')))
    (here/'beta.json').write_text(json.dumps(tab(beta[0]),separators=(',',':')))
    print('PASS 3 separate reconstructions, all entries agree',g*g)
if __name__=='__main__':main()
