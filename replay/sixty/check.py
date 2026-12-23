"""Small standalone checks on the recorded arrays. Run with assertions enabled."""
from pathlib import Path
from math import isqrt
from itertools import combinations
import json
assert __debug__
root=Path(__file__).resolve().parent
def read(s):return json.loads((root/s).read_bytes())
def prime(n):return n>1 and all(n%i for i in range(2,isqrt(n)+1))
P=[p for p in range(38,367) if prime(p)]
assert len(P)==60
unit=read('units/certificate.json')
assert [a['p'] for a in unit]==P
# Independently verify the determinant with Fourier coefficients in the augmentation ideal.
for row in unit:
    p,r,q,z,n,delta=(row[k] for k in ('p','r','q','z','size','det'))
    d=(p-1)//2
    assert prime(q) and (q-1)%p==0 and n==d-1 and 1<z<q and pow(z,p,q)==1
    w=r*r%p
    assert len({pow(w,i,p) for i in range(d)})==d and pow(w,d,p)==1
    log={pow(z,i,q):i for i in range(p)}
    a=[log[pow((1-pow(z,pow(r,j,p),q))*(1-pow(z,-pow(r,j,p),q)),(q-1)//p,q)] for j in range(d)]
    for k in range(1,d):
        assert sum(x*pow(w,i*k,p) for i,x in enumerate(a))%p
    assert delta%p
print('PASS 60 split-place Fourier tests, max auxiliary prime',max(v['q'] for v in unit))
D=(3,4,7,8,11,12,16,19,27,28,43,67,163)
T=read('centres.json')
assert sorted(map(int,T))==P[:35]
total=0
for p in P[:35]:
    t=T[str(p)]
    assert sorted(map(int,t['tests']))==t['D']==[d for d in D if pow(-d,(p-1)//2,p)==p-1]
    assert t['aux'] and all(prime(q) and q%p==1 and n>0 for q,n in t['aux'])
    total+=len(t['D'])
assert total==230
print('PASS index of 230 inert centres at 35 levels. The index does not assert localization.')
z=read('three.json')
assert sorted(map(int,z))==[167,197,211]
for p in [167,197,211]:
    box=z[str(p)]
    q=box['q']
    tests=T[str(p)]['tests']
    assert q==T[str(p)]['aux'][0][0] and set(box['results'])==set(tests)
    pairs=list(combinations(range(len(box['R'])),3))
    for d,r in box['results'].items():
        X=r['Q']
        Y=[(a-b)%q for a,b in zip(r['nu'],r['H'],strict=True)]
        assert len(X)==len(Y)==len(box['R'])
        A=[((Y[j]-Y[i])*(X[k]-X[i])-(Y[k]-Y[i])*(X[j]-X[i]))%q for i,j,k in pairs]
        assert A==tests[d]==r['dets'] and all(A)
        i,j,k=pairs[0]
        def f(i,t):return (Y[i]+t*X[i])%q
        assert not any(f(i,t)==f(j,t)==f(k,t) for t in range(q))
    print('PASS',p,len(pairs)*len(tests),'minors and',q*len(tests),'residue tests')
print('These checks start with the arrays supplied. They do not compute the heights or prove the geometric hypotheses.')
