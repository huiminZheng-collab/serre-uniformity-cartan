"""Portable terminal certificate. No third-party dependencies. This does not generate input data."""
from pathlib import Path
import json
from math import gcd
if not __debug__:raise RuntimeError("Run without -O")
home=Path(__file__).resolve().parent
records=json.loads((home/'angles.json').read_bytes())
p,q=79,317
jvals={-4:1728,-8:8000,-11:-32768,-16:287496,-19:-884736,-67:-5280**3,-163:-640320**3}
assert set(records)==set(map(str,jvals))
def label(b):
    return [v.split() for v in (home/f'descent/psi3_{b}.txt').read_text().splitlines()]
A=label(317);B=label(1423)
assert len(A)==391 and len(B)==1085
def anchor(X,n):
    r,=[v for v in X if v[0]==str(jvals[-67]%n)]
    return list(map(int,r[1:]))
a,b=anchor(A,317),anchor(B,1423)
allpairs=[(i,j)for i in range(len(A))for j in range(len(B))]
for k,count in ((2,5364),(4,86),(8,7)):
    allpairs=[(i,j) for i,j in allpairs if (int(A[i][k//2])*b[k//2-1]-int(B[j][k//2])*a[k//2-1])%p==0]
    assert len(allpairs)==count
    print('k',k,'remaining pairs',count)
assert len({i for i,j in allpairs})==7
ids={}
for i,j in allpairs:
    d,=[d for d,v in jvals.items() if A[i][0]==str(v%317) and B[j][0]==str(v%1423)]
    ids[d]=i+1
assert set(ids)==set(jvals) and (ids[-8],ids[-163])==(323,44)
def loop(d,n):
    e=abs(d)%2
    return any((2*x+e*y)**2-d*y*y==4*n and gcd(x,y)==1 for x in range(-5,6) for y in range(5))
def clean(r):
    return all(pow(3*(h*h-2+s*2*r),39,p)==78 for h in (0,1) for s in (-1,1))
assert [r for r in range(2,40) if clean(r)]==[23,26]
for r in (23,26):
    for i in range(1,40):
        V=[(j,t) for j in range(1,40) for t in range(79)
           if any((3*(i*i+j*j+s*2*r*i*j)-t*t)%79==0 for s in (1,-1))]
        assert len(V)==80 and sum(j==i for j,t in V)==4 and (i,0) not in V
def dot(u,v):return sum(a*b for a,b in zip(u,v,strict=True))
def det(x,y,z):
    return dot(x,[y[i]*z[j]-y[j]*z[i] for i,j in ((1,2),(2,0),(0,1))])%q
count=0
for d in jvals:
    rec=records[str(d)]
    assert set(rec['tests'])=={str(n) for n in [2,4] if not loop(d,n)}
    choices=[]
    for n,(delta,u,ob) in rec['tests'].items():
        data=[rec['columns'][i] for i in [n,'23','26']]
        t,Q,nu,H,L=zip(*data)
        assert list(t)==[{'2':-18,'4':-34}[n],2,2]
        assert all((x-y)%q==z for x,y,z in zip(nu,H,L))
        assert det(t,Q,L)==delta and delta
        assert dot(u,t)==0 and dot(u,Q)%q==0 and dot(u,L)%q==ob and ob
        assert not any(dot(u,[x+w*y for x,y in zip(L,Q)])%q==0 for w in range(q))
        choices.append((max(map(abs,u)),n,u,delta,ob))
        count+=1
    _,n,u,delta,ob=min(choices)
    print('D',d,'row',ids[d],'degrees',n,'23 26','Z',u,'det',delta,'QZ 0 LZ',ob)
assert count==11
print('PASS 11 triples; 7 discs; 7 x 317 first-order residues excluded including zero.')

