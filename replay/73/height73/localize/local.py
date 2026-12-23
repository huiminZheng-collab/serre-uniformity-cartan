"""Compute the single-prime test. Reads only good.log until PASS. No bad table is used."""
from pathlib import Path
from math import comb
from cm import cm as integer_cm
from collections import Counter
import numpy as np
if not __debug__:raise RuntimeError("Assertions must be on")
p=73
Q=293
keys=(2,4,6,8,10,12)
m=lambda k:(p+1)*(p-1-k)
n=1+m(min(keys))//2
def mul(x,y,mod=p,L=n):
    # Signed int64 exact bound for each convolution is 2591*(5329-1)^2 < 2^37.
    return np.convolve(x,y)[:L]%mod
def series(s,h):
    M=p*p
    j=s+p*h
    r=j*pow(j-1728,-1,M)%M
    a,b=-3*r%M,-2*r%M
    D=np.array([1,0,a,b],dtype=np.int64)
    # Newton iteration in (Z/p^2)[[X]] for inverse square root
    g=np.array([1],dtype=np.int64)
    while len(g)<n:
        L=min(2*len(g),n)
        w=-mul(mul(g,g,M,L),D,M,L);w[0]+=3
        g=mul(g,w%M,M,L)*pow(2,-1,M)%M
    assert len(g)==n and np.array_equal(mul(mul(g,g,M),D,M),np.eye(1,n,dtype=np.int64)[0])
    L=[]
    for i,x in enumerate(g):
        j=2*i+1
        if j%p==0:
            assert not x%p and j<p*p
            x//=p;j//=p
        L.append(x*pow(j,-1,p)%p)
    # V=(2X*dPsi/dX)/Psi-8 for Psi = T^8*psi_3(T)
    psi=[3,0,6*a%p,12*b%p,-a*a%p]
    V=[]
    for i in range(n):
        c=(2*i-8)*psi[i] if i<len(psi) else 0
        V.append((c-sum(u*V[i-j] for j,u in enumerate(psi[1:],1) if i>=j))*pow(3,-1,p)%p)
    return np.array(L),np.array(V)
def values(s):
    L0,V=series(s,0)
    L1,V1=series(s,1)
    assert np.array_equal(V,V1)
    delta=(L1-L0)%p
    assert not delta[:(p-1)//2].any()
    W=np.zeros(n,dtype=np.int64);W[::p]=L0[:len(W[::p])]
    for h in range(p):
        L=(L0+h*delta)%p
        if h==p-1:assert np.array_equal(series(s,h)[0],L)
        step=mul(L,W);step=mul(step,step)
        H=mul(V,L);out={}
        for k in keys:
            H=mul(H,step)
            out[k]=int(H[m(k)//2])
        yield (s,h),out
def supersingular():
    ss=[]
    for j in range(p):
        if j==0:a,b=0,1
        elif j==1728%p:a,b=1,0
        else:
            r=j*pow(j-1728,-1,p)%p
            a,b=-3*r,-2*r
        if sum(pow(x**3+a*x+b,36,p) for x in range(p))%p==0:ss.append(j)
    assert ss==[9,56]
    return ss
def coeff(v):
    a=v[:];out=[]
    # Newton interpolation converted to monomials by Horner
    for i in range(len(a)):
        out.append(a[0])
        a=[(y-x)*pow(i+1,-1,p)%p for x,y in zip(a,a[1:])] if i+1<p else []
    r=[0]
    for i in reversed(range(len(out))):
        r=[(-i*x+y)%p for x,y in zip(r+[0],[0]+r)]
        r[0]=(r[0]+out[i])%p
    while len(r)>1 and not r[-1]:r.pop()
    assert all(sum(t*j**i for i,t in enumerate(r))%p==u for j,u in enumerate(v))
    return r
bad={}
for s in supersingular():
    bad.update(values(s))
    for k in keys:
        f=coeff([bad[s,h][k] for h in range(p)])
        assert len(f)<=k+2
        print('Gamma',s,k,'constant-first',f)
good=[]
for t in Path('good.log').read_text().splitlines():
    tag,*r=t.split();good.append((tag,dict(zip(range(2,36,2),map(int,r),strict=True))))
assert len(good)==472==len({tuple(r.values()) for j,r in good})
kk=(2,4,6,10)
# Even unknown pairing scalars cannot lead to a collision in any given j-fibre.
projections=set()
for j,v in good:
    if j.startswith('c'):continue
    canonical=min(tuple(v[k]*pow(c,k,p)%p for k in kk) for c in range(1,37))
    assert (j,canonical) not in projections
    projections.add((j,canonical))
print('distinct pairs of j and orbit of four readings',len(projections))
cm={-d:integer_cm(d) for d in (7,11,28,43,163)}
ref=cm[-43];[(i0,v0)]=[(i,v) for i,(j,v) in enumerate(good,1) if j==str(ref%Q)]
g0=bad[ref%p,ref//p%p]
print('reference',i0,v0,g0)
assert all(v0[k] and g0[k] for k in (2,4,6,10))
def search(keys):
    rows=Counter()
    for i,(j,v) in enumerate(good,1):rows[tuple(v[k]*g0[k]%p for k in keys)]+=1
    poss=[];count=0
    for (s,h),g in bad.items():
        for c in range(1,37):
            term=tuple(pow(c,k,p)*v0[k]*g[k]%p for k in keys)
            if rows[term]:
                count+=rows[term]
                if len(keys)>=3:
                    for i,(j,v) in enumerate(good,1):
                        if tuple(v[k]*g0[k]%p for k in keys)==term:poss.append((i,j,s,h,c))
    print(keys,count)
    if len(keys)>=3:assert len(poss)==count
    return sorted(poss)
search((2,));search((2,4))
print('negative control 2,4,6',search((2,4,6)))
final=search((2,4,6,10))
assert len(final)==5
for d,j in cm.items():
    [(i,y,s,h,c)]=[r for r in final if r[1]==str(j%Q)]
    assert (s,h)==(j%p,j//p%p) and c==(7 if s==9 else 1)
    print('CM',d,'row',i,y,s,h,c)
# Wrong relaxation allowing a fresh c per k. Count row-branch pairs, ignoring c.
pairs=[(v,b) for j,v in good for b in bad]
for k in kk:
    ok={b:{pow(c,k,p)*g[k]*v0[k]%p for c in range(1,37)} for b,g in bad.items()}
    pairs=[(v,b) for v,b in pairs if v[k]*g0[k]%p in ok[b]]
    print('negative control, unrelated scalings through',k,'row-branch pairs',len(pairs))
assert len(pairs)==689
print('PASS independent')
# Cross-check against public rows only after test.
table=Path('../source/level73/serre73_wave1/table293.txt')
if table.exists():
    assert Path('good.log').read_text()==table.read_text()
    print('all 8024 entries and labels equal to pinned table')

def B(s):
    u=s*pow(s-1728,-1,p)%p
    a,b=-3*u,-2*u
    return sum(comb(36,i)*comb(36-i,71-3*i)*pow(a,71-3*i,p)*pow(b,36-i-71+3*i,p) for i in range(24) if 0<=71-3*i<=36-i)%p
print('B(9), B(56), ratio',B(9),B(56),B(9)*pow(B(56),-1,p)%p)
print('reference B^k Gamma',{k:pow(B(56),k,p)*g0[k]%p for k in keys})
assert B(9)==71 and B(56)==42 and (B(9)+7*B(56))%p==0
import json
fn=table.parent/'bad73.json'
if fn.exists():
    data=json.loads(fn.read_text())
    wrong=0
    for (s,h),g in bad.items():
        for k in keys:
            v=data[f'{s},{h}'][str(k)]
            assert v==pow(B(s),k,p)*g[k]%p
            wrong+=v!=g[k]
    print('all 876 entries B^k Gamma match pinned data. Raw Gamma mismatch count',wrong)
