"""Standalone small checks. No package, internet or repository checkout required.
Run from proof73. The last two checks take the new numerical summaries as inputs.
"""
from math import isqrt
from pathlib import Path
import json
assert __debug__
for p in (73,79,293,439,317,1423,998244353,1004535809):
    assert all(p%i for i in range(2,isqrt(p)+1))
print('level, auxiliary and transform primes checked by trial division')
def coefficient():
    # X=T^2. Solve (1+aX^2+bX^3)*H^2=1 successively by schoolbook products.
    p=73;M=p*p;j=56+7*p;n=2590
    a=3*j*pow(1728-j,-1,M)%M;b=2*j*pow(1728-j,-1,M)%M
    h=[1];h2=[1];L=[1]
    for i in range(1,n+1):
        c=-((a*h2[i-2] if i>=2 else 0)+(b*h2[i-3] if i>=3 else 0))%M
        h2.append(c)
        x=(c-sum(h[k]*h[i-k] for k in range(1,i)))*pow(2,-1,M)%M
        h.append(x);d=2*i+1
        if d%p==0:
            assert x%p==0
            d//=p;x//=p
        L.append(x*pow(d,-1,p)%p)
    # Direct negative exponent, without using Frobenius or packed polynomials.
    inv=[1]
    for i in range(1,n+1):
        inv.append(-sum(L[k]*inv[i-k] for k in range(1,i+1))%p)
    f=[3,0,6*a,12*b,-a*a]
    V=[]
    for i in range(n+1):
        r=(2*i-8)*f[i] if i<5 else 0
        V.append((r-sum(f[k]*V[i-k] for k in range(1,min(i,4)+1)))*pow(3,-1,p)%p)
    def times(x,y):
        return [sum(a*b for a,b in zip(x[:i+1],y[i::-1]))%p for i in range(n+1)]
    exponent=5180
    while exponent:
        if exponent&1:V=times(V,inv)
        exponent//=2
        if exponent:inv=times(inv,inv)
    assert V[n]==53 and V[n]*42**2%73==52
    print('raw k=2 at 56,7 by direct negative powering',V[n],'scaled',V[n]*42**2%73)
coefficient()
# Markings modulo sign at the elliptic invariant of level 79. i acts by [[0,-1],[1,0]].
p=79
marks={(a,(3-a*a)*pow(c,-1,p)%p,c) for a in range(p) for c in range(1,40)}
def involution(X):
    a,b,c=X;s=1 if -b%p<=39 else -1
    return (-a*s%p,-c*s%p,-b*s%p)
assert {involution(x) for x in marks}==marks and all(involution(involution(x))==x for x in marks)
fixed=sum(involution(x)==x for x in marks)
pairs=(len(marks)-fixed)//2
assert (fixed,pairs,fixed*2+pairs,fixed+2*pairs)==(41,1520,1602,3081)
print('elliptic fibre at 79',fixed,pairs,'printed',fixed*2+pairs,'actual',fixed+2*pairs)
# Recover the pairing from precomputed good tables using cross multiplication on all columns.
def good(r,z):
    log={pow(z,k,r):k for k in range(73)}
    H=[sum(pow(i,k,73)*log[pow(1-pow(z,i,r),(r-1)//73,r)] for i in range(1,73))%73 for k in range(2,35,2)]
    T=[(j,list(map(int,w))) for a,j,*w in map(str.split,Path('evidence/tables.txt').read_text().splitlines()) if int(a)==r]
    assert all(len(w)==17 for _,w in T)
    return H,T
A,X=good(293,16);B,Y=good(439,2)
pairs=[(i,j) for i,(_,x) in enumerate(X,1) for j,(_,y) in enumerate(Y,1) if all((a*v-b*u)%73==0 for a,b,u,v in zip(A,B,x,y))]
assert pairs==[(91,767),(125,38),(193,190),(195,180),(243,500)]
print('complete simultaneous good pairs',pairs)
# Solve the 3-by-2 linear equations directly. Read only the newly computed rows.
q=293
for D,r in json.loads(Path('evidence/reconstructed.json').read_text()).items():
    t=r['t'];Q=r['Q'];L=[(a-b)%q for a,b in zip(r['nu'],r['H'])]
    roots=[]
    for u in range(q):
        d=(L[0]+u*Q[0])*pow(t[0],-1,q)%q
        if all((a+u*b-d*c)%q==0 for a,b,c in zip(L,Q,t)):roots.append(u)
    a=[-k for k in r['minimum']]
    prod=lambda v:sum(x*y for x,y in zip(v,a))
    assert not roots and not prod(t) and prod(Q)%q==0 and prod(L)%q
    print(D,'witness',a,'constant',prod(L)%q,'roots',roots)
print('PASS short checks')
