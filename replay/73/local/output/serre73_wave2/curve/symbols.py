"""All mod points, raw symbols (default m=3) from P,F(P). No original data input.
The signed orbit grouping treats trace zero separately. Python 3.12 + python-flint.
"""
from flint import fq_default_ctx
from pathlib import Path
from collections import Counter
from functools import lru_cache
from random import Random
from math import gcd
import os,sys
if not __debug__:raise RuntimeError('Use Python without -O')
here=Path(__file__).resolve().parent
p=73
nu=5
I=range(1,37)
M=3
K3=list(range(2,36,2))
K2=[k for k in range(2,36,2) if k not in (8,26)]
K=K3
def phase(x):return min(x%p,-x%p)
def mult(m,k):return (pow(m,-2*k,p)-m*m)%p
def check_tate():
    a=[(x*x-nu*y*y,M*(M-1)//2*x-p*(M*x//p)*(M*x//p-1)//2-(M*x//p)*(M*x%p)) for x in range(p) for y in range(p)]
    good=[k for k in range(2,p-1,2) if sum(w*pow(v,k,p) for v,w in a)%p==0]
    assert all(k in good and mult(M,k) for k in K)
    return good
@lru_cache(None)
def cartans(t):
    # trace zero A^2=nu I up to sign, via Q(v)=det(v,A v)
    # F(X,Y)=(-Y,X+tY) in the basis P,F(P), det F=1
    a=[]
    for c in I:
        for b in range(p):
            d=(b*b-4*nu)*pow(4*c,-1,p)%p
            for s in (1,-1):
                if (d-s*c)%p==0 and (2*d*t-b-s*b)%p==0 and (c-b*t+d*t*t-s*d)%p==0:
                    a.append((c,b,d))
    assert len(a)==(36 if not t else int(pow(t*t-4,36,p)==72))
    return a
@lru_cache(None)
def orbit(t):
    seen=set();reps=[];d=0
    for i in range(p):
        for j in range(p):
            if not (i or j) or (i,j) in seen:continue
            x,y=i,j;h=0
            while (x,y) not in seen:
                seen.add((x,y));h+=1
                x,y=-y%p,(x+t*y)%p
            if not d:d=h
            assert h==d and (x,y)==(i,j)
            reps.append((i,j))
    assert len(seen)==p*p-1==d*len(reps)
    assert (not t and d==4) or (t and 74%d==0)
    return d,reps
def points(q,A,B,t,F,z,lg,rng):
    a,b=F(A),F(B)
    d,reps=orbit(t%p)
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P;X,Y=Q
        if x==X and y==-Y:return None
        m=(3*x*x+a)/(2*y) if P==Q else (y-Y)/(x-X)
        xx=m*m-x-X
        return xx,m*(x-xx)-y
    def mul(h,P):
        r=None
        for bit in bin(h)[2:]:
            r=add(r,r)
            if bit=='1':r=add(r,P)
        return r
    def miller(P,S):
        # binary divisor addition, including the vertical final line
        D=P;f=F.one()
        x,y=S
        for bit in bin(p)[3:]:
            f=f*f
            for E in ([D,P] if bit=='1' else [D]):
                R=add(D,E)
                u,v=D
                if R is None:f*=x-u
                else:
                    lam=(3*u*u+a)/(2*v) if D==E else (E[1]-v)/(E[0]-u)
                    f*=(y-v-lam*(x-u))/(x-R[0])
                D=R
        assert D is None and f!=0
        return f
    tr,tr1=2,t
    for _ in range(d):tr,tr1=tr1,t*tr1-q*tr
    co,r=divmod(q**d+1-tr,p*p)
    assert r==0 and co%p,(q,t,d,co%p)
    frob=lambda P:tuple(w.frobenius(1) for w in P)
    for _ in range(300):
        x=F([rng.randrange(q) for _ in range(d)])
        y=(x*x+a)*x+b
        if not y.is_square():continue
        P=mul(co,(x,y.sqrt()))
        if P is None:continue
        assert mul(p,P) is None
        Q=frob(P)
        assert add(P,frob(Q))==mul(t%p,Q)
        X=[None]
        for _ in range(1,p):X.append(add(X[-1],P))
        if Q not in X:break
    else:raise RuntimeError('no basis')
    Y=[None]+[frob(U) for U in X[1:]]
    eps=-miller(P,Q)/miller(Q,P)
    e=next(i for i in range(1,p) if F(pow(z,i,q))==eps)
    values=[]
    for i,j in reps:
        x,y=add(X[i],Y[j])
        div=3*x**4+6*a*x*x+12*b*x-a*a
        assert div==(x-add((x,y),(x,y))[0])*(2*y)**2 and div!=0
        values.append((i,j,lg(int((div if M==3 else 2*y).norm()))))
    for c,h,k in cartans(t%p):
        work=[0]*37;tot=[0]*37
        for i,j,v in values:
            w=phase(e*(c*i*i+h*i*j+k*j*j))
            work[w]+=v;tot[w]+=d
        assert tot==[0]+[2*(p+1)]*36
        yield P,Q,(c,h,k),tuple(sum(work[w]*pow(w,r,p) for w in I)%p for r in K)
