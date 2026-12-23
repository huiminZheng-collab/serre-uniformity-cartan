"""Specialize the cyclic modular polynomials without reading their tables.
All truncated series have coefficients in F_293. Uses NumPy integer convolution.
"""
import numpy as np
import json
from math import gcd
if not __debug__: raise RuntimeError("enable assertions")
q=293
C={-7:-(15**3),-11:-(32**3),-28:255**3,-43:-(960**3),-163:-(640320**3)}
used={-7:[5,13,20],-11:[2,13,20],-28:[2,5,20],-43:[2,5,20],-163:[2,5,20]}
def divs(n):return [i for i in range(1,n+1) if n%i==0]
def mob(n):return 1 if n==1 else -sum(mob(i) for i in divs(n) if i<n)
def degree(n):return sum(1 for a in divs(n) for b in range(n//a) if gcd(a,b,n//a)==1)
levels=[2,4,5,13,20]
assert [degree(n) for n in levels]==[3,6,6,14,36]
N=max(n*degree(n) for n in levels)
def eisen(weight):
    v=240 if weight==4 else -504
    return np.array([1]+[v*sum(d**(weight-1) for d in divs(k))%q for k in range(1,N+2)],dtype=np.int64)
E4,E6=eisen(4),eisen(6)
U=np.convolve(E4,np.convolve(E4,E4))[:N+2]%q
delta=(U-np.convolve(E6,E6)[:N+2])*pow(1728,-1,q)%q
assert delta[0]==0 and delta[1]==1
J=np.zeros(N+1,dtype=np.int64)
for i in range(N+1):J[i]=(U[i]-delta[2:i+2]@J[:i][::-1])%q
assert np.array_equal(np.convolve(J,delta[1:])[:N+1]%q,U[:N+1])
assert J[:4].tolist()==[x%q for x in [1,744,196884,21493760]]
# A[r,h] is the coefficient of u^{-h} in j(u)^r.
A=np.zeros((N+1,N+1),dtype=np.int64)
v=np.array([1],dtype=np.int64)
for r in range(N+1):
    A[r,:r+1]=v[:r+1][::-1]
    v=np.convolve(v,J)[:N+1]%q
def trace(n,r):
    t=np.zeros(n*r+1,dtype=np.int64)
    for a in divs(n):
        d=n//a
        for k in range(r+1):
            z=sum(mob(c)*(d//c) for c in divs(gcd(a,d)) if k%(d//c)==0)
            if z:
                assert a*k%d==0
                t[a*k//d]+=A[r,k]*z
    t=t%q
    f=np.zeros_like(t);res=t.copy()
    for h in range(n*r,-1,-1):
        f[h]=res[h]%q
        res[:h+1]-=f[h]*A[h,:h+1]
    assert np.array_equal(f@A[:len(f),:len(f)]%q,t)
    return f
def specialization(n,j):
    m=degree(n)
    powers=np.array([pow(j,h,q) for h in range(n*m+1)],dtype=np.int64)
    S=[0]+[int(f@powers[:len(f)]%q) for f in traces[n]]
    c=[1]
    for r in range(1,m+1):
        c.append(-sum(c[r-i]*S[i] for i in range(1,r+1))*pow(r,-1,q)%q)
    return c  # descending powers of Y
def val(c,x):
    a=0
    for t in c:a=(a*x+t)%q
    return a
def det(rows):
    M=[r.copy() for r in rows];d=1
    for i in range(len(M)):
        k=next((k for k in range(i,len(M)) if M[k][i]),None)
        if k is None:return 0
        if k!=i:d=-d;M[i],M[k]=M[k],M[i]
        d=d*M[i][i]%q
        for k in range(i+1,len(M)):
            s=M[k][i]*pow(M[i][i],-1,q)%q
            M[k]=[(a-s*b)%q for a,b in zip(M[k],M[i])]
    return d
def resultant(f,g):
    rows=[]
    for r,s in ((f,g),(g,f)):
        for k in range(len(s)-1):rows.append([0]*k+r+[0]*(len(s)-2-k))
    return det(rows)
traces={n:[trace(n,r) for r in range(1,degree(n)+1)] for n in levels}
table={}
print("D j Phi2 Phi4 Phi5 Phi13 Phi20 Res(Phi4,Phi5) modulo 293")
for D,x in C.items():
    j=x%q
    assert j not in (0,1728%q)
    c=table[D]={n:specialization(n,j) for n in levels}
    R=resultant(c[4],c[5])
    print(D,j,*[val(c[n],j) for n in levels],R)
    assert R and all(val(c[n],j) for n in used[D])
    assert all(val(c[n],j)==0 for n in [2,5,13] if n not in used[D])
with open("modular.json","w") as f:json.dump(table,f)
print("PASS all 15 unmarked nonloops by direct cyclic modular polynomials")
