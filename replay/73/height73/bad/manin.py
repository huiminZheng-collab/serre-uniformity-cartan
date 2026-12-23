"""Verify the P and T certificates from rational Manin symbols.
No modular symbol matrix from the repository is read."""
from math import gcd,isqrt
from collections import defaultdict
from functools import cache
import json
from pathlib import Path
from forms import arr,rank
def path(a,b):
    # list (sign, SL2 matrix) for infinity to a/b via convergents
    x,y=0,1;u,v=1,0
    L=[]
    while b:
        t,r=divmod(a,b);a,b=b,r
        x,y,u,v=u,v,x+t*u,y+t*v
        det=u*y-v*x
        assert abs(det)==1
        L.append((det,(u,x,v,y) if det==1 else (x,u,y,v)))
    return L
def reps(l):
    M=[(l,0,0,1)]
    for a in range(l):
        # H=(1 a;0 l); H{0,infty}={a/l,infty}
        for s,(i,j,k,h) in path(a,l):
            M.extend([(l*i-a*k,l*j-a*h,k,h)] if s==-1 else [(l*j-a*h,a*k-l*i,h,-k)])
    return M
# H=(l 0;0 1) has adj(H)=diag(1,l) (implemented below)
class Space:
    def __init__(self,n):
        self.n=n; self.p=p=73
        self.labels=[(i,1) for i in range(n)]+[(1,j) for j in range(0,n,p)]
        self.I=I={v:i for i,v in enumerate(self.labels)}
        self.dim=len(I)
        self.inv=[pow(a,-1,n) if a%p else 0 for a in range(n)]
        self.moves=[]
        seen=set()
        for j,(a,b) in enumerate(self.labels):
            if j in seen:continue
            k=self.index(b,-a);seen.update([j,k])
            self.moves.append((j,[(k,-1)] if k!=j else []))
        # three-term relations for R=(0 -1;1 -1), and R^2
        seen=set(); rows=[]
        for j,(a,b) in enumerate(self.labels):
            if j in seen:continue
            r=[j,self.index(b,-a-b),self.index(-a-b,a)]
            seen.update(r)
            z=[0]*self.dim
            for k in set(r):z[k]=1
            self.reduce(z)
            rows.append({h:z[h] for h in range(self.dim) if z[h]})
        # sparse rational row echelon with unit pivots
        piv=set()
        while rows:
            z=rows.pop()
            if not z:continue
            k=next(k for k in z if abs(z[k])==1)
            assert k not in piv
            piv.add(k)
            a=-z.pop(k)
            self.moves.append((k,[(i,a*t) for i,t in z.items()]))
            for w in rows:
                if k in w:
                    b=w.pop(k)*a
                    for i,t in z.items():
                        w[i]=w.get(i,0)+b*t
                        if not w[i]:del w[i]
        self.basis=sorted(set(range(self.dim))-{a for a,_ in self.moves})
        print('N P1 free',n,len(I),len(self.basis),flush=True)
    def index(self,a,b):
        n=self.n
        return a*self.inv[b%n]%n if b%73 else n+(b*self.inv[a%n]%n)//73
    def reduce(self,v):
        for i,z in self.moves:
            t=v[i];v[i]=0
            if t:
                for j,s in z:v[j]+=s*t
        return v
    def cycle(self,r):
        # infinity -> r/N, plus its conjugate, and W-images 0 -> -1/r, etc.
        v=[0]*self.dim
        for t in (r,-r):
            for s,(_,_,c,d) in path(t,self.n)+path(-1,t):v[self.index(c,d)]+=s
            v[self.index(1,0)]-=1
        return self.reduce(v)
    def push(self,L,v):
        z=[0]*L.dim
        for t,(a,b) in zip(v,self.labels):z[L.index(a,b)]+=t
        return L.reduce(z)
    def apply(self,l,v):
        y=[0]*self.dim
        m=reps(l);m[0]=(1,0,0,l)
        for i in self.basis:
            t=v[i]
            if not t:continue
            a,b=self.labels[i]
            for u,r,s,w in m:y[self.index(a*u+b*s,a*r+b*w)]+=t
        return self.reduce(y)
def add(x,y):return [a+b for a,b in zip(x,y)]
def lin(coeff,v):
    return [sum(c*x for c,x in zip(coeff,u)) for u in zip(*v)]
def main():
    B=Space(73);A=Space(73**2)
    dat=json.loads(Path('../source/level73/serre73_wave1/rank/integral73.json').read_text())
    P=dat['P']
    assert len(P)==194 and P[-1]==1
    # old annihilator solely serves to select a test vector
    L=[-36,-72,73,32,-19,-4,1]
    v=[0]*A.dim
    for r in range(2,20):
        v=add(v,[r*r*t for t in A.cycle(r)])
    k=[v]
    for _ in range(len(L)-1):k.append(A.apply(5,k[-1]))
    v=lin(L,k)
    assert not any(A.push(B,v))
    K=[v]
    for i in range(193):K.append(A.apply(5,K[-1]))
    print('old push 0, Krylov columns built',flush=True)
    assert not any(lin(P,K))
    assert rank(arr([[z[i]%293 for i in A.basis] for z in K[:-1]]))==193
    print('P relation and rank 193',flush=True)
    u=lin([i*c for i,c in enumerate(P)][1:],K)
    for l in range(2,73):
        if any(l%i==0 for i in range(2,isqrt(l)+1)):continue
        T=dat['T'][str(l)]
        assert len(T)<=193
        assert A.apply(l,u)==lin(T,K)
        print('B verified',l,flush=True)
    print('PASS')
if __name__=='__main__':main()
