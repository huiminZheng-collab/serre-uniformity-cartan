from math import prod
"""Geometric separation by univariate resultants. All bounds are below p."""
from itertools import combinations_with_replacement,combinations
from direct73 import p,SS,d,rho,units

from flint import nmod_poly as P
import json
if not __debug__:raise RuntimeError("use assertions")
X=P([0,1],p)
def fit(t,vals,cap):
    f=P([],p)
    for i in range(cap+1):
        w=prod((t-j) for j in range(cap+1) if j!=i)
        f+=w*(pow(int(w(i)),-1,p)*vals[i]%p)
    assert all(int(f(i))==y for i,y in enumerate(vals))
    return f
def main():
    U=units(p)
    data=json.loads((d/'bad73.json').read_bytes())
    K=(2,4,6,8,10,12)
    F={s:{k:fit(X,[rho(p,k,U)*data[f'{s},{h}'][str(k)]%p for h in range(p)],(k+1)//1) for k in K} for s in SS}
    def pair(s,t,ks,verbose):
        A=F[s];B=F[t]
        if s==t and any(A[k].degree()==1 for k in ks):
            if verbose:print(s,t,'linear')
            return True
        def diff(x,k):
            u=A[k](x)-B[k]
            if s==t:
                u,r=divmod(u,x-X)
                assert not r and int(u(x))==int(A[k].derivative()(x))
            return u
        i=ks[0];v=int(s==t)
        def res(k):
            deg=(A[i].degree()-v)*(B[k].degree()-v)+(A[k].degree()-v)*(B[i].degree()-v)
            assert deg+2<p
            return fit(X,[int(diff(x,i).resultant(diff(x,k))) for x in range(deg+3)],deg)
        R=[res(k) for k in ks[1:]]
        H=R[0]
        for a in R[1:]:H=H.gcd(a)
        if verbose:print(s,t,'deg',[u.degree() for u in R],'gcd',H)
        if H.degree()==0:return True
        if not H:return False
        for z,m in H.factor()[1]:
            if z.degree()!=1:return False
            x=int(-z[0]/z[1])
            b=diff(x,i)
            for k in ks[1:]:b=b.gcd(diff(x,k))
            if verbose:print('fibre',x,b)
            if b.degree()!=0:return False
        return True
    for ks in [(2,6,8),(2,4,6),(2,4,6,8),(2,8,10),(2,4,8)]:
        unresolved=[(s,t) for s,t in combinations_with_replacement(SS,2) if not pair(s,t,ks,ks in ((2,6,8),(2,4,6)))]
        print('triple or tuple',ks,'unresolved',unresolved)

    C={}
    for s in SS:
        for h in range(p):
            r=tuple(int(F[s][k](h)) for k in (2,4,6))
            if r in C:print('collision',C[r],(s,h),r)
            C[r]=(s,h)
if __name__=='__main__':main()
