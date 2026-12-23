"""Compute class polynomials at every relevant discriminant using integer bounds."""
from derivative import I,S,ataninv,one,radius,up
from math import factorial,gcd,isqrt
from functools import lru_cache
import json
from pathlib import Path
assert __debug__
pi=ataninv(5).scale(16)-ataninv(239).scale(4)
zero=I(0)
class Z:
    def __init__(self,x,y=zero):self.x,self.y=x,y
    def __add__(self,z):return Z(self.x+z.x,self.y+z.y)
    def __neg__(self):return Z(-self.x,-self.y)
    def __sub__(self,z):return self+(-z)
    def __mul__(self,z):return Z(self.x*z.x-self.y*z.y,self.x*z.y+self.y*z.x)
    def scale(self,k):return Z(self.x.scale(k),self.y.scale(k))
    def over(self,k):return Z(self.x.over(k),self.y.over(k))
    def __truediv__(self,z):
        v=self*Z(z.x,-z.y)
        d=z.x*z.x+z.y*z.y
        return Z(v.x/d,v.y/d)
    def integer(self):
        assert self.y.l<=0<=self.y.r
        a=up(self.x.l,S)
        assert a==self.x.r//S
        return a
O=Z(one)
def jvalue(a,b,D):
    u=isqrt((-D)*S*S)
    w=Z(-(pi*I(u,u+1)).over(a),-pi.scale(b).over(a)).over(128)
    assert max(map(abs,w.x.tup()))+max(map(abs,w.y.tup()))<S
    t=O;x=O;k=104
    for i in range(1,k+1):
        t=(t*w).over(i)
        x=x+t
    d=radius(up(3*S,factorial(k+1)))
    x=x+Z(d,d)
    for _ in range(7):x=x*x
    assert max(map(abs,x.x.tup()))+max(map(abs,x.y.tup()))<S//128
    n=72
    A=B=O;t=O
    for i in range(1,n+1):
        t=t*x
        A=A+t.scale(240*sum(d**3 for d in range(1,i+1) if i%d==0))
        B=B-t.scale(504*sum(d**5 for d in range(1,i+1) if i%d==0))
    er=radius(up(S*1008*(n+1)**6,128**(n+1)))
    A=A+Z(er,er);B=B+Z(er,er)
    e=A*A*A
    return e.scale(1728)/(e-B*B)
def reduced(D):
    for a in range(1,isqrt(abs(D)//3)+1):
        for b in range(1-a,a+1):
            c,r=divmod(b*b-D,4*a)
            if not r and gcd(a,b,c)==1 and (c>a or c==a and b>=0):yield a,b,c
@lru_cache(None)
def H(D):
    P=[O]
    for a,b,c in reduced(D):
        z=jvalue(a,b,D)
        P=[u-v*z for u,v in zip([Z(zero)]+P,P+[Z(zero)])]
    assert len(P)>1
    return [v.integer() for v in P]
def orders(n):
    for t in range(isqrt(4*n-1)+1):
        for b in range(1,isqrt(4*n-t*t)+1):
            D,r=divmod(t*t-4*n,b*b)
            if r or D%4>1:continue
            a,rem=divmod(t-b*(D%2),2)
            assert rem==0
            if gcd(a,b)==1:yield t,b,D
def run():
    ns=(2,5,13,20)
    ds={-7,-11,-28,-43,-163,-31,-83}
    for n in ns:
        ds|={D for t,b,D in orders(n)}
        print(n,'possible (trace,index,disc)',list(orders(n)))
    polys={D:H(D) for D in sorted(ds,reverse=True)}
    for D,p in polys.items(): print(D,list(reduced(D)),p)
    Path('logs/classes.json').write_text(json.dumps(polys))
    for D,chosen in ((-7,(5,13,20)),(-11,(2,13,20)),(-28,(2,5,20)),(-43,(2,5,20)),(-163,(2,5,20))):
        j=-H(D)[0]%293
        for n in ns:
            hits={E for t,b,E in orders(n) if sum(a*j**i for i,a in enumerate(H(E)))%293==0}
            if n in chosen:assert not hits
            print(D,j,n,'possible loops',sorted(hits))
    print('PASS')
if __name__=='__main__':run()
