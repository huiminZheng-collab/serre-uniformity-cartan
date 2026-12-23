"""Pure integer interval arithmetic for the ring class polynomials used in the jets."""
from math import isqrt,gcd,factorial
from pathlib import Path
import json
if not __debug__:raise RuntimeError('assertions required')
S=1<<384
class I:
    __slots__=('l','h')
    def __init__(self,l,h=None):
        self.l,self.h=(l*S,l*S) if h is None else (l,h)
    def __add__(x,y):return I(x.l+y.l,x.h+y.h)
    def __neg__(x):return I(-x.h,-x.l)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        z=(x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return I(min(z)//S,-(-max(z)//S))
    def div(x,n):
        assert n>0
        return I(x.l//n,-(-x.h//n))
    def inv(x):
        assert x.l>0
        return I(S*S//x.h,-((-S*S)//x.l))
    def abs(x):return max(-x.l,x.h)
    def integer(x):
        assert -(-x.l//S)==x.h//S
        return x.h//S
class C:
    __slots__=('a','b')
    def __init__(self,a,b=0):
        self.a=a if isinstance(a,I) else I(a)
        self.b=b if isinstance(b,I) else I(b)
    def __add__(x,y):return C(x.a+y.a,x.b+y.b)
    def __neg__(x):return C(-x.a,-x.b)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):return C(x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a)
    def div(x,n):return C(x.a.div(n),x.b.div(n))
    def inv(x):
        u=(x.a*x.a+x.b*x.b).inv()
        return C(x.a*u,-x.b*u)
    def pad(x):return x+C(I(-1,1),I(-1,1))
    def size(x):return x.a.abs()+x.b.abs()
def atan(v):
    a=I(0)
    for i in range(100):a=a+I((-1)**i).div(v**(2*i+1)*(2*i+1))
    assert v**201>S
    return a+I(0,1)
pi=I(16)*atan(5)-I(4)*atan(239)
def exponential(z):
    v=z.div(128)
    assert v.size()<S and factorial(121)>3*S
    u=C(1)
    for h in range(120,0,-1):u=C(1)+(v*u).div(h)
    u=u.pad()
    for h in range(7):u=u*u
    return u
def jinv(D,a,b):
    w=isqrt(-D*S*S)
    z=C(-(pi*I(w,w+1)).div(a),-(pi*I(b)).div(a))
    t=exponential(z)
    assert (t.a.abs()**2+t.b.abs()**2)*200**2<S**2
    u=C(1);e4=C(1);e6=C(1)
    for i in range(1,128):
        u=u*t
        e4=e4+C(240*sum(j**3 for j in range(1,i+1) if i%j==0))*u
        e6=e6-C(504*sum(j**5 for j in range(1,i+1) if i%j==0))*u
    assert 2*504*128**6*S<200**128 and 2*129**6<200*128**6
    e4=e4.pad();e6=e6.pad()
    v=e4*e4*e4
    return C(1728)*v*(v-e6*e6).inv()
def poly(D):
    P=[C(1)]
    for a in range(1,isqrt(-D//3)+1):
        for b in range(-a+1,a+1):
            c,r=divmod(b*b-D,4*a)
            if r or c<a or (c==a and b<0) or gcd(a,b,c)!=1:continue
            j=jinv(D,a,b)
            P=[x-y*j for x,y in zip([C(0)]+P,P+[C(0)])]
    assert all(y.b.integer()==0 for y in P)
    return [x.a.integer() for x in P]
def verify():
    packet=json.loads(Path('../source/level73/serre73_wave2/divisors/packets.json').read_text())
    q=293;m=q*q
    for D in sorted(map(int,packet)):
        P=poly(D)
        roots=set()
        for entry in packet[str(D)]:
            u,v=entry['lift']
            for y in {v,-v%m}:
                a=b=0
                for c in P[::-1]:a,b=(u*a+2*y*b+c)%m,(u*b+y*a)%m
                assert (a,b)==(0,0)
                roots.add((u%q,y%q))
        assert len(roots)==len(P)-1
        print(D,P,'distinct roots mod 293',sorted(roots))
    print('PASS exact CM coefficients and all Hensel lifts')
if __name__=='__main__':verify()
