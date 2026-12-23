"""Certified intervals for the five class-number-one j values. Integer arithmetic."""
from math import isqrt
from fractions import Fraction
if not __debug__:raise RuntimeError("assertions required")
scale=10**90
def ceil(a,b):return -((-a)//b)
class I:
    def __init__(self,x,y=None):
        self.l=x*scale if y is None else x
        self.h=self.l if y is None else y
        assert self.l<=self.h
    def __add__(x,y):return I(x.l+y.l,x.h+y.h)
    def __neg__(x):return I(-x.h,-x.l)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        c=[u*v for u in (x.l,x.h) for v in (y.l,y.h)]
        return I(min(c)//scale,ceil(max(c),scale))
    def __pow__(x,m):
        assert m>=0
        r=I(1)
        for _ in range(m):r=r*x
        return r
    def divide(x,n):
        assert n>0
        return I(x.l//n,ceil(x.h,n))
    def inv(x):
        assert x.l>0
        return I(scale**2//x.h,ceil(scale**2,x.l))
def atan(r):
    v=sum(Fraction((-1)**k,(2*k+1)*r**(2*k+1)) for k in range(100))
    e=v+Fraction(1,201*r**201)
    return I(int(v*scale),int(e*scale)+1)
pi=I(16)*atan(5)-I(4)*atan(239)
def ex(x):
    assert 0<x.l<=x.h<41*scale
    t=v=I(1)
    for i in range(1,301):
        t=(t*x).divide(i)
        v=v+t
    return v+I(0,2*t.h)
def reduced(d):
    for a in range(1,isqrt(d//3)+1):
        for b in range(-a,a+1):
            c,r=divmod(b*b+d,4*a)
            if r or a>c or (b<0 and (a==c or a==-b)):continue
            from math import gcd
            if gcd(a,b,c)==1:yield a,b,c
def cm(d):
    forms=list(reduced(d))
    assert len(forms)==1 and forms[0][0]==1
    assert pow(-d,36,73)==72
    y=isqrt(scale**2*d)
    ep=ex(pi*I(y,y+1));t=ep.inv()
    assert 0<t.l<=t.h<scale//1000
    if d%2:t=-t;ep=-ep
    E=D=I(1)
    for i in range(1,25):
        E=E+I(240*sum(h**3 for h in range(1,i+1) if i%h==0))*(t**i)
        D=D*(I(1)-t**i)**24
    w=scale//1000**25
    a=480*25**4*w;b=96*w
    E=E+I(-a,a)
    D=D*(I(1)+I(-b,b))
    j=ep*(E**3)*D.inv()
    z=ceil(j.l,scale)
    assert z==j.h//scale
    print(-d,'primitive reduced',forms,'j',z,'error numerators',j.l-z*scale,j.h-z*scale,'/ 10^90')
    return z
if __name__=='__main__':
    for d in [7,11,28,43,163]:cm(d)
