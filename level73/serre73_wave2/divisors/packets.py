"""CM support and degree/loop audit for X_ns+(73) at q=293."""
from pathlib import Path
from math import gcd,isqrt,prod
from functools import cache
from collections import Counter
import json
from flint import acb,arb,nmod_poly,ctx
if not __debug__:raise RuntimeError('enable checks')
root=Path(__file__).resolve().parents[2]/'serre73_wave1'
p,q=73,293
J={-7:-3375,-11:-32768,-28:16581375,-43:-884736000,-163:-262537412640768000}
def chi(D,k):
    a=pow(D,k//2,k);return a if a<2 else -1
def forms(D):
    for a in range(1,isqrt(abs(D)//3)+1):
        for b in range(1-a,a+1):
            c,e=divmod(b*b-D,4*a)
            if e==0 and gcd(a,b,c)==1 and (c>a or c==a and b>=0):yield a,b,c
def coeffs(D,bits):
    ctx.prec=bits;v=[acb(1)]
    for a,b,_ in forms(D):
        j=(acb(-b,arb(-D).sqrt())/(2*a)).modular_j()
        v=[x-j*y for x,y in zip([acb(0)]+v,v+[acb(0)])]
    assert len(v)>1
    return [int(z.unique_fmpz())for z in v]
@cache
def H(D):
    v=coeffs(D,512);assert v==coeffs(D,320)
    if D in J:assert v==[-J[D],1]
    return v
@cache
def fac(D):
    f=nmod_poly(H(D),q)
    return sorted([(tuple(int(t) for t in a.coeffs()),b) for a,b in f.factor()[1]])
def candidates(n):
    for t in range(1+isqrt(4*n-1)):
        for f in range(1,1+isqrt(4*n-t*t)):
            D,rem=divmod(t*t-4*n,f*f)
            if rem!=0 or D%4>1:continue
            a,rem=divmod(t-(D%2)*f,2)
            assert rem==0
            if gcd(a,f)==1:yield t,f,D
def decomp(n):
    raw=Counter();inner=Counter();outer={};d=0
    for t,f,D in candidates(n):
        assert chi(D,p)
        h=len(H(D))-1
        e=3 if D==-3 else 2 if D==-4 else 1
        raw[D]+=2 if t else 1
        if chi(D,p)<0:
            assert e==1
            inner[D]+=2 if t else 1
            d+=h*(2 if t else 1)
        if t==0:
            assert D not in outer and D!=-4
            count,m=divmod(p-chi(D,p),2*e);assert m==0
            outer[D]=count;d+=h*count
    for D in raw:
        e=3 if D==-3 else 2 if D==-4 else 1
        assert raw[D]%e==0
        raw[D]//=e
    # degree psi(n) for all n
    deg=n
    for r in range(2,n+1):
        if n%r==0 and all(r%z for z in range(2,1+isqrt(r))):deg=deg//r*(r+1)
    assert d%2==0
    loop={D:[E for E in raw if int(nmod_poly(H(E),q)(j%q))==0] for D,j in J.items()}
    return deg,deg-d//2,dict(inner),outer,dict(raw),loop
def info(n):
    deg,t,iy,o,raw,loop=decomp(n)
    s=set(iy)|set(o)
    trouble=[D for D in s if any(len(a)>3 or b>1 or len(a)==2 and a[0] in (0,(-1728)%q) for a,b in fac(D)) or D in o and chi(D,q)>0]
    return 'n',n,'trace',t,'Y',iy,'O',o,'usable',[D for D in J if not loop[D]],'trouble',trouble
if __name__=='__main__':
 for n in list(range(2,35)):
    if isqrt(n)**2!=n:print(*info(n))
 for D in (-3,-7,-8,-11,-12,-15,-20,-24,-28,-31,-32,-39,-40,-43,-44,-47,-48,-51,-52,-76,-19,-60,-75):
    print('D',D,chi(D,p),chi(D,q),fac(D))

