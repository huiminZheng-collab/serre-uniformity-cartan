"""Certified derivative bounds without Arb. All endpoints are outward-rounded integers."""
from math import isqrt,factorial
from fractions import Fraction
import json
from pathlib import Path
from functools import cache
bits=560;S=1<<bits
data=json.loads(Path('../source/level73/serre73_wave1/rank/integral73.json').read_text())
P=data['P']; G=[i*a for i,a in enumerate(P)][1:]
def sign(t):
    # Horner at scale S^3, accumulated flooring error less than 5^193.
    v=0
    for a in P[::-1]:v=((v*t)>>bits)+(a<<(bits*3))
    if abs(v)<=5**193:
        assert t%S==0 and sum(a*(t//S)**i for i,a in enumerate(P))==0
        return 0
    return 1 if v>0 else -1
def isolate():
    for h in (256,1024,4096,16384):
        pts=[j*S//h for j in range(-5*h,5*h+1)]
        sg=[sign(x) for x in pts]
        L=[(x,x) for x,s in zip(pts,sg) if not s]
        L+=[(x,y) for x,y,l,r in zip(pts,pts[1:],sg,sg[1:]) if l*r==-1]
        if len(L)==193:break
    print('grid',h,len(L),flush=True)
    assert len(L)==193
    for l,r in sorted(L):
        s=sign(l)
        while r-l>1:
            k=(l+r)//2
            u=sign(k)
            if not u:l=r=k;break
            if u==s:l=k
            else:r=k
        assert (l==r and sign(l)==0) or sign(l)*sign(r)==-1
        yield l,r
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[1],x[1]-y[0]
def times(x,y):
    a,b=x;c,d=y
    z=(a*c,a*d,b*c,b*d)
    return min(z)>>bits,-((-max(z))>>bits)
def inv(x):
    a,b=x;assert a*b>0
    return S*S//b,-((-S*S)//a)
def fixed(x,y=1):return x*S//y,-((-x*S)//y)
def ev(L,x):
    y=(0,0)
    for c in L[::-1]:y=plus(times(y,x),fixed(c))
    return y
def atan(v):
    z=sum(Fraction((-1)**i,(2*i+1)*v**(2*i+1)) for i in range(140))
    assert v**281>S
    r=fixed(z.numerator,z.denominator)
    return r[0],r[1]+1
def log12(x):
    z=times(minus(x,fixed(1)),inv(plus(x,fixed(1))))
    assert z[0]>=0 and z[1]*2<=S
    u=z;v=(0,0)
    for k in range(100):
        v=plus(v,times(u,fixed(2,2*k+1)))
        u=times(times(u,z),z)
    return v[0],v[1]+4*u[1]
ln2=log12(fixed(2))
def log(x):
    k=x[0].bit_length()-1-bits
    v=(x[0]>>k,-((-x[1])>>k)) if k>=0 else (x[0]<<(-k),x[1]<<(-k))
    return plus(log12(v),times(ln2,fixed(k)))
def weights():
    pi=minus(times(fixed(16),atan(5)),times(fixed(4),atan(239)))
    c=times(pi,fixed(2,73))
    K=1000000
    H=sum(S//i for i in range(1,K+1))
    gamma=minus((H-S//K-1,H+K),log(fixed(K)))
    for i in range(1,73):
        x=times(c,fixed(i));u=fixed(1);v=minus((0,0),plus(gamma,log(x)))
        for j in range(1,90):
            u=times(times(x,u),fixed(-1,j));v=minus(v,times(u,fixed(1,j)))
        w=max(abs(t) for t in u)
        assert w*10**40<S
        yield times(fixed(2,i),(v[0]-w,v[1]+w))
    # elementary bound for the tail: c>0.086, exp(2pi)>530
    assert c[0]*1000>86*S and sum(Fraction(628,100)**i/factorial(i) for i in range(24))>530
    assert Fraction(4*1086,530*86)*Fraction(100,628)<Fraction(16,1000)
def main():
    W=list(weights())
    out=['# left right (units 2^-560), lower bound after tail (units 10^-9)']
    for x in isolate():
        a=[None,fixed(1)]
        d=inv(ev(G,x))
        for n in range(2,73):
            if str(n) in data['T']:y=times(ev(data['T'][str(n)],x),d)
            else:
                l=next(l for l in range(2,n) if n%l==0)
                y=times(a[l],a[n//l])
                if n%(l*l)==0:y=minus(y,times(fixed(l),a[n//l//l]))
            assert max(abs(u) for u in y)<=2*n*S+S//1000
            a.append(y)
        assert a[5][0]<=x[1] and a[5][1]>=x[0]
        v=fixed(-16,1000)
        for f,w in zip(a[1:],W):v=plus(v,times(f,w))
        bound=v[0]*10**9//S
        assert bound>320000000,bound
        out.append(f'{x[0]} {x[1]} {bound}')
    assert len(out)==194
    Path('intervals.log').write_text('\n'.join(out)+'\n')
    print('all simple real roots',len(out)-1,'minimum bound (10^-9)',min(int(t.split()[-1]) for t in out[1:]))
if __name__=='__main__':main()
