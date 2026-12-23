"""Ring class polynomial certificates by rational interval arithmetic, no CAS.
A complex ball (a,b,r) contains numbers within l1 distance r/S of (a+i b)/S.
Polynomial coefficients are in ascending order throughout.
"""
from math import isqrt, gcd, factorial
from fractions import Fraction
from pathlib import Path
from itertools import product
import json
if not __debug__: raise RuntimeError("enable assertions")
S=10**120
def up(x,d):return (x+d-1)//d
def norm(z):return abs(z[0])+abs(z[1])
def plus(u,v):return tuple(a+b for a,b in zip(u,v))
def scale(u,k):return (u[0]*k,u[1]*k,u[2]*abs(k))
def num(k):return (k*S,0,0)
def prod(u,v):
    a,b,r=u;c,d,t=v
    return ((a*c-b*d)//S,(a*d+b*c)//S,2+up(norm(u)*t+norm(v)*r+r*t,S))
def over(u,k):
    assert k>0
    return (u[0]//k,u[1]//k,2+up(u[2],k))
def reciprocal(u):
    a,b,r=u; d=a*a+b*b
    w=(a*S*S//d,-b*S*S//d,0)
    res=plus(num(1),scale(prod(w,u),-1))
    rho=norm(res)+res[2]; assert rho<S
    return (w[0],w[1],up(norm(w)*rho,S-rho))
def pi():
    N=160
    def atan(k):return sum(Fraction((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(N))
    t=(16*atan(5)-4*atan(239))*S
    assert 20*S<5**(2*N+1)
    return (int(t),0,2)
PI=pi()
def exp(z):
    N=380
    assert norm(z)+z[2]<=48*S and 2*48**(N+1)*S<factorial(N+1)
    v=num(1)
    for k in range(N,0,-1):v=plus(num(1),over(prod(v,z),k))
    return plus(v,(0,0,1))
def jvalue(d,a,b):
    z=over(prod(PI,(isqrt(d*S*S),b*S,1)),a)
    u=exp(scale(z,-1)); assert 200*(norm(u)+u[2])<S
    x=y=num(1);v=num(1)
    N=80
    for k in range(1,N+1):
        v=prod(v,u)
        x=plus(x,scale(v,240*sum(t**3 for t in range(1,k+1) if k%t==0)))
        y=plus(y,scale(v,-504*sum(t**5 for t in range(1,k+1) if k%t==0)))
    assert 1008*(N+1)**6*S<200**(N+1)
    x=plus(x,(0,0,1));y=plus(y,(0,0,1))
    x3=prod(x,prod(x,x));y2=prod(y,y)
    return prod(scale(x3,1728),reciprocal(plus(x3,scale(y2,-1))))
def forms(d):
    return [(a,b,c) for a in range(1,isqrt(d//3)+1) for b in range(1-a,a+1)
            if (b*b+d)%(4*a)==0 and (c:=(b*b+d)//(4*a))>=a and gcd(a,b,c)==1
            and (c!=a or b>=0)]
def polynomial(d):
    f=[num(1)]
    for a,b,c in forms(d):
        w=jvalue(d,a,b)
        f=[plus(x,scale(prod(w,y),-1)) for x,y in zip([num(0)]+f,f+[num(0)])]
    H=[]
    for a,b,r in f:
        k=(a+S//2)//S
        assert 2*r<S and abs(a-k*S)+abs(b)<=r
        H.append(k)
    assert len(H)>1 and H[-1]==1
    return H,f
def mul(z,w,p,t):
    a,b=z;c,d=w
    return ((a*c+t*b*d)%p,(a*d+b*c)%p)
def value(H,z,p,t):
    a,b=0,0
    for c in reversed(H):
        a,b=mul((a,b),z,p,t)
        a=(a+c)%p
    return a,b
def roots(H,p,t):
    assert pow(t,(p-1)//2,p)==p-1
    rem=[h%p for h in H]
    rr=[]
    for a in range(p):
        for b in range((p+1)//2):
            if value(rem,(a,b),p,t)!=(0,0): continue
            g=[-a%p,1] if b==0 else [(a*a-t*b*b)%p,(-2*a)%p,1]
            while value(rem,(a,b),p,t)==(0,0):
                k=len(g)-1
                s=[0]*(len(rem)-k)
                for i in reversed(range(len(s))):
                    s[i]=rem[i+k]
                    for j,x in enumerate(g):rem[i+j]=(rem[i+j]-s[i]*x)%p
                assert all(x==0 for x in rem)
                rr.append((a,b))
                if b:rr.append((a,p-b))
                rem=s
            if rem==[1]:return rr
    raise AssertionError(rem)
def lift(H,z,p,t):
    der=[i*x for i,x in enumerate(H)][1:]
    a,b=value(der,z,p,t)
    inv=pow(a*a-t*b*b,-1,p)
    c,d=value(H,z,p*p,t)
    assert c%p==d%p==0
    h,k=mul((c//p,d//p),(-a*inv,b*inv),p,t)
    w=(z[0]+p*h,z[1]+p*k)
    assert value(H,w,p*p,t)==(0,0)
    return w
def frobenius(z):
    p,t=293,2
    a,b=z
    h=pow((a-1728)**2-t*b*b,-1,p)
    u,v=mul(z,((a-1728)*h,-b*h),p,t)
    def chi(a):return {0:0,1:1,p-1:-1}[pow(a,(p-1)//2,p)]
    def model(x,y):
        e,f=mul((x,y),(x,y),p,t)
        e,f=mul((x,y),(e-3*u,f-3*v),p,t)
        return ((e-2*u)%p,(f-2*v)%p)
    if b==0:
        t1=-sum(chi(model(x,0)[0]) for x in range(p))
        return t1,t1*t1-2*p
    return None,-sum(chi(e*e-t*f*f) for e,f in (model(x,y) for x,y in product(range(p),repeat=2)))
data={}
for d in (7,8,11,20,28,31,43,44,51,52,80,83,163):
    H,f=polynomial(d)
    a=roots(H,73,5); b=roots(H,293,2)
    assert len(b)==len(set(b))
    lifts=[lift(H,z,293,2) for z in b]
    assert all(z not in [(0,0),(1728%293,0)] for z in b)
    traces=[frobenius(z) for z in b]
    print(-d,"H",H,"radii * 10^120",*[x[2] for x in f])
    print("  73",a,"293",b,"293^2",lifts,"(t,t2)",traces)
    data[str(-d)]=dict(H=H,balls=f,forms=forms(d),roots73=a,roots293=b,lifts=lifts,traces=traces)
Path("class.json").write_text(json.dumps(data,indent=2))
r=json.loads(Path("../evidence/source/level73/serre73_wave2/divisors/packets.json").read_text())
for D,X in data.items():
    for z,y,t in zip(X["roots293"],X["lifts"],X["traces"]):
        i=next(v for v in r[D] if v["j"][0]==z[0] and (v["j"][1]-z[1])*(v["j"][1]+z[1])%293==0)
        assert i["lift"][0]==y[0] and (i["lift"][1]-(y[1] if i["j"][1]==z[1] else -y[1]))%293**2==0
        assert (i["trace"],i["trace_square"])==t
print("PASS all 13 discriminants, all roots, lifts and traces (up to conjugation)")
