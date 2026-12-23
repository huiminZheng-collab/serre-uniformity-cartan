"""Exact local horizontal lengths only. No good-prime part or vertical term."""
from bound73 import *
from flint import fmpz
from functools import lru_cache
from time import monotonic
@lru_cache(None)
def symbol(d,r):
    # All d are negative prime discriminants, so Kronecker(d,r) = (r / |d|).
    assert d in (-43,-31,-83)
    x=pow(r%(-d),(-d-1)//2,-d)
    return -1 if x>1 else x
def localfactor(d1,d2,r,v,c):
    a,b=symbol(d1,r),symbol(d2,r)
    if a*b==0:
        return v+1 if a+b==1 else int(v%2==0)
    if a!=b:
        assert v%2==0
        return v//2+1
    t=0
    while c%r==0:
        c//=r;t+=1
    assert 2*t<=v
    return (t+1)*(v-t+1) if a==1 else int(t%2==0 and v%2==0)
def weight(d1,d2,n,x):
    u=d1*d2*n*n-x*x
    assert u>0 and u%(4*p**3)==0
    M=u//4
    b=valuation(M)
    assert 3<=b<=6
    if b%2==0:return 0,0
    c=gcd(n,(x-n)//2)
    t=M//p**b
    val=1
    for r in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61):
        if t%r:continue
        v=0
        while t%r==0:t//=r;v+=1
        val*=localfactor(d1,d2,r,v,c)
        if not val:return 0,0
    if t>1:
        chk=1
        for r,v in fmpz(t).factor():
            assert r.is_prime() and 0<v
            chk*=int(r)**v
            val*=localfactor(d1,d2,int(r),v,c)
        assert chk==t
    return val*(b-1)//2,b
def go(count=193):
    start=monotonic()
    out=[]
    for d1,d2 in pairs:
        stat=Counter()
        for m in lis[-count:]:
            a=[]
            for j in range(3):
                n=m*q**j
                z=0
                for x in progression(n,d1*d2):
                    v,b=weight(d1,d2,n,x)
                    z+=v
                    if v:stat[j,b]+=1
                a.append(z)
            out.append([d1,d2,m,*a,138*(a[0]-2*a[1]+a[2])%293])
        print('pair,valid x by q power and b,seconds',d1,d2,dict(stat),round(monotonic()-start,3),flush=True)
    return out
if __name__=='__main__':
    import sys
    count=int(sys.argv[1])
    data=go(count)
    if count==len(lis):
        print('p=73 H, q=293, no vertical or good terms. Columns d1,d2,m,H(m),H(mq),H(mq^2),138*(H0-2H1+H2) mod 293')
        for row in data:print(*row)

