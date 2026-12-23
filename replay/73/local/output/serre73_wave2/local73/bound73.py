"""No large tables. 73-adic endpoint and candidate counts, using only integers."""
from pathlib import Path
from itertools import combinations
from math import gcd,isqrt
from collections import Counter
import json
p,q=73,293
lis=json.loads((Path(__file__).resolve().parents[2]/'serre73_wave1/rank/span73.json').read_text())['selected']
assert len(lis)==len(set(lis))==193
assert all(0<m<=223 and m%p and isqrt(m)**2!=m for m in lis)
pairs=list(combinations([-43,-31,-83],2))
def root(D,k):
    a=next(i for i in range(1,p) if (i*i-D)%p==0)
    for j in range(1,k):
        a+=p**j*(-((a*a-D)//p**j)*pow(2*a,-1,p)%p)
    assert (a*a-D)%p**k==0
    return a
def progression(n,D,k=3):
    top=isqrt(D*n*n)
    h=p**k
    r=(root(D,k)*n)%h
    assert r!=0
    for x in (r,h-r):
        yield from range(x+(x%2!=n%2)*h,top+1,2*h)
def valuation(M):
    b=0
    while M%p==0:
        b+=1;M//=p
    return b
if __name__=='__main__':
    assert pow(p,q-1,q*q)%q==1
    print('f_q(73),f_q(73)/72 mod 293',pow(p,q-1,q*q)//q,(pow(p,q-1,q*q)//q)*pow(72,-1,q)%q)
    print('indices',len(lis),max(lis),'max n',max(lis)*q*q)
    for D1,D2 in pairs:
        D=D1*D2
        assert all(pow(e,p//2,p)==p-1 for e in (D1,D2))
        assert D1%4==D2%4==1 and gcd(D1,D2)==1 and gcd(p,D)==1
        print(D1,D2,'sqrt mod p^3',root(D,3))
        for i in range(3):
            ns=[m*q**i for m in lis]
            def count(k):
                h=p**k
                a=root(D,k)
                t=0
                for n in ns:
                    top=isqrt(n*n*D)
                    r=(n*a)%h
                    assert r!=0
                    for x in (r,h-r):
                        t+=max(0,1+(top-x-(x%2!=n%2)*h)//(2*h))
                return t
            hist=[count(k) for k in range(3,11)]
            assert hist[-1]==0 and max(ns)**2*D<4*p**10
            print(i,'positive x with v>=3..10',hist,'v=3,5,7,9',[b-c for b,c in zip(hist[::2],hist[1::2])])

