"""Minimal examples sorted by n, pair position, x for three mixed families."""
from math import isqrt,gcd
from itertools import count
assert __debug__
p=73;q=293
pairs=[(43,31),(43,83),(31,83)]
ms=[i for i in range(2,230) if i%p and isqrt(i)**2!=i]
def factor(n):
    r=2
    while r*r<=n:
        if n%r==0:
            e=0
            while n%r==0:n//=r;e+=1
            yield r,e
        r=3 if r==2 else r+2
    if n>1:yield n,1
def chi(a,r):
    z=pow(r,a//2,a)
    return z if z in (0,1) else -1
def test(n,a,b,x):
    m=(n*n*a*b-x*x)//4
    exponents=dict(factor(m))
    ideals=[];ob=[];weight=1
    for r,v in exponents.items():
        z=chi(a,r)+chi(b,r)
        if z==0:
            assert v%2==0
            e=[v//2]
        elif abs(z)==1:e=[v]
        else:
            d=gcd(n,(x-n)//2)
            c=0
            while d%r==0:d//=r;c+=1
            e=[c,v-c]
        ideals.append((r,z,e))
        for u in e:
            if z>=0:weight*=u+1
            elif u%2:ob.append((r,u))
    return m,exponents,ideals,ob,weight
def walk():
    for n in sorted(m*q**j for m in ms for j in range(3)):
        for a,b in pairs:
            D=a*b; bound=isqrt(D*n*n)
            s=next(s for s in count(1) if s*s%(p*p)==D%(p*p))
            starts=sorted((n*t% (2*p*p)) for t in (s+(1-s%2)*p*p,-s-(1-s%2)*p*p))
            for k in range(0,bound+1,2*p*p):
                for start in starts:
                    x=start+k
                    if x<=bound:yield n,a,b,x
need={'two-odd-branches','b-smaller-than-rational','ramified','v2','b3','b5','split-positive-weight','nonsquarefree-2-part'}
for n,a,b,x in walk():
    if need=={'b5'} and (a*b*n*n-x*x)%(4*p**5):continue
    m,v,I,O,R=test(n,a,b,x)
    assert m%(p*p)==0 and (x-n)%2==0
    def note(s):
        if s in need:
            print(s,'n a b x M',n,a,b,x,m,'ideals(r,chi_sum,e)',I,'odd',O,'R' if len(O)==1 else 'excluded',R if len(O)==1 else '');need.remove(s)
    if len(set(r for r,e in O))<len(O):note('two-odd-branches')
    if len(O)==1:
        r,e=O[0]
        if e<v[r]:note('b-smaller-than-rational')
        if r in (a,b):note('ramified')
        if r==2:note('v2')
        if r==p:note('b'+str(e))
        if any(z==2 and min(es)>0 for _,z,es in I):note('split-positive-weight')
        if n%4==0:note('nonsquarefree-2-part')
    if not need:break
assert not need
for a,b in pairs:
    for m in ms:
        vals=[]
        for x in range(1 if m%2 else 2,isqrt(a*b*m*m)+1,2):
            if (a*b*m*m-x*x)%(4*p):continue
            M,v,I,O,R=test(m,a,b,x)
            if len(O)==1 and O[0][0]==p:vals.append((m,x,M,O[0][1],R))
        if vals:print('first p-contacts',a,b,'(m,x,M,b,R)',vals);break
