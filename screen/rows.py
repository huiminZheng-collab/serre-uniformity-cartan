"""Change only h0 in the 96- and 6-fold rows of Wang v1. Based on wild/audit.py. Run without -O."""
from fractions import Fraction as F
from math import gcd,lcm,comb,isqrt
from functools import cache
from itertools import combinations,product
from bisect import bisect_left,bisect_right
from collections import defaultdict, Counter
from flint import arb, ctx, fmpz_poly, nmod_poly
ctx.prec=192
def R(x):return arb(x.numerator)/x.denominator if isinstance(x,F) else arb(x)
def mu(a,b):return 1/a-1/b
def mass(I):return mu(I[0],I[1])
L2=R(2).log();L3=R(3).log()
@cache
def P(N,s,i):
    # p_j = C(i+s/N,i-j) C(i-s/N,j), up to scalar
    a=[comb(i,k) for k in range(i+1)]
    for k in range(i+1):
        for t in range(1,i-k+1):a[k]*=s+N*(i+1-t)
        for t in range(1,k+1):a[k]*=N*(i+1-t)-s
    div=gcd(*a);a=[u//div for u in a]
    if i:
        last=P(N,s,i-1)
        pol=fmpz_poly(a)*fmpz_poly(last[::-1])-fmpz_poly(a[::-1])*fmpz_poly(last)
        assert pol[0] and pol==int(pol[0])*fmpz_poly([1,-1])**(2*i-1)
    return a
def parts(b,inds):
    six=len(inds)==1
    for s,M in zip([1,5,7,11],inds):
        for i in range(M+1):
            half=F(1,3) if six else 1-F(s,12)
            ends=[2*i+1-half,2*i+1+half]
            if s==1 and i==0:
                if six:
                    c=1-F(2,3)*(1+b);ends.extend([1-c,1+c])
                else:ends.extend([F(2,3)-b,F(2,3)+b,F(4,3)-b,F(4,3)+b])
            ends.sort()
            for j,(l,h) in enumerate(zip(ends,ends[1:])):yield (l,h,s,i,1+j%2)
def integrate_min(l,h,br):
    points=sorted({l,h}|{F(u-v,m-n) for (m,v),(n,u) in combinations(br,2) if m!=n and l<F(u-v,m-n)<h})
    res=arb(0)
    for a,b in zip(points,points[1:]):
        m,c=min(br,key=lambda p:p[0]*(a+b)/2+p[1])
        res+=R(m)*R(b/a).log()+R(c*mu(a,b))
    return res
def kalpha(bands,six,j):
    k=-L2/2+L3/4 if six else -2*L2
    for l,h,s,i,n in bands:
        if n==1:k+=integrate_min(l,h,[(F(1,2),0),(-F(1,2),2*i+1)])
        else:k+=integrate_min(l,h,[(1,0),(-1,2),(0,F(299,300) if six else 1-F(1,j))])
    return k
def horner(coeff,x):
    y=R(0)
    for c in reversed(coeff):y=y*x+c
    return y
def cost96(bands,A,K,J,h0):
    small=(-R(h0)).exp();rat=small/(64*(1-small))
    hc=((729**2+972**2+270**2+1)*small**2+(64+36*small)**2).log()/2
    assert 2000*small<64*(1-small)
    x=y=R(1)
    for _ in range(4):
        x=rat*(1+9*x)**3*(1+x)
        y=(rat*(9+y)**3*(1+y)).root(3)
    def C(x):
        total=arb(0)
        for l,h,s,i,n in bands:
            p=P(24,s,i)
            total+=(x.root(12)**s*horner(p,x)**2+horner(p[::-1],x)**2).log()*R(n*mu(l,h))/2
        return total
    cb=(C(x)+3*C(y))/4
    return R(A)*hc-24*K*(1-small).log()+96*cb
for b,inds in [('.36',[10]),('.095',[85,29,15,1])]:
    b=F(b);six=len(inds)==1;bands=list(parts(b,inds));N=3 if six else 24
    B=sum(mass(t) for t in bands if t[4]==2)
    A=sum(mass(t)*t[4]*(N*t[3]+t[2]) for t in bands)
    M0=sum(mass(t)*t[4] for t in bands if t[2:4]==(1,0))
    K=kalpha(bands,six,3)
    D=K*(3 if six else 24)-R(A)
    assert D>0
    u=R((3 if six else 48)*B)/D
    print('degree',6 if six else 96,'b',b,'B',B,'D',D,'u',u)
    def fun(t):
        if six:
            return 6*(R(A-M0)*L2/3).max(K*R(t)/2+R(A-M0)*(1+(-R(t)/2).exp()).log()/3)/D
        return cost96(bands,A,K,None,t)/D
    if six:
        assert u<R('7.328') and 4*R('7.328')/(R(B)*(1-R(4)/73**2))<165
    else:assert u<R('7.705')
    other=R("653.143" if six else "278.120")-fun(20)
    for h,cap in ([('10','376.91'),('12.36','442.02')] if six else [('12.36','310.16')]):
        a=other+fun(h)
        assert a<R(cap)
        print('h0',h,'adjusted upper bound',a,'cap',cap)
print('PASS')
