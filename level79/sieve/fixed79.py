"""Verify the small CM counts, cusp requirement and kernel basis for C12,C14,C16."""
from math import isqrt,gcd
if not __debug__:raise RuntimeError("assertions required")
def h(d):
    return sum(1 for a in range(1,isqrt(d//3)+1) for b in range(-a,a+1)
        if (b*b+d)%(4*a)==0 for c in [(b*b+d)//(4*a)]
        if a<=c and gcd(a,b,c)==1 and (b>=0 or abs(b)<a<c))
u,v=(2,2,-3),(-19,11,-5)
assert [u[i]*v[j]-u[j]*v[i] for i,j in [(1,2),(2,0),(0,1)]]==[23,67,60]
print('primitive kernel basis',u,v)
for n,t0 in [(12,-23),(14,-67),(16,-60)]:
    total=0
    for t in range(0,isqrt(4*n-1)+1):
        for f in range(1,isqrt(4*n-t*t)+1):
            d,r=divmod(4*n-t*t,f*f)
            if r or (-d)%4>1:continue
            a=t-((-d)%2)*f
            assert a%2==0
            if gcd(f,a//2)>1:continue
            inert=pow(-d,39,79)==78
            if t and not inert:continue
            assert d not in (3,4) and 79%d!=0 and d%79
            mult=(2*int(inert) if t else (41 if inert else 39))*h(d)
            print(n,'trace',t,'index',f,'D',-d,'inert',inert,'h',h(d),'degree',mult)
            total+=mult
    at_infinity=sum(1 for a in range(1,n+1) if a*a==n for b in range(a) if gcd(a,b)==1)
    print(n,'CM degree',total,'cusps',39*at_infinity,'sum',total+39*at_infinity)
    assert total+39*at_infinity==2*(24-t0)
print('PASS counts conditional on Hecke and geometric inputs')
