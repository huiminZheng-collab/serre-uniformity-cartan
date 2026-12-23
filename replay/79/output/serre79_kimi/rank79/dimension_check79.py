"""Independent exact genus checks and PSL(2,79) coset counts."""
from collections import Counter
p=79
N=p*p

def class_number_disc_minus_4p2(p):
    D=-4*p*p
    total=0
    a=1
    while 3*a*a<=-D:
        for b in range(-a,a+1):
            num=b*b-D
            if num%(4*a):continue
            c=num//(4*a)
            if c<a:continue
            if (abs(b)==a or a==c) and b<0:continue
            from math import gcd
            if gcd(gcd(a,abs(b)),c)==1:total+=1
        a+=1
    return total

def genus_x0_prime_power(p,power):
    n=p**power
    index=n+p if power==2 else p+1
    nu2=0 if p%4==3 else 2
    nu3=0 if p%3==2 else 2
    cusps=p+1 if power==2 else 2
    from fractions import Fraction
    g=1+Fraction(index,12)-Fraction(nu2,4)-Fraction(nu3,3)-Fraction(cusps,2)
    assert g.denominator==1
    return dict(index=index,nu2=nu2,nu3=nu3,cusps=cusps,genus=int(g))

full=genus_x0_prime_power(p,2)
old=genus_x0_prime_power(p,1)
fixed=class_number_disc_minus_4p2(p)
plus=(2*full['genus']+2-fixed)//4
print('X0(79^2):',full)
print('X0(79):',old)
print('reduced primitive forms of discriminant -4*79^2:',fixed)
print('positive quotient genus:',plus,'positive new dimension:',plus-old['genus'])
assert (full,old['genus'],fixed,plus,plus-old['genus'])==(
    dict(index=6320,nu2=0,nu3=2,cusps=80,genus=487),6,40,234,228)

eps=next(a for a in range(2,p) if pow(a,(p-1)//2,p)==p-1)
def norm(M):return min(M,tuple((-x)%p for x in M))
def mul(A,B):
    a,b,c,d=A;e,f,g,h=B
    return ((a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p)
def inv(A):
    a,b,c,d=A
    return (d%p,(-b)%p,(-c)%p,a%p)
G=set()
for a in range(p):
    ai=pow(a,-1,p) if a else None
    for b in range(p):
        for c in range(p):
            if a:G.add(norm((a,b,c,(1+b*c)*ai%p)))
            elif b*c%p==p-1:
                for dd in range(p):G.add(norm((a,b,c,dd)))
H=set()
for a in range(p):
    for b in range(p):
        n=(a*a-eps*b*b)%p
        if n==1:H.add(norm((a,eps*b%p,b,a)))
        if n==p-1:H.add(norm((a,eps*b%p,(-b)%p,(-a)%p)))
assert len(G)==p*(p*p-1)//2 and len(H)==p+1
identity=(1,0,0,1)
involutions=[];order3=[]
for h in H:
    if h==identity:continue
    h2=mul(h,h)
    if norm(h2)==identity:involutions.append(h)
    elif norm(mul(h2,h))==identity:order3.append(h)
h=involutions[0]
centralizer=sum(norm(mul(g,h))==norm(mul(h,g)) for g in G)
fixed_coset_count=0
for g in G:
    if norm(mul(mul(inv(g),h),g)) in H:fixed_coset_count+=1
assert fixed_coset_count%len(H)==0
nu2=fixed_coset_count//len(H)
nu3=0
cusps=(p-1)//2
index=len(G)//len(H)
from fractions import Fraction
g=1+Fraction(index,12)-Fraction(nu2,4)-Fraction(nu3,3)-Fraction(cusps,2)
print('PSL2 nonsquare:',eps,'group order:',len(G),'normalizer order:',len(H),'index:',index)
print('normalizer involutions:',len(involutions),'order-3 elements:',len(order3))
print('one involution centralizer order:',centralizer,'fixed cosets:',nu2)
print('nonsplit-normalizer genus:',g)
assert (index,len(involutions),centralizer,nu2,nu3,cusps,g)==(3081,41,80,41,0,39,228)
print('PASS')
