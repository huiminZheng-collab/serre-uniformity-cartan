"""Check the 79-adic special-arm multiplicities from the action on markings."""
from flint import nmod_poly as Poly
from math import factorial
from collections import Counter
if not __debug__: raise RuntimeError('enable assertions')
p=79
J=Poly([0,1],p)
a=3*J
b=2*J
den=1728-J
# In (x^3 + (3j/(1728-j))x + 2j/(1728-j))^39 select x^78.
# If the three multiplicities are i,j,k then i+j+k=39, 3i+j=78.
C=Poly([],p)
for i in range(40):
    r=78-3*i
    s=39-i-r
    if min(r,s)<0:continue
    C+=(factorial(39)//factorial(i)//factorial(r)//factorial(s)%p)*(a**r)*(b**s)*(den**i)
ss=(J-15)*(J-17)*(J-21)*(J-64)*(J-69)*(J*J+14*J+62)
assert pow((14*14-4*62)%p,39,p)==p-1
assert C == J**13*(J-69)**19*ss*int(C[C.degree()])
print('Hasse cleared numerator',C.factor())
# Cartans are matrices A with A^2=3I and trace zero modulo sign.
def canonical(a,b,c):
    return min((a%p,b%p,c%p),(-a%p,-b%p,-c%p))
S={canonical(x,y,(3-x*x)*pow(y,-1,p)) for x in range(p) for y in range(1,p)}
assert len(S)==3081
def order(t):
    # class of t + sqrt(3) in F_{79^2}^* / F_79^*
    a,b=1,0
    for i in range(1,81):
        a,b=(t*a+3*b)%p,(a+t*b)%p
        if b==0:return i
t=next(t for t in range(1,p) if order(t)==80)
d=pow(t*t-3,-1,p)
def act(A):
    a,b,c=A
    u,v,w,x=t*a+3*c,t*b-3*a,a+t*c,b-t*a
    return canonical((u*t-v)*d,(v*t-3*u)*d,(w*t-x)*d)
assert {act(A) for A in S}==S
o=Counter()
while S:
    m=S.pop()
    b=act(m)
    n=1
    while b!=m:
        S.remove(b)
        n+=1
        b=act(b)
    o[n]+=1
assert o=={80:38,40:1,1:1}
print('inertia generator t',t,'prequotient orbits',sorted(o.items()))
post=Counter()
for n,c in o.items():
    h=2 if 40%n==0 else 1
    size=n*h//2
    post[size,2//h]+=c
print('coarse (size,horizontal multiplicity), number',sorted(post.items()))
Y=[sum(e*c for (n,e),c in post.items() if n==u) for u in (40,1)]
assert Y==[77,1] and Y[0]*40+Y[1]==3081
for A,x,y in [([[-1,1],[1,-40]],[79,2],Y),([[-1,1,1],[1,-2,0],[1,0,-80]],[79,40,1],[38,1,1])]:
    assert [sum(i*j for i,j in zip(row,x)) for row in A]==[-m for m in y]
    print('horizontal intersections',y,'vertical orders',x)
print('PASS special and ordinary-shaped supersingular arms')

