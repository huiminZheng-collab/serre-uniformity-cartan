"""Finite orbit genus check and exceptional-characteristic map identity."""
from axes import mm,minus,identity,p
from collections import Counter
def norm(v):return min(v,minus(v))
Js={norm((a,b,(5-a*a)*pow(b,-1,p)%p,-a%p)) for a in range(p) for b in range(1,p)}
assert len(Js)==p*(p-1)//2==2628
def cycles(M):
    a,b,c,d=M
    h=(d,-b%p,-c%p,a)
    assert mm(M,h)==identity
    seen=set();lengths=Counter()
    for J in Js:
        if J in seen:continue
        U=J
        n=0
        while U not in seen:
            seen.add(U);n+=1
            U=norm(mm(mm(M,U),h))
        assert J==U
        lengths[n]+=1
    assert seen==Js
    return lengths
S=(0,72,1,0);T=(1,1,0,1);U=mm(S,T)
e2,e3,cusps=[cycles(X) for X in [S,U,T]]
print('orders 2,3, cusp cycles',e2,e3,cusps)
defect=sum(sum((m-1)*b for m,b in Z.items()) for Z in [e2,e3,cusps])
assert defect-2*len(Js)==2*193-2 and cusps==Counter({73:36})
print('genus',1+defect//2-len(Js))
def product(*a):
    P=[1]
    for Q in a:
        V=[0]*(len(P)+len(Q)-1)
        for i,u in enumerate(P):
            for j,v in enumerate(Q):V[i+j]=(V[i+j]+u*v)%5
        P=V
    return P
# Char 5, f=(X^2+X+3)/(X+1), f'=(X^2+2X-2)/(X+1)^2
P=[3,1,1];Q=[1,1];R=[-2,2,1]
lhs=product([1,0,0,1],R,R)
rhs=product(P,P,P,Q);v=product(Q,Q,Q,Q)
for i,x in enumerate(v):rhs[i]=(rhs[i]+2*x)%5
assert lhs==rhs
print('char 5 n=2 cleared equation',lhs)
