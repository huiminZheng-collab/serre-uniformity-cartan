"""Hecke-algebra replay. No beta, fix cofactors, one_test, or choices of 193 spanning indices read."""
from core import *
from math import isqrt
from functools import cache
from itertools import combinations
rank=wave.parent/'serre73_wave1'/'rank'
height=wave/'height'
ints=get(rank/'integral73.json')
P=po([i%q for i in ints['P']])
assert P.degree()==g
def inv(t):
    a,b,c=P.xgcd(t)
    assert a==1 and (t*c)%P==1
    return c
def coords(t):return [int(t[i]) for i in range(g)]
Tp={int(k):po(v) for k,v in get(rank/'span73.json')['T'].items()}
for d,v in ints['T'].items():assert Tp[int(d)]==po([z%q for z in v])*inv(P.derivative())%P
T=mat(read('T5.json'));assert T.charpoly()==P
sums={int(k):v for k,v in get(wave/'logs'/'sums.json').items()}
rows=[]
r=mat([sums[-83]])
for _ in range(g):rows.append(vec(r));r=r*T
L=mat(rows).inv()
def u(w):return po(vec(mat([w])*L))
V={d:u(v) for d,v in sums.items()}
assert V[-83]==1
for d in (7,11,28,163):V[-d]=u(get(wave/'logs'/f'ss{d}.json')['log'])
# Brandt adjacency operators, solve the vertical equations as a 5x5 cofactor.
def parse(prefix):
    return {n:np.array(v,dtype=np.int64) for n,v in (json.loads(t.split('=')[1]) for t in (height/'brandt.out').read_text().splitlines() if t.startswith(prefix+'='))}
B=parse('BRANDT');CM=parse('CM');I=np.eye(6,dtype=np.int64)
@cache
def S(m):
    if m==1:return I
    if m in B:return B[m]
    l=next(i for i in range(2,m) if m%i==0)
    n=m//l
    return (B[l]@S(n)-(l*S(n//l) if n%l==0 else 0))%q
def column(v):return mat([[int(t)%q] for t in v])
J=mat((72*I-12).tolist())
def lift(x):
    z=mat((72*I-12)[1:,1:].tolist()).solve(column(x[1:]))
    w=column([0]+vec(z));assert J*w==column(x)
    return w
U={k:((q+1)*I-S(q))@v for k,v in CM.items()}
ns=[m for m in range(229,1,-1) if m%73 and isqrt(m)**2!=m]
fermat=(pow(73,q-1,q*q)-1)//q
solutions=[]
for a,b in [(-31,-83),(-43,-83),(-43,-31)]:
    hor={}
    for line in (height/f'h{-a}_{-b}.out').read_text().splitlines():
        i,x,y,z,_=map(int,line.split());hor[i]=x-2*y+z
    assert sorted(hor)==ns[::-1] and len(ns)==211
    M=mat([coords(V[a]*V[b]*Tp[n]%P) for n in ns])
    h=column([hor[n]+fermat*int((column(S(n)@U[a]).transpose()*lift(U[b]))[0,0]) for n in ns])
    # The augmented row reduction tests consistency of all 211 equations.
    R,r=(mat([x+y for x,y in zip(table(M),table(h))])).rref()
    assert r==g and M.rank()==g
    f=column([R[i,g] for i in range(g)])
    assert M*f==h
    solutions.append(vec(f))
    print('pair',a,b,'rank',r,'functional',vec(f)[:6])
assert solutions[0]==solutions[1]==solutions[2]
def fun(t):return dot(coords(t%P),solutions[0])
logs=data('../packet25/log8.json')['v']
W=data('../packet25/log20.json')['v']
X=data('../packet13/sums13.json')
D={2:2*V[-7]+u(logs['O']),5:2*V[-11]+u(W['O'])+u(W['Y']),
   13:2*V[-43]+2*u(X['Y-51'])+u(X['Y-52'])+u(X['O-52'])}
D[20]=(D[5]*(Tp[2]-1)+2*V[-11]+2*V[-31])%P
op={2:Tp[2],5:Tp[5],13:Tp[13],20:(Tp[2]**2-3)*Tp[5]%P}
assert op[20]==Tp[20]-Tp[5]
A=inv(1-Tp[293])
raw=data('../third_audit/joined73.json')
answer={}
for d,y in read('tangents.json').items():
    inds=y['indices'];t=u(y['tangent'])
    tr=[int((op[i]*P.derivative()%P)[g-1]) for i in inds]
    H=[fun(t*(D[i]-2*V[int(d)]*op[i])*A) for i in inds]
    Q=[fun(t*t*op[i]) for i in inds]
    v=raw[d]['nu'];R=[(i-j)%q for i,j in zip(v,H)]
    # Check all 293 residue classes without the trace-zero integer coefficients.
    survivors=[j for j in range(q) if mat([tr,[(a+j*b)%q for a,b in zip(R,Q)]]).rank()<2]
    det=int(mat([tr,Q,R]).det())
    assert det!=0 and survivors==[]
    print(d,'H',H,'Q',Q,'det',det,'survivors',survivors)
    answer[d]=dict(H=H,Q=Q,L=R,det=det)
put('scalar.json',answer)
print('PASS 633 moments and 1465 tests, including parameter zero')
