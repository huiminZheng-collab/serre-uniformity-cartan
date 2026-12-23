"""Check that nonsquare indices prime to 73 span the integral Hecke algebra at 293."""
from screen import projection
from krylov import *
from random import Random
import itertools
t=293
Z0=json.loads((here/'integral73.json').read_bytes())
C=P([u%t for u in Z0['P']],t)
Y,cut=projection(t,7)
assert Y.ncols()==g and C.degree()==g and C.gcd(C.derivative()).degree()==0
H=cut(mod(obtain(5),t))
assert H.charpoly()==C
rnd=Random(73293)
for _ in range(30):
    c=N([[rnd.randrange(t)] for i in range(g)],t)
    v=Y*c
    U=mod(obtain(5),t)
    cols=[];w=v
    for i in range(g):
        cols.append(w.entries())
        w=U*w
    K=N(cols,t).transpose()
    if K.rank()==g:break
assert K.rank()==g
J=piv(K.transpose())
def take(M):return N([row for i,row in enumerate(M.tolist()) if i in J],t)
D=take(K).inv()
def vec(B):
    r=D*take(B)
    assert K*r==B
    return P([int(b) for b in r.entries()],t)
T={1:P([1],t)}
L=list(range(1,230))
for n in L[1:]+[293]:
    if n%p==0:continue
    f=next(k for k in range(2,n+1) if n%k==0)
    if f==n:
        A=mod(obtain(n),t)
        assert U*A==A*U
        T[n]=vec(A*v)
        if n<73:
            assert T[n]*C.derivative()%C==P([a%t for a in Z0['T'][str(n)]],t)
        elif n==293:
            assert T[n]==P(json.loads((here/'aux73.json').read_bytes())['293']['reduced'],t)
    else:
        w=n//f
        T[n]=(T[w]*T[f]-(f*T[w//f] if w%f==0 else 0))%C
for a in L:
    if a%p==0:continue
    for b in range(1,230//a+1):
        if b%p==0 or a*b>=230:continue
        assert (T[a]*T[b])%C==sum((i*T[a*b//(i*i)] for i in range(1,min(a,b)+1) if a%i==0 and b%i==0),P([],t))
indices=[n for n in L if n%p and isqrt(n)**2!=n]
def row(n):return [int(T[n][i]) for i in range(g)]
mat=N([row(n) for n in indices],t)
chosen=[indices[i] for i in piv(mat.transpose())]
print('nonsquares',len(indices),'rank',len(chosen),'first full cutoff',max(chosen))
print('omitted through cutoff',[n for n in indices if n<max(chosen) and n not in chosen])
assert len(chosen)==g and N([row(i) for i in chosen],t).det()
(here/'span73.json').write_text(json.dumps(dict(selected=chosen,T={i:row(i) for i in T})))
print('PASS')
