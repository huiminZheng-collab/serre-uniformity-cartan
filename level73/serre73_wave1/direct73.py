"""Independent bad-to-good localization using one good prime."""
from flint import nmod_poly as P
from pathlib import Path
from itertools import combinations
from collections import Counter
from unit73 import units,rho
import json
if not __debug__:raise RuntimeError("assertions are required")
p=73
N=p*p-1
d=Path(__file__).resolve().parent
def generators(q,z=16):
    logs={pow(z,i,q):i for i in range(p)}
    return {k:sum(pow(i,k,p)*logs[pow(1-pow(z,i,q),(q-1)//p,q)] for i in range(1,p))%p for k in range(2,36,2)}
def model(s,h):
    assert s not in (0,1728%p)
    j=s+p*h
    u=j*pow(j-1728,-1,p*p)%(p*p)
    return -3*u,-2*u
def gammas(s,h,keys):
    a,b=model(s,h)
    c=(P([b,a,0,1],p)**36)
    B=int(c[71]);assert not c[72] and B
    M=p*p
    D=P([1,0,a,b],M)
    n=1+(p+1)*(p-1-min(keys))//2
    # If r<=n<p², then p³ | r*binom(p³,r), so p² | binom(p³,r).
    H=D.pow_trunc((p**3-1)//2,n)
    assert (H*H*D).truncate(n)==1
    L=[]
    for i in range(n):
        j=2*i+1
        y=int(H[i])
        if j%p==0:
            assert y%p==0
            j//=p;y//=p
        L.append(y*pow(j,-1,p)%p)
    A=P(L,p).inverse_series_trunc(n)
    Z=P([0,1],p)
    Ψ=P([3,0,6*a,12*b,-a*a],p)
    D=P([1,0,a,b],p)
    V={3:(2*Z*Ψ.derivative()*Ψ.inverse_series_trunc(n)).truncate(n)-8,
       2:(Z*D.derivative()*D.inverse_series_trunc(n)).truncate(n)-3}
    T={}
    for k in keys:
        m=(p+1)*(p-1-k)
        r=m//2
        U=A.pow_trunc(m,r+1)
        val=lambda t:int(V[t].mul_low(U,r+1)[r])
        g2,g3=val(2),val(3)
        assert ((pow(3,-2*k,p)-9)*g2-(pow(2,-2*k,p)-4)*g3)%p==0
        T[k]=pow(B,k,p)*g3%p
    return T

J={-7:-3375, -11:-32768, -28:16581375, -43:-884736000, -163:-640320**3}
SS=(9,56)
def read(q,keys):
    H=generators(q,{293:16,439:2}[q])
    rows={}
    for line in (d/f'table{q}.txt').read_text().splitlines():
        j,*t=line.split()
        r=dict(zip(range(2,36,2),map(int,t),strict=True))
        rows[len(rows)]=(j,{k:r[k]*pow(H[k],-1,p)%p for k in keys})
    assert rows and (q!=293 or len(rows)==472)
    return rows
