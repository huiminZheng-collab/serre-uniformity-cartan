"""Independent exact verification of rational and reduced Hecke data."""
from pathlib import Path
from math import isqrt
import numpy as np
import sympy as sp
import json
import hashlib
assert __debug__
source=Path('../evidence/source/level73/serre73_wave1/rank')
g=193
def read(name):
    dat=(source/(name+'.json')).read_bytes()
    print(name,hashlib.sha256(dat).hexdigest())
    return json.loads(dat)
def op(n,N=5329):
    r=6 if N==73 else 450
    return np.fromfile(f'logs/operator-{N}-{n}.bin',dtype='<i2').reshape((r,r)).T.astype('int64')
def sparse(X):
    rows=[[(int(i),int(r[i])) for i in np.flatnonzero(r)] for r in X]
    def mv(v):
        return np.array([sum(int(v[i])*c for i,c in row) for row in rows],dtype=object)
    return mv
def rankdet(R,q):
    X=R.copy()%q
    n,m=X.shape
    d=1
    t=0
    for j in range(m):
        piv=np.flatnonzero(X[t:,j])
        if not len(piv):continue
        i=t+piv[0]
        if t!=i:X[[t,i]]=X[[i,t]];d=-d
        b=int(X[t,j])
        d=d*b%q
        X[t]=X[t]*pow(b,-1,q)%q
        X[t+1:]=(X[t+1:]-X[t+1:,j,None]*X[t])%q
        t+=1
        if t==n:break
    return t,(d%q if t==n==m else 0)
def mul(a,b,C,q):
    v=np.convolve(a,b)%q
    while len(v)>g:
        i=len(v)-len(C)
        v[i:] -= v[-1]*C
        v=v[:-1]%q
    return v
def regular(a,C,q):
    rows=[]
    for _ in range(g):
        rows.append(a)
        a=(np.r_[0,a[:-1]]-a[-1]*C[:-1])%q
    return np.array(rows)
def prove():
    Z=read('integral73')
    Q=read('aux73')
    S=read('span73')
    P=Z['P']
    B={int(t):v for t,v in Z['T'].items()}
    B.update({int(t):v['numerator'] for t,v in Q.items()})
    assert set(B)=={l for l in range(2,73) if sp.isprime(l)}|{293,439}
    assert len(P)==g+1 and P[-1]==1 and all(0<len(b)<=g for b in B.values())
    x=sp.Symbol('x')
    C=sp.Poly.from_list(P[::-1],x,domain=sp.ZZ)
    O=sp.Matrix(op(5,73)).charpoly(x).as_poly(x)
    U,V=sp.Poly(2,x),sp.Poly(x,x)
    for j in range(2,73):U,V=V,V.mul_ground(1)*sp.Poly(x,x)-5*U
    R=O*(V-(1+5**72))
    assert C.gcd(R).degree()==0
    assert C.gcd(C.diff()).degree()==0
    print('O5',O.all_coeffs(),'P coprime R5, squarefree')
    F=op(0);A=op(5)
    assert F.trace()==18 and np.array_equal(F@F,np.eye(450,dtype='int64')) and np.array_equal(F@A,A@F)
    apply=sparse(A)
    # Find a cyclic vector modulo 293, using only the missing-spectrum annihilator R5.
    def krylov(seed):
        a=np.array([i**2+1+seed*(i+1) for i in range(450)],dtype='int64')
        u=(a+F@a).astype(object)
        v=u.copy()
        for c in R.all_coeffs()[1:]:v=apply(v)+int(c)*u
        col=[v]
        for _ in range(g): col.append(apply(col[-1]))
        K=np.array(col,dtype=object).T
        return K
    for seed in range(32):
        K=krylov(seed)
        M=np.array(K[:,:g]%293,dtype='int64')
        rank=rankdet(M,293)[0]
        print('seed',seed,'mod 293 rank',rank,flush=True)
        if rank==g:break
    assert rank==g
    v=K[:,0]
    assert np.array_equal(sparse(F)(v),v) and not (K@np.array(P,dtype=object)).any()
    D=np.array([(i+1)*a for i,a in enumerate(P[1:])],dtype=object)
    w=K[:,:g]@D
    for l,b in B.items():
        assert np.array_equal(sparse(op(l))(w),K[:,:len(b)]@np.array(b,dtype=object)),l
    print('P(A)v=0 and T_l P\'(A)v=B_l(A)v exactly',sorted(B),flush=True)
    for t in (293,439):
        a=Q[str(t)]
        C0=np.array([c%t for c in P],dtype='int64')
        D0=np.array(D%t,dtype='int64')
        E=np.zeros(g,dtype='int64');E[0]=1
        T=np.array(a['reduced']+[0]*(g-len(a['reduced'])),dtype='int64')
        assert rankdet(regular(D0,C0,t),t)[0]==g
        assert list(mul(T,D0,C0,t))==[c%t for c in B[t]] and len(B[t])==g
        R0=regular(T,C0,t)
        rank,d=rankdet(R0,t)
        d1=rankdet(np.eye(g,dtype='int64')-R0,t)[1]
        tr=B[t][-1]
        print(t,'trace',tr,'det',d,'det(I-T)',d1,'nullity',g-rank,'#X',1+t-tr,flush=True)
        assert (tr,d,d1,g-rank)=={293:(-178,71,195,0),439:(-344,0,1,1)}[t]
    q=293
    C0=np.array([c%q for c in P],dtype='int64')
    T={int(t):np.array(a,dtype='int64') for t,a in S['T'].items()}
    assert set(T)=={i for i in range(1,230) if i%73}|{293}
    assert np.array_equal(T[1],E)
    assert all(len(a)==g and np.min(a)>=0 and np.max(a)<q for a in T.values())
    for l in sorted(T):
        if l==1:continue
        f=next(d for d in range(2,l+1) if l%d==0)
        if f==l:
            assert np.array_equal(M@T[l]%q,op(l)@M[:,0]%q),l
        else:
            b=l//f
            assert np.array_equal(T[l],(mul(T[f],T[b],C0,q)-(f*T[b//f] if b%f==0 else 0))%q)
    assert list(T[293])==Q['293']['reduced']
    selected=S['selected']
    indices=[m for m in range(1,230) if m%73 and isqrt(m)**2!=m]
    assert len(indices)==211 and len(selected)==g and set(selected)<=set(indices)
    def stats(ls):return rankdet(np.array([T[m] for m in ls]),q)
    print('Hecke span',len(indices),'basis',len(selected),'basis rank/det',stats(selected))
    assert stats(selected)==(193,48)
    for limit in (208,222,223):
        r=stats([m for m in indices if m<=limit])[0]
        print('cutoff',limit,'rank',r)
        assert r==192+(limit==223)
    d0=np.array(D%q,dtype='int64')
    traces=[int(mul(tt,d0,C0,q)[-1]) for tt in (T[2],T[5],T[13],(T[20]-T[5])%q)]
    print('C_2,C_5,C_13,C_20 traces mod 293',traces)
    assert traces==[q-16,q-33,q-27,q-46]
    print('PASS')
if __name__=='__main__':prove()
