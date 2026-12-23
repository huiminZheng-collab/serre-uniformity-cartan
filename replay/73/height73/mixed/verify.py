"""Certified comparisons. Norm sieve outputs precede all repository comparisons."""
from pathlib import Path
import math,json,functools
import numpy as np
here=Path(__file__).resolve().parent
assert __debug__
base=here.parent/'source'/'level73'
wave=base/'serre73_wave2'
hdir=wave/'height'
p,q,g=73,293,193
pairs=[(43,31),(43,83),(31,83)]
ms=[m for m in range(2,230) if m%p and math.isqrt(m)**2!=m]
def read(name):return json.loads(Path(name).read_text())
def rows(path,n=0):
    for s in Path(path).read_text().splitlines()[n:]:yield list(map(int,s.split()))
def unit(r):
    assert r%q
    return ((1-pow(r,1-q,q*q))//q)%q
coef=unit(p)*pow(p-1,-1,q)%q
assert coef==124 and unit(p)==138
H={}; K={}; L={}; N={}; W={}
for a,b,m,j,c,t,h,l,k,k1,k3,k5,h2,hr,hgood in rows(here/'mixed.log',1):
    u=a,b,m,j
    assert u not in H and k1==0 and k==k3+k5 and l==k3+2*k5
    H[u]=h;L[u]=l;N[u]=c;W[u]=(k3,k5)
for a,b,m,j,c,t,h,l,k,k1,k3,k5,*_ in rows(here/'unmarked.log',1):
    u=a,b,m,j
    assert u not in K and l==L[u] and W[u]==(k3,k5)
    assert h==138*l%293 and k==k1+k3+k5
    K[u]=k
sizes={0:0,1:0,2:0}
for a,b in pairs:
    for aa,bb,m,j,c,t,k1,k3,k5 in rows(here/f'direct{a}_{b}.log'):
        u=a,b,m,j
        assert (aa,bb)==(a,b) and j==2 and W[u]==(k3,k5) and u not in K
        K[u]=k1+k3+k5
        sizes[2]+=c
for a,b,m,j,c,*_ in rows(here/'unmarked.log',1):sizes[j]+=c
keys={(a,b,m,j) for a,b in pairs for m in ms for j in range(3)}
assert set(H)==set(K)==keys
print('nonsquares',len(ms),'all horizontal',len(H),'candidates',sum(N.values()))
print('full unmarked candidates',sizes,'total',sum(sizes.values()))
recon={}
def trip(Y,a,b,m):
    return tuple(Y[a,b,m,j] for j in range(3))
def diff(t):return t[0]-2*t[1]+t[2]
def square(t):return ((q+1)**2+q)*t[0]-2*(q+1)*t[1]+t[2]
out=['a b m raw_difference_hor signed_vertical_num signed_vertical_modq height_modq']
for a,b in pairs:
    print((a,b),'b=3/5 kernel counts',tuple(sum(W[a,b,m,j][i] for m in ms for j in range(3)) for i in [0,1]))
    for m in ms:
        x=diff(trip(H,a,b,m));d=square(trip(K,a,b,m))
        assert d%q==diff(trip(K,a,b,m))%q
        v=d*coef%q
        recon[a,b,m]=(x+v)%q
        out.append(' '.join(map(str,[a,b,m,x,d,v,recon[a,b,m]])))
(here/'rebuilt.log').write_text('\n'.join(out)+'\n')
print('computed',len(recon),'mixed values before reading any repository arrays')
# Independent linear reconstruction from T5, Hecke coordinates and CM logs.
def Z(x):return np.asarray(x,dtype=np.int64)
def eye(n):return np.eye(n,dtype=np.int64)
def invert(A):
    n=A.shape[0]
    R=np.hstack((A%q,eye(n)))
    d=1
    for j in range(n):
        i=j+int(np.flatnonzero(R[j:,j])[0])
        if i!=j:R[[i,j]]=R[[j,i]];d=-d
        s=int(R[j,j]);d=d*s%q
        R[j]=(R[j]*pow(s,-1,q))%q
        x=R[:,j].copy()
        x[j]=0
        R=(R-x[:,None]*R[j])%q
    assert np.array_equal(A@R[:,n:]%q,eye(n))
    return d,R[:,n:]
def orbit(r,op=None):
    if op is None:op=T 
    o=[r]
    for i in range(g-1):o.append(o[-1]@op%q)
    return Z(o)
sp=read(base/'serre73_wave1'/'rank'/'span73.json')
T=Z(read(wave/'curve'/'T5.json'))
logs={-int(k):Z(v) for k,v in read(wave/'logs'/'sums.json').items()}
# Use descending pivots for a different chart.
coords=Z([sp['T'][str(m)] for m in ms])%q
R=coords[::-1].copy();ix=np.arange(len(R))[::-1]
for j in range(g):
    i=j+int(np.flatnonzero(R[j:,j])[0]);ix[[i,j]]=ix[[j,i]]
    R[[i,j]]=R[[j,i]]
    u=R[j]*pow(int(R[j,j]),-1,q)%q
    R[j+1:]=(R[j+1:]-R[j+1:,j,None]*u)%q
piv,extras=ix[:g],ix[g:]
print('descending pivot complement',[ms[i] for i in extras])
S=[]
for a,b in pairs:
    # e_a T_m beta e_b^t = h_m. Solve for beta e_b^t first.
    X=coords@orbit(logs[a])%q
    dx,Y=invert(X[piv])
    hv=Z([recon[a,b,m] for m in ms])
    col=Y@hv[piv]%q
    assert np.array_equal(X@col%q,hv)
    db,U=invert(orbit(logs[b]))
    mat=orbit(col,T.T).T@U.T%q
    assert np.array_equal(mat,mat.T) and np.array_equal(mat@T.T%q,T@mat%q)
    assert np.array_equal(X@mat@logs[b]%q,hv)
    det=invert(mat)[0]
    print((a,b),'det(X),det(Vb),det(beta)',dx,db,det)
    S.append(mat)
    # Replay sensitivity to horizontal subtraction and vertical sign.
    d=Z([square(trip(K,a,b,m)) for m in ms])%q
    rh=Z([diff(trip(H,a,b,m)) for m in ms])%q
    def residual(v):return (v[extras]-X[extras]@(Y@v[piv]%q))%q
    cd=residual(d);cr=residual(rh)
    assert np.all((cr+coef*cd)%q==0)
    assert np.any(cd)
    print('nonzero slopes',int(np.count_nonzero(cd)),'forced',sorted(set((-int(r)*pow(int(c),-1,q))%q for r,c in zip(cr,cd) if c)))
    # Adding one for every matching kernel produces precisely the same
    # residual change as increasing the vertical coefficient by f(p).
    wrong=(cr+(coef+unit(p))*cd)%q
    assert np.any(wrong)
    assert np.all((cr+unit(p)*cd+(coef-unit(p))*cd)%q==0)
assert all(np.array_equal(s,S[0]) for s in S)
(here/'rebuilt_beta.log').write_text(json.dumps(S[0].tolist(),separators=(',',':'))+'\n')
# Only now compare to the repository Brandt labelling and height tables.
br=(hdir/'brandt.out').read_text().splitlines()
def get(k):return {abs(x):Z(y) for x,y in (json.loads(r.split('=',1)[1]) for r in br if r.startswith(k+'='))}
B=get('BRANDT');C=get('CM')
@functools.cache
def Sn(n):
    if n==1:return eye(6)
    a=next(a for a in B if n%a==0);v=n//a
    return B[a]@Sn(v)-(a*Sn(v//a) if v%a==0 else 0)
for a,b,m,j in keys:
    assert K[a,b,m,j]==int(C[a]@Sn(m*q**j)@C[b])
print('all',len(K),'unmarked counts agree with Brandt multiplicities on six geometric points')
for a,b in pairs:
    for m,t,u,v,s in rows(hdir/f'h{a}_{b}.out'):
        assert (t,u,v)==trip(H,a,b,m) and s==diff((t,u,v))%q
    h=read(hdir/'moments.json')[f'{a}_{b}']['h']
    assert all(recon[a,b,m]==h[str(m)] for m in ms)
for a,b,m,h0,h1,h2,r in rows(wave/'local73'/'horizontal73.out',4):
    assert trip(L,-a,-b,m)==(h0,h1,h2)
assert np.array_equal(S[0],Z(read(hdir/'beta.json')))
print('PASS 1899 horizontal values, 633 mixed values and three identical beta reconstructions.')
