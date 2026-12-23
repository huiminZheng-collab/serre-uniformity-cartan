"""Ordinary q=293, full 293 jets at rational CM lifts by torsion lifting.
Uses the given root-independent Eisenstein shell convention.
"""
from points import *
from flint import nmod_poly
import numpy as np
from functools import lru_cache
N=q*q
start=monotonic()
def note(*v):print(round(monotonic()-start,2),*v,flush=True)
@lru_cache(None)
def phi():return read(root/'phi.json')
def get_weights(H,j0):
    P=nmod_poly(H,N)
    h=int(P(j0))
    assert h%q==0
    u=(j0-h*pow(int(P.derivative()(j0)),-1,N))%N
    assert P(u)==0
    V=nmod_poly([int(nmod_poly(r,N)(u)) for r in phi()],N)
    V=V(nmod_poly([u,1],N))
    assert V.degree()==q+1 and V[q+1]==1
    assert all(int(V[i])%q==0 for i in range(q+1))
    assert V[0]==0 and V[1]==0
    return u,[int(V[q+1-i])//q for i in range(1,q+1)]
def elliptic_weights(D,w):
    assert D in (-3,-4)
    if D==-3:a,u,v,m=3,256,4*pow(27,-1,q)%q,4608
    else:a,u,v,m=2,-11664,27*pow(4,-1,q)%q,31104
    # y= j-j0= uX/(1+vX), X = y/(u-vy). Convert a linear functional in y to one in X.
    from math import comb
    W=np.zeros((q,q),dtype=np.int64)
    W[0,0]=1
    for i in range(1,q):
        # [y^i]X^j = binom(i-1,j-1) * v^(i-j) * u^(-i)
        uc=pow(u,-i,q)
        c=1
        for k in range(i,0,-1):
            W[i,k]=c*uc%q
            if k>1:c=c*(k-1)*v*pow(i-k+1,-1,q)%q
    assert W[23,5]==comb(22,4)*pow(v,18,q)*pow(u,-23,q)%q
    assert W[q-1,1]==pow(v,q-2,q)*pow(u,1-q,q)%q
    def row(r):
        y=np.zeros(q*a,dtype=np.int64)
        y[a-1::a]=((r+v*np.r_[r[1:],0])*pow(m,-1,q))%q
        return y.tolist()
    return tuple(row(v) for v in [W[0],np.array(w,dtype=np.int64)@W%q,W[-1]])
def execute(D,H,h,t):
    assert len(h)==2
    j0=(-h[0])%q
    u,w=get_weights(H,j0)
    n=q*({-3:3,-4:2}.get(D,1))
    note('start',D,j0,'CM lift',u,'wt',w[:4])
    K,R,j,delta,ep,e,r,reps,E=prepare(D,h,t,n)
    assert j==j0
    # Unique Frobenius powers index every nonzero label.
    ch=next(c for c in range(1,p) if (c*c*(t*t-4)-5)%p==0)
    fr=(pow(2*ch,-1,p),t*pow(2,-1,p)%p)
    lookup={}
    for i,a in enumerate(reps):
        b=a
        for k in range(e):
            assert b not in lookup
            lookup[b]=(i,k%r,1 if k<r else -1)
            b=times(fr,b)
        assert b==a
    card=len(reps)
    assert len(lookup)==p*p-1
    note('torsion',D,j0,'r',r,'reps',card)
    EE=np.empty((card,n,r),dtype=np.float64)
    for i,a in enumerate(reps):
        x=E(*a)
        EE[i]=[tuple(map(int,x[k].to_list())) for k in range(n)]
    note('E coefficients',D,j0)
    assert np.all(EE==np.rint(EE)) and np.all((0<=EE)&(EE<q))
    # Separate linear functionals for tangent, log J, Cartier.
    if D in (-3,-4):
        v0,v1,v2=elliptic_weights(D,w)
    else:
        U=nmod_poly([12*j0,12],q).inverse_series_trunc(n)
        wt=nmod_poly(w[::-1],q).mul_low(U,n)
        v0=[int(U[0])]
        v1=[int(wt[n-1-k]) for k in range(n)]
        v2=[int(U[n-1-k]) for k in range(n)]
    M=np.empty((n,n),dtype=np.float64)
    X=EE.transpose(1,0,2).reshape(n,-1).copy()
    def contracted(l):
        M[:]=0
        for i in range(n):
            M[i,:n-i]=l[i:]
        XX=M@X
        assert n*(q-1)**2<2**53
        return ((XX.astype(np.int64)%q).astype(np.float64).reshape(n,card,r)).transpose(1,0,2).copy()
    logs=contracted(v1)
    car=contracted(v2)
    d0={-3:3,-4:2}.get(D,1)
    tan=EE[:,:d0,:].copy()*0
    for k in range(d0):tan[:,k,:]=EE[:,d0-k-1,:]*v0[d0-1]%q
    del X,M
    # trace-bilinear contractions in F_{q^r}; avoid lifting more than one representative
    # of each orbit. Under q-Frobenius on labels the twisted E1 series changes
    # by delta^(-(q-1)/2) times field Frobenius.
    corr=delta**(-((q-1)//2))
    assert (corr**((q**r-1)//(q-1)))==(1 if e==r else -1)
    coeff=(2 if e!=r else 1)/delta
    tr=[int((K.gen()**i*coeff).trace()) for i in range(2*r)]
    trace=nmod_mat([tr[i:i+r] for i in range(r)],q)
    F=lin(K,lambda x:corr*x.frobenius())
    assert F*trace*F.transpose()==trace
    assert F**r==lin(K,lambda x: x if e==r else -x)
    blocks={b:np.zeros((3,p),dtype=np.int64) for b,_ in chosen}
    cases2=[[] for _ in range(r)]
    for b in blocks:
        for i,a in enumerate(reps):
            nm=(a[1]**2-5*a[0]**2)%p
            for s in (-1,1):
                ix,f,sign=lookup[times((s,b),a)]
                cases2[f].append((b,i,nm,ix,sign))
    for k in range(r):
        mat=np.asarray([list(map(int,x)) for x in trace.tolist()],dtype=np.float64)
        trace=trace*F.transpose()
        if not cases2[k]:continue
        ix=np.asarray([a[1] for a in cases2[k]])
        iy=np.asarray([a[3] for a in cases2[k]])
        def traceprod(V):
            assert n*r*r*(q-1)**3<2**53
            acc=[]
            for lo in range(0,len(ix),256):
                T=(V[ix[lo:lo+256]].reshape(-1,r)@mat).reshape(-1,n,r)
                acc.append(np.sum(T*EE[iy[lo:lo+256]],axis=(1,2)).astype(np.int64)%q)
            return np.concatenate(acc)
        a1=traceprod(logs)
        a2=traceprod(car)
        a0=np.sum((tan[ix]@mat)*EE[iy,:d0,:],axis=(1,2)).astype(np.int64)%q
        for jx,(b,i,nm,idx,sign) in enumerate(cases2[k]):
            blocks[b][:,nm]+=sign*np.asarray([a0[jx],a1[jx],a2[jx]])
    raw=[]
    for b,k in chosen:
        cc=np.asarray([(pow(ep,(i*k)%p,q)+pow(ep,(-i*k)%p,q))%q for i in range(p)])
        raw.append((blocks[b]@cc)%q)
    raw=np.array(raw,dtype=np.int64).T
    pred=(raw@np.asarray(basis,dtype=np.int64))%q
    tan,log,car=pred.tolist()
    scale=pow(next(x for x in raw[0].tolist() if x),-1,q)
    row=((raw[0]*scale)%q).tolist()
    if len(H)==2:assert row==read(root/'centers.json')[str(D)]
    else:assert row==dict(read(root/'inners.json')[str(D)])[j0]
    if (root/'T293.json').exists():
        assert nmod_mat([tan],q)*nmod_mat(read(root/'T293.json'),q)==nmod_mat([car],q)
    if (base/'T293.json').exists():
        assert nmod_mat([tan],q)*nmod_mat(read(base/'T293.json'),q)==nmod_mat([car],q)
    result=dict(D=D,j=j0,lift=u,t=t,r=r,tan=tan,log=log,cartier=car,wt=w)
    (root/'logs').mkdir(exist_ok=True)
    f=root/'logs'/f'{D}_{j0}.json'
    if f.exists():assert read(f)==result
    else:f.write_text(json.dumps(result))
    note('done',D,j0,log[:5])
    return result
def main():
    ds=[int(d) for d in sys.argv[1:]] or [-43,-31,-83]
    for D in ds:
        D,s,sg,H,fac=next(v for v in cases if v[0]==D)
        assert s==1 and sg==-1
        for h,t in fac:
            if len(h)==2:execute(D,H,h,t)
if __name__=='__main__':main()
