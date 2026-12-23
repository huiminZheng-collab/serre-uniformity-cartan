"""All marked local terms using Frob^2 anti-invariant Eisenstein jets."""
from coords import *
from math import comb
N=q+1
def weights(info):
    u,v=info['lift']
    M=q*q
    assert [u%q,v%q]==info['j']
    phi=read(root/'phi.json')
    assert len(phi)==N+1
    f=[]
    for row in phi:
        a=b=0
        for t in row[::-1]:a,b=(a*u-2*b*v+t)%M,(b*u-a*v)%M
        f.append((a,b))
    gp=[(0,0)]*(N+1)
    gp[0]=f[-1]
    for i,r in enumerate(f[-2::-1]):
        for k in range(i+1,-1,-1):
            x,y=gp[k-1] if k else r
            a,b=gp[k]
            gp[k]=(x+a*u+2*b*v)%M,(y+a*v+b*u)%M
    # A second check by the binomial theorem, using the same unshifted polynomial.
    powers=[(1,0)]
    for i in range(N):
        x,y=powers[-1];powers.append(((u*x+2*y*v)%M,(v*x+u*y)%M))
    for i in range(N+1):
        a=b=0
        for k in range(i,N+1):
            x,y=powers[k-i];c,d=f[k];e=comb(k,i)
            a+=e*(x*c+2*y*d);b+=e*(x*d+y*c)
        assert gp[i]==(a%M,b%M)
    assert gp[-1]==(1,0) and all(not(a%q or b%q) for a,b in gp[:-1])
    wt=[(a//q,b//q)for a,b in gp[-2::-1]]
    assert any(wt[-1])
    return wt
def make_h(j,d,W):
    # lambda^2 * coefficient functional applied to X^m/(12*(j+X)).
    a,b=invj(*j)
    y=mul2(d,(a*pow(12,-1,q),b*pow(12,-1,q)))
    x,z=0,0
    H=[]
    for w in W[::-1]:
        x,z=mul2((x,z),(-a,-b))
        x=(x+w[0])%q;z=(z+w[1])%q
        H.append(mul2((x,z),y))
    return np.array(H[::-1],dtype=np.int64)
def bilinear(E,H):
    n,T,r=E.shape
    assert (n,T,r)==(ns,N,2)
    ix=np.arange(N)[:,None]+np.arange(N)[None,:]
    W=np.vstack((H,np.zeros_like(H)))[ix]
    X=E.transpose(0,2,1).reshape(n,2*N).astype(np.float64)
    assert np.min(X)>=0 and np.max(X)<q and N*2*2*q*q<2**53
    values=[]
    for ii in (0,1):
        a=W[:,:,ii]
        b=W[:,:,1-ii]*(2-ii)
        L=np.block([[a,b],[b,2*a]])%q
        Y=((X@L.astype(np.float64)).astype(np.int64)%q).astype(np.float64)
        Z=(Y@X.T).astype(np.int64)%q
        assert np.array_equal(Z,Z.T)
        values.append(Z.astype(np.int16))
    return np.stack(values,axis=2)
def compute(env,checkcoords=True,verify=None):
    start=monotonic()
    K,R,j,w,U,V,ep,info=env
    D=info['D']
    def note(*v):print(D,round(monotonic()-start,2),*v,flush=True)
    wt=weights(info)
    note('weights',wt[:3],wt[-1])
    E,d=coeff_jets(env,N)
    note('torsion jets',E.shape,'lambda^2',d.tolist())
    zero=(0,0)
    h0=make_h(info['j'],d,[(1,0)])[0]
    wl=make_h(info['j'],d,wt)
    wc=make_h(info['j'],d,[zero]*(q-1)+[(1,0),zero])
    logs=bilinear(E,wl)
    note('contracted logs')
    cars=bilinear(E,wc)
    note('contracted Cartier')
    if verify is not None:verify(env,wt,E,d,logs,cars)
    a,b=E[:,0,:].T
    ids=np.arange(ns)
    def con(P):
        v,t=E[P,0,:].T
        T=np.stack(mul2(mul2((a,b),(v,t)),h0),axis=1)
        return np.hstack((T,logs[ids,P],cars[ids,P]))
    rows=evaluate(env,con)
    note('all contractions')
    B=np.asarray(basis,dtype=np.int64)
    T=np.asarray(read(base/'T293.json'),dtype=np.int64)
    records=[]
    if checkcoords:
        past=read(home/f'coords{-D}.json')['rows']
    for i,(kind,J,Tmp) in enumerate(rows):
        P=normalize(Tmp[:,:2])
        if checkcoords:assert P==past[i]['P'] and J==tuple(past[i]['J'])
        TR,TI,LR,LI,CR,CI=(Tmp.T@B)%q
        assert np.array_equal((TR@T)%q,CR) and np.array_equal((-TI@T)%q,CI)
        records.append(dict(type=kind,J=J,P=P,tan=np.stack((TR,TI),axis=1).tolist(),log=np.stack((LR,LI),axis=1).tolist()))
    note('Cartier PASS')
    return dict(**info,rows=records,weights=wt)
def combine(z):
    D=z['D']
    rows=z['rows']
    if D==-8:
        lookup={r['J']:r for r in rows};F=z['F']
        for r in rows:
            conj=lookup[normJ(mm(mm(F,r['J']),inv2(F)))]
            for f in ('tan','log','P'):
                assert conj[f]==[[a,-b%q]for a,b in r[f]]
    sums={}
    for typ in z['marks']:
        subset=[r['log']for r in rows if r['type']==typ]
        if not subset:continue
        vals=np.sum(np.asarray(subset,dtype=np.int64),axis=0)%q
        if D==-8:assert not np.any(vals[:,1])
        sums[typ]=((1 if D==-8 else 2)*vals[:,0]%q).tolist()
    return sums
if __name__=='__main__':
    for D in map(int,sys.argv[1:] or (-8,-20)):
        data=compute(setup(D))
        data['v']=combine(data)
        print('v',D,{k:v[:8]for k,v in data['v'].items()},flush=True)
        path=home/f'log{-D}.json'
        obj=json.dumps(data,separators=(',',':'))
        if path.exists():assert read(path)==json.loads(obj)
        else:path.write_text(obj)
