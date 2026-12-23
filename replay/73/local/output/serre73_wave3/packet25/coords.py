from axis import *
labels=[(i,k)for i in range(37) for k in range(0 if i else 1,p if i else 37)]
ns=len(labels)
assert ns==2664
def coeff_jets(env,N):
    K,R,j,w,U,V,ep,info=env
    Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
    X,E=lift(R,-3*k,-2*k,U,N)
    Y,G=lift(R,-3*k,-2*k,V,N)
    def term(i,k):
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=36 else -1
        x,y=X[i];u,v=Y[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*v-y).mul_low((u-x).inverse_series_trunc(N),N)
    odd=K.gen()-K.gen().frobenius(2)
    assert odd.frobenius(2)==-odd
    lam=odd if U[1].frobenius(2)==-U[1] else K.one()
    assert all(Z[0].frobenius(2)==Z[0] and (Z[1]/lam).frobenius(2)==Z[1]/lam for Z in (U,V))
    even=(K.one(),w)
    basis4=even+(odd,w*odd) if lam==odd else (odd,w*odd)+even
    coeff=nmod_mat([flat(s)for s in basis4],q).inv()
    mat=np.asarray(coeff.tolist(),dtype=np.int64)
    arr=np.empty((ns,N,4),dtype=np.int64)
    for row,(i,k) in enumerate(labels):
        f=term(i,k)
        arr[row]=[flat(f[t])for t in range(N)]
    out=(arr@mat)%q
    assert not np.any(out[:,:,:2])
    if lam==1:return out[:,:,2:],np.asarray([1,0],dtype=np.int64)
    d=(np.asarray(flat(lam**2))@mat)%q
    assert not any(d[2:])
    return out[:,:,2:],d[:2]
def mul2(x,y):
    a,b=x;c,d=y
    return ((a*c+2*b*d)%q,(a*d+b*c)%q)
def invj(a,b):
    h=pow(int((a*a-2*b*b)%q),-1,q)
    return (a*h%q,-b*h%q)
def normalize(P):
    a,b=next(x for x in P if any(x))
    x,y=invj(a,b)
    return ((P@np.array([[x,y],[2*y,x]],dtype=np.int64))%q).tolist()
def idx(M,labels=labels):
    a,b,c,d=M
    i,k=np.asarray(labels,dtype=np.int64).T
    x=(a*i+b*k)%p;y=(c*i+d*k)%p
    norm=(i*y-k*x)%p
    m=np.minimum(norm,p-norm)
    assert np.array_equal(np.bincount(m),np.asarray([0]+[74]*36))
    for r in sorted(set(a for a,b in chosen)):
        ij=(r*i+x)%p;kl=(r*k+y)%p
        im=(r*i-x)%p;km=(r*k-y)%p
        def pack(u,v):
            s=np.where((u>36)|((u==0)&(v>36)),-1,1)
            h=(s*u)%p;t=(s*v)%p
            z=np.where(h==0,t-1,36+(h-1)*p+t)
            assert z.min()>=0 and z.max()<ns
            return z,s
        plus,pos=pack(ij,kl);minus,neg=pack(im,km)
        yield r,m,plus,pos,minus,neg
def evaluate(env,con):
    K,R,j,w,U,V,ep,info=env
    tab=np.array([[2*(pow(ep,m*k,q)+pow(ep,-m*k,q))%q for k in range(37)]for m in range(37)],dtype=np.int64)
    sel=sorted(set(a for a,b in chosen))
    pick=[np.asarray([b for a,b in chosen if a==r],dtype=np.int64)for r in sel]
    rows=[]
    for kind,JJ in info['marks'].items():
        for J in JJ:
            chunks=[]
            for (r,m,P,e,Q,f),cols in zip(idx(J),pick):
                Z=con(P)*e[:,None]+con(Q)*f[:,None]
                subtotal=np.zeros((37,Z.shape[1]),dtype=np.int64)
                np.add.at(subtotal,m,Z)
                chunks.append(tab[cols]@subtotal%q)
            rows.append((kind,J,np.concatenate(chunks)))
    return rows
def run(D,seed=0,save=True):
    env=setup(D,seed)
    E,d=coeff_jets(env,1)
    E=E[:,0,:]
    def con(P):
        a,b=E.T;c,h=E[P,:].T
        return np.stack(mul2(mul2((a,b),(c,h)),d),axis=1)
    rows=evaluate(env,con)
    rec=[dict(type=t,J=M,P=normalize(P))for t,M,P in rows]
    info=env[-1]
    def key(P):return tuple(map(tuple,P))
    pts={key(t['P'])for t in rec}
    assert len(pts)==len(rec)
    if D==-8:
        lookup={r['J']:r['P']for r in rec}
        F=info['F']
        for r in rec:
            M=normJ(mm(mm(F,r['J']),inv2(F)))
            assert lookup[M]==[[a,-b%q]for a,b in r['P']]
    else:
        assert not any(tuple((a,-b%q)for a,b in r['P']) in pts for r in rec)
    if save:
        path=home/f'coords{-D}.json'
        obj=json.dumps(dict(**info,rows=rec),separators=(',',':'))
        if path.exists():assert json.loads(obj)==read(path)
        else:path.write_text(obj)
    print('coordinates',D,'seed',seed,'count',len(rec),rec[0]['P'][:3],flush=True)
    return pts
if __name__=='__main__':
    for D in (-8,-20):
        pts=run(D)
        assert run(D,99,False)==pts
