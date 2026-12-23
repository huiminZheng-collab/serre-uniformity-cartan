"""Closed traces for 13. Q-adic precision q², 294 jet coefficients."""
from axes import *
from math import comb
N=q+1
@lru_cache(None)
def phi():return read(root/'phi.json')
def weights(rec):
    # Evaluate Phi_q(sigma(u),Y), then Taylor-expand at Y=u, in Z/q^2[i].
    u,v=rec['lift'];M=q*q
    assert K(rec['lift'])==K(rec['j'])
    F=[]
    for row in phi():
        a=b=0
        for c in reversed(row):a,b=(a*u-2*b*v+c)%M,(b*u-a*v)%M
        F.append((a,b))
    assert len(F)==N+1
    V=[(1,0)]
    for i in range(N):
        a,b=V[-1];V.append(((a*u+2*b*v)%M,(b*u+a*v)%M))
    wt=[]
    for i in range(N,-1,-1):
        a=b=0
        for k in range(i,N+1):
            x,y=F[k];c,d=V[k-i];w=comb(k,i)
            a+=w*(x*c+2*y*d);b+=w*(x*d+y*c)
        if i==N:assert (a%M,b%M)==(1,0)
        else:
            assert a%q==b%q==0
            wt.append(K([a//q%q,b//q%q]))
    assert len(wt)==N and wt[-1]
    return wt
def covector(wt,j,delta):
    # functional on (A*B)(X) = E1_twisted(v;X) * E1_twisted(w;X).
    u=R([12*j*delta,12*delta]).inverse_series_trunc(N)
    l=R(wt[::-1]).mul_low(u,N)
    return np.array([pack(l[N-1-k]) for k in range(N)],dtype=np.int64)
def dot(A,B):
    assert A.shape[1]*(q-1)**2<2**53
    assert max(A.max(),B.max())<q and min(A.min(),B.min())>=0
    return (A.astype(np.float64)@B.astype(np.float64)).astype(np.int64)%q
def pairings(raw,E,W,j,delta):
    A,B=E
    ix=np.arange(N)[:,None]+np.arange(N)[None,:]
    h=covector(W,j,delta)
    x,y=np.vstack([h,np.zeros_like(h)])[ix].transpose(2,0,1)
    C=(dot(A,x)+2*dot(B,y))%q
    D=(dot(A,y)+dot(B,x))%q
    real=(dot(C,A.T)+2*dot(D,B.T))%q
    imag=(dot(C,B.T)+dot(D,A.T))%q
    assert np.array_equal(real,real.T) and np.array_equal(imag,imag.T)
    # Verify a set of entries by a direct FLINT multiplication, with no bilinear transform.
    rng=Random(1287)
    inv=R([12*j*delta,12*delta]).inverse_series_trunc(N)
    for _ in range(16):
        i,k=rng.randrange(len(raw)),rng.randrange(len(raw))
        f=raw[i].mul_low(raw[k],N).mul_low(inv,N)
        s=sum((w*f[z] for z,w in enumerate(W)),K(0))
        assert pack(s)==[int(real[i,k]),int(imag[i,k])]
    return real.astype(np.int16),imag.astype(np.int16)
def collect(m,h,k,T,L):
    rows=np.arange(len(vi))[None,:]
    Z=np.sign(h)*L[rows,abs(h)-1]+np.sign(k)*L[rows,abs(k)-1]
    return T@accum(m,Z)%q
def compute(lab,rec,j,delta,P,Q,ep,items,coords):
    tic=monotonic()
    def note(*s):print(lab['D'],j,round(monotonic()-tic,2),*s,flush=True)
    wt=weights(rec)
    note('weights',list(map(pack,wt[:3])),pack(wt[-1]))
    raw=forms(j,delta,P,Q,N)
    E=np.asarray([[pack(f[i]) for i in range(N)] for f in raw],dtype=np.int64).transpose(2,0,1)
    note('jets',E.shape)
    LR,LI=pairings(raw,E,wt,j,delta)
    note('log')
    CR,CI=pairings(raw,E,[K(int(i==q-1)) for i in range(N)],j,delta)
    note('Cartier')
    T=synthesis(ep)
    B=np.asarray(basis,dtype=np.int64)
    H=np.asarray(read(base/'T293.json'),dtype=np.int64)
    s,t=pack((12*j*delta)**-1)
    records=[]
    for kind,J in items:
        m,h,k=image(J)
        ar,ai=coord(ep,J,*E[:,:,0])
        assert normalize(ar,ai)==coords[(lab['D'],tuple(pack(j)),J)]
        tr,ti=((s*ar+2*t*ai)@B)%q,((s*ai+t*ar)@B)%q
        lr,li,cr,ci=(collect(m,h,k,T,L)@B%q for L in (LR,LI,CR,CI))
        assert np.array_equal(tr@H%q,cr) and np.array_equal(-ti@H%q,ci)
        if lab['D']==-51:
            assert not np.any(ti) and not np.any(li)
            if pack(j)==[212,0]:
                old=read(base/'tangents.json')['-28']['point']
                assert len(old)==len(ar)
                assert normalize(ar,ai)!=normalize(np.array(old),np.zeros_like(ar))
        records.append(dict(kind=kind,axis=J,tangent=np.stack([tr,ti],axis=1).tolist(),log=np.stack([lr,li],axis=1).tolist()))
    note('Cartier passed',len(records))
    return dict(**lab,weights=list(map(pack,wt)),lift=rec['lift'],records=records)
def run():
    coords={(z['D'],tuple(z['j']),tuple(z['axis'])):z['coord'] for z in read(here/'coords13.json')}
    cols=[]; vals={}
    for data in systems():
        rec=compute(*data,coords)
        cols.append(rec)
        for z in rec['records']:
            k=z['kind']+str(rec['D'])
            d=1 if rec['D']==-51 else 2
            vals[k]=(vals.get(k,0)+d*np.asarray(z['log'])[:,0])%q
        path=here/f"log{-rec['D']}_{rec['j'][0]}.json"
        src=json.dumps(rec,separators=(',',':'))
        if path.exists():assert read(path)==json.loads(src)
        else:path.write_text(src)
    vals['Y-43']=np.asarray(read(root/'logs'/'-43_61.json')['log'])
    vals['packet13']=(vals['Y-52']+vals['O-52']+2*vals['Y-51'])%q
    vals['F13']=(vals['packet13']+2*vals['Y-43'])%q
    path=here/'sums13.json'
    obj={k:v.tolist() for k,v in vals.items()}
    if path.exists():assert read(path)==obj
    else:path.write_text(json.dumps(obj))
    for k,v in vals.items():print(k,v[:8],flush=True)
if __name__=='__main__':run()
