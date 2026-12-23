"""Read-only diagnostic for the Kimi -48 failure, adapted from closure79/outer_log79.py.
Limited to the specified twist and discriminant. No changes to Kimi's computations."""
import sys,os
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'serre79_kimi'/'closure79'))
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
# Original SHA256 e0410fa41760dabcfc60a6f343e6f5275009441329fb08db1c063f24a7bbae59
from axis_driver79 import *
from forms79 import piv,mat
from math import comb
labels=[(i,k) for i in range(40) for k in range(0 if i else 1,p if i else 40)]
ns=len(labels);N=q+1
assert ns==3120
def mul2(x,y,mod=q):
    a,b=x;c,d=y
    return (a*c+3*b*d)%mod,(a*d+b*c)%mod
def invj(a,b,mod=q):
    h=pow(int((a*a-3*b*b)%mod),-1,mod);return a*h%mod,-b*h%mod
def ev(co,x,mod):
    a,b=0,0
    for c in reversed(co):a,b=mul2((a,b),x,mod);a=(a+c)%mod
    return a,b
def root_lift(D,h):
    assert len(h)==3 and h[2]==1
    a=-h[1]*pow(2,-1,q)%q
    b=next(j for j in range(1,(q+1)//2) if (3*j*j-a*a+h[0])%q==0)
    x=a,b;H=read(root/'support_packets.json')[str(D)]['class_polynomial']
    assert ev(H,x,q)==(0,0)
    der=ev([i*c for i,c in enumerate(H)][1:],x,q)
    v,w=mul2(ev(H,x,q*q),invj(*der,mod=q*q),q*q)
    lift=(a-v)%(q*q),(b-w)%(q*q)
    assert ev(H,lift,q*q)==(0,0) and tuple(i%q for i in lift)==x
    return x,lift
def normalize(P):
    a,b=next(x for x in P if any(x));x,y=invj(a,b)
    return ((P@np.array([[x,y],[3*y,x]],dtype=np.int64))%q).tolist()
def coeff_jets(env,N):
    K,R,j,delta,U,V,ep,info=env
    Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
    assert info['D']==-48 and delta==K(3).sqrt();A,B=-3*k*delta**2,-2*k*delta**3;X,E=lift(R,A,B,U,N);Y,G=lift(R,A,B,V,N)
    def term(i,k):
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=39 else -1;x,y=X[i];u,v=Y[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*v-y).mul_low((u-x).inverse_series_trunc(N),N)
    assert all(x.frobenius(2)==x for x in [*U,*V]);odd=K.zero()
    lam=odd if U[1].frobenius(2)==-U[1] else K.one()
    assert all(Z[0].frobenius(2)==Z[0] and (Z[1]/lam).frobenius(2)==Z[1]/lam for Z in (U,V))
    iota=K(3).sqrt();even=(K.one(),delta)
    basis4=(K.one(),iota) if lam==1 else ((odd,delta*odd)+even)
    M=nmod_mat([flat(s) for s in basis4],q);I=piv(M);assert len(I)==len(basis4)
    coeff=mat([[M.tolist()[r][i] for i in I] for r in range(len(basis4))]).inv();matrix=np.asarray(coeff.tolist(),dtype=np.int64)
    arr=np.empty((ns,N,K.degree()),dtype=np.int64)
    for row,(i,k) in enumerate(labels):
        f=term(i,k);arr[row]=[flat(f[t]) for t in range(N)]
    out=(arr[:,:,I]@matrix)%q;assert np.array_equal((out@np.asarray(M.tolist(),dtype=np.int64))%q,arr)
    if lam==1:return out,np.asarray([1,0],dtype=np.int64)
    assert not np.any(out[:,:,:2])
    d=(np.asarray(flat(lam**2))[I]@matrix)%q;assert not any(d[2:]) and np.array_equal((d@np.asarray(M.tolist(),dtype=np.int64))%q,np.asarray(flat(lam**2)))
    return out[:,:,2:],d[:2]
def idx(M):
    a,b,c,d=M;i,k=np.asarray(labels,dtype=np.int64).T
    x=(a*i+b*k)%p;y=(c*i+d*k)%p;norm=(i*y-k*x)%p;m=np.minimum(norm,p-norm)
    assert np.array_equal(np.bincount(m),np.asarray([0]+[80]*39))
    for r in sorted(set(a for a,b in chosen)):
        ij=(r*i+x)%p;kl=(r*k+y)%p;im=(r*i-x)%p;km=(r*k-y)%p
        def pack(u,v):
            s=np.where((u>39)|((u==0)&(v>39)),-1,1);h=(s*u)%p;t=(s*v)%p
            z=np.where(h==0,t-1,39+(h-1)*p+t)
            assert z.min()>=0 and z.max()<ns
            return z,s
        plus,pos=pack(ij,kl);minus,neg=pack(im,km)
        yield r,m,plus,pos,minus,neg
def evaluate(env,con):
    K,R,j,delta,U,V,ep,info=env
    tab=np.array([[2*(pow(ep,m*k,q)+pow(ep,-m*k,q))%q for k in range(40)] for m in range(40)],dtype=np.int64)
    sel=sorted(set(a for a,b in chosen));pick=[np.asarray([b for a,b in chosen if a==r],dtype=np.int64) for r in sel]
    rows=[]
    for kind,JJ in info['marks'].items():
        for J in JJ:
            chunks=[]
            for (r,m,P,e,Q,f),cols in zip(idx(J),pick):
                Z=con(P)*e[:,None]+con(Q)*f[:,None];subtotal=np.zeros((40,Z.shape[1]),dtype=np.int64)
                np.add.at(subtotal,m,Z);chunks.append(tab[cols]@subtotal%q)
            rows.append((kind,J,np.concatenate(chunks)))
    return rows
def weights(D):
    j,lift=root_lift(D,factor_for(D)[0][0]);u,v=lift;M=q*q;phi=read(root/'phi.json');assert len(phi)==N+1
    f=[]
    for row in phi:
        a=b=0
        for t in row[::-1]:a,b=(a*u-3*b*v+t)%M,(b*u-a*v)%M
        f.append((a,b))
    gp=[(0,0)]*(N+1);gp[0]=f[-1]
    for i,r in enumerate(f[-2::-1]):
        for k in range(i+1,-1,-1):
            x,y=gp[k-1] if k else r;a,b=gp[k]
            gp[k]=(x+a*u+3*b*v)%M,(y+a*v+b*u)%M
    powers=[(1,0)]
    for i in range(N):
        x,y=powers[-1];powers.append(((u*x+3*y*v)%M,(v*x+u*y)%M))
    for i in range(N+1):
        a=b=0
        for k in range(i,N+1):
            x,y=powers[k-i];c,d=f[k];e=comb(k,i);a+=e*(x*c+3*y*d);b+=e*(x*d+y*c)
        assert gp[i]==(a%M,b%M)
    assert gp[-1]==(1,0) and all(not(a%q or b%q) for a,b in gp[:-1])
    wt=[(a//q,b//q) for a,b in gp[-2::-1]];assert any(wt[-1])
    return j,lift,wt
def make_h(j,d,W):
    a,b=invj(*j);y=mul2(d,(a*pow(12,-1,q),b*pow(12,-1,q)));x=z=0;H=[]
    for w in W[::-1]:
        x,z=mul2((x,z),(-a,-b));x=(x+w[0])%q;z=(z+w[1])%q;H.append(mul2((x,z),y))
    return np.array(H[::-1],dtype=np.int64)
def bilinear(E,H):
    n,T,r=E.shape;assert (n,T,r)==(ns,N,2)
    ix=np.arange(N)[:,None]+np.arange(N)[None,:];W=np.vstack((H,np.zeros_like(H)))[ix]
    X=E.transpose(0,2,1).reshape(n,2*N).astype(np.float64);assert np.min(X)>=0 and np.max(X)<q and N*2*2*q*q<2**53
    values=[]
    for ii in (0,1):
        a=W[:,:,ii];b=W[:,:,1-ii]*(3-2*ii)
        L=np.block([[a,b],[b,3*a]])%q
        Y=((X@L.astype(np.float64)).astype(np.int64)%q).astype(np.float64);Z=(Y@X.T).astype(np.int64)%q
        assert np.array_equal(Z,Z.T);values.append(Z.astype(np.int16))
    return np.stack(values,axis=2)
def compute(env):
    start=monotonic();K,R,j,delta,U,V,ep,info=env;D=info['D']
    def note(*v):print(D,round(monotonic()-start,2),*v,flush=True)
    jj,lift,wt=weights(D);assert K(jj[0])+K(3).sqrt()*jj[1]==j
    info=dict(info);info['j']=list(jj);info['lift']=list(lift);env=K,R,j,delta,U,V,ep,info
    note('weights',wt[:3],wt[-1]);E,d=coeff_jets(env,N);note('torsion jets',E.shape,'lambda^2',d.tolist())
    d=mul2(d,invj(0,1))
    h0=make_h(jj,d,[(1,0)])[0];wl=make_h(jj,d,wt);wc=make_h(jj,d,[(0,0)]*(q-1)+[(1,0),(0,0)])
    logs=bilinear(E,wl);note('contracted logs');cars=bilinear(E,wc);note('contracted Cartier')
    a,b=E[:,0,:].T;ids=np.arange(ns)
    def con(P):
        v,t=E[P,0,:].T;T=np.stack(mul2(mul2((a,b),(v,t)),h0),axis=1)
        return np.hstack((T,logs[ids,P],cars[ids,P]))
    rows=evaluate(env,con);note('all contractions')
    B=np.asarray(basis,dtype=np.int64);T=mat(read(root/'T317.json'));Tn=np.asarray(T.tolist(),dtype=np.int64);records=[]
    for kind,J,Tmp in rows:
        P=normalize(Tmp[:,:2]);TR,TI,LR,LI,CR,CI=(Tmp.T@B)%q
        Rj=read(root/'j0.json');vals=[]
        for mon in Rj['monomials']:
            z=P[mon[0]]
            for u in mon[1:]:z=mul2(z,P[u])
            vals.append(z)
        den=tuple(sum(a*b for a,b in zip(Rj['den'],(v[0] for v in vals)))%q for _ in [0])
        dn=(sum(Rj['den'][i]*vals[i][0] for i in range(len(vals)))%q,sum(Rj['den'][i]*vals[i][1] for i in range(len(vals)))%q)
        nm=(sum(Rj['num'][i]*vals[i][0] for i in range(len(vals)))%q,sum(Rj['num'][i]*vals[i][1] for i in range(len(vals)))%q)
        assert mul2(nm,invj(*dn))==jj
        import scale79 as geometric_scale
        pivot=next(i for i,z in enumerate(P) if any(z))
        rho,pred=geometric_scale.chart(Rj,{tuple(map(tuple,P)):list(jj)},pivot)
        assert np.array_equal(np.stack((TR,TI),axis=1),np.stack(pred,axis=2)[0])
        if not records:print('First tangent',TR[:4],TI[:4],flush=True)
        A0,A1,C0,C1=TR.copy(),TI.copy(),CR.copy(),CI.copy()
        assert np.array_equal((TR@Tn)%q,CR) and np.array_equal((-TI@Tn)%q,CI)
        records.append(dict(type=kind,J=J,P=P,tan=np.stack((TR,TI),axis=1).tolist(),log=np.stack((LR,LI),axis=1).tolist()))
    note('Cartier PASS')
    sums={}
    for typ in info['marks']:
        subset=[r['log'] for r in records if r['type']==typ]
        if subset:
            vals=np.sum(np.asarray(subset,dtype=np.int64),axis=0)%q;sums[typ]=(2*vals[:,0]%q).tolist()
    return dict(**info,rows=records,weights=wt,v=sums)

if __name__=='__main__':
    D=-48
    h,m=factor_for(D)[0];assert m==1
    env=setup(D,h,0,0)[:8]
    data=compute(env)
    assert len(data['rows'])==39 and len(data['v']['O'])==228
    print('PASS 39 marked representatives, j values, Wronskian tangent and Cartier. Trace prefix',data['v']['O'][:10])
    (out/'O48_trial.json').write_text(json.dumps(data,separators=(',',':')),encoding='ascii')
