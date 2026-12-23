"""Lift points on a modular curve directly via sparse quadrics, in affine parameter f1/f0."""
from chart import *
lib2=ct.CDLL('./solver.so')
L=two/'logs'
pak=read(two/'divisors/packets.json')
def z(v):return np.stack([v,np.zeros_like(v)],axis=-1)
def pairs():
    for D,t in read(C/'tangents.json').items():
        obj=read(L/('ss'+D[1:]+'.json' if D!='-43' else 'logs/-43_61.json'))
        yield int(D),(obj['lift'],0),z(t['point']),z(t['tangent']),z(obj['log'])
    for D,rows in read(L/'inners.json').items():
        for j,P in rows:
            obj=read(L/f'logs/{D}_{j}.json')
            yield int(D),(obj['lift'],0),z(P),z(obj['tan']),z(obj['log'])
    for name in ['log8','log20','jet44_127','jet44_229','jet80_62','jet80_229']:
        obj=read(three/'packet25'/f'{name}.json')
        for r in obj['rows']:yield obj['D'],tuple(obj['lift']),np.array(r['P']),np.array(r['tan']),np.array(r['log'])
    co={(r['D'],tuple(r['j']),tuple(r['axis'])):r['coord'] for r in read(three/'packet13/coords13.json')}
    for name in ['log51_212','log51_243','log52_233']:
        obj=read(three/'packet13'/f'{name}.json')
        for r in obj['records']:
            P=co[obj['D'],tuple(obj['j']),tuple(r['axis'])]
            yield obj['D'],tuple(obj['lift']),np.array(P),np.array(r['tangent']),np.array(r['log'])
phi=mat(L/'phi.json')
Tq=mat(C/'T293.json')
T5=mat(C/'T5.json')
cm=read(two.parents[3]/'height/class.json')
@cache
def weights(u):
    m=q*q
    # Substitute into the first argument, translate second by repeated Horner.
    a,b=u
    y=np.zeros((295,2),dtype=np.int64)
    for r in phi[::-1]:
        v,t=y.T
        y=np.stack([v*a-2*t*b+r,t*a-v*b],1)%m
    R=np.zeros_like(y)
    for h in y[::-1]:
        v,t=R.T
        Z=np.stack([v*a+2*t*b,t*a+v*b],1)
        Z[0]+=h
        Z[1:]+=R[:-1]
        R=Z%m
    assert tuple(R[-1])==(1,0) and not np.any(R[:-1]%q)
    return R[:-1]//q
def prod(x,y): # series [2,n]
    n=x.shape[1]
    return np.array([np.convolve(x[0],y[0])[:n]+2*np.convolve(x[1],y[1])[:n],
                     np.convolve(x[0],y[1])[:n]+np.convolve(x[1],y[0])[:n]])%q
def inv(x):
    a,b=map(int,x[:,0])
    den=pow((a*a-2*b*b)%q,-1,q)
    r=np.array([[a*den%q],[-b*den%q]])
    while r.shape[1]<x.shape[1]:
        n=min(2*r.shape[1],x.shape[1])
        r=np.pad(r,((0,0),(0,n-r.shape[1])))
        y=-prod(x[:,:n],r)
        y[0,0]+=2
        r=prod(y,r)
    return r
def quad(P,R):
    Y=np.zeros((295,2,d),dtype=np.int32)
    Y[0]=P.T
    def jac(v):
        J=(R.reshape(-1,4*d).reshape(-1,4,d)*v[:4][None,:,None]).sum(1)
        J[:,:4]+=R@v
        assert J.shape[1]==228
        return J%q
    A=jac(P[:,0]);E=jac(P[:,1])
    J=np.block([[A,2*E],[E,A]])%q
    assert not np.any(J@Y[0].ravel()%q)
    J=np.vstack([np.eye(2*d,dtype=np.int64)[[0,1,d,d+1]],J])
    L=np.hstack([J,np.eye(J.shape[0],dtype=np.int64)])
    Z,I=reduce(L,2*d)
    assert len(I)==2*d,('rank',len(I))
    K=Z[:2*d,2*d:].astype(np.int64)
    Y[1]=K[:,1].reshape(2,d)
    r=R.reshape(-1,4*d)
    k=len(r)
    left=(-K[:,4:4+k]@r[:,d:]).reshape(2*d,3,d)
    right=(-K[:,4+k:]@r[:,d:]).reshape(2*d,3,d)
    M=np.ascontiguousarray(np.concatenate([left,right],axis=2)%q,dtype=np.int32)
    lib2.expand(ct.c_void_p(M.ctypes.data),ct.c_void_p(Y.ctypes.data))
    assert np.all(Y[2:,:,:2]==0)
    return Y.astype(np.int64).transpose(1,0,2)
def compute(P,u,R,I,W,Num,Den):
    Y=quad(P,R)
    def evalpoly(V):
        # Write sum x^h y_b linear(y), x=y1.
        A=np.zeros((len(V)//648,4*d),dtype=np.int64)
        A[:,I]=V.reshape(-1,648)
        S=(Y@A.reshape(-1,d).T%q).reshape(2,295,-1,4)
        H=np.zeros((2,295),dtype=np.int64)
        for l in reversed(range(S.shape[2])):
            H=prod(H,Y[:,:,1])
            for b in range(4):H+=prod(S[:,:,l,b],Y[:,:,b])
        return H%q
    W1=evalpoly(W)
    for i in range(5):
        D=evalpoly(Den[:,i])
        if np.any(D[:,0]):break
    X=prod(evalpoly(Num[:,i]),inv(D))
    assert np.array_equal(X[:,0],np.array(u)%q)
    X[:,0]=0
    assert np.any(X[:,1])
    # Sum b_m [X^(m-1)] omega/dX = Res sum b_m X^(-m) omega.
    V=np.zeros((2,294),dtype=np.int64)
    for row in weights(u)[::-1]:
        V=prod(V,X[:,:294]);V[:,0]+=row
    # (X/t)^294=(X/t) (X/t)^293.
    U=X[:,1:];T=np.zeros_like(U)
    T[:,::293]=U[:,:2]*np.array([[1],[-1]])
    F=prod(inv(W1[:,:294]),inv(U))
    H=prod(prod(V,F),inv(T))
    def scalar(x):return np.stack([x[0]@Y[0,:294]+2*x[1]@Y[1,:294],x[1]@Y[0,:294]+x[0]@Y[1,:294]])%q@B*p%q
    A=np.zeros_like(H);A[:,0]=F[:,0]
    Cx=inv(W1[:,:294])
    E=np.zeros_like(H);E[:,0]=Cx[:,0]
    Cw=np.zeros_like(H);Cw[:,:q]=Cx[:,:q][:,::-1]
    assert np.array_equal(scalar(Cw),((scalar(E)@Tq)*np.array([[1],[-1]]))%q)
    return scalar(A).T,scalar(H[:,::-1]).T
def run():
    data=np.load('chart.npz')
    args=[data[k] for k in ['R','I','W','N','D']]
    args[0]=args[0].reshape(-1,4,d)
    count=0;done={};out=[];sums={};cent={}
    def conj(a):return a*[1,-1]%q
    for D,u,P,tan,v in pairs():
        assert any((a,b) in (u,(u[0],-u[1]%(q*q))) for a,b in [r['lift'] for r in pak[str(D)]])
        assert list(u) in cm[str(D)]['lifts']
        if P[0,1]==0: P=P*pow(int(P[0,0]),-1,q)%q
        assert tuple(P[0])==(1,0)
        key=tuple(P.ravel())
        if key in done:
            assert np.array_equal(done[key],v)
            continue
        t,l=compute(P,u,*args)
        assert np.array_equal(t,tan),(D,u,'tangent',t[:5],tan[:5])
        assert np.array_equal(l,v),(D,u,'log',l[:5],v[:5])
        done[key]=l;done[tuple(conj(P).ravel())]=conj(l)
        if D in [-43,-31,-83]:
            j=int(u[0]%q);k=j*pow(j-1728,-1,q)%q
            trace=sum({1:-1,q-1:1,0:0}[pow(x**3-3*k*x-2*k,(q-1)//2,q)] for x in range(q))
            assert trace and pow(trace**2-4*q,(p-1)//2,p)==p-1
            rows=[t[:,0]]
            for _ in range(1,g):rows.append(rows[-1]@T5%q)
            note('ordinary',D,j,trace,'det',det(np.stack(rows)))
        if D in [-43,-7,-11,-28,-163]:cent[D]=t[:,0]
        count+=1
        mult=1 if np.array_equal(P,conj(P)) else 2
        if mult==1:assert not np.any(l[:,1])
        sums[D]=(sums.get(D,0)+mult*l[:,0])%q
        out.append([D,u,l.tolist()])
        if count%10==0 or count<14:note('closed',count,'geometric',len(done),'D',D,'u',u,'b294',weights(u)[0].tolist(),'initial',l[:2].tolist())
    assert count==185 and len(done)==356
    Path('verified_logs.json').write_text(json.dumps(out))
    np.savez('traced.npz',**{'v'+str(i):r for i,r in sums.items()},**{'e'+str(i):r for i,r in cent.items()})
    note('PASS all jets',len(done),'geometric x 193')
if __name__=='__main__':run()
