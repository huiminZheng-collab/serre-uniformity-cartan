"""Certificate verification, from exact cusp products to all 15 normalized values.
Run in proof73 with Python -B, no -O. No imports from the reviewed repository.
"""
import sys,json,ctypes as ct
from pathlib import Path
from collections import Counter
import numpy as np
assert sys.byteorder=='little' and __debug__
q=293
p=73
root=Path('evidence/source/level73')
a,b,c=[root/f'serre73_wave{i}' for i in range(1,4)]
def read(path):return json.loads(path.read_bytes())
def V(obj):return np.asarray(obj,dtype='i8')
lib=ct.CDLL('./logs/elim.so')
def solve(A,B=None,need=None):
    if B is None:B=np.empty((len(A),0),dtype='i8')
    n=A.shape[1]
    X=np.ascontiguousarray(np.column_stack((A,B))%q,dtype='i4')
    piv=np.empty(min(X.shape),dtype='i4')
    r=lib.elim(ct.c_void_p(X.ctypes.data),*X.shape,n,ct.c_void_p(piv.ctypes.data))
    if need!=None:assert r==need,(r,need)
    else:assert r==n
    assert not X[r:].any()
    Z=np.zeros((n,B.shape[1]),dtype='i8')
    Z[piv[:r]]=X[:r,n:]
    if B.shape[1]:assert not ((A@Z-B)%q).any()
    return Z
def pack(x):return int.from_bytes(np.asarray(x,dtype='<u4').tobytes(),'little')
def unpack(v,n):return np.frombuffer((v% (1<<(32*n))).to_bytes(4*n,'little'),dtype='<u4').astype('i8')%q
def prod(x,y):
    assert len(x)*(q-1)**2<2**32
    return unpack(pack(x)*pack(y),len(x))
def quot(x,y):
    v=np.array([pow(int(y[0]),-1,q)])
    while len(v)<len(y):
        m=min(2*len(v),len(y))
        t=-prod(y[:m],v);t[0]+=2
        v=prod(t%q,v)
    z=prod(x,v)
    assert np.array_equal(prod(z,y),x)
    return z
def cusp(i):return np.fromfile(f'logs/cusp{i}.bin',dtype='<u2').reshape(228,-1).astype('i8')
def basis(f):
    t=list(map(pack,f))
    return np.stack([unpack(t[i]*t[j],f.shape[1]) for i,j in S])
def mulall(x,G):
    h=pack(x)
    return np.stack([unpack(h*pack(v),len(x)) for v in G])
def pointset():
    pts={}
    def add(tag,z):
        r=V(z)
        if r.ndim==1:r=np.stack((r*pow(int(r[0]),-1,q)%q,r*0),1)
        assert tuple(r[0])==(1,0)
        for v in (r,r*[1,-1]%q):
            k=v.tobytes()
            if k in pts:assert pts[k][0]==tag
            pts[k]=tag,v
    for d in ('-7','-11','-43'):add(d,centres[d]['point'])
    for j,r in read(b/'logs/inners.json')['-31']:add('31',r)
    for d in (8,20):
        for w in read(c/f'packet25/coords{d}.json')['rows']:add(str(d),w['P'])
    for w in read(c/'packet13/coords13.json'):add(str(-w['D']),w['coord'])
    assert Counter(d for d,v in pts.values())=={'-7':1,'-11':1,'-43':1,'31':3,'8':36,'20':76,'51':2,'52':76}
    return [d for d,v in pts.values()],np.stack([v for d,v in pts.values()])
def check_raw():
    W=cusp(1)[:,:1261];G=basis(W)
    solve(W[:,:421].T);solve(G[:,:841].T)
    tags,Z=pointset()
    s=V(raw['s']);t=V(raw['t'])
    assert not (Z.transpose(0,2,1)@np.stack((s,t),1)%q).any()
    f=W[0];ds=s@W%q;k=np.arange(1261)
    wr=(prod(f,k*ds%q)-prod(ds,k*f%q))%q
    cubes=np.stack([prod(W[i],G[j]) for i,j in T])
    wrsol=solve(cubes.T,wr[:,None]).ravel()
    A,B=Z.transpose(2,0,1)
    def product(a,b,i,j):return ((a[:,i]*b[:,j])%q)
    i,j=V(S).T
    U=(product(A,A,i,j)+2*product(B,B,i,j))%q
    L=(product(A,B,i,j)+product(B,A,i,j))%q
    i,j=V(T).T
    x=(A[:,i]*U[:,j]+2*B[:,i]*L[:,j])%q@wrsol%q
    y=(A[:,i]*L[:,j]+B[:,i]*U[:,j])%q@wrsol%q
    assert np.all((x!=0)|(y!=0))
    for name,w in weights.items():
        v=V(raw['co'][name]);h=V([w.get(tag,0) for tag in tags])
        assert not ((U@v-x*h)%q).any() and not ((L@v-y*h)%q).any()
        assert sum(h)==degrees[name]
    print('checked cubic Wronskian and residues, geometric points',len(tags),flush=True)
    for name,r in list(eta.items())+[('shared',raw)]:
        u=V([r['u']]) if r is not raw else V(list(raw['co'].values()))
        if r is not raw:
            z=V(centres[name]['point'])
            assert not (z@V([r['s'],r['t']]).T%q).any()
        D=V(r['s'])@W%q;E=V(r['t'])@W%q
        A1=mulall(D,G).T;A2=mulall(E,G).T
        solve(np.column_stack([A1,A2]),need=1296-228-(196 if r is raw else 1))
        # Certify existence of V, even when the archive supplies only U.
        solve(A1,A2@u.T%q)
        print(name,'common divisor degree',196 if r is raw else 1,flush=True)
def getseries():
    lhs=[];rhs=[];Y={};block=[];low=[];high=[]
    old=np.load('jets/cusps.npy')
    for i in range(1,37):
        W=cusp(i);assert np.array_equal(W[:,:155].T,old[i-1])
        G=basis(W)
        D=den@W%q;N=num@G%q
        Z=np.stack([quot(u,s) for u,s in zip(N,D)])
        assert not ((Z[:,0]*36+V(list(degrees.values())+[1]*5))%q).any()
        ix=np.arange(1,8 if i==11 else 7)
        low.extend(W[:,ix].T);high.extend(W[:,q*ix].T)
        rhs.extend((Z[:,q*ix].T-Z[:,ix].T)%q)
        Y[i]=W[:,:681],G[:,:34],Z[:,:681]
    A=V(low)@C%q;B=V(high)@C%q
    assert np.array_equal(A@V(read(b/'curve/T293.json'))%q,B)
    cor=solve((A-B)%q,V(rhs));assert not (((A-B)@cor-rhs)%q).any()
    print('Cartier equations',len(A),'full rank. all nine corrections unique',flush=True)
    for i,(W,G,Z) in Y.items():Y[i]=(W,G,dict(zip(names,(Z+(C@cor%q).T@W)%q)))
    return Y
def act(k,j,n,t,N):
    if n==1:return Y[k][2][j][t]
    l=n if n!=20 else 2
    def ph(i):return min(i%73,-i%73)
    if n==20:
        x=act(ph(k*37),j,10,2*t,N)
        if t%2==0:x+=2*act(ph(k*2),j,10,t//2,N)
        return (x-3*act(k,j,5,t,N))%q
    if n==10:l=2
    x=act(ph(k*pow(l,-1,73)),j,n//l,t*l,N)
    if t%l==0:x+=l*act(ph(k*l),j,n//l,t//l,N)
    return x%q
def verify():
    cc=read(c/'third_audit/joined_cert.json')
    dc=read(c/'third_audit/distributed_cert.json')
    Z={}
    for name,r in centres.items():
        point=V(r['point']);e=V(r['tangent']);i,j=V(S).T
        p2=point[i]*point[j]%q
        r0=73*(point@C)%q;ix=np.flatnonzero(r0)[0]
        rho=int(e[ix])*pow(int(r0[ix]),-1,q)%q
        assert rho and np.array_equal(e,r0*rho%q)
        out=[];ims=[]
        for n in r['indices']:
            key=name+':'+str(n)
            A=cc[key];B=dc[key]
            x=V(A['lambda_coeff']);u=V(A['num']);l=V(B['x']);v=V(B['u'])
            assert x@point%q==1 and l@point[-len(l):]%q==1
            for k,(W,G,src) in Y.items():
                image=V([act(k,name,n,i,34) for i in range(34)])
                fixed=src[str(n)][:34] if n!=20 else V([act(k,'5',2,i,34) for i in range(34)])+src['rem'][:34]
                assert not (36*image[0]+{2:3,5:6,13:14,20:36}[n])%q
                assert not (36*fixed[0]+{2:38,5:78,13:82,20:164}[n])%q
                both=(fixed-2*image)%q
                assert np.array_equal(prod(x@W[:,:34]%q,both),u@G%q)
                assert np.array_equal(prod(l@W[-len(l):,:25]%q,image[:25]),v@G[:,:25]%q)
            out.append(int(u@p2*rho%q));ims.append(int(v@p2*rho%q))
        print(name,'images',ims,'normalized',out,flush=True)
        Z[name]=out
    Path('evidence/nu.json').write_text(json.dumps(Z))
if __name__=='__main__':
    S,T=read(c/'fixed/powers.json');assert len(S)==648 and len(T)==1068
    C=V(read(b/'curve/basis.json')['C'])
    centres=read(b/'curve/tangents.json');eta=read(c/'third_audit/eta_raw.json')
    raw=read(c/'fixed/raw.json')
    weights={'2':{'-7':2,'8':1},'5':{'20':1,'-11':2},'13':{'52':1,'51':2,'-43':2},'rem':{'20':-1,'31':2}}
    degrees={'2':38,'5':78,'13':82,'rem':-70}
    names=list(weights)+list(eta)
    den=V([raw['s']]*4+[r['s'] for r in eta.values()])
    num=V([raw['co'][i] for i in weights]+[r['u'] for r in eta.values()])
    check_raw()
    Y=getseries()
    verify()
    print('PASS')

