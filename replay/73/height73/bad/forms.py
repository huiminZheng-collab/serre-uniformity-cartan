"""From exact Tate expansions to the fifteen normalized differentials.
Reads the submitted unnormalized sections and checks their divisors, then
solves again for Cartier and verifies the global quotient identities."""
import json,ctypes,math
from pathlib import Path
import numpy as np
q=293;p=73
base=Path('../source/level73')
s2=base/'serre73_wave2';s3=base/'serre73_wave3'
def read(f):return json.loads(f.read_text())
def arr(v):return np.asarray(v,dtype=np.int64)
lib=ctypes.CDLL('./linear.so')
ptr=ctypes.c_void_p
lib.eliminate.argtypes=[ptr,ctypes.c_int,ctypes.c_int,ctypes.c_int,ptr,ctypes.c_int]
def elim(a,w=None,back=False):
    a=np.array(a%q,dtype=np.int32,order='C')
    h,k=a.shape;P=np.zeros(k,dtype=np.int32)
    n=lib.eliminate(a.ctypes.data,h,k,w or k,P.ctypes.data,int(back))
    return a,P[:n]
def rank(a):return len(elim(a)[1])
def sol(a,b):
    v=a.shape[1]
    m,P=elim(np.hstack((a,b)),v,True)
    assert len(P)==v and not np.any(m[v:,v:])
    x=arr(m[:v,v:])
    assert np.array_equal(a@x%q,b%q)
    return x
def mul(f,h,n):
    # nonnegative or signed integer operations, exact binary64, no FFT
    return (np.convolve(f[:n].astype(float),h[:n].astype(float))[:n].astype(np.int64)%q)
def div(f,h):
    n=len(f);a=pow(int(h[0]),-1,q);b=np.zeros(n,dtype=np.int64)
    for j in range(n):b[j]=(f[j]-h[1:j+1]@b[:j][::-1])*a%q
    assert np.array_equal(mul(h,b,n),f)
    return b
def poly(f,g):
    a,b=f;c,d=g
    return (a*c+2*b*d)%q,(a*d+b*c)%q
def row(r):
    z=arr(r)
    a,b=(z.T if z.ndim==2 else (z,np.zeros_like(z)))
    j=next(i for i,x in enumerate(a+b) if x)
    u,v=map(int,[a[j],b[j]])
    inv=pow(u*u-2*v*v,-1,q)
    return poly((a,b),((u*inv)%q,(-v*inv)%q))
def supports():
    out={}
    def add(r,name):
        a,b=row(r)
        for c in [b,-b%q]:
            k=(tuple(a),tuple(c))
            if k in out:assert out[k]==name
            out[k]=name
    for i in ('-7','-11','-43'):add(Y[i]['point'],i)
    for _,r in read(s2/'logs/inners.json')['-31']:add(r,'31')
    for i in ('8','20'):
        for r in read(s3/f'packet25/coords{i}.json')['rows']:add(r['P'],i)
    for r in read(s3/'packet13/coords13.json'):add(r['coord'],str(-r['D']))
    a,b=arr(list(out)).transpose(1,0,2)
    assert len(a)==196
    return (a,b),list(out.values())
def eval2(z,L):
    return poly(tuple(x[:,P[:,0]] for x in z),tuple(x[:,P[:,1]] for x in z))
def eval3(z,U):
    return poly(tuple(x[:,R[:,0]] for x in z),tuple(x[:,R[:,1]] for x in U))
def val(z,w):return arr([x@w%q for x in z])
def inputs():
    n=1261;W=arr(Cusps[0,:,:n])
    U=arr([mul(W[i],W[j],n) for i,j in P])
    V=arr([mul(W[i],U[j],n) for i,j in R])
    assert [rank(a) for a in (W[:,:421],U[:,:841],V)]==[228,648,1068]
    print('Tate ranks 228 648 1068',flush=True)
    z,labels=supports()
    z2=eval2(z,P);z3=eval3(z,z2)
    r=read(s3/'fixed/raw.json')
    s,t=arr(r['s']),arr(r['t'])
    assert not val(z,s).any() and not val(z,t).any()
    sf,tf=s@W%q,t@W%q
    S=arr([mul(sf,u,n) for u in U]).T
    T=arr([mul(tf,u,n) for u in U]).T
    assert 1296-rank(np.hstack((S,T)))==424
    coeff=arr(list(r['co'].values())).T
    sol(S,T@coeff%q)
    assert np.all(z[0][:,0]==1) and not z[1][:,0].any()
    theta=np.arange(n)
    w=sol(V.T,((mul(sf*theta%q,W[0],n)-mul(sf,W[0]*theta%q,n))%q)[:,None])
    D=val(z3,w)
    assert (D[0]+D[1]).all()
    weights={'2':{'-7':2,'8':1},'5':{'-11':2,'20':1},'13':{'-43':2,'52':1,'51':2},'rem':{'20':-1,'31':2}}
    target=arr([[weights[key].get(i,0) for key in r['co']] for i in labels])
    assert np.array_equal(val(z2,coeff),D*target%q)
    print('424 base kernel, 196 simple base points, 4 x 196 residue tests',flush=True)
    raw=read(s3/'third_audit/eta_raw.json')
    for name,w in raw.items():
        y=arr(Y[name]['point']);a,b=arr(w['s']),arr(w['t'])
        assert (y@a)%q==(y@b)%q==0
        u=a@W%q;v=b@W%q
        eq=arr([mul(u,f,n) for f in U]+[mul(v,f,n) for f in U])
        assert 1296-rank(eq)==229
        assert np.array_equal(mul(v,arr(w['u'])@U%q,n),mul(u,arr(w['v'])@U%q,n))
    for k,x in r['co'].items():raw[k]={'s':s,'u':x}
    print('single point checks 5 x 229',flush=True)
    return raw
def J(b):return min(b%73,(-b)%73)-1
def hecke(B,b,k,m):
    return sum(a*B[J(b*a*pow(m//a,-1,p)),:,k//a*(m//a)] for a in range(1,math.gcd(k,m)+1) if k%a==m%a==0)%q
def main():
    raw=inputs()
    names=list(raw)
    assert names==['-7','-11','-28','-43','-163','2','5','13','rem']
    s=arr([r['s'] for r in raw.values()])
    u=arr([r['u'] for r in raw.values()])
    assert np.array_equal(arr(Cusps[:,:,0]),arr(B['A'])) and rank(arr(B['A']))==35
    assert not np.any(arr(B['A'])@C%q) and rank(C)==193
    L=[];A=[];D=[];H=[];U=[]
    for i in range(36):
        n=2052
        F=arr(Cusps[i])
        U2=arr([mul(F[a],F[b],n) for a,b in P])
        val=arr([div(x,y) for x,y in zip(u@U2%q,s@F%q)])
        assert not np.any((36*val[:,0]+arr([1]*5+[38,78,82,-70]))%q)
        H.append(val[:,:661]);U.append(U2[:,:34])
        L.extend(F[:,1:8].T);A.extend(F[:,293::293].T)
        D.extend((val[:,293::293]-val[:,1:8]).T)
    X=arr(L)@C%q;Z=arr(A)@C%q
    assert rank(X.reshape(36,7,193)[:,:6].reshape(-1,193))==192
    assert rank(X)==rank(X-Z)==rank(Z)==193
    act=sol(X,Z)
    assert np.array_equal(act,arr(read(s2/'curve/T293.json')))
    adjust=C@sol(X-Z,arr(D))%q
    H=(arr(H)+adjust.T@arr(Cusps[:,:,:661]))%q
    print('Cartier 6 rows each rank 192, 7 rows each rank 193, all 252 checked',flush=True)
    op={};v=arr(Y['-43']['tangent'])
    T=arr(read(s2/'curve/T5.json'))
    orb=[]
    for _ in range(193):orb.append(v);v=v@T%q
    orb=arr(orb)
    assert rank(orb)==193
    span=read(base/'serre73_wave1/rank/span73.json')['T']
    def divisors(n):return [a for a in range(1,n+1) if n%a==0]
    # Check all Hecke coordinates at once via a cyclic row. Each T_n commutes with T5.
    V=sol(X.T[:,elim(X.T)[1]],orb[0,:,None])
    ii=elim(X.T)[1]
    # direct T_5 matrix before using cyclicity
    for m in [5,2,3]:
        W=arr([hecke(Cusps,b,k,m) for b in range(1,37) for k in range(1,8)])@C%q
        assert np.array_equal(sol(X,W),arr(read(s2/f'curve/T{m}.json')))
    for m in range(2,230):
        if m%73==0 or math.isqrt(m)**2==m:continue
        W=arr([hecke(Cusps,h//7+1,h%7+1,m) for h in ii])%q
        check=(V[:,0]@W%q)@C%q
        assert np.array_equal(check,arr(span[str(m)])@orb%q),m
    print('211 Hecke coordinates checked from cusps, including composite indices',flush=True)
    cert=read(s3/'third_audit/joined_cert.json')
    U=arr(U)
    result={}
    for tag in Y:
        h=Y[tag];a=arr(h['point']);e=arr(h['tangent']);r=p*a@C%q
        k=np.flatnonzero(r)[0];rho=int(e[k])*pow(int(r[k]),-1,q)%q
        assert rho and np.array_equal(r*rho%q,e)
        result[tag]=[]
        for m in h['indices']:
            f=cert[tag+':'+str(m)]
            lam,num=arr(f['lambda_coeff']),arr(f['num'])
            assert lam@a%q==1
            for j in range(36):
                ls=lam@arr(Cusps[j,:,:34])%q
                def at(i):
                    image=hecke(H,j+1,i,m)[names.index(tag)]
                    if m==20:
                        image-=hecke(H,j+1,i,5)[names.index(tag)]
                        fix=hecke(H,j+1,i,2)[names.index('5')]+H[j,-1,i]
                    else:fix=H[j,names.index(str(m)),i]
                    return (fix-2*image)%q
                assert np.array_equal(mul(ls,arr([at(i) for i in range(34)]),34),num@U[j]%q)
            value=int(rho*(num@(a[P[:,0]]*a[P[:,1]]%q))%q)
            assert f['value']==value
            result[tag].append(value)
        print(tag,'rho',rho,'nu',result[tag])
    Path('nu.json').write_text(json.dumps(result))
    print('PASS 15 x 1224 coefficient checks')
B=read(s2/'curve/basis.json');C=arr(B['C'])
Y=read(s2/'curve/tangents.json')
P,R=map(arr,read(s3/'fixed/powers.json'))
if __name__=='__main__':
    Cusps=arr(np.fromfile('cusps.bin',dtype='<u2').reshape(36,228,2052))
    main()
