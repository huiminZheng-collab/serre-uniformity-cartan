"""Independent level-79 transfer. No labels or tables used to select any survivor."""
from pathlib import Path
from itertools import product
from collections import defaultdict
import sys,json,numpy as np
assert __debug__ and sys.byteorder=='little'
p=79;K=range(2,38,2)
base=Path('evidence/source/level79')
CM={-4:1728,-8:8000,-11:-32768,-16:287496,-19:-96**3,-67:-5280**3,-163:-640320**3}
assert all(pow(D,39,p)==78 for D in CM)
assert pow(5,39,p)==1 and pow(3,39,p)==78
def rows(r,z):
    log={pow(z,i,r):i for i in range(p)}
    assert len(log)==p and pow(z,p,r)==1
    H={k:sum(pow(i,k,p)*log[pow(1-pow(z,i,r),(r-1)//p,r)] for i in range(1,p))%p for k in K}
    print(r,'H',H,flush=True)
    assert all(H.values())
    T=[t.split(' ',1)[1] for t in Path('evidence/good79.txt').read_text().splitlines() if t.startswith(str(r)+' ')]
    if r==317:assert T==(base/'inputs/local79/table317.txt').read_text().splitlines()
    def c(n,k):return (pow(n,-2*k,p)-n*n)%p
    old=(base/f'sieve/psi5_{r}.txt').read_text().splitlines()
    index={x:i for i,x in enumerate(old,1)}
    assert len(index)==len(T)==len(old)
    R={}
    for i,l in enumerate(T,1):
        j,*x=l.split()
        R[i]=(j,dict(zip(K,map(int,x),strict=True)))
        y=[R[i][1][k]*c(5,k)*pow(c(3,k),-1,p)%p for k in K]
        R[i]=(*R[i],index.pop(' '.join([j]+list(map(str,y)))))
    assert not index
    return R,H
A,H=rows(317,10);B,L=rows(1423,8)
pairs=list(product(A,B))
for k in [2,4,8]+[k for k in K if k not in (2,4,8)]:
    pairs=[(i,j) for i,j in pairs if (A[i][1][k]*L[k]-B[j][1][k]*H[k])%p==0]
    print(k,len(pairs),flush=True)
assert len(pairs)==7
def label(y):
    s=y%p
    if s!=1728%p:return (s,y//p%p)
    assert not (y-1728)%(p*p)
    return s,((y-1728)//(p*p))*pow(1728,-1,p)%p
expected={}
for d,y in CM.items():
    [(i,j)]=[(i,j) for i,j in pairs if (A[i][0],B[j][0])==(str(y%317),str(y%1423))]
    print(d,'j',y%317,y%1423,'psi3 rows',i,j,'psi5 rows',A[i][2],B[j][2],label(y),flush=True)
    expected[d]=(i,j)
assert len(set(expected.values()))==7
s0=1728%p
def model(s,h):
    if s==s0:
        u=1 if pow(h,39,p)!=78 else 3
        v=next(r for r in range(p) if not (r*r-u*h)%p)
        return -3*u,2*p*u*v
    j=s+p*h
    d=j*pow(1728-j,-1,p*p)%(p*p)
    return 3*d,2*d
def tr(s):
    a,b=(0,1) if not s else model(s,0)
    return -sum({0:0,1:1,78:-1}[pow(i**3+a*i+b,39,p)] for i in range(p))
S=[s for s in range(p) if tr(s)==0]
print('rational SS roots',S,flush=True)
assert S==[15,17,21,64,69]
def pack(x):return int.from_bytes(np.asarray(x,dtype='<u8').tobytes(),'little')
def unpack(v,n,M):return (np.frombuffer((v&((1<<(64*n))-1)).to_bytes(8*n,'little'),dtype='<u8')%np.uint64(M)).astype('i8')
def mul(x,y,n,M=p):
    assert n*(M-1)**2<2**64
    return unpack(pack(x)*pack(y),n,M)
def power(x,k,n,M):
    t=np.array([1])
    while k:
        if k&1:t=mul(t,x,n,M)
        x=mul(x,x,n,M);k//=2
    return t
def gamma(s,h,ks):
    a,b=model(s,h);n=3041
    D=np.array([1,0,a,b])%(p*p)
    H=power(D,(p**3-1)//2,n,p*p)
    Z=mul(mul(H,H,n,p*p),D,n,p*p)
    assert Z[0]==1 and not Z[1:].any()
    l=[]
    for i,y in enumerate(H):
        m=i*2+1
        if not m%p:
            assert y%p==0
            y//=p;m//=p
        l.append(y*pow(m,-1,p)%p)
    l=np.array(l)
    f=np.array([3,0,6*a,12*b,-a*a])%p
    v=np.zeros(n,dtype='i8')
    for i in range(n):
        j=min(i,4)
        v[i]=((2*i*f[i] if i<=4 else 0)-f[1:j+1]@v[i-j:i][::-1])*53%p
    v[0]=p-8
    w=np.zeros(n,dtype='i8');w[::p]=l[:len(w[::p])]
    U=mul(l,v,n);T=mul(l,w,n);T=mul(T,T,n)
    out={}
    for k in range(2,max(ks)+1,2):
        U=mul(U,T,n)
        if k in ks:out[k]=int(U[40*(78-k)])
    return out
ks=[2,4,6,8,10]
# For each regular family the coefficient is polynomial in h of degree <= k+1.
# Directly evaluate all 395 labels, avoiding any interpolation assumption.
G={}
for s in S:
    for h in range(79):G[s,h]=gamma(s,h,ks)
    print('branch',s,'done',flush=True)
Path('evidence/gamma79.json').write_text(json.dumps({str(u):w for u,w in G.items()}))
ref=-67;b0=label(CM[ref])
for ix,T in enumerate([A,B]):
    W=T[expected[ref][ix]][1]
    assert all(W[k] and G[b0][k] for k in ks)
    for l in range(1,len(ks)+1):
        targets=defaultdict(list)
        for u,g in G.items():
            for x in range(1,40):targets[tuple(W[k]*g[k]*pow(x,k,p)%p for k in ks[:l])].append((u,x))
        out=[(i,u,x) for i,(_,f,_) in T.items() for u,x in targets[tuple(f[k]*G[b0][k]%p for k in ks[:l])]]
        print(ix,ks[:l],len(out),flush=True)
    print(out)
    assert {(i,u) for i,u,x in out}=={(expected[d][ix],label(CM[d])) for d in CM}
print('PASS both good tables and the common-scale match')

