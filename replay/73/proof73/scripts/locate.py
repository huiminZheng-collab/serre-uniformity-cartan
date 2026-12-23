"""Python 3, NumPy, little endian. Run from proof73. All products use exact integers."""
from pathlib import Path
from collections import Counter
from itertools import product
import sys,json
import numpy as np
assert __debug__ and sys.byteorder=='little'
one=Path('evidence/source/level73/serre73_wave1')
p=73
K=range(2,36,2)
J={-7:-3375,-11:-32768,-28:16581375,-43:-884736000,-163:-640320**3}
assert all(pow(d,36,p)==72 for d in J)
def units(r,z):
    D={pow(z,i,r):i for i in range(73)}
    assert len(D)==73 and pow(z,73,r)==1
    def H(k):return sum(pow(i,k,p)*D[pow(1-pow(z,i,r),(r-1)//73,r)] for i in range(1,73))%73
    h={k:H(k) for k in K}
    print(r,'H',h)
    return h,H
def load(r,z):
    h,H=units(r,z)
    raw=[l.split(' ',1)[1] for l in Path('evidence/tables.txt').read_text().splitlines() if l.startswith(str(r)+' ')]
    rows={}
    for i,line in enumerate(raw,1):
        j,*w=line.split()
        x=dict(zip(K,map(int,w),strict=True))
        if j.startswith('c'):
            d=int(j[1:])
            assert all(x[k]==(pow(3,-2*k,p)-9)*pow(-5*pow(d,-1,p),k,p)*H(2*k)%p for k in K)
        rows[i]=(j,x)
    assert len(rows)==len({tuple(w.values()) for j,w in rows.values()})
    assert {j for j,w in rows.values() if j.startswith('c')}=={'c'+str(i) for i in range(1,37)}
    assert raw==(one/f'table{r}.txt').read_text().splitlines()
    print(r,'all rows match',len(rows))
    return rows,h
for m in [2,3,5,7]:
    print('multiplier zeros',m,[k for k in K if not (pow(m,-2*k,p)-m*m)%p])
A,u=load(293,16);B,v=load(439,2)
assert all(u.values()) and [k for k in K if not v[k]]==[14]
pairs=list(product(A,B))
for k in [14,2,4]+[k for k in K if k not in (14,2,4)]:
    pairs=[(i,j) for i,j in pairs if (A[i][1][k]*v[k]-B[j][1][k]*u[k])%p==0]
    print('k',k,len(pairs))
assert len(pairs)==len(J)
expected={}
for D,y in J.items():
    [(i,j)]=[(i,j) for i,j in pairs if (str(y%293),str(y%439))==(A[i][0],B[j][0])]
    expected[D]=(i,j)
    print(D,y,y%293,y%439,i,j,y%73,y//73%73)
assert len(set(expected.values()))==5
def hasse(a,b):
    f=[1]
    for _ in range(36):
        g=[0]*(len(f)+3)
        for i,x in enumerate(f):
            g[i]+=x*b;g[i+1]+=x*a;g[i+3]+=x
        f=[i%p for i in g]
    return f
def model(j):
    d=j*pow(1728-j,-1,p*p)%(p*p)
    return 3*d%(p*p),2*d%(p*p)
assert hasse(0,1)[72] and hasse(1,0)[72]
roots=[s for s in range(p) if s not in (0,1728%p) and not hasse(*model(s))[72]]
assert roots==[9,56]
# test reduced Hasse polynomial after clearing the denominator via interpolation on all admissible j
ratio=set()
for j in range(p):
    if j in (0,1728%p,*roots):continue
    poly=(j-9)*(j+17)*(j*j-16*j+8)*(j*j-5*j+9)
    ratio.add(hasse(*model(j))[72]*pow(1728-j,18,p)*pow(poly*j**12,-1,p)%p)
assert len(ratio)==1
print('Hasse polynomial constant',ratio)
def mul(a,b,n,M):
    # digits store least significant degree first, no integer carry
    assert n*(M-1)**2<1<<64
    def pack(x):return int.from_bytes(np.asarray(x,dtype='<u8').tobytes(),'little')
    w=(pack(a)*pack(b))&((1<<(64*n))-1)
    return (np.frombuffer(w.to_bytes(8*n,'little'),dtype='<u8')%np.uint64(M)).astype('i8')
def power(x,k,n,M):
    t=np.array([1])
    while k:
        if k&1:t=mul(t,x,n,M)
        k>>=1
        if k:x=mul(x,x,n,M)
    return t
def recip(x,n):
    A=np.zeros(n,dtype='i8');c=pow(int(x[0]),-1,73);A[0]=c
    for i in range(1,n):
        d=min(i,len(x)-1)
        A[i]=-c*(x[1:d+1]@A[i-d:i][::-1])%73
    return A
keys=[2,4,6,8,10,12]
n=2591
def gam(s,h):
    a,b=model(s+73*h)
    D=np.array([1,0,a,b])
    # H = (1+aX²+bX³)^(-1/2) mod p² by exact powering followed by square check
    M=p*p
    H=power(D,(p**3-1)//2,n,M)
    check=mul(mul(H,H,n,M),D,n,M)
    assert check[0]==1 and not any(check[1:])
    l=[]
    for i,z in enumerate(H):
        m=2*i+1
        if not m%p:
            assert not z%p
            m//=p;z//=p
        l.append(z*pow(m,-1,p)%p)
    l=np.array(l)
    # T Ψ'/Ψ = -8 + 2X f'/f, X=T².
    f=np.array([3,0,6*a,12*b,-a*a])%p
    V=mul(2*f*np.arange(5)%p,recip(f,n),n,p)
    V[0]=(-8)%p
    lp=np.zeros(n,dtype='i8');lp[::73]=l[:len(lp[::73])]
    # -m = 1+(p+1)k-p². Frobenius eliminates the last term.
    U=mul(V,l,n,p);S=mul(l,lp,n,p);S=mul(S,S,n,p)
    G={}
    for k in keys:
        U=mul(U,S,n,p)
        G[k]=int(U[37*(72-k)])
    return G
bad={(s,h):gam(s,h) for s in roots for h in range(73)}
Path('evidence/raw_gamma.json').write_text(json.dumps({f'{s},{h}':w for (s,h),w in bad.items()},indent=1))
saved=json.loads((one/'bad73.json').read_text())
for s in roots:
    b=hasse(*model(s))[71]
    print('shell scaling B at',s,b)
    assert b and all(saved[f'{s},{h}'][str(k)]==pow(b,k,p)*bad[s,h][k]%p for h in range(p) for k in keys)
print('raw G at 56,7',bad[56,7],'saved',saved['56,7'])
def local(rows,r,ix):
    ref=J[-43]
    [w0]=[w for j,w in rows.values() if j==str(ref%r)]
    g0=bad[ref%73,ref//73%73]
    K0=[2,4,6,10]
    assert all(w0[k] and g0[k] for k in K0)
    out=[]
    for i,(j,w) in rows.items():
        for a,f in bad.items():
            for c in range(1,37):
                if (w[2]*g0[2]-w0[2]*f[2]*c**2)%73==0:out.append((i,a,c))
    print('single prime',r,2,len(out))
    for k in K0[1:]:
        out=[(i,a,c) for i,a,c in out if (rows[i][1][k]*g0[k]-w0[k]*bad[a][k]*pow(c,k,p))%73==0]
        print('single prime',r,k,len(out))
    assert len(out)==5
    assert {(i,a) for i,a,c in out}=={(expected[D][ix],(j%73,j//73%73)) for D,j in J.items()}
    print('raw scale candidates',out)
    return {(i,a):c for i,a,c in out}
U=local(A,293,0);V=local(B,439,1)
for D,y in J.items():
    a=(y%73,y//73%73)
    assert U[expected[D][0],a]==V[expected[D][1],a]
print('PASS')

