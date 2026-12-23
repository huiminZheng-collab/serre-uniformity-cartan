"""Verify the modular polynomial via j=1728 E4^3/(E4^3-E6^2) and exact GMP convolution."""
from check_basis import *
import ctypes as ct
lib=ct.CDLL('./poly.so')
L=two/'logs'
phi=mat(L/'phi.json')
G,S=[np.array(a,dtype=np.int64) for a in read(L/'phi_rat.json')]
m=q*q
assert np.array_equal(phi,phi.T) and (phi> -1).all() and (phi<m).all() and phi.shape==(295,295)
R=phi.copy()
R[294,0]-=1
R[0,294]-=1
R[q,q]+=1
R[1,1]+=1
assert not np.any(R%q) and not np.any(R[-1,:])
R=(R//q)%q
coef=np.zeros(m+q+1,dtype=np.int64)
for i in range(q+1):coef[i:i+m+1:q]+=R[i,:q+1]
rhs=np.zeros(m+q+len(S),dtype=np.int64)
rhs[m:m+len(G)]+=G
rhs[1:1+len(G)]-=G
assert not np.any((np.convolve(coef,S)-rhs)%q)
print('verified symmetric rational expansion',len(G)-1,len(S)-1,flush=True)
n=m+q+len(S)
assert n==86167 and (n+1)*(m-1)**2<2**63
def prod(x,y,mod=m):
    assert len(x)==len(y)<=n+1
    x=np.ascontiguousarray(x%mod,dtype=np.int64)
    y=np.ascontiguousarray(y%mod,dtype=np.int64)
    z=np.zeros_like(y);ptr=ct.c_void_p
    lib.product(ptr(x.ctypes.data),ptr(y.ctypes.data),len(x),ptr(z.ctypes.data))
    return z%mod
e4=np.zeros(n+1,dtype=np.int64);e6=e4.copy()
e4[0]=e6[0]=1
for i in range(1,n+1):
    e4[i::i]+=240*pow(i,3,m)%m
    e6[i::i]+=(-504)*pow(i,5,m)%m
E=prod(e4,prod(e4,e4))
D=(E-prod(e6,e6))*pow(1728,-1,m)%m
assert tuple(D[:2])==(0,1)
D=D[1:]
B=np.ones(1,dtype=np.int64)
while len(B)<n:
    a=min(n,2*len(B));B=np.pad(B,(0,a-len(B)))
    V=-prod(D[:a],B);V[0]+=2
    B=prod(B,V)
J=prod(E[:-1],B)
assert np.array_equal(prod(D,J),E[:-1]) and list(J[:4])==[u%m for u in [1,744,196884,21493760]]
Y=J
for b in bin(q)[3:]:
    Y=prod(Y,Y)
    if b=='1':Y=prod(Y,J)
Y[::q]-=J[:len(Y[::q])]
assert not np.any(Y%q)
C=(Y//q)%q
print('Kronecker series terms',n,flush=True)
# Giant and baby powers of J. Shift for each monomial is relative to block endpoint.
def ev(f,D):
    assert len(f)<=D+1
    f=np.pad(f,(0,D+1-len(f)))
    out=np.zeros(n,dtype=np.int64)
    for k in reversed(range(0,D+1,b)):
        if k//b<D//b:out=prod(out,P[b],q)
        for i,c in enumerate(f[k:k+b]):
            h=D-k-i
            out[h:]+=c*P[i][:n-h]
        out%=q
    return out
b=18
P=[np.zeros(n,dtype=np.int64)];P[0][0]=1
for i in range(b):P.append(prod(P[-1],J,q))
assert np.array_equal(prod(C,ev(S,len(S)-1),q),ev(G,len(S)-1+q))
print('PASS 86167 Tate coefficients, Phi293 mod 85849')
