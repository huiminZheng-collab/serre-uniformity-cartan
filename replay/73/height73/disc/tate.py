import numpy as np, json
from ranks import *
def rank(A):
    A=A.copy()%q
    i=0
    for j in range(A.shape[1]):
        if i==len(A):break
        P=np.flatnonzero(A[i:,j])
        if not P.size:continue
        k=i+P[0]
        A[[k,i]]=A[[i,k]]
        A[i]=A[i]*pow(int(A[i,j]),-1,q)%q
        A[i+1:]=(A[i+1:]-A[i+1:,j,None]*A[i])%q
        i+=1
    return i
M=np.loadtxt('tate.log',dtype=np.int64)
assert M.shape==(36+7*g,228)
B=arr(read(c/'basis.json')['C'])
V=M@B%q
A=V[36:36+g]
assert not V[:36].any()
assert rank(M[:36])==35 and det(A)
print('Tate residue rank 35, regular basis leading determinant',det(A))
s=read(root/'serre73_wave1/rank/span73.json')['T']
for i,r in enumerate([2,5,13]):
    k=36+g*(1+2*i)
    U0=(V[k:k+g]+V[k+g:k+2*g])%q
    v=arr(s[str(r)])
    w=np.eye(g,dtype=np.int64)[0]
    K=orb(w)
    assert det(K)
    assert det(A)
    P=orb(v@K%q)
    if r!=13:
        assert np.array_equal(P,K@(T if r==5 else U)%q)
    def solve(A,B):
        C=np.hstack([A,B])
        for i in range(g):
            k=i+np.flatnonzero(C[i:,i])[0]
            C[[k,i]]=C[[i,k]]
            C[i]=C[i]*pow(int(C[i,i]),-1,q)%q
            f=C[:,i].copy();f[i]=0
            C=(C-f[:,None]*C[i])%q
        return C[:,g:]
    Z=solve(K,P)
    assert np.array_equal(A@Z%q,U0)
    print('Tate Hecke',r,'trace',np.trace(Z)%q)
P=arr([i%q for i in read(root/'serre73_wave1/rank/integral73.json')['P']])
assert (P[-1]==1 and len(P)==g+1 and not ((P[:-1]@K+K[-1]@T)%q).any())
def trim(a):
    while a and not a[-1]:a.pop()
    return a
a=list(map(int,P));b1=[i*a[i]%q for i in range(1,len(a))]
while b1:
    while len(a)>=len(b1):
        c0=a[-1]*pow(b1[-1],-1,q)%q
        a=trim(a[:-len(b1)]+[(x-c0*y)%q for x,y in zip(a[-len(b1):],b1)])
    a,b1=b1,a
assert len(a)==1
print('PASS cyclic relation, T5 separable')
