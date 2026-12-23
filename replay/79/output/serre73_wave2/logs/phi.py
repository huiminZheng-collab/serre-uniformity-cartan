"""Construct the classical modular polynomial mod ell^2.
Interpolation uses a small rational approximation. The certificate does not
assume a denominator bound. It tests a long Laurent identity.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from flint import nmod_poly,nmod_mat
from math import isqrt
from pathlib import Path
from time import monotonic
import json,sys
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
start=monotonic()
def note(*v):print(round(monotonic()-start,3),*v,flush=True)
root=Path(__file__).parent.resolve()
def jdelta(p,n):
    m=p*p
    E=[0]*n
    E[0]=1
    for k in range(1,n):
        a=240*k**3%m
        for i in range(k,n,k):E[i]+=a
    D=[1]+[0]*(n-1)
    for a in range(1,isqrt(n)+2):
        for i in (a*(3*a-1)//2,a*(3*a+1)//2):
            if i<n:D[i]=(-1)**a
    J=nmod_poly(E,m).pow_trunc(3,n).mul_low(nmod_poly(D,m).pow_trunc(24,n).inverse_series_trunc(n),n)
    assert list(map(int,J.truncate(4).coeffs()))==[a%m for a in (1,744,196884,21493760)]
    C=J.pow_trunc(p,n)
    cc=[int(C[i])-(int(J[i//p]) if not i%p else 0) for i in range(n)]
    assert all(x%p==0 for x in cc)
    return nmod_poly([int(z) for z in J.coeffs()],p),nmod_poly([x//p for x in cc],p)
def discover(p):
    # C=t^p delta, J=t j.  S(j) delta=G(j)
    d=(p-1)//12+2;D=p+d
    n=D+d+32
    J,C=jdelta(p,n)
    R=[];A=nmod_poly([1],p);t=nmod_poly([0,1],p)
    for i in range(D+1):
        R.append([0]*(D-i)+[int(A[l]) for l in range(n-D+i)])
        A=A.mul_low(J,n)
    A=C
    for i in range(d+1):
        R.append([0]*(d-i)+[int(-A[l]) for l in range(n-d+i)])
        A=A.mul_low(J,n)
    B,r=nmod_mat(R,p).transpose().nullspace()
    note('degree bound',d,'kernel dim',r)
    assert r>=1
    G=nmod_poly([int(B[i,0]) for i in range(D+1)],p)
    S=nmod_poly([int(B[i,0]) for i in range(D+1,D+d+2)],p)
    g=G.gcd(S)
    G=G//g;S=S//g
    a=pow(int(S.leading_coefficient()),-1,p)
    S=S*a;G=G*a
    assert G.degree()<=p+S.degree()
    return G,S
def materialize(p,G,S):
    P=nmod_poly([0,-1]+[0]*(p*p-2)+[1],p)
    R,B=divmod(P*G,S)
    assert B.is_zero() and R.degree()<=p*p+p
    A=[[0]*(p+2) for _ in range(p+2)]
    for i in range(1,p):
        for j in range(p+1):
            A[i][j]=p*int(R[i+j*p])
    for j in range(1,p):
        A[0][j]=A[j][0];A[p][j]=A[j][p]
    A[0][0]=p*int(R[0])
    A[p][p]=p*int(R[p*p+p])
    A[p][0]=A[0][p]=p*((int(R[p])-A[0][1]//p)%p)
    for i in range(p+1):
        for j in range(p+1):
            assert A[i][j]==A[j][i]
    check=[0]*(p*p+p+1)
    for i in range(p+1):
        for j in range(p+1):check[i+j*p]+=A[i][j]//p
    assert nmod_poly(check,p)==R
    A[0][p+1]=A[p+1][0]=1
    A[p][p]=(A[p][p]-1)%(p*p);A[1][1]=(A[1][1]-1)%(p*p)
    return A
def evaluate(G,S,J,p,n):
    # t^D G(j) and t^d S(j) with t=z and J=t*j.
    # D=deg(S)+p. Block sums grouped by powers J^(b*i).
    d=S.degree();D=p+d
    b=isqrt(D)+1
    polys=[(D,G),(d,S)]
    C=np.array([[int(G[i*b+j]) if i*b+j<=e else 0 for j in range(b)] for e,G in polys for i in range(1+e//b)],dtype='float64')
    assert b*(p-1)**2<2**53
    W=np.zeros((b,n),dtype='float64')
    R=nmod_poly([1],p)
    for j in range(b):
        # t^(b-1-j) J^j
        L=list(map(int,R.truncate(n-b+1+j).coeffs()))
        W[j,b-1-j:b-1-j+len(L)]=L
        R=R.mul_low(J,n)
    X=C@W
    del C,W
    t=nmod_poly([0,1],p)
    start_idx=0
    for e,P in polys:
        o=nmod_poly([],p)
        for i in reversed(range(e//b+1)):
            row=X[start_idx+i]
            assert np.all(row==np.rint(row))
            temp=nmod_poly((row.astype(np.int64)%p).tolist(),p)
            if i==e//b:
                shift=b-1-e%b
                assert temp.truncate(shift).is_zero()
                o=temp.right_shift(shift)
                # This loses shift terms. We compute them directly at full precision below.
                if shift:
                    top=nmod_poly([],p)
                    for j in reversed(range(e%b+1)):
                        top=top.mul_low(J,n)+nmod_poly([0]*(e%b-j)+[int(P[i*b+j])],p)
                    # Horner above multiplies J by lower coeffs with the right shifts
                    assert top.truncate(n-shift)==o
                    o=top
            else:
                # tail result t^(e-(i+1)b) G_{>=i+1}(j)
                sh=e-i*b-b+1
                o=o.mul_low(R,n)+temp.left_shift(sh).truncate(n)
        start_idx+=e//b+1
        yield o
def certify(p,G,S):
    d=S.degree()
    n=p*p+p+d+1
    J,C=jdelta(p,n)
    note('j delta ready',n)
    A,B=evaluate(G,S,J,p,n)
    assert B.mul_low(C,n)==A
    note('full Laurent certificate passed',p,n)
def main():
    p=int(sys.argv[1]) if len(sys.argv)>1 else 293
    G,S=discover(p)
    note('reduced degrees',G.degree(),S.degree())
    A=materialize(p,G,S)
    prefix='phi' if p==293 else f'phi{p}'
    (root/(prefix+'.json')).write_text(json.dumps(A,separators=(',',':')))
    (root/(prefix+'_rat.json')).write_text(json.dumps([list(map(int,X.coeffs())) for X in (G,S)]))
    note('table written',p)
    if '--fast' not in sys.argv:certify(p,G,S)
if __name__=='__main__':main()
