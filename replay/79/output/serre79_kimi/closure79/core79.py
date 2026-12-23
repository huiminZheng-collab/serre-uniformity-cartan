from plans79 import *
import numpy as np
from random import Random
N=3*mdeg+1
dat=read('basis.json');C,A=mat(dat['C']),dat['A']
def lin(v,W):return sum((int(a)*t for a,t in zip(v,W) if a),po([]))
def dot(u,v):return sum(int(a)*int(b) for a,b in zip(u,v))%q
def cols(F,n):
    def r(f):
        v=list(map(int,f.truncate(n).coeffs()));return v+[0]*(n-len(v))
    return mat([r(f) for f in F]).transpose()
def pick(X,idx):return mat([X[j] for j in idx])
def left(A):
    i=piv(A.transpose());assert len(i)==A.ncols()
    return (i,pick(A.tolist(),i).inv())
def solve(M,b):return M[1]*pick(b.tolist(),M[0])
def setup(force=False):
    global W,U,V,R2,R3,P,T
    W=get(1,N)
    assert W==base(1,N) and cols(W,mdeg+1).rank()==h
    def span(H,k,n,d):
        ps=[(i,j) for i in range(k) for j in range(len(H)) if H is not W or i<=j]
        u=[W[i].mul_low(H[j],N) for i,j in ps]
        ind=piv(cols(u,n));note('rank',len(ind),'target',d);assert len(ind)==d
        return [ps[i] for i in ind],[u[i] for i in ind]
    if force or not (here/'powers.json').exists():
        P,U=span(W,10,2*mdeg+1,2*mdeg+1-g)
        T,V=span(U,6,N,3*mdeg+1-g)
        save('powers.json',[P,T])
    else:
        P,T=load('powers.json')
        U=[W[i].mul_low(W[j],N) for i,j in P]
        V=[W[i].mul_low(U[j],N) for i,j in T]
    R2=left(cols(U,2*mdeg+1));R3=left(cols(V,N))
    assert len(P)==2*mdeg+1-g and len(T)==3*mdeg+1-g
    note('M,2M,3M independent',len(W),len(U),len(V))
if __name__=='__main__':setup(True)
