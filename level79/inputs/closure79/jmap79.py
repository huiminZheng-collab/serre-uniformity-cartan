from plans79 import *
import numpy as np,random
if not __debug__:raise RuntimeError('enable assertions')
A0=89;N=A0+p;target=7*mdeg+1-g
assert c*A0>7*mdeg and c*(A0-1)<7*mdeg
def prod(f,v):
    a=f[v[0]]
    for j in v[1:]:a=a.mul_low(f[j],N)
    return a
def check(R):
    W=R['monomials'];assert all(len(t)==7 and min(t)>=0 and max(t)<h for t in W)
    assert len(W)==len(R['num'])==len(R['den']);nz=0
    for b in range(1,c+1):
        f=get(b,N);P=[prod(f,v) for v in W]
        S=lambda z:sum((x*t for x,t in zip(z,P) if x),po([]))
        D=S(R['den']);U=S(R['num']);assert D.truncate(p).is_zero()
        assert all(int(U[i])==(int(D[p+i])+744*int(D[i]))%q for i in range(A0))
        nz+=int(D[p]!=0)
    assert nz;note('Tate certificate verified, first denominator terms nonzero at',nz,'cusps')
if __name__=='__main__':
    check(load('j0.json'));note('PASS')
