"""Numerical kernels for level 73. PARI columns transposed back."""
from flint import fmpz_mat as Z,fmpq_mat as Q,nmod_mat as N,nmod_poly as P,fmpz_poly as Poly,fmpq
from pathlib import Path
from math import isqrt
from functools import lru_cache
import sys,json
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).parent.resolve()
base=here/'.'
p=73;q=1000003;g=193;d=450
primes=[n for n in range(2,p) if all(n%j for j in range(2,isqrt(n)+1))]
@lru_cache(None)
def obtain(n):
    f=base/f'matrix{n}.txt'
    e,t=f.read_text().splitlines()
    A=Z(json.loads(t.replace('~',''))).transpose()
    assert e=='1' and A.ncols()==A.nrows()==d
    return A
def I(d):
    h=Z(d,d)
    for i in range(d):h[i,i]=1
    return h
def mod(H,a):return N(H.tolist(),a)
def piv(H):
    B,k=H.rref()
    return [next(j for j in range(B.ncols()) if B[i,j]) for i in range(k)]
def aux(l):
    vals={int(t):Poly(json.loads(v)[::-1]) for t,v in (line.split(' ',1) for line in (base/'old.out').read_text().splitlines())}
    x=Poly([0,1]);a,b=Poly([2]),x
    for _ in range(2,p):a,b=b,x*b-l*a
    return vals[l]*(b-(1+l**(p-1)))
