from krylov import *
A={n:obtain(n) for n in [0,5,7,317]}
assert A[0]*A[0]==I(d)
assert sum(A[0][i,i] for i in range(d))==19
for i,n in enumerate(A):
    for m in list(A)[i+1:]:
        assert A[n]*A[m]==A[m]*A[n]
        print('commute',n,m,flush=True)
print('Fricke involution, trace 19, dimensions',d,flush=True)
print('PASS')
