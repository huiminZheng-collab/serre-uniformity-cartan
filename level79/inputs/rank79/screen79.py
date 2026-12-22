from krylov import *
def basis(K,q):
    L=piv(K)
    B=N([[row[j] for j in L] for row in K.tolist()],q)
    J=piv(B.transpose())
    def cut(X):return N([row for i,row in enumerate(X.tolist()) if i in J],q)
    C=cut(B).inv()
    def restrict(X):
        V=X*B
        R=C*cut(V)
        assert B*R==V
        return R
    return B,restrict
def projection(t,l=7):
    B,restrict=basis(mod(obtain(0)+I(d),t),t)
    U=restrict(mod(obtain(l),t))
    H=aux(l)
    J=mod(I(U.ncols()),t)
    R=J
    for i in reversed(range(H.degree())):R=R*U+J*int(H[i]%t)
    Y,block=basis(B*R,t)
    print('ell',l,'q',t,'Fricke+',B.ncols(),'rank',Y.ncols(),flush=True)
    return Y,block
