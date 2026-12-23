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
def report(n,A,t):
    P0=A.charpoly()
    disc=P0.gcd(P0.derivative()).degree()
    det=int((-1)**g*P0(0));det1=int(P0(1))
    print(n,'degree',P0.degree(),'trace',int(-P0[g-1]),'det T',det,'det I-T',det1,'disc defect',disc,flush=True)
    print(n,'T invertible',det!=0,'I-T invertible',det1!=0,'simple',disc==0,flush=True)
    if n==t:print(n,'q prime to #J(F_q)',det1!=0,flush=True)
    return P0
def main(t):
    Y,cut=projection(t)
    if Y.ncols()!=g:
       for l in [2,3,5,11,13]:
        Y,cut=projection(t,l)
        if Y.ncols()==g:break
    assert Y.ncols()==g
    A={}
    for n in (t,5,7):
        if not (base/f'matrix{n}.txt').exists():continue
        A[n]=cut(mod(obtain(n),t))
        P0=report(n,A[n],t)
        if n==t:(here/f'T{n}_mod.json').write_text(json.dumps(list(map(int,P0.coeffs()))))
if __name__=='__main__':
    for t in list(map(int,sys.argv[1:])) or [317]:main(t)
