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
def main(t):
    Y,cut=projection(t)
    if Y.ncols()!=g:
       for l in [2,3,5,11,13]:
        Y,cut=projection(t,l)
        if Y.ncols()==g:break
    assert Y.ncols()==g
    A={}
    for n in (t,2,3,5,7,11,13):
        if not (base/f'matrix{n}.txt').exists():continue
        A[n]=cut(mod(obtain(n),t))
        P0=A[n].charpoly()
        print(n,'trace',int(-P0[g-1]),'det T',int(-P0(0)),'det I-T',int(P0(1)),'disc defect',P0.gcd(P0.derivative()).degree(),flush=True)
        if n==t:(here/f'T{n}_mod.json').write_text(json.dumps(list(map(int,P0.coeffs()))))
    for j in ():
        G=A[7]+j*A[2]
        P0=G.charpoly()
        if not P0.gcd(P0.derivative()).degree():
            print('simple T7 +',j,'T2, factors',[(h.degree(),e) for h,e in P0.factor()[1]],flush=True)
            (here/f'P{t}.json').write_text(json.dumps(list(map(int,P0.coeffs()))))
            break
if __name__=='__main__':
    for t in list(map(int,sys.argv[1:])) or [q]:main(t)
