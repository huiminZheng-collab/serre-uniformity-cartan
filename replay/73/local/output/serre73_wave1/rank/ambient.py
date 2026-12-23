"""Recover the Fricke-positive new block via T5 on all 450 integral symbols."""
from krylov import *
from flint import fmpq_poly as Qpoly
def rows(X,J):return Z([row for i,row in enumerate(X.tolist()) if i in J])
def main():
    F=obtain(0);U=obtain(5);M=F+I(d)
    assert F*F==I(d) and F*U==U*F and sum(F[i,i] for i in range(d))==18
    # Auxiliary vector only. The final block is characterized by its T5 polynomial.
    Q0=aux(7)
    G=obtain(7)
    for seed in range(10):
        u=M*Z([[i*i+1+seed*(i+1)] for i in range(d)])
        v=u
        for i in reversed(range(Q0.degree())):v=G*v+Q0[i]*u
        cols=[];w=v
        for i in range(g):cols.append(w.entries());w=U*w
        K=Z(cols).transpose()
        J=piv(mod(K,q).transpose())
        print('seed',seed,'rank',len(J),flush=True)
        if len(J)==g:break
    assert len(J)==g and F*K==K 
    names=[i for i in primes if i < int(sys.argv[1])]
    print('tr F',sum(F[i,i] for i in range(d)),'primes',names,flush=True)
    Y=[w.entries()]
    for n in names:
        A=obtain(n)
        assert A*U==U*A
        Y.append((A*v).entries())
    Y=Z(Y).transpose()
    D=rows(K,J).solve(rows(Y,J))
    assert Q(K)*D==Q(Y)
    print('solved',flush=True)
    R=[Qpoly(row) for row in D.transpose().tolist()]
    C=Qpoly([0]*g+[1])-R[0]
    assert C.denom()==1
    C0=C.numer()
    arr=list(map(int,C0.coeffs()))
    assert C0.resultant(C0.derivative())%q
    assert C0.gcd(aux(5)).degree()==0
    print('T5 Q factors',[(u.degree(),m) for u,m in C0.factor()[1]],flush=True)
    data={'P':arr,'T':{},'aux':{}}
    for n,W in zip(names,R[1:]):
        B=(W*C.derivative())%C
        assert B.denom()==1
        G=B.numer()
        data['T'][n]=list(map(int,G.coeffs()))
    out=here/f'integral{sys.argv[1]}.json'
    if out.exists():assert json.loads(out.read_bytes())==json.loads(json.dumps(data))
    out.write_text(json.dumps(data,separators=(',',':')))
    print('PASS')
if __name__=='__main__':main()
