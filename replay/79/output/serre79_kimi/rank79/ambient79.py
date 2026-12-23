"""Recover the 228-dimensional Fricke-positive new block via simple T7."""
from krylov import *
from flint import fmpq_poly as Qpoly
import hashlib
q=317
def rows(X,J):return Z([row for i,row in enumerate(X.tolist()) if i in J])
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def inputs():return {f:sha(base/f) for f in ['matrix0.txt','matrix7.txt','old79.out']}
def save_block(seed,v,K,J):
    data={'inputs':inputs(),'seed':seed,'v':[int(x) for x in v.entries()],
          'K':[[int(x) for x in row] for row in K.tolist()],'J':J}
    (here/'block79.json').write_text(json.dumps(data,separators=(',',':')))
def load_block():
    data=json.loads((here/'block79.json').read_bytes())
    assert data['inputs']==inputs()
    return data['seed'],Z([[x] for x in data['v']]),Z(data['K']),data['J']
def main():
    F=obtain(0);U=obtain(7);M=F+I(d)
    assert F*F==I(d) and F*U==U*F and sum(F[i,i] for i in range(d))==19
    if (here/'block79.json').exists():
        seed,v,K,J=load_block()
        print('loaded block seed',seed,'rank',len(J),flush=True)
    else:
        Q0=aux(7)
        for seed in range(20):
            u=M*Z([[i*i+1+seed*(i+1)] for i in range(d)])
            v=u
            for i in reversed(range(Q0.degree())):v=U*v+Q0[i]*u
            cols=[];w=v
            for i in range(g):cols.append(w.entries());w=U*w
            K=Z(cols).transpose()
            J=piv(mod(K,q).transpose())
            print('seed',seed,'rank',len(J),flush=True)
            if len(J)==g:break
        assert len(J)==g and F*K==K
        save_block(seed,v,K,J)
        print('block checkpoint saved',flush=True)
    assert len(J)==g and F*K==K
    names=[i for i in primes if i < p]
    missing=[n for n in names if not (base/f'matrix{n}.txt').exists()]
    if missing:
        print('BLOCK_READY missing matrices',missing,flush=True)
        return
    print('tr F',sum(F[i,i] for i in range(d)),'primes',names,flush=True)
    w=v
    for i in range(g):w=U*w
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
    saved=json.loads((here/'P7_mod317.json').read_bytes())
    assert [int(x)%q for x in arr]==saved
    print('T7 Q factors',[(u.degree(),m) for u,m in C0.factor()[1]],flush=True)
    data={'P':arr,'T':{},'aux':{},'separator':7,'projection_prime':317}
    for n,W in zip(names,R[1:]):
        B=(W*C.derivative())%C
        assert B.denom()==1
        G=B.numer()
        data['T'][n]=list(map(int,G.coeffs()))
    out=here/'integral79.json'
    if out.exists():assert json.loads(out.read_bytes())==json.loads(json.dumps(data))
    out.write_text(json.dumps(data,separators=(',',':')))
    print('PASS')
if __name__=='__main__':main()
