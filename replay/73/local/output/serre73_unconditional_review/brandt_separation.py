"""Test separation of the height functional from arbitrary Brandt matrix coefficients.
Inputs are saved Hecke coordinates and Brandt matrices. At all three levels we
read the horizontal sums first, then compare the recovered moments.
No changes to the original records. Requires python-flint.
"""
import json
from functools import cache
from math import isqrt
from pathlib import Path
from flint import fmpz_mat, nmod_mat

root = Path(__file__).resolve().parents[1]
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def read(path):
    return json.loads(path.read_bytes())

def pivots(A):
    M, rank = A.rref()
    return [next(j for j in range(M.ncols()) if M[i,j]) for i in range(rank)]

def finish73(sol,co):
    """Recover beta and the obstructions without archived vertical data or beta."""
    from flint import nmod_poly
    q,g=293,193
    d=root/'serre73_wave2'
    e=root/'serre73_wave3'
    def M(L): return nmod_mat(L,q)
    def mat(name): return M(read(d/'curve'/(name+'.json')))
    def P(X): return nmod_poly(X,q)
    def vector(z): return list(map(int,z.entries()))
    T=mat('T5')
    f=T.charpoly()
    assert f.degree()==g and f.gcd(f.derivative()).degree()==0
    def kry(v):
        rows=[]
        for i in range(g):
            rows.append(vector(v))
            v=v*T
        return M(rows)
    logs={int(k):M([v]) for k,v in read(d/'logs/sums.json').items()}
    base={k:kry(logs[k]) for k in (-43,-31,-83)}
    print('log determinants', [int(A.det()) for A in base.values()])
    beta=[]
    for name,fv in sol.items():
        a,b=[-int(x) for x in name.split('_')]
        h=list(fv)
        for i in range(g-1):
            h.append(-sum(int(f[j])*h[i+j] for j in range(g))%q)
        H=M([h[i:i+g] for i in range(g)])
        U=base[a].inv()*H*base[b].inv().transpose()
        assert U==U.transpose() and T*U==U*T.transpose()
        beta.append(U)
    assert beta[0]==beta[1]==beta[2]
    U=beta[0]
    print('projected height matrix determinant',int(U.det()))
    I=M([[int(i==j) for i in range(g)] for j in range(g)])
    diff=I-mat('T293')
    print('det(I-T293)',int(diff.det()))
    assert int(diff.det())==195
    inv=diff.inv()
    op={2:mat('T2'),5:T}
    key=base[-43]
    for n in (2,5,13,20,293):
        power=P(co[str(n)])%f
        rows=[]
        for _ in range(g):
            coeffs=list(map(int,power.coeffs()))
            rows.append(coeffs+[0]*(g-len(coeffs)))
            power=(power*P([0,1]))%f
        W=M(rows)
        A=key.inv()*W*key
        if n in op: assert op[n]==A
        if n==293: assert mat('T293')==A
        if n==13: op[13]=A
        if n==20: assert A-T==(op[2]*op[2]-3*I)*T
    op[20]=(op[2]*op[2]-3*I)*T
    tr={n:sum(int(C[i,i]) for i in range(g))%q for n,C in op.items()}
    traces={2:-16,5:-33,13:-27,20:-46}
    assert all(tr[i]==v%q for i,v in traces.items())
    for k in (7,11,28,163):
        logs[-k]=M([read(d/f'logs/ss{k}.json')['log']])
    l8=read(e/'packet25/log8.json')['v']
    l20=read(e/'packet25/log20.json')['v']
    l13=read(e/'packet13/sums13.json')
    D={2:2*logs[-7]+M([l8['O']]),
       5:2*logs[-11]+M([l20['O']])+M([l20['Y']]),
       13:2*logs[-43]+2*M([l13['Y-51']])+M([l13['Y-52']])+M([l13['O-52']])}
    D[20]=D[5]*(op[2]-I)+2*logs[-11]+2*logs[-31]
    third=read(e/'third_audit/joined73.json')
    vectors={-7:[17,-77,33],-11:[25,38,-31],-28:[53,44,-50],
             -43:[8,70,-53],-163:[76,90,-91]}
    result={}
    for k,y in read(d/'curve/tangents.json').items():
        a=vectors[int(k)]
        t=M([y['tangent']])
        ns=y['indices']
        assert sum(x*traces[n] for x,n in zip(a,ns,strict=True))==0
        def pair(v): return int((t*U*v.transpose())[0,0])
        H=[pair((D[n]-2*logs[int(k)]*op[n])*inv) for n in ns]
        Q=[pair(t*op[n]) for n in ns]
        L=[(x-y)%q for x,y in zip(third[k]['nu'],H,strict=True)]
        def dot(row): return sum(x*y for x,y in zip(a,row,strict=True))%q
        det=int(M([[tr[i] for i in ns],Q,L]).det())
        assert dot(Q)==0 and dot(L) and det
        print('D',k,'QZ',dot(Q),'LZ',dot(L),'det',det)
        result[k]=(H,Q,dot(L),det)
    assert len(result)==5
    truth=read(e/'fixed/five.json')
    assert result=={k:(v['H'],v['Q'],v['LZ'],v['det']) for k,v in truth.items()}
    print('PASS projected moments to five discs; archived five.json only used for comparison')

def main(p, q, g, here, path):
    here = root / here
    dat = read(root / path)
    if p == 73:
        ns = [i for i in range(2,230) if i%73 and isqrt(i)**2 != i]
        co = dat['T']
    else:
        ns = dat['ns' if p == 79 else 'height_ns_excluding_multiples_of_167']
        co = dat['coordinates']
    assert len(set(ns)) == len(ns) and all(n % p and n % q and isqrt(n)**2!=n for n in ns)
    def M(rows): return nmod_mat(rows,q)
    A = [list(co[str(i)]) for i in ns]
    assert all(len(r) <= g for r in A)
    A = [r+[0]*(g-len(r)) for r in A]
    f = (here/'brandt.out').read_text().splitlines()
    base = {n:fmpz_mat(S) for n,S in (json.loads(t[7:]) for t in f if t.startswith('BRANDT='))}
    h = base[2].nrows()
    Id = fmpz_mat([[int(i==j) for j in range(h)] for i in range(h)])
    for l, b in base.items():
        assert l>=2 and all(l%i for i in range(2,isqrt(l)+1))
        assert all(sum(b[i,j] for i in range(h))==l+1 for j in range(h))
    @cache
    def S(n):
        if n == 1: return Id
        ell = next(l for l in base if n%l == 0)
        m = n//ell
        return base[ell]*S(m)-(ell*S(m//ell) if m%ell==0 else 0*Id)
    B = [[int(u) for u in S(n).entries()] for n in ns]
    col = pivots(M(B))
    assert len(col)==fmpz_mat(B).rank()
    U = [[r[j] for j in col] for r in B]
    combined = [r+v for r,v in zip(A,U)]
    R = M(combined)
    print('level',p,'q',q,'rows',len(ns),'Hecke',M(A).rank(),'Brandt',len(col),
          'joint',R.rank(),'intersection',M(A).rank()+len(col)-R.rank())
    assert M(A).rank()==g
    chosen = pivots(R.transpose())
    if len(chosen)!=g+len(col):
        print('FAIL: cannot eliminate arbitrary Brandt terms on this row set')
        return
    block = M([combined[i] for i in chosen])
    det = int(block.det())
    assert det
    print('Brandt column indices (zero based)',col,'unit determinant',det,
          'last selected index',ns[chosen[-1]],'held out',len(ns)-len(chosen))
    L = block.inv()
    assert L*block==M([[int(i==j) for j in range(len(chosen))] for i in range(len(chosen))])
    # Check all raw columns, including the discarded Brandt columns.
    project = M([[int(L[i,j]) for j in range(len(chosen))] for i in range(g)])
    assert project*M([B[i] for i in chosen]) == M([[0]*(h*h) for _ in range(g)])
    assert project*M([A[i] for i in chosen]) == M([[int(i==j) for j in range(g)] for i in range(g)])
    print('projector PA=I and PB=0 for all',h*h,'raw Brandt columns')
    pairs = {73:['43_31','43_83','31_83'],79:['4_11','4_67','11_67'],
             83:['23_131','23_7','131_7']}[p]
    solutions = {}
    for name in pairs:
        vals = {}
        for line in (here/f'h{name}.out').read_text().splitlines():
            n,x,y,z,r = map(int,line.split())
            assert (x-2*y+z)%q==r and n not in vals
            vals[n] = r
        rhs = M([[vals[n]] for n in ns])
        sol = L*M([[vals[ns[i]]] for i in chosen])
        assert R*sol==rhs
        solutions[name]=[int(sol[i,0]) for i in range(g)]
        assert any(sol[i,0] for i in range(g,len(chosen)))
    # Comparison is deliberately delayed until all three projections have finished.
    if p==73: finish73(solutions,co)
    orig = read(here/'moments.json')
    for name,vec in solutions.items():
        found = [int(z) for z in (M(A)*M([[v] for v in vec])).entries()]
        assert found==[orig[name]['h'][str(n)] for n in ns]
        print('recovered',name,len(found),'moments; first six',found[:6])
    # Reject a one-entry perturbation on a held-out row.
    bad = next(j for j in range(len(ns)) if j not in chosen)
    rhs[bad,0] = (int(rhs[bad,0])+1)%q
    assert R*sol!=rhs
    print('PASS: rejection control, all recovered moments match')

if __name__=='__main__':
    main(73,293,193,'serre73_wave2/height','serre73_wave1/rank/span73.json')
    main(79,317,228,'serre79_kimi/closure79','serre79_kimi/closure79/hecke_indices.json')
    main(83,167,253,'serre83_independent/closure','serre83_independent/closure/hecke_indices_extended.json')
