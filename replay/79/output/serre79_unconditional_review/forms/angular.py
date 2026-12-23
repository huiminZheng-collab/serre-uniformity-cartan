"""Check 14 angular differential evaluations using explicit conjugated axes, a different solve,
and extra jets. Input consists of previously audited normalized centre jets and cusp bases."""
from pathlib import Path
import json,sys
if not __debug__:raise RuntimeError("enable assertions")
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
out=here.parents[1]
sys.path.insert(0,str(out/'codex_1722/main79'))
from part import m,mat,po,cusp,read,vec
p,q,nu,z=79,317,3,10
def mul(L,R):
    a,b,c,d=L;e,f,g,h=R
    return ((a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p)
def J(b):return (0,pow(b,-1,p),nu*b%p,0)
def M(b,t):return mul(mul((1,0,t,1),J(b)),(1,0,-t,1))
targets=[(b,t,M(b,t)) for b in range(1,40) for t in range(p)]
assert len({min(A,tuple(-x%p for x in A)) for b,t,A in targets})==79*39
def lines(b,r):
    for j,t,A in targets:
        L=mul(J(b),A)
        u=(L[0]+L[3])*pow(2*nu,-1,p)%p
        if min(u,p-u)==r:yield j,t
N=36;train=28
assert 39*train>2*493+80
P=m.source('powers.json')[0]
T=m.source('tangents.json')
expected=json.loads((here.parent/'angles.json').read_bytes())
cs=list(range(39,0,-1))
source={b:read(f'normalized/cusp{b}.json')['jets'] for b in cs}
W={b:cusp(b,N) for b in cs}
def concatenate(fun):
    a=[];e=[]
    for b in cs:
        Z=m.rows(fun(b),N).tolist()
        a+=Z[:train]
        e+=Z[train:]
    return mat(a),mat(e)
R,S=concatenate(lambda b:[W[b][i].mul_low(W[b][j],N) for i,j in P])
L=m.left(R)
for r in (23,26):
    pairs={b:list(lines(b,r)) for b in cs}
    for b,values in pairs.items():
        assert len(values)==80
        assert len([t for j,t in values if j==b])==4 and (b,0) not in values
    for D,d in T.items():
        def eta(b):
            Z=[sum(pow(z,i*t%p,q)*source[j]['center'+D][i] for j,t in pairs[b])%q for i in range(N)]
            f=po([(-2*u)%q for u in Z])
            assert (39*int(f[0])-160)%q==0
            return [f.mul_low(w,N) for w in W[b]]
        A,B=concatenate(eta)
        proj=m.solve(L,A)
        K,dim=(A-R*proj).nullspace()
        assert dim>=186 and A*K==R*proj*K and B*K==S*proj*K
        y=d['point'];y2=[y[i]*y[j]%q for i,j in P]
        den=vec(mat([y])*K); num=vec(mat([y2])*proj*K)
        ef=vec(mat([y])*m.C)
        i=next(i for i,v in enumerate(ef) if v)
        scale=d['tangent'][i]*pow(79*ef[i],-1,q)%q
        u=expected[D]['columns'][str(r)][2]
        assert any(den) and all((scale*a-u*b)%q==0 for a,b in zip(num,den))
        print('r',r,'D',D,'dim',dim,'nu',u,flush=True)
print('PASS 14 angular columns, 28 fit + 8 extra terms at 39 cusps')

