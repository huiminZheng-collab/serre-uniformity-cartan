"""Stack two CM pairs. Eliminate independent Brandt nuisances for each."""
from test import d, M, B, g, q, load, pivots, fmpz_mat
import json
if not __debug__:raise RuntimeError('enable assertions')
base=d.parents[1]/'codex_p107_angles'/'height107'
def flat(T):return list(map(int,T.entries()))
def rows(T):return [list(map(int,x)) for x in T.tolist()]
T=M(load('S.json'))
assert T==M(load('T2.json'))+3*M(load('T3.json'))
P=T.charpoly()
assert P.gcd(P.derivative()).degree()==0
def kry(i):
    r=M([load('sums_aux.json')[str(-i)]])
    v=[]
    for _ in range(g):v.append(flat(r));r=r*T
    return M(v)
K=kry(19)
Ki=K.inv()
coords={}
for name in ['hecke480.json','hecke.json']:
    a=load(name); assert a['charpoly']==[int(x) for x in P.coeffs()]
    for n,v in a['rows'].items():
        assert len(v)==g
        assert coords.setdefault(int(n),v)==v
A=[];hs=[];Z=[];labels=[]
for i in [11,267]:
    h={}
    for s in (base/f'signed19_{i}.txt').read_text().splitlines():
        n,x,y,z,w=map(int,s.split())
        assert n not in h and (x-2*y+z)%q==w
        h[n]=w
    ns=sorted(n for n in coords if n in h and (i==11 or n<=302))
    Y=kry(i)
    W=M([coords[n] for n in ns])*Y*Ki
    z=[[int(x) for x in B(n).entries()] for n in ns]
    c=pivots(M(z))
    assert len(c)==fmpz_mat(z).rank()==10
    print('pair 19',i,'#rows',len(ns),'log rank',Y.rank(),'Hecke rank',W.rank(),'Brandt cols',c)
    for n,u in zip(ns,z):
        v=[u[j] for j in c]
        Z.append((v+[0]*10) if i==11 else ([0]*10+v))
        labels.append((i,n))
        hs.append([h[n]])
    A+=rows(W)
R=[x+y for x,y in zip(A,Z,strict=True)]
ix=pivots(M(R).transpose())
print('rows',len(R),'Hecke',M(A).rank(),'Brandt',M(Z).rank(),'joint',len(ix),'unused',len(R)-len(ix))
assert len(ix)==g+20
D=M([R[i] for i in ix])
print('det',D.det(),'supplementary pivot labels',[labels[i] for i in ix if labels[i][0]==267])
v=D.solve(M([hs[i] for i in ix]))
assert M(R)*v==M(hs)
u=flat(v)[:g]
for i in range(g-1):u.append(-sum(int(P[j])*u[i+j] for j in range(g))%q)
beta=Ki*M([u[i:i+g] for i in range(g)])*Ki.transpose()
assert beta==beta.transpose() and T*beta==beta*T.transpose()
for m in [2,3,643]:
    C=M(load(f'T{m}.json'))
    assert C*beta==beta*C.transpose()
print('det K',K.det(),'rank beta',beta.rank(),'det beta',beta.det())
assert beta==M(json.loads((base/'beta.json').read_bytes()))
assert u[:g]==json.loads((base/'mixed107.json').read_bytes())['moments']
print('PASS beta from projected signed tables matches prior 433x433 entries')

