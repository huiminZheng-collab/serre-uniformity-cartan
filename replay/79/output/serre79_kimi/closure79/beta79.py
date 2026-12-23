from pathlib import Path
from functools import cache
from flint import fmpz_mat as Z,nmod_mat
from math import isqrt
import json,os
if not __debug__:raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent;p,q,g=79,317,228
def get(t):return json.loads(Path(t).read_bytes())
def save(name,obj):
    tmp=here/(name+'.tmp');tmp.write_text(json.dumps(obj,separators=(',',':')),encoding='ascii');os.replace(tmp,here/name)
def mat(y):return nmod_mat(y,q)
def row(r):return list(map(int,r.entries()))
def tab(t):return [list(map(int,v)) for v in t.tolist()]
def matI(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def phi(r):return (pow(r,q-1,q*q)-1)//q
q79=phi(p)
lines=(here/'brandt.out').read_text().splitlines();assert lines[-1]=='DONE'
weights=json.loads(next(t.split('=',1)[1] for t in lines if t.startswith('E=')))
assert len(weights)==7 and sorted(weights)==[1,1,1,1,1,1,2]
B={n:Z(m) for n,m in (json.loads(t.split('=')[1]) for t in lines if t.startswith('BRANDT='))}
E=Z(matI(7))
for i,w in enumerate(weights):E[i,i]=w
for l,x in B.items():
    rows=tab(x)
    assert x.transpose()*E==E*x and all(sum(rows[i][j] for i in range(7))==l+1 for j in range(7)) and x*B[2]==B[2]*x
Id=Z(matI(7))
@cache
def brandt(m):
    if m==1:return Id
    if m in B:return B[m]
    l=next(i for i in B if m%i==0);n=m//l
    return B[l]*brandt(n)-(0*Id if n%l else l*brandt(n//l))
cm={-a:Z([u]).transpose() for a,u in (json.loads(t.split('=')[1]) for t in lines if t.startswith('CM='))}
v={a:((q+1)*Id-B[q])*x for a,x in cm.items()}
u=E.inv()*Z([[1] for _ in range(7)])
I=12*u*u.transpose()-(p-1)*E.inv()
for t in v.values():
    assert sum(row(t))==0 and I*E*t==(1-p)*t
vertical_factor=q79*pow(p-1,-1,q)%q
def vertical(a,b,n):return int((v[a].transpose()*E*brandt(n)*v[b])[0,0])*vertical_factor%q
T=mat(get(here/'T7.json'));P=T.charpoly();assert P.degree()==g and P.gcd(P.derivative())==1
S=get(here/'hecke_indices.json');ns=S['ns'];pick=S['selected'];assert len(pick)==g and set(pick)<=set(ns)
def coords(L):return mat([[int(S['coordinates'][str(n)][j]) if j<len(S['coordinates'][str(n)]) else 0 for j in range(g)] for n in L])
A=coords(pick);allrows=coords(ns);assert A.det()
def kry(x):
    r=mat([x]);rr=[]
    for _ in range(g):rr.append(row(r));r=r*T
    return mat(rr)
V={-int(a):kry(z) for a,z in get(here/'sums.json').items()};invs={a:t.inv() for a,t in V.items()}
def main():
    print('indices',len(ns),'extra',len(S['extra']),'det',A.det(),'vertical factor',vertical_factor,flush=True)
    beta=[];raw={}
    for a,b in [(4,11),(4,67),(11,67)]:
        hor={}
        for s0 in (here/f'h{a}_{b}.out').read_text().splitlines():
            n,x,y,z,r=map(int,s0.split());assert n not in hor and r==(x-2*y+z)%q;hor[n]=r
        assert list(hor)==ns
        h={n:(hor[n]+vertical(a,b,n))%q for n in ns}
        m=A.solve(mat([[h[n]] for n in pick]));test=row(allrows*m)
        errs=[(n,h[n],t) for n,t in zip(ns,test) if h[n]!=t]
        print('pair',a,b,'extra mismatches',errs,flush=True);assert not errs
        f=row(m)
        for _ in range(g-1):f.append(-sum(int(P[j])*y for j,y in enumerate(f[-g:]))%q)
        H=mat([f[i:i+g] for i in range(g)]);U=invs[a]*H*invs[b].transpose()
        assert V[a]*U*V[b].transpose()==H and U==U.transpose() and T*U==U*T.transpose()
        print('rank H,beta det,initial',H.rank(),U.rank(),U.det(),tab(U)[0][:6],flush=True)
        raw[f'{a}_{b}']={'h':h,'powers':f};beta.append(U)
    assert all(x==beta[0] for x in beta)
    for l in (2,3,7,317):
        Y=mat(get(here/f'T{l}.json'));assert Y*beta[0]==beta[0]*Y.transpose()
    save('moments.json',raw);save('beta.json',tab(beta[0]))
    save('stage_beta.json',dict(stage='height_matrix',pairs=[(4,11),(4,67),(11,67)],rank=beta[0].rank(),determinant=int(beta[0].det()),vertical_factor=vertical_factor,entries=g*g))
    print('PASS 3 reconstructions, all entries agree',g*g,flush=True)
if __name__=='__main__':main()
