"""Reconstruct beta with one pair of ordinary points. No Brandt or vertical table."""
from pathlib import Path
from flint import fmpz_mat as Z, nmod_mat
from findbasis import count,forms
import json
if not __debug__:raise ValueError("Enable assertions.")
root=Path(__file__).resolve().parent
d=root.parents[1]/'serre79_kimi'/'closure79'
def read(name):return json.loads((d/(name+'.json')).read_bytes())
q=317
g=228
def M(L):return nmod_mat(L,q)
def flat(T):return list(map(int,T.entries()))
def ids(A):
    r,k=A.rref()
    return [next(j for j in range(r.ncols()) if r[i,j])for i in range(k)]
def kry(v):
    w=M([v]); L=[]
    for _ in range(g):
        L.append(flat(w))
        w=w*T
    return M(L)
L=list(forms())+[Z([[4,1,1,-1],[1,6,-2,-2],[1,-2,8,-3],[-1,-2,-3,42]])]
thetas=[]
for G in L:
    assert G==G.transpose() and G.det()==79**2
    for k in (1,2,3):
        assert Z([r[:k]for r in G.tolist()[:k]]).det()>0
    J=G.inv()*79
    assert all(x.denominator==1 for x in J.entries())
    assert all(int(J[i,i])%2==0 and int(G[i,i])%2==0 for i in range(4))
    thetas.append(count(G,300))
assert M([v[1:14]for v in thetas]).rank()==7
hecke=read('hecke_indices')
ns=[n for n in range(2,301)if n%79 and n not in {a*a for a in range(18)}]
assert ns==hecke['ns']
powers=[hecke['coordinates'][str(n)]for n in ns]
A=[row+[0]*(g-len(row))for row in powers]
B=[[th[n]for th in thetas] for n in ns]
full=[a+b for a,b in zip(A,B)]
R=M(full)
ix=ids(R.transpose())
assert len(ix)==g+7
S=M([full[j] for j in ix])
print('level79 theta rank',M(B).rank(),'joint',len(ix),'det',S.det(),'last',ns[ix[-1]],'holdout',len(ns)-len(ix))
P=M(S.inv().tolist()[:g])
assert P*M([B[i]for i in ix])==M([[0]*7 for _ in range(g)])
assert P*M([A[i]for i in ix])==M([[int(i==j)for j in range(g)]for i in range(g)])
T=M(read('T7'));F=T.charpoly()
assert F.degree()==g and F.gcd(F.derivative()).degree()==0
logs=read('sums')
def recover(a,b):
    raw=(root/f'fresh{a}_{b}.txt').read_text().splitlines()
    assert len(raw)==len(ns)
    rhs=[]
    for m,s in zip(ns,raw):
        n,x,y,z,r=map(int,s.split());assert m==n and (x-2*y+z)%q==r
        rhs.append([r])
    X=S.solve(M([rhs[i] for i in ix]))
    assert R*X==M(rhs)
    m=flat(X)[:g]
    assert flat(P*M([rhs[i] for i in ix]))==m
    for i in range(g-1):m.append((-sum(m[i+j]*int(F[j])for j in range(g)))%q)
    H=M([m[i:i+g]for i in range(g)])
    Ka=kry(logs[str(-a)]); Kb=kry(logs[str(-b)])
    U=Ka.inv()*H*Kb.inv().transpose()
    assert U==U.transpose() and T*U==U*T.transpose()
    assert Ka*U*Kb.transpose()==H
    print('pair',a,b,'log det',Ka.det(),Kb.det(),'beta rank',U.rank(),'beta det',U.det(),'theta correction',flat(X)[g:])
    return U
U=recover(11,67)
for n in (2,3,317):
    X=M(read('T'+str(n)))
    assert X*U==U*X.transpose()
print('primary pair complete before any comparison')
assert U==recover(4,11)==recover(4,67)
assert U==M(read('beta'))
for pair in ['11_67','4_11','4_67']:
    assert (root/f'fresh{pair}.txt').read_text().splitlines()==(d/f'h{pair}.out').read_text().splitlines()
print('PASS 3x(280x3) horizontal entries and',g*g,'beta entries agree with archived data')

