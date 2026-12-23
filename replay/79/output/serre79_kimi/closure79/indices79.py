from pathlib import Path
from flint import nmod_poly,nmod_mat
from math import isqrt
import json,os
here=Path(__file__).resolve().parent;q=317;g=228;p=79
Z=json.loads((here.parent/'rank79'/'integral79.json').read_bytes())
P=nmod_poly([x%q for x in Z['P']],q);dP=P.derivative();unit,inv,_=dP.xgcd(P);assert unit==1
T={1:nmod_poly([1],q)}
for n in range(2,301):
    if n%p==0:continue
    r=next(i for i in range(2,n+1) if n%i==0)
    if n==r:T[n]=nmod_poly(Z['T'][str(n)],q)*inv%P
    else:T[n]=(T[n//r]*T[r]-(r*T[n//(r*r)] if n%(r*r)==0 else 0))%P
ns=[n for n in range(2,301) if n%p and isqrt(n)**2!=n]
def matrix(L):return nmod_mat([[int(T[n][j]) for j in range(g)] for n in L],q)
R=matrix(ns);r,d=R.rref();assert d==g
rt,d=R.transpose().rref();assert d==g
piv=[]
for i in range(d):piv.append(next(j for j in range(rt.ncols()) if rt[i,j]))
selected=[ns[i] for i in piv];A=matrix(selected);assert A.det()
out=dict(stage='hecke_indices',limit=300,ns=ns,selected=selected,extra=[n for n in ns if n not in selected],pivot_determinant=int(A.det()),coordinates={str(n):list(map(int,T[n].coeffs())) for n in ns})
tmp=here/'hecke_indices.tmp.json';tmp.write_text(json.dumps(out,separators=(',',':')),encoding='ascii');os.replace(tmp,here/'hecke_indices.json')
print('indices',len(ns),'selected',len(selected),'extra',len(out['extra']),'max',max(ns),'det',out['pivot_determinant'],flush=True)
print('PASS full Hecke algebra span',flush=True)
