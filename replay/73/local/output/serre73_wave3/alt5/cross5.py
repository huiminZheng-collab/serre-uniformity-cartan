"""Recompute the joint necessary conditions with the psi5 tables. No psi3 table input here."""
import json
from pathlib import Path
from collections import defaultdict
if not __debug__:raise RuntimeError("assertions required")
base=Path(__file__).resolve().parent
K=tuple(range(2,36,2))
p=73
cm={-7:-3375,-11:-32768,-28:16581375,-43:-884736000,-163:-640320**3}
local={tuple(map(int,key.split(','))):{int(i):v for i,v in values.items()} for key,values in json.loads((base.parent.parent/'serre73_wave1/bad73.json').read_bytes()).items()}
assert set(local)=={(s,h) for s in (9,56) for h in range(p)}
def table(q,z):
    rows=[]
    for line in (base/f'psi5_{q}.txt').read_text().splitlines():
        j,*v=line.split()
        rows.append((j,dict(zip(K,map(int,v),strict=True))))
    assert len(rows)==len(set(tuple(x.values()) for _,x in rows))=={293:472,439:784}[q]
    logz={pow(z,i,q):i for i in range(73)}
    assert len(logz)==p
    H={k:sum(pow(i,k,p)*logz[pow(1-pow(z,i,q),(q-1)//p,q)] for i in range(1,p))%p for k in K}
    return rows,H
A,U=table(293,16)
B,V=table(439,2)
assert all(U.values()) and [k for k in K if not V[k]]==[14]
pairs=[(i,j) for i in range(len(A)) for j,(_,b) in enumerate(B) if not b[14]]
sizes=[len(pairs)]
for k in K:
    pairs=[(i,j) for i,j in pairs if (A[i][1][k]*V[k]-B[j][1][k]*U[k])%p==0]
    sizes.append(len(pairs))
print('joint sizes',sizes)
assert sizes==[6136,86]+16*[5]
found={}
for i,j in pairs:
    [D]=[D for D,y in cm.items() if (A[i][0],B[j][0])==(str(y%293),str(y%439))]
    found[D]=i,j
assert set(found)==set(cm)
for q,rows,col in [(293,A,0),(439,B,1)]:
    [(j0,w0)]=[v for v in rows if v[0]==str(cm[-43]%q)]
    S=(2,4,6,10)
    b0=local[56,7]
    assert all(w0[k]*b0[k]%p for k in S)
    lookup=defaultdict(list)
    for label,v in local.items():
        for c in range(1,37):
            lookup[tuple(w0[k]*v[k]*pow(c,k,p)%p for k in S)].append((label,c))
    hits=[(i,label,c) for i,(_,u) in enumerate(rows) for label,c in lookup.get(tuple(u[k]*b0[k]%p for k in S),())]
    assert sorted(hits)==sorted((found[D][col],(y%p,y//p%p),1) for D,y in cm.items())
for D,y in cm.items():
    i,j=found[D]
    print(D,'psi5 rows (1-based)',i+1,j+1,'bad label',y%p,y//p%p)
print('PASS joint and bad label tests')
