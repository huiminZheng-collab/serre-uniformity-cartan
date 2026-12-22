"""Level 73. Independent comparisons from raw tables. Uses standard library only.
Regenerate inputs via cartan73.py and localize.py (python-flint)."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
from math import prod
import json

if not __debug__:raise RuntimeError('run with assertions')
root=Path(__file__).parent
p=73
cm={-7:-3375,-11:-32768,-28:16581375,-43:-884736000,-163:-640320**3}
assert {d for d in (-3,-4,-7,-8,-11,-12,-16,-19,-27,-28,-43,-67,-163) if pow(d,36,p)==p-1}==set(cm)
K=tuple(range(2,36,2))
def read(q):
    rows=[]
    for r in (root/f'table{q}.txt').read_text().splitlines():
        j,*vs=r.split()
        rows.append((j,dict(zip(K,map(int,vs),strict=True))))
    assert len(rows)==len({tuple(v.values()) for _,v in rows})=={293:472,439:784}[q]
    assert {j for j,v in rows if j.startswith('c')}=={f'c{a}' for a in range(1,37)}
    return rows
def H(q,z):
    assert z!=1 and pow(z,p,q)==1
    logs={pow(z,i,q):i for i in range(p)}
    return {k:sum(pow(i,k,p)*logs[pow(1-pow(z,i,q),(q-1)//p,q)] for i in range(1,p))%p for k in K}
A,B=read(293),read(439)
U,V=H(293,16),H(439,2)
assert all(U.values()) and [k for k in K if V[k]==0]==[14]
print("H293", U, "H439",V)
sel=[j for j,(_,w) in enumerate(B) if not w[14]]
assert len(sel)==13
pairs=list(product(range(len(A)),sel))
assert len(pairs)==6136
for k in (2,4):
    pairs=[(i,j) for i,j in pairs if (A[i][1][k]*V[k]-B[j][1][k]*U[k])%p==0]
    print('after 14 then through',k,len(pairs))
assert len(pairs)==5
ans={}
for i,j in pairs:
    assert all((A[i][1][k]*V[k]-B[j][1][k]*U[k])%p==0 for k in K)
    [(D,y)]=[(D,y) for D,y in cm.items() if (A[i][0],B[j][0])==(str(y%293),str(y%439))]
    ans[D]=(i+1,j+1)
assert set(ans)==set(cm)
print("two good places, row pairs",ans)
# Use a single CM point with singleton j-fibre to remove the unknown local norm scalar.
bad={tuple(map(int,key.split(','))):{int(k):v for k,v in a.items()} for key,a in json.loads((root/'bad73.json').read_bytes()).items()}
assert set(bad)==set(product((9,56),range(p)))
def test(q,rows,idx):
    ref=cm[-43]
    [(i0,r0)]=[(i,w) for i,(j,w) in enumerate(rows) if j==str(ref%q)]
    b0=bad[ref%p,ref//p%p]
    ks=(2,4,6,10)
    assert all(r0[k] and b0[k] for k in ks)
    print(q,'reference raw', [r0[k] for k in ks], 'reference local', [b0[k] for k in ks])
    for m in range(1,len(ks)+1):
        ids=ks[:m]
        T=defaultdict(list)
        for b,a in bad.items():
            for c in range(1,37):
                T[tuple(a[k]*r0[k]*pow(c,k,p)%p for k in ids)].append((b,c))
        ps=[(i+1,b,c) for i,(_,w) in enumerate(rows) for b,c in T.get(tuple(w[k]*b0[k]%p for k in ids),())]
        print(q,ids,len(ps))
    assert len(ps)==5
    assert sorted(ps)==sorted((ans[D][idx],(y%p,y//p%p),1) for D,y in cm.items())
    print(q,ps)
test(293,A,0)
test(439,B,1)
print('PASS')
