"""Good-place-only comparison using new psi5 tables. Standard library. No bad prime data."""
from pathlib import Path
from collections import Counter
if not __debug__:raise RuntimeError("assertions required")
base=Path(__file__).resolve().parent
K=tuple(range(2,38,2))
p=79
cm={-4:1728,-8:8000,-11:-32768,-16:287496,-19:-884736,-67:-5280**3,-163:-640320**3}
assert {d for d in (-3,-4,-7,-8,-11,-12,-16,-19,-27,-28,-43,-67,-163) if pow(d,39,p)==78}==set(cm)
def scalar(m,k):return (pow(m,-2*k,p)-m*m)%p
def table(q,z):
    rows=[]
    for line in (base/f'psi5_{q}.txt').read_text().splitlines():
        j,*v=line.split()
        rows.append((j,dict(zip(K,map(int,v),strict=True))))
    assert len(rows)==len(set(tuple(x.values()) for _,x in rows))=={317:391,1423:1085}[q]
    assert {j for j,w in rows if j.startswith('c')}=={f'c{i}' for i in range(1,40)}
    logz={pow(z,i,q):i for i in range(p)}
    assert len(logz)==p and pow(z,p,q)==1
    H={k:sum(pow(i,k,p)*logz[pow(1-pow(z,i,q),(q-1)//p,q)] for i in range(1,p))%p for k in K}
    assert all(H.values()) and all(scalar(3,k)*scalar(5,k)%p for k in K)
    counts=Counter(int(j) for j,w in rows if not j.startswith('c'))
    print(q,'points',len(rows),'cusps',39,'fibres',sorted(Counter(counts[j] for j in range(q)).items()),'H',[H[k] for k in K])
    return rows,H
A,U=table(317,10)
B,V=table(1423,8)
pairs=[(i,j) for i,(_,a) in enumerate(A) for j,(_,b) in enumerate(B) if (a[2]*V[2]-b[2]*U[2])%p==0]
sizes=[len(A)*len(B),len(pairs)]
for k in K[1:]:
    pairs=[(i,j) for i,j in pairs if (A[i][1][k]*V[k]-B[j][1][k]*U[k])%p==0]
    sizes.append(len(pairs))
    if k==4:short=[(i,j) for i,j in pairs if (A[i][1][8]*V[8]-B[j][1][8]*U[8])%p==0]
print('joint sizes',sizes)
assert sizes==[424235,5364,86]+16*[7]
assert short==pairs
print('PASS k=2,4,8 alone yields the same seven full pairs')
for i,j in pairs:
    ds=[D for D,y in cm.items() if (A[i][0],B[j][0])==(str(y%317),str(y%1423))]
    print(i+1,j+1,A[i][0],B[j][0],ds)
assert len(pairs)==len(cm)
assert {(A[i][0],B[j][0]) for i,j in pairs}=={(str(y%317),str(y%1423)) for y in cm.values()}
assert len({i for i,j in pairs})==len({j for i,j in pairs})==7
print('PASS seven good-place pairs without bad labels')
# Use Kimi table, if available, only now. Returning the row within that table is convenient.
old=base.parent/'serre79_kimi'/'local79'/'table317.txt'
if old.is_file():
    labs={}
    for n,line in enumerate(old.read_text().splitlines(),1):
        j,*v=line.split()
        key=j,tuple(int(x)*scalar(5,k)*pow(scalar(3,k),-1,p)%p for k,x in zip(K,v,strict=True))
        assert key not in labs
        labs[key]=n
    assert {(j,tuple(v.values())) for j,v in A}==set(labs)
    print('PASS all 391*18 psi3 comparisons')
    for i,j in pairs:
        [D]=[d for d,y in cm.items() if (A[i][0],B[j][0])==(str(y%317),str(y%1423))]
        print(D,'Kimi psi3 index (1-based)',labs[A[i][0],tuple(A[i][1].values())])
