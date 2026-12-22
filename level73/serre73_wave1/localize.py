"""Combine full coarse moduli points at good q with supersingular branches at 73."""
from direct73 import *
from unit73 import bern
from math import factorial
from collections import Counter, defaultdict
from separate73 import fit
if not __debug__: raise RuntimeError("assertions required")

def main():
    ks=(2,4,6,8,10,12)
    C=units(p);B=bern(p)
    assert all(C[k] and (C[k]*(p-1-k)*factorial(p-1-k)+B[p-1-k])%p==0 for k in C)
    assert pow(5,(p-1)//2,p)==p-1
    assert all((P([b,a,0,1],p)**36)[72] for a,b in [(0,1),(1,0)])
    assert {s for s in range(p) if s not in (0,1728%p) and not (P([model(s,0)[1],model(s,0)[0],0,1],p)**36)[72]}==set(SS)
    print('SS',SS, 'CM', J)
    F={k:rho(p,k,C) for k in ks}
    print('local factors',F)
    D={(s,h):gammas(s,h,ks) for s in SS for h in range(p)}
    (d/'bad73.json').write_text(json.dumps({f'{s},{h}':v for (s,h),v in D.items()}),encoding='ascii')
    T={b:{k:w*F[k]%p for k,w in a.items()} for b,a in D.items()}
    X=P([0,1],p)
    pol={s:{k:fit(X,[T[s,h][k] for h in range(p)],k+1) for k in ks} for s in SS}
    for s in SS:print('branch',s,pol[s])
    for q in (293,439):
        if not (d/f'table{q}.txt').exists(): continue
        R=read(q,ks)
        def pairs(I):
            U=defaultdict(list)
            for b in T:U[tuple(T[b][k] for k in I)].append(b)
            return [(i,j,b) for i,(j,u) in R.items() for b in U[tuple(u[k] for k in I)]]
        for n in range(1,len(ks)+1):
            a=pairs(ks[:n])
            print(q,len(R),ks[:n],len(a))
        print(q, 'matched', [(i+1,j,b,T[b]) for i,j,b in a])
        expect=sorted((str(j%q),(j%p,(j//p)%p)) for j in J.values())
        for n in (1,2,3):print(q,n,'minimal', min((len(pairs(kk)),kk) for kk in combinations(ks,n)))
        assert sorted((j,b) for i,j,b in a)==expect
        data={}
        for N,j in J.items():
            [(i,y,b)]=[v for v in a if v[1]==str(j%q)]
            data[N]=dict(row=i+1,j=int(y),branch=b,labels=T[b])
        (d/f"matched{q}.json").write_text(json.dumps(data,indent=1),encoding='utf8')
        for n in (2,3):
            for I in combinations(ks,n):
                if len(pairs(I))!=5:continue
                dist=Counter()
                for j,u in R.values():
                    for s in SS:
                        g=pol[s][I[0]]-u[I[0]]
                        for k in I[1:]:g=g.gcd(pol[s][k]-u[k])
                        dist[g.degree()]+=1
                print('geometric',I,dist)
                if dist=={0:len(R)*2-5,1:5}:break
    print('PASS')
if __name__=='__main__':main()
