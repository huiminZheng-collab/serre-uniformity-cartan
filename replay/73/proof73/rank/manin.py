"""Independent integral sparse elimination of all Farey-edge relations."""
from math import gcd
from pathlib import Path
from collections import Counter
assert __debug__
def setup(n):
    p=73
    def pair(i):
        return (1,i) if i<n else ((i-n)*p,1)
    def lbl(c,d):
        assert gcd(gcd(c,d),n)==1
        if c%p: return d*pow(c,-1,n)%n
        return n+(c*pow(d,-1,n)%n)//p
    m=n+n//p
    pivot={}
    def add(u,v,w=1):
        for a,b in v.items():
            u[a]=u.get(a,0)+w*b
            if not u[a]: del u[a]
    def reduce_eq(eq):
        while any(a in pivot for a in eq):
            k=max(a for a in eq if a in pivot)
            add(eq,pivot[k],eq.pop(k))
    def push(*terms):
        row={}
        for a,sg in terms: add(row,{a:sg})
        reduce_eq(row)
        if row:
            g=gcd(*row.values())
            assert g
            row={a:b//g for a,b in row.items()}
            i=max(a for a,b in row.items() if abs(b)==1)
            s=-row.pop(i)
            pivot[i]={a:s*b for a,b in row.items()}
    for i in range(m):
        c,d=pair(i)
        push((i,1),(lbl(-c,d),-1))
        push((i,1),(lbl(d,-c),1))
    for i in range(m):
        c,d=pair(i)
        push((i,1),(lbl(d,-c-d),1),(lbl(-c-d,c),1))
    basis=[i for i in range(m) if i not in pivot]
    ix={a:i for i,a in enumerate(basis)}
    print(n,'dimension',len(basis),flush=True)
    assert len(basis)==(450 if n>p else 6)
    forms=[]
    for i in range(m):
        e={i:1}
        reduce_eq(e)
        forms.append({ix[a]:b for a,b in e.items()})
    for i in range(m):
        c,d=pair(i)
        for row in [[(i,1),(lbl(-c,d),-1)],[(i,1),(lbl(d,-c),1)],[(i,1),(lbl(d,-c-d),1),(lbl(-c-d,c),1)]]:
            e={}
            for a,b in row:add(e,forms[a],b)
            assert not e
    print('max length',max(map(len,forms)),'max coef',max(abs(x) for f in forms for x in f.values()))
    with open(f'logs/edges{n}.txt','w') as out:
        print(n,len(basis),m,file=out)
        for i in basis:
            c,d=pair(i)
            a,b=(0,-1) if c==1 else (1,0)
            assert a*d-b*c==1
            print(a,b,c,d,file=out)
        for f in forms: print(len(f),*(z for ab in f.items() for z in ab),file=out)
if __name__=='__main__':
    for n in (73,5329): setup(n)
