"""Rigorous intervals for L'(f,1) at all 193 embeddings. Python-flint/Arb."""
from pathlib import Path
from flint import arb,ctx,fmpq,fmpz_poly
import json,sys
from math import isqrt
if not __debug__:raise RuntimeError("Run without optimization")
folder=Path(__file__).resolve().parent
p=73;q=1000003;dim=193
primes=[n for n in range(2,p) if all(n%j for j in range(2,isqrt(n)+1))]
def parse(cut):
    data=json.loads((folder/f'integral{cut}.json').read_bytes())
    f=fmpz_poly(data['P'])
    assert f.degree()==dim and f.resultant(f.derivative())%q

    h={int(n):row for n,row in data['T'].items() if int(n)<cut}
    assert sorted(h)==[n for n in primes if n<cut] and all(len(row)<=dim for row in h.values())
    h[0]=list(map(int,f.derivative().coeffs()))
    lc,fac=f.factor()
    assert lc==1 and all(m==1 for g,m in fac)
    return sorted((g for g,_ in fac),key=lambda g:g.degree()),h
def evaluate(row,x):
    s=arb(0)
    for c in reversed(row):s=s*x+arb(c)
    return s
def get(x,h,cut):
    a=[None,arb(1)]
    den=evaluate(h[0],x)
    for n in range(2,cut):
        if n in h:a.append(evaluate(h[n],x)/den);continue
        l=next(l for l in h if n%l==0);k=n//l
        a.append(a[l]*a[k]-(l*a[k//l] if k%l==0 else 0))
    assert (a[5]-x).contains(0)
    return a
def certify(facs,h,bits,cut):
    ctx.prec=bits
    c=2*arb.pi()/p
    weights=[None]+[2*(c*n).gamma_upper(0)/n for n in range(1,p)]
    tail=4*(-p*c).exp()/(p*c*(1-(-c).exp()))
    assert tail<arb(16000000)/10**9
    for n in range(cut,p):
        tail+=weights[n]*arb(n).sqrt()*sum(n%j==0 for j in range(1,n+1))
    print('bits',bits,'terms',cut-1,'tail',tail.str(15),flush=True)
    trace=[arb(0) for _ in range(cut)]
    worst=None
    for g in facs:
        roots=g.complex_roots()
        assert len(roots)==g.degree()
        lows=[]
        for root,m in roots:
            assert m==1 and root.imag==0
            a=get(root.real,h,cut)
            for n in range(1,cut):trace[n]+=a[n]
            val=sum(weights[n]*a[n] for n in range(1,cut))
            lows.append((val-tail).lower())
        z=min(lows)
        print('degree',g.degree(),'minimum lower bound >',int((z*10**9).floor().unique_fmpz())/10**9,flush=True)
        if worst is None or z<worst:worst=z
    tr={n:int(trace[n].unique_fmpz()) for n in range(1,cut)}
    print('traces',list(tr.values()))
    print('minimum',worst.str(20),flush=True)
    assert worst>arb(0)/10**9
    print('193/193 verified',flush=True)
if __name__=='__main__':
    cut=int(sys.argv[1])
    f,h=parse(cut)
    for bits in [768,1024]:certify(f,h,bits,cut)
    print('END')
