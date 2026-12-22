"""Second independent local computation with psi2, unknown common scale, and a good-place anchor.
Does not read Kimi's local outputs or any calibrated unit constants."""
from pathlib import Path
from flint import nmod_poly as Poly
from collections import defaultdict
from itertools import combinations
if not __debug__:raise RuntimeError("assertions required")
base=Path(__file__).resolve().parent
p=79
S=1728%p
K=(2,4,6,8,10,12)
cm={-4:1728,-8:8000,-11:-32768,-16:287496,-19:-884736,-67:-5280**3,-163:-640320**3}
def model(s,h):
    if s==S:
        # For h != 0 take u=h^(-1), so b^2/(4u^3)=p^2 h mod p^3.
        u=pow(h,-1,p) if h else 1
        a,b=-3*u,2*p*u if h else 0
    else:
        j=s+p*h
        d=1728-j
        a,b=3*j*d,2*j*d*d
    disc=4*a**3+27*b*b
    assert disc%p
    j=1728*4*a**3*pow(disc,-1,p**3)%p**3
    assert j%p==s
    if s==S:assert (j-1728-1728*p*p*h)%p**3==0
    else:assert j//p%p==h
    return a%(p*p),b%(p*p)
def ss(s):
    if s==0:return False
    a,b=model(s,0)
    return not (Poly([b,a,0,1],p)**39)[78]
def values(s,h):
    a,b=model(s,h)
    m0=(p+1)*(p-1-min(K))
    n=m0//2+1
    D=Poly([1,0,a,b],p*p)
    H=Poly([1],p*p);N=1
    while N<n:
        N=min(n,N*2)
        # H is the inverse square root of D, lifted by Newton iteration.
        H=H.mul_low(3-D.mul_low(H.mul_low(H,N),N),N)*pow(2,-1,p*p)
    assert D.mul_low(H.mul_low(H,n),n)==1
    L=[]
    for i in range(n):
        c=int(H[i]);k=2*i+1
        if k%p==0:
            assert c%p==0
            k//=p;c//=p
        assert k%p
        L.append(c*pow(k,-1,p)%p)
    U=Poly(L,p).inverse_series_trunc(n)
    D=Poly([1,0,a,b],p)
    V=D.derivative().left_shift(1).mul_low(D.inverse_series_trunc(n),n)-3
    out=[]
    for k in K:
        m=(p+1)*(p-1-k);r=m//2
        # Frobenius decomposition U^m=U^(m%p)*U(Z^p)^(m//p)
        part=U.pow_trunc(m%p,r+1).mul_low(V,r+1)
        high=U.pow_trunc(m//p,1+r//p)
        out.append(sum(int(high[i])*int(part[r-p*i]) for i in range(1+r//p))%p)
    return tuple(out)
roots=[s for s in range(p) if ss(s)]
assert roots==[15,17,21,64,69]
local={(s,h):values(s,h) for s in roots for h in range(p)}
expected_labels = [tuple(map(int, r.split())) for r in (base/'labels79.txt').read_text(encoding='ascii').splitlines()]
assert [(s,h,*v) for (s,h),v in sorted(local.items())]==expected_labels
def expected(D):
    j=cm[D]
    return (S,0) if D==-4 else (j%p,j//p%p)
print("roots",roots,"parameters",len(local),"relative channels",K,flush=True)
for q in [317,1423]:
    rows=[(a[0],tuple(map(int,a[1:1+len(K)]))) for a in (s.split() for s in (base/f'psi5_{q}.txt').read_text().splitlines())]
    anchor=-67
    ref=local[expected(anchor)]
    [anchor_row]=[v for j,v in rows if j==str(cm[anchor]%q)]
    assert all(anchor_row) and all(ref)
    print(q,'reference',anchor_row,ref,flush=True)
    indices={317:(46,75,105,162,202,216,227),1423:(194,533,690,974,477,1068,428)}[q]
    good=[]
    for idx in indices:
        j,v=rows[idx-1]
        R=tuple(v[r]*ref[r]*pow(anchor_row[r],-1,p)%p for r in range(len(K)))
        assert R[0]
        good.append((idx,j,R))
    # Ignore even the condition that the ratio at k=2 be a square.
    for h in range(2,len(K)+1):
        weighted=[(i,j,b) for i,j,R in good for b,G in local.items() if G[0] and
              all((G[r]*pow(R[0],r+1,p)-R[r]*pow(G[0],r+1,p))%p==0 for r in range(1,h))]
        print(q,'paired rows, weights through',K[h-1],len(weighted))
        if len(weighted)==7:
            assert {(j,b) for i,j,b in weighted}=={(str(y%q),expected(D)) for D,y in cm.items()}
            break
    assert len(weighted)==7
    # Test all small sets of scale-free ratios after the two good-place sieve.
    alternatives=[]
    for width in (1,2,3):
        for W in combinations(range(1,len(K)),width):
            test=[(i,j,b) for i,j,R in good for b,G in local.items() if G[0] and
                 all((G[r]*pow(R[0],r+1,p)-R[r]*pow(G[0],r+1,p))%p==0 for r in W)]
            if sorted(test)==sorted(weighted):alternatives.append([2]+[K[r] for r in W])
        if alternatives:break
    print(q,'small scale-free channel sets',alternatives)
    for i in range(1,len(K)+1):
        Y=defaultdict(list)
        for b,G in local.items():
            for c in range(1,40):
                Y[tuple(G[r]*anchor_row[r]*pow(c,K[r],p)%p for r in range(i))].append((b,c))
        hits=[(idx,j,b,c) for idx,(j,v) in enumerate(rows,1) for b,c in Y.get(tuple(v[r]*ref[r]%p for r in range(i)),())]
        print(q,'through',K[i-1],'count',len(hits))
    print(q,hits[:20],flush=True)
    assert len(hits)==7 and len({i for i,j,b,c in hits})==7
    assert {(j,b) for i,j,b,c in hits}=={(str(y%q),expected(D)) for D,y in cm.items()}
print('PASS relative formal-group sieve')
