"""Independent reconstruction of raw formal logarithmic derivatives using Newton inverse roots.
Requires python-flint 0.9.0, Python 3.11+. No imports from stored project scripts.
"""
import json,sys
from pathlib import Path
from flint import nmod_poly as Poly
from itertools import product
from collections import Counter,defaultdict
from math import gcd

if not __debug__: raise RuntimeError('Do not disable assertions')
short='--short' in sys.argv
root=Path(__file__).resolve().parent
wave1=root.parents[1]/'serre73_wave1'
wave3=root.parents[1]/'serre73_wave3'
p=73
CM={-7:-3375, -11:-32768, -28:16581375, -43:-884736000, -163:-640320**3}
K=tuple(range(2,36,2))
ref=(56,7)

def curve(j):
    v=j*pow(1728-j,-1,p*p)%(p*p)
    return (3*v,2*v)
def hasse(a,b):
    poly=Poly([b,a,0,1],p)**((p-1)//2)
    return int(poly[p-1]),int(poly[p-2])
def gamma(s,h):
    a,b=curve(s+p*h)
    # z=T^2. Newton step for 1/sqrt(1+a*z^2+b*z^3) over Z/p^2.
    M=p*p
    n=1+(p+1)*(p-1-min(K))//2
    f=Poly([1,0,a,b],M)
    g=Poly([1],M)
    m=1
    while m<n:
        m=min(2*m,n)
        g=(g.mul_low(3-g.mul_low(g,m).mul_low(f,m),m)*pow(2,-1,M)).truncate(m)
    assert g.mul_low(g,n).mul_low(f,n)==1
    coeff=[]
    for i in range(n):
        u=2*i+1
        z=int(g[i])
        v=gcd(u,M)
        assert v in (1,p) and z%v==0
        coeff.append((z//v)*pow(u//v,-1,p)%p)
    ell=Poly(coeff,p)
    # ell^(-m_k) = ell^(1+(p+1)k) mod z^n since ell^(p^2) == 1
    power=ell
    step=ell.pow_trunc(2*(p+1),n)
    # psi_3 = T^-8 * P(T^2), derivative d/dT
    pol=Poly([3,0,6*a,12*b,-a*a],p)
    w=Poly([0,2],p)*pol.derivative()-8*pol
    r=w.mul_low(pol.inverse_series_trunc(n),n)
    values={}
    for k in K:
        t=(p+1)*(p-1-k)//2
        power=power.mul_low(step,t+1)
        values[k]=int(power.mul_low(r,t+1)[t])
    return values
def read(q):
    vals=[]
    for row in (wave1/f'table{q}.txt').read_text().splitlines():
        j,*data=row.split()
        vals.append((j,dict(zip(K,map(int,data),strict=True))))
    assert len(vals)=={293:472,439:784}[q]
    if not short: assert len(vals)==len({tuple(x.values()) for _,x in vals})
    if short:vals=[(j,{k:x[k] for k in (4,8,32)}) for j,x in vals]
    return vals
bad_b={s:c for s in range(p) if s not in {0,1728%p} for t,c in [hasse(*curve(s))] if not t}
assert set(bad_b)=={9,56} and all(bad_b.values())
assert hasse(0,1)[0] and hasse(1,0)[0]
print("B",bad_b)
G={(s,h):gamma(s,h) for s,h in product(bad_b,range(p))}
if not short:
    old=json.loads((wave1/'bad73.json').read_bytes())
    assert len(old)==len(G)
    for (s,h),v in G.items():
        assert all(x==v[int(k)]*pow(bad_b[s],int(k),p)%p for k,x in old[f'{s},{h}'].items())
    print('ref raw',G[ref])
    print('ref scaled',old['56,7'])

if short:print('ref raw 4,8,32',[G[ref][k] for k in (4,8,32)])
for q in ([293] if short else [293,439]):
    rows=read(q)
    # Verify sizes of every j-fibre, including twists, and cusp values.
    z={293:16,439:2}[q]
    logs={pow(z,r,q):r for r in range(p)}
    def H(k):
        return sum(pow(i,k,p)*logs[pow(1-pow(z,i,q),(q-1)//p,q)] for i in range(1,p))%p
    assert {j for j,v in rows if j.startswith('c')}=={f'c{i}' for i in range(1,37)}
    for j,v in rows:
        if j.startswith('c'):
            assert all(v[k]==(pow(3,-2*k,p)-9)*pow(-5*pow(int(j[1:]),-1,p),k,p)*H(2*k)%p for k in [4,8,32])
    count=Counter(j for j,v in rows)
    squares={i*i%q for i in range(1,q)}
    leg=[0]+[1 if i in squares else -1 for i in range(1,q)]
    def number(a,b):
        t=-sum(leg[(x**3+a*x+b)%q] for x in range(q))
        assert 4*q<p*p
        if not t:return 36
        return int(pow(t*t-4,36,p)==p-1)
    for j in range(q):
        if j in (0,1728%q):
            # Average over all coefficient choices, uniformly distributed over twists.
            N=sum(number(0,i) if j==0 else number(i,0) for i in range(1,q))
            assert N==(q-1)*count[str(j)]
        else:
            h=j*pow(1728-j,-1,q)%q
            assert number(3*h,2*h)==count[str(j)]
    print('special j,0 and 1728, cusps',count['0'],count[str(1728%q)],sum(j.startswith('c') for j,v in rows))
    good,=[r for j,r in rows if j==str(CM[-43]%q)]
    keys=[k for k in good if good[k] and G[ref][k]]
    print(q,'reference valid',keys)
    # The ratio c must be the same for all columns. Precompute each right side.
    right={(s,h,c):{k:g[k]*good[k]*pow(c,k,p)%p for k in keys} for (s,h),g in G.items() for c in range(1,p//2+1)}
    left={i:{k:v[k]*G[ref][k]%p for k in keys} for i,(j,v) in enumerate(rows,1)}
    def hits(A):
        rev=defaultdict(list)
        for i,v in left.items():rev[tuple(v[k] for k in A)].append(i)
        return sorted((i,s,h,c) for (s,h,c),v in right.items() for i in rev.get(tuple(v[k] for k in A),()))
    if not short:
        case=hits([2,4,6,10])
        assert len(case)==5
        assert sorted((rows[i-1][0],s,h) for i,s,h,c in case)==sorted((str(j%q),j%p,j//p%p) for j in CM.values())
        print(q,'four columns',case)
        for i,s,h,c in case:
            assert c in (bad_b[s]*pow(bad_b[ref[0]],-1,p)%p,(-bad_b[s]*pow(bad_b[ref[0]],-1,p))%p)
        assert case==hits(keys)

    # Short independent check using 293 only.
    if q==293:
        A=(4,8,32)
        assert all((pow(3,-2*k,p)-9)%p for k in A)
        assert all(v[k] for k in A for v in (good,G[ref]))
        print('readouts at D=-43:',good)
        for k in A: print('zeros',k,sum(not u[k] for u in G.values()),sum(not u[k] for u in left.values()))
        cert=hits(A)
        print('three columns',cert)
        assert len(cert)==10
        if not short:assert {(i,s,h) for i,s,h,c in cert}=={(i,s,h) for i,s,h,c in case}
        # Quotient fourth powers plus two cross-powers. Explicitly branch around zeros.
        image4={pow(c,4,p) for c in range(1,p)}
        assert len(image4)==18
        cands=[(i,b) for i in left for b in G]
        print('candidates',len(cands))
        for k,r in [(8,2),(32,8)]:
            cands=[(i,b) for i,b in cands if (left[i][k]*pow(G[b][4]*good[4],r,p)-
                       pow(left[i][4],r,p)*G[b][k]*good[k])%p==0]
            print('cross',k,len(cands))
        valid=[]
        for i,b in cands:
            u=left[i];g=G[b]
            if g[4]:
                t=u[4]*pow(g[4]*good[4],-1,p)%p
                if t in image4:valid.append((i,*b,t))
            elif not u[4]:
                for t in image4:
                    if all(u[k]==g[k]*good[k]*pow(t,k//4,p)%p for k in A):
                        valid.append((i,*b,t))
        print('4th powers',valid)
        assert sorted(valid)==sorted(set((i,s,h,pow(c,4,p)) for i,s,h,c in cert))
        assert sorted((rows[i-1][0],s,h) for i,s,h,t in valid)==sorted((str(j%q),j%p,j//p%p) for j in CM.values())
        if short:print('PASS only 293, no stored local data');continue
        # Check the orbit intersections using the alternate psi_5 table; 4,8,32 only.
        def symbol(j,v,psi):
            return j,tuple(v[k]*pow(pow(psi,-2*k,p)-psi**2,-1,p)%p for k in A)
        tags=Counter(symbol(j,v,3) for j,v in rows)
        alt=Counter()
        for line in (wave3/'alt5'/'psi5_293.txt').read_text().splitlines():
            j,*vs=line.split()
            alt[symbol(j,dict(zip(K,map(int,vs),strict=True)),5)]+=1
        assert tags==alt
        print('all three alternate-symbol columns verified')
    print(q,'PASS')

