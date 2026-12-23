"""Find missing directions before computing heights, using only log vectors and a cyclic Hecke operator."""
import json
from pathlib import Path
from itertools import combinations
from flint import nmod_mat, nmod_poly

if not __debug__:
    raise RuntimeError("run without -O")
root = Path(__file__).resolve().parents[1]

def check(p,q,path,op,files,anchor,edges,extra=()):
    d=root/path
    def load(name): return json.loads((d/(name+'.json')).read_bytes())
    def M(a): return nmod_mat(a,q)
    def poly(v): return nmod_poly(v,q)
    def entries(t): return list(map(int,t.entries()))
    T=None
    for name,c in op:
        A=c*M(load(name))
        T = A if T is None else A+T
    P=T.charpoly()
    g=P.degree()
    print('p',p,'q',q,'degree',g,'repeated part',P.gcd(P.derivative()).degree())
    V={}
    for name in files:
        for s,v in load(name).items():
            i=abs(int(s))
            if i in V: assert V[i]==v
            V[i]=v
    w=M([V[anchor]])
    basis=[]
    for i in range(g):
        basis.append(entries(w))
        w=w*T
    K=M(basis)
    inv=K.inv()
    labels=sorted(set(i for e in edges for i in e)|set(extra))
    U={i:poly(entries(M([V[i]])*inv)) for i in labels}
    assert U[anchor]==1
    print('anchor',-anchor,'det K',K.det())
    for i in labels:
        miss=P.gcd(U[i])
        print('label',-i,'codimension',miss.degree(),'missing factor',miss if miss.degree()<=8 else 'large')
    D=P
    coeff=[]
    products=[]
    for i,j in edges:
        u=(U[i]*U[j])%P
        products.append(u)
        d,a,b=D.xgcd(u)
        assert a*D+b*u==d
        coeff=[(t*a)%P for t in coeff]+[b%P]
        D=d
        print('edge',(-i,-j),'misses',P.gcd(u).degree(),'degrees, remaining',D.degree())
    assert D==1
    s=poly([])
    for r,z in zip(coeff,products,strict=True):s+=r*z
    assert s%P==1
    print('Bezout PASS, multiplier degrees', [a.degree() for a in coeff])
    for x,y in combinations(labels,2):
        if (x in extra or y in extra) and (x,y) not in ((4,16),(3,267)):
            print('exploratory log pair',(-x,-y),'missing degrees',P.gcd(U[x]*U[y]).degree())
    if p==107:
        assert P.gcd(U[11]).degree()==P.gcd(U[267]).degree()==2
        assert P.gcd(U[11]*U[267]).degree()==4
        for i in (11,267):
            for fac,_ in P.gcd(U[i]).factor()[1]:
                print(-i,'missing irreducible',fac)

check(73,293,'serre73_wave2',[('curve/T5',1)],['logs/sums'],43,[(43,31),(43,83),(31,83)])
check(79,317,'serre79_kimi/closure79',[('T7',1)],['sums'],4,[(4,11),(4,67),(11,67)],[16])
check(83,167,'serre83_independent/closure',[('T2',1),('T3',2)],['sums','extra_sums'],23,[(23,131),(23,7),(131,7)])
check(107,643,'workbuddy107/ordinary',[('S',1)],['sums','sums_aux'],19,[(19,11),(19,267)],[3])

