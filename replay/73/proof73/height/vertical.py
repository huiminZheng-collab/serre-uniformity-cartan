"""Exact recovery of the vertical correction at 73 from unmarked CM counts.
Requires only Python >=3.9. No supplied numeric data enter the matrices.
The last check reads the submitted numbers after constructing all tables.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import isqrt, gcd
from pathlib import Path
import json
if not __debug__: raise RuntimeError("enable assertions")
P,Q=73,293
pairs=((43,31),(43,83),(31,83))
L=(11,43,31)
R=(163,7,83)
ms=[m for m in range(2,230) if m%P and isqrt(m)**2!=m]
assert len(ms)==211

def h(d):
    # Primitive reduced positive binary forms of prime discriminant -d.
    return sum(1 for a in range(1,isqrt(d//3)+1) for b in range(-a,a+1)
               if (b*b+d)%(4*a)==0 and (c:=(b*b+d)//(4*a))>=a
               and (b>=0 or (abs(b)<a<c)) and gcd(a,b,c)==1)
def trace(j):
    a,b=(0,1) if j==0 else (1,0) if j==1728%P else tuple(-i*j*pow(j-1728,-1,P)%P for i in (3,2))
    return -sum(chi(x**3+a*x+b,P) for x in range(P))
def chi(r,l):return {l-1:-1,1:1,0:0}[pow(r,(l-1)//2,l)]
@lru_cache(None)
def factor(u):
    r=2;out=[]
    while r*r<=u:
        if u%r==0:
            k=0
            while u%r==0:k+=1;u//=r
            out.append((r,k))
        r=3 if r==2 else r+2
    if u>1:out.append((u,1))
    return out
def pairing(a,b,n):
    """Sum of R(x) for 73 the unique obstruction, with no length factor."""
    assert a!=b and n%P
    D=a*b
    top=isqrt(D*n*n)
    result=0
    for t in range(n%2,2*P,2):
        if (D*n*n-t*t)%P:continue
        for x in range(t,top+1,2*P):
            m=(D*n*n-x*x)//4
            w=1; bad=[]
            for r,e in factor(m):
                u,v=chi(r,a),chi(r,b)
                if u==-v:
                    assert e%2==0 and u
                    w*=1+e//2
                else:
                    if u*v==0: seq=[e]
                    else:
                        c=gcd((x-n)//2,n);k=0
                        while c%r==0:c//=r;k+=1
                        assert k*2<=e
                        seq=[e-k,k]
                    for i in seq:
                        if u+v>0:w*=1+i
                        elif i%2:bad.append(r)
            assert len(bad)%2==1
            if bad==[P]:result+=w
    return result
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(A,x):return [dot(r,x) for r in A]
def mm(A,B):return [[dot(r,c) for c in zip(*B)] for r in A]
def bil(A,x,y):return dot(x,mv(A,y))
def trans(A):return [list(r) for r in zip(*A)]
def check_graph():
    # Vertex order A, J_1, J_2, D_1,...,D_6, E_1,...,E_6, F_1,...,F_6.
    mult=[36,24,12]+[74]*6+[37]*6+[1]*6
    M=[[0]*21 for i in mult]
    for a,b in [(0,1),(1,2)]+[(i,j) for i in range(3,9) for j in (0,i+6,i+12)]:M[a][b]=M[b][a]=1
    for i,d in enumerate(mult):M[i][i]=-dot(M[i],mult)//d
    assert mv(M,mult)==[0]*21
    for i in range(3,9):
        v=[0]*21
        v[i]=2; v[i+6]=v[i+12]=1
        check=[0]*21;check[0]=2;check[i+12]=-72
        assert mv(M,v)==check
    print("intersection diagonal",*[M[i][i] for i in range(21)])
def feature():
    print("rational supersingular invariants", [j for j in range(P) if trace(j)==0])
    assert sum(trace(j)==0 for j in range(P))==2
    for a in L+R:
        assert all(a%l for l in range(2,isqrt(a)+1)) and a%4==3 and chi(P,a)==-1
        assert h(a)==(3 if a in (31,83) else 1)
    assert all(chi(Q,a)==1 for a in (43,31,83))
    vectors={11:[1,0,0,0],43:[0,1,0,0],31:[1,0,1,0],163:[1,0,0,0],7:[0,1,0,0],83:[0,1,1,0]}
    diag=[1,1,2,2]
    G=[[i==j and x or 0 for j in range(4)] for i,x in enumerate(diag)]
    gram={(a,b):pairing(a,b,1) for a,b in combinations(L+R,2)}
    print("distinct CM pairings n=1",gram)
    assert all(gram[a,b]==bil(G,vectors[a],vectors[b]) for a,b in gram)
    def matrix(n):
        # Entries <u,S_n v> in distinct left and right bases. The last
        # basis vector on each side is the all-ones vector on the six points.
        sigma=sum(d for d in range(1,n+1) if n%d==0)
        E=[[pairing(a,b,n) for b in R]+[sigma*h(a)] for a in L]+[[sigma*h(b) for b in R]+[6*sigma]]
        A=[[1,0,0,0],[0,1,0,0],[-1,0,1,0],[0,-1,-1,1]]
        B=[[1,0,0,0],[0,1,0,0],[0,-1,1,0],[-1,0,-1,1]]
        assert mm(A,[vectors[a] for a in L]+[[1]*4])==mm(B,[vectors[b] for b in R]+[[1]*4])==[[int(i==j) for j in range(4)] for i in range(4)]
        T=mm(mm(A,E),trans(B))
        assert trans(T)==T
        S=[[x//d for x in row] for d,row in zip(diag,T)]
        assert mm(G,S)==T and all(min(r)>=0 and sum(r)==sigma for r in S)
        return S
    S={n:matrix(n) for n in [1,*ms,Q]}
    for n in S:
        assert mm(S[n],S[Q])==mm(S[Q],S[n])
    print("S_293 on invariant columns",S[Q])
    d={a:[(Q+1)*i-j for i,j in zip(x,mv(S[Q],x))] for a,x in vectors.items() if a in (43,31,83)}
    assert all(dot(diag,x)==0 for x in d.values())
    print("d vectors",d)
    with open("invariant.json","w") as f:json.dump({"S":S,"d":d},f)
    return {(a,b,n):dot(mv(G,d[a]),mv(S[n],d[b])) for a,b in pairs for n in ms}
def reconstruct():
    check_graph()
    raw=feature()
    coeff=(pow(P,Q-1,Q*Q)-1)//Q*pow(72,-1,Q)%Q
    assert coeff==124
    rows={}
    count=Counter();singles=Counter()
    for line in Path("horizontal.tsv").read_text().splitlines():
        a,b,m,n,size,single,bad,good,z=map(int,line.split())
        assert (a,b,m) in raw and n in (m,Q*m,Q*Q*m)
        assert (a,b,n) not in rows and z==(good+138*bad)%Q
        rows[a,b,n]=z
        count[a,b]+=size;singles[a,b]+=single
    assert len(rows)==1899
    print("representatives by pair",count,"total",sum(count.values()))
    print("single obstruction by pair",singles,"total",sum(singles.values()))
    out={}
    with open("mixed.tsv","w") as f:
        for a,b,m in raw:
            x,y,z=(rows[a,b,n] for n in (m,Q*m,Q*Q*m))
            combined=(x-2*y+z)%Q
            extra=raw[a,b,m]*coeff%Q
            t=(combined+extra)%Q
            out[a,b,m]=t
            print(a,b,m,x,y,z,combined,raw[a,b,m],extra,t,file=f)
    print("nonzero vertical corrections",sum(int(x%Q!=0) for x in raw.values()))
    return rows,out
if __name__=="__main__":
    rows,out=reconstruct()
    # Open archived outputs only after the entire computation above.
    repo=Path("../evidence/source/level73/serre73_wave2/height")
    moments=json.loads((repo/"moments.json").read_text())
    for a,b in pairs:
        archive=(repo/f"h{a}_{b}.out").read_text().splitlines()
        assert len(archive)==211
        for m,r in zip(ms,archive):
            x,y,z=(rows[a,b,n] for n in (m,Q*m,Q*Q*m))
            assert list(map(int,r.split()))==[m,x,y,z,(x-2*y+z)%Q]
            assert out[a,b,m]==moments[f"{a}_{b}"]["h"][str(m)]
    print("PASS all 1899 horizontal levels and 633 mixed heights")
