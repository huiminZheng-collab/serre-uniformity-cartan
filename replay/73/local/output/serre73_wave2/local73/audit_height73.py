"""Read-only independent comparisons for ../height. Run with python -B audit_height73.py."""
import json
from pathlib import Path
from math import isqrt,gcd
from itertools import combinations
from collections import Counter
from flint import fmpz,nmod_mat as mat
if not __debug__:raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent
base=here.parent
height=base/'height'
q=293
p=73
g=193
M=p*p
def read(t):return json.loads(t.read_bytes())
def F(r):
    assert r%q
    return (1-pow(r,1-q,q*q))//q%q
assert F(73)==138
stats=Counter()
def term(a,b,n,x):
    # Factor the full norm. No preliminary reduction of the 73-exponent.
    D=a*b
    norm=(D*n*n-x*x)//4
    assert 4*norm==D*n*n-x*x>0 and norm%M==0
    prod=1
    ideal=[]
    factors=fmpz(norm).factor()
    for R,e in factors:
        assert R.is_prime()
        r=int(R)
        prod*=r**e
        l1=R.jacobi(a)
        l2=R.jacobi(b)
        if l1*l2<0:
            assert e%2==0
            ideal.append((r,e//2,1))
        elif not l1*l2:
            ideal.append((r,e,l1 or l2))
        else:
            # Content test of nu_x in basis 1, (1+sqrt(D))/2.
            u=0
            while n%(r**(u+1))==0 and (x-n)%(2*r**(u+1))==0:u+=1
            assert 2*u<=e
            ideal.extend([(r,u,l1),(r,e-u,l1)])
    assert prod==norm
    obstruct=[(r,e) for r,e,z in ideal if z<0 and e%2]
    assert len(obstruct)%2
    if len(obstruct)>1:return 0
    r,e=obstruct[0]
    assert r!=q
    weight=1
    for u,d,z in ideal:
        if z>0:weight*=1+d
    stats['2' if r==2 else '73' if r==p else 'ram' if r in (a,b) else 'other']+=1
    return F(r)*weight*((e+1)//2-(r==p))
def horizontal(a,b,n):
    # Both roots modulo p^2. Positive x only. The two signs cancel w1*w2/8=1/2.
    D=a*b
    u=isqrt(D*n*n)
    roots=[z for z in range(n%2,2*M,2) if (D*n*n-z*z)%M==0]
    assert len(roots)==2
    # x and -x exchange prime ideals and thus yield identical products.
    return sum(term(a,b,n,x) for y in roots for x in range(y,u+1,2*M))%q
def powers(v,T):
    row=mat([v],q);A=[]
    for i in range(g):
        A.append([int(x) for x in row.entries()])
        row=row*T
    return mat(A,q)
def main():
    readm=lambda t:mat(read(t),q)
    T=readm(base/'curve'/'T5.json')
    U=readm(height/'beta.json')
    assert U==U.transpose() and T*U==U*T.transpose() and U.det()==263
    L=read(base/'logs'/'sums.json')
    K={-int(d):powers(x,T) for d,x in L.items()}
    L={-int(d):mat([x],q) for d,x in L.items()}
    assert all(A.rank()==g for A in K.values())
    span=read(base.parent/'serre73_wave1'/'rank'/'span73.json')
    B={};C={}
    for row in (height/'brandt.out').read_text().splitlines():
        if row.startswith('BRANDT='):
            l,z=json.loads(row.split('=')[1]);B[l]=mat(z,q)
        if row.startswith('CM='):
            d,z=json.loads(row.split('=')[1]);C[-d]=mat([z],q)
    Id=mat([[int(i==j) for j in range(6)] for i in range(6)],q)
    # Closed form sum over j for S_{l^e} rather than Hecke recursion.
    from math import comb
    def S(n):
        A=Id
        for l,e in fmpz(n).factor():
            l=int(l)
            P=Id*0
            for j in range(1+e//2):
                Z=Id
                for _ in range(e-2*j):Z=Z*B[l]
                P=P+Z*(((-l)**j*comb(e-j,j))%q)
            A=A*P
        return A
    D={a:V*(Id-B[q]) for a,V in C.items()}
    ns=[m for m in range(2,230) if isqrt(m)**2!=m and m%73]
    co=mat([span['T'][str(m)] for m in ns],q)
    for a,b in combinations((43,31,83),2):
        v=co*K[a]*U*L[b].transpose()
        vals=[list(map(int,r.split())) for r in (height/f'h{a}_{b}.out').read_text().splitlines()]
        assert [r[0] for r in vals]==ns
        ct=0; used=0
        for i,(m,x,y,z,w) in enumerate(vals):
            for j,A in enumerate((x,y,z)):
                if j==2 and m not in (2,3,6,10):continue
                t=horizontal(a,b,m*q**j)
                assert t==A,(a,b,m,j,t,A)
                ct+=1
            vert=int((D[a]*S(m)*D[b].transpose())[0,0])*124%q
            assert w==(x-2*y+z)%q
            assert (w+vert)%q==int(v[i,0])
            used+=int(vert!=0)
        print(a,b,'independent horizontal comparisons',ct,'direct beta checks',len(ns),'nonzero vertical',used,flush=True)
    print('unique obstruction statistics',stats)
    print('PASS')
if __name__=='__main__':main()
