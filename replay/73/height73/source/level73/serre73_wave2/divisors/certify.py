"""Fixed and auxiliary CM packets for X_ns^+(73) at 293.
No Jacobian logs are inferred here. Run from this directory, with assertions enabled.
"""
from packets import *
from itertools import product,combinations
from fractions import Fraction as Q
from flint import nmod_mat
import sys
def poly(A,l):return nmod_poly([int(v)%l for v in A],l)
ind=[2,3,5,6,7,8,10,11,13,19,20]
def traces():
    R=json.loads((root/'rank/span73.json').read_text())
    Z=json.loads((root/'rank/integral73.json').read_text())
    trac={n:decomp(n)[1] for n in ind}
    assert len(Z['P'])==194 and Z['P'][-1]==1
    for l in (293,439):
        A=poly(Z['P'],l);B=A.derivative()
        g,b,_=B.xgcd(A)
        assert g==1 and B*b%A==1
        T={1:poly([1],l)}
        for n in range(2,21):
            v=next(i for i in range(2,n+1)if n%i==0)
            if n==v:T[n]=poly(Z['T'][str(n)],l)*b%A
            else:T[n]=(T[n//v]*T[v]-(v*T[n//(v*v)] if n%(v*v)==0 else 0))%A
            if l==293:assert T[n]==poly(R['T'][str(n)],l)
        C={i:(T[i] if i not in [8,20] else T[i]-T[i//4]) for i in ind}
        assert all((int((C[n]*B%A)[192])-trac[n])%l==0 for n in ind)
        if l==293:
            M=nmod_mat([[int(C[i][j])for j in range(193)] for i in (2,5,13,20)],293)
            assert M.rank()==4
    assert 293*439>2*193*max(decomp(n)[0] for n in ind)
    print('Hecke independent trace check mod 293,439',trac,'rank four PASS')
    return trac
def mul(x,y,m):
    a,b=x;c,d=y;return ((a*c+2*b*d)%m,(a*d+b*c)%m)
def inv(x,m):
    a,b=x;v=pow(a*a-2*b*b,-1,m);return a*v%m,-b*v%m
def ev(co,x,m):
    a,b=0,0
    for c in reversed(co):
        a,b=mul((a,b),x,m);a=(a+c)%m
    return a,b
def root_data(D,g):
    assert 1<=len(g)-1<=2 and g[-1]==1
    if len(g)==2:
        a,b=-g[0]%q,0
    else:
        a=-g[1]*pow(2,-1,q)%q
        b,=[j for j in range(1,(q+1)//2) if (2*j*j-a*a+g[0])%q==0]
    x=a,b;co=H(D);m=q*q
    assert ev(co,x,q)==(0,0)
    der=ev([i*c for i,c in enumerate(co)][1:],x,m)
    v,w=mul(ev(co,x,m),inv(der,m),m)
    lift=(a-v)%m,(b-w)%m
    assert ev(co,lift,m)==(0,0) and tuple(i%q for i in lift)==x
    assert x not in ((0,0),(1728%q,0))
    k=mul(x,inv((a-1728,b),q),q)
    A=mul((-3,0),k,q);B=mul((-2,0),k,q)
    if b==0:
        t=-sum(chi(i**3+A[0]*i+B[0],q) for i in range(q))
        t2=t*t-2*q
    else:
        F=[chi(i,q)for i in range(q)]
        def summand(i,j):
            y=mul((i,j),(i,j),q);r,s=mul((y[0]+A[0],y[1]+A[1]),(i,j),q)
            return F[((r+B[0])**2-2*(s+B[1])**2)%q]
        t=None;t2=-sum(summand(i,j)for i in range(q)for j in range(q))
    if chi(D,q)<0:
        assert abs(t2)==2*q and t in (0,None)
        f2=t2//2%p
        label_order=next(i for i in range(1,p)if pow(f2,i,p)==1)
    else:
        assert b==0 and t is not None and t%q and (t*t-4*q)%D==0
        assert isqrt((t*t-4*q)//D)**2==(t*t-4*q)//D
        t0,t1=1,0
        for label_order in range(1,2*(p+1)+1):
            t0,t1=-q*t1%p,(t0+t*t1)%p
            if t0==1 and t1==0:break
        assert (t0,t1)==(1,0)
    return dict(g=g,j=x,lift=lift,trace=t,trace_square=t2,torsion_degree=(2 if chi(D,q)<0 else 1)*label_order)
def supporting():
    Td=traces()
    indices=[2,5,13,20]
    I=set(J);O=set()
    for n in indices:
        d,t,inner,outer,raw,loop=decomp(n)
        print('C',n,d,t,inner,outer,'loops',loop)
        # Diagonal modular polynomial: each cyclic subgroup (a,b,e) has
        # pole order max(1,a/e) and no leading cancellation since n is nonsquare.
        degree=sum(max(Q(1),Q(n,e*e)) for e in range(1,n+1) if n%e==0
                   for b in range(e) if gcd(n//e,b,e)==1)
        assert sum((len(H(D))-1)*c for D,c in raw.items())==degree
        print('diagonal degree',degree)
        I|=set(inner)
        O|=set(outer)
    assert I=={-7,-11,-20,-28,-31,-43,-44,-51,-52,-80,-163}
    assert O=={-8,-20,-52,-80}
    assert all(chi(D,p)==-1 for D in I)
    assert all(chi(D,q)==-1 for D in O)
    branches={-7:(5,13,20),-11:(2,13,20),-28:(2,5,20),-43:(2,5,20),-163:(2,5,20)}
    for D,inds in branches.items():
        assert all(not decomp(n)[5][D] for n in inds)
        ts=[Td[n] for n in inds];l=gcd(*ts)
        V=[x for x in product(range(-16,17),repeat=3)if x>(0,0,0) and not sum(t*a for t,a in zip(ts,x))]
        def cross(v,w):return tuple(v[i-2]*w[i-1]-v[i-1]*w[i-2]for i in range(3))
        def ok(v,w):return any(tuple(t*e//l for t in ts)==cross(v,w)for e in (1,-1))
        cost=lambda v:sum(abs(a)*decomp(n)[0]for n,a in zip(inds,v))
        roots=min((max(cost(v),cost(w)),cost(v)+cost(w),v,w)for v,w in combinations(V,2)if ok(v,w))
        print('center',D,'indices',inds,'primitive trace-zero basis',roots[2:])
    return I,O
def collision(a,b):
    def norm(D):return abs(D)//(4 if D%4==0 else 1)
    A=norm(a);B=norm(b);M=4*A*B
    assert isqrt(A*B)**2!=A*B
    pot=[t for t in range(-isqrt(M),1+isqrt(M))if (M-t*t)%q==0]
    assert all(t%p!=0 and (M-t*t)%p!=0 for t in pot)
    return pot
def outer_period(D):
    # For the old comparators both CM invariants have degree two at q.
    assert D in (-24,-40) and len(fac(D))==1 and len(fac(D)[0][0])==3
    (t,u),=[(isqrt(v),b) for b in range(1,2*q//isqrt(-D)+1) if (v:=4*q*q+D*b*b)>0 and isqrt(v)**2==v and isqrt(v)%q]
    x,y=1,0
    for i in range(1,p+2):
        x,y=(t*x+u*D*y)*37%p,(u*x+t*y)*37%p
        if x*y==0:break
    assert i=={-24:3,-40:37}[D]
    print('old outer',D,'t,f',t,u,'relative period',i,'closed count, degree',(p-chi(D,p))//(2*i),2*i)
def main():
    assert chi(2,q)==-1
    I,O=supporting()
    assert chi(-8,p)==1 and chi(5,p)==-1 and q%p==1 and chi(-1,p)==1
    # At j=8000 the Frobenius swaps the two -8 eigenlines.
    def anti_frob(c):
        x=5*pow(-q*c,-1,p)%p
        return min(x,p-x)
    assert all(anti_frob(c)!=c and anti_frob(anti_frob(c))==c for c in range(1,(p+1)//2))
    print('O(-8) Frobenius: 18 pairs')
    all_data={};by_poly={}
    ni=[0,0];no=[0,0]
    for D in sorted(I|O|{-83},reverse=True):
        rows=[]
        n=-D//(4 if D%4==0 else 1)
        # For two embeddings of the same order with trace-zero axes, t=Tr(alpha*dual(beta)).
        # Apart from proportional axes t²<4n². If D odd then t=2 mod 4.
        if chi(D,q)==-1:
            assert not [t for t in range(-2*n+1,2*n) if (D%4==0 or t%4==2) and (4*n*n-t*t)%q==0]
        for g,b in fac(D):
            assert b==1
            r=root_data(D,g)
            if D in I:
                ni[len(g)-2]+=1
            if D in O:
                assert len(g)==3 or D==-8
                no[1]+=(p-chi(D,p))//(4 if len(g)==2 else 2)
            r.update(inner=D in I,outer_per_j=(p-chi(D,p))//2 if D in O else 0)
            print(D,'x',r['j'],'lift',r['lift'],'t,t2',r['trace'],r['trace_square'],'torsion d',r['torsion_degree'],'Y',int(D in I),'O',r['outer_per_j'])
            rows.append(r);by_poly.setdefault(g,[]).append(D)
        all_data[D]=rows
    for g,v in by_poly.items():
        for a,b in combinations(v,2):
            print('common j',g,a,b,'possible quaternion trace',collision(a,b))
    assert ni==[11,5] and no==[0,166]
    print('inner,outer degree1/degree2',ni,no)
    for D in (-24,-40):outer_period(D)
    print('PASS degree/CM arithmetic only. No marked torsion coordinates or logarithm values.')
    return all_data
if __name__=='__main__':
    z=main()
    Path(__file__).with_name('packets.json').write_text(json.dumps(z,indent=2),encoding='utf8')
