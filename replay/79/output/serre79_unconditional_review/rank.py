"""Exact rank and coordinate audit. Read the archived integral PARI matrices directly."""
import json
from math import isqrt
from pathlib import Path
from flint import arb,ctx,fmpz_mat as Z,fmpz_poly as Poly,nmod_mat as N,nmod_poly
if not __debug__: raise RuntimeError('assertions are required')
p,q,g,d=79,317,228,527
here=Path(__file__).resolve().parent
r=here.parent/'serre79_kimi'/'rank79'
c=r.parent/'closure79'
def read(x):return json.loads(x.read_bytes())
def M(a):return N(a,q)
def vec(x):return list(map(int,x.entries()))
def mod(x):return M(x.tolist())
def prime(l):return l>=2 and all(l%a for a in range(2,isqrt(l)+1))
def matrix(n):
    a,b=((r if n<p or n==q else c)/f'matrix{n}.txt').read_text().splitlines()
    assert a=='1'
    X=Z(json.loads(b.replace('~',''))).transpose()
    assert (X.nrows(),X.ncols())==(d,d)
    return X
def take(X,ix):return M([X.tolist()[i] for i in ix]) if X.ncols()==1 else M([u for i,u in enumerate(X.tolist()) if i in ix])
def main():
    dat=read(r/'integral79.json')
    P=Poly(dat['P'])
    F=matrix(0);T=matrix(7)
    X=Poly([0,1])
    old=next(Poly(json.loads(s.split(' ',1)[1])[::-1]) for s in (r/'old79.out').read_text().splitlines() if s.startswith('7 '))
    a,b=Poly([2]),X
    for _ in range(2,79):a,b=b,X*b-7*a
    annih=old*(b-(1+7**78))
    assert annih.gcd(P).degree()==0
    assert P.degree()==g and P.leading_coefficient()==1 and P.resultant(P.derivative())%q
    assert F*T==T*F and sum(F[i,i] for i in range(d))==19
    v=Z([[i*i+1] for i in range(d)])
    v=F*v+v
    z=Z(d,1)
    for a in reversed(annih.coeffs()):z=T*z+v*a
    assert F*z==z
    cols=[];w=z
    for _ in range(g):cols.append(vec(w));w=T*w
    K=Z(cols).transpose()
    assert K*Z([[-int(P[i])] for i in range(g)])==w
    k=mod(K);v=mod(z)
    ff,rank=k.transpose().rref()
    assert rank==g
    ix=[next(j for j in range(d) if ff[i,j]) for i in range(g)]
    ki=take(k,ix).inv()
    print('T7 old and boundary gcd over Q = 1; new positive cyclic rank',rank,flush=True)
    Pd=P.derivative()
    der=K*Z([[x] for x in Pd.coeffs()])
    assert der.nrows()==d
    def pol(a):return nmod_poly(a,q)
    A=pol([int(x)%q for x in P.coeffs()])
    coord={1:pol([1])}
    t=read(c/'hecke_indices.json')
    for n in range(2,318):
        if n%p==0 or 300<n<317:continue
        if prime(n):
            B=matrix(n)
            if n<p:
                C=dat['T'][str(n)]
                assert len(C)<=g and B*der==K*Z([[u] for u in C+[0]*(g-len(C))])
            b=mod(B)*v;co=ki*take(b,ix)
            assert k*co==b
            coord[n]=pol(vec(co))
        else:
            l=next(i for i in range(2,n) if n%i==0)
            a=n//l
            coord[n]=(coord[l]*coord[a]-(l*coord[a//l] if a%l==0 else 0))%A
        if str(n) in t['coordinates']:assert coord[n]==pol(t['coordinates'][str(n)])
    assert t['ns']==[i for i in range(2,301) if i%p and isqrt(i)**2!=i]
    U=M(read(c/'T7.json')); assert U.charpoly()==A
    a=M([read(c/'sums.json')['-11']]);L=[]
    for _ in range(g):L.append(vec(a));a=a*U
    L=M(L);assert L.det()
    for n in (2,3,7,317):
        a=coord[n];rows=[]
        for _ in range(g):
            rows.append([int(a[j]) for j in range(g)])
            a=(a*pol([0,1]))%A
        assert M(rows)*L==L*M(read(c/f'T{n}.json'))
    print('exact P(T7), all 21 small primes, 280 T_n, T317 and geometric T2,T3,T7,T317 agree',flush=True)
    ctx.prec=960
    c0=2*arb.pi()/p
    # Gamma(0,x)=-Ei(-x), computed independently of the saved upper-gamma routine.
    weights=[-2*(-c0*n).ei()/n for n in range(1,p)]
    tail=4*(-p*c0).exp()/(p*c0*(1-(-c0).exp()))
    assert tail<arb('0.01556')
    def ev(a,x):
        z=arb(0)
        for v in reversed(a):z=z*x+v
        return z
    count=0
    tr={i:arb(0) for i in (2,4,12,16)}
    for f,h in sorted(P.factor()[1],key=lambda u:u[0].degree()):
        assert h==1
        lows=[]
        for root,m in f.complex_roots():
            assert m==1 and root.imag==0
            x=root.real;den=ev(Pd.coeffs(),x)
            aa=[None,arb(1)]
            for n in range(2,p):
                if prime(n):a=ev(dat['T'][str(n)],x)/den
                else:
                    l=next(i for i in range(2,n) if n%i==0)
                    b=n//l;a=aa[l]*aa[b]-(l*aa[b//l] if b%l==0 else 0)
                aa.append(a)
            assert (aa[7]-x).contains(0)
            for i in tr:tr[i]+=aa[i]-(aa[i//4] if i%4==0 else 0)
            b=sum(x*y for x,y in zip(aa[1:],weights,strict=True))-tail
            assert b>arb('0.41453642')
            count+=1;lows.append(int((b*10**8).floor().unique_fmpz()))
        print('degree',f.degree(),'minimum after tail >=',min(lows),'/ 10^8')
    assert count==g
    ans={i:int(x.unique_fmpz()) for i,x in tr.items()}
    assert ans=={2:-18,4:-34,12:-23,16:-60}
    print('PASS 228 real eigenlines; cyclic traces',ans)
if __name__=='__main__': main()

