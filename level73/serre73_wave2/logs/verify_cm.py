"""Class-polynomial check by complex interval arithmetic and reduced forms.
Only the classical integrality and CM interpretation of the class polynomial
are used. The exact output is compared with the separate PARI/GP table.
"""
from math import gcd,isqrt
from pathlib import Path
from flint import acb,arb,ctx,nmod_poly
import json
if not __debug__:raise RuntimeError('assertions required')
root=Path(__file__).resolve().parent
def forms(D):
    for a in range(1,isqrt((-D)//3)+1):
        for b in range(-a+1,a+1):
            u=b*b-D
            if u%(4*a):continue
            c=u//(4*a)
            if c<a or (a==c and b<0) or gcd(a,b,c)!=1:continue
            yield a,b,c
def coeffs(D):
    P=[acb(1)]
    for a,b,c in forms(D):
        z=acb(-b,arb(-D).sqrt())/(2*a)
        j=z.modular_j()
        P=[v-j*w for v,w in zip([acb(0)]+P,P+[acb(0)])]
    return [int(v.unique_fmpz()) for v in P]
def main():
    cases=json.loads((root/'cases.json').read_bytes())
    for D,s,sg,H,fac in cases:
        assert pow(D,36,73)==72 and sg==-1 and pow(D,146,293)==1 and s==1
        for prec in (192,384):
            ctx.prec=prec
            assert coeffs(D)==H
        Q=nmod_poly(H,293)
        assert Q.gcd(Q.derivative())==1
        P=nmod_poly([1],293)
        for h,t in fac:
            v=nmod_poly(h,293)
            P*=v
            assert len(v.factor()[1])==1
            d=len(h)-1
            assert d==1
            j=(-h[0])%293
            if D==-4:a,b=1,0
            else:
                k=j*pow(j-1728,-1,293)%293
                a,b=-3*k,-2*k
            chars=[pow(x**3+a*x+b,146,293) for x in range(293)]
            assert t==-sum(1 if c==1 else -1 if c==292 else 0 for c in chars)
            assert pow(t*t-4,36,73)==72
            r=t*t-4*293**d
            assert r%D==0 and isqrt(r//D)**2==r//D
        assert P==Q
        print(D,list(forms(D)),'degree',len(H)-1)
        for h,t in fac:
            j=(-h[0])%293
            f=nmod_poly(H,293**2)
            u=(j-int(f(j))*pow(int(f.derivative()(j)),-1,293**2))%293**2
            assert f(u)==0
            print(' j,t,lift',j,t,u)
    print('CLASS POLYNOMIALS CHECKED at 192 and 384 bits')
if __name__=='__main__':main()
