from math import gcd,isqrt
from pathlib import Path
from flint import acb,arb,ctx,nmod_poly
import json,os
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent
p,q=79,317
f={-4:[-1728,1],-11:[32768,1],-16:[-287496,1],-67:[147197952000,1]}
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
        z=acb(-b,arb(-D).sqrt())/(2*a);j=z.modular_j()
        P=[v-j*w for v,w in zip([acb(0)]+P,P+[acb(0)])]
    return [int(v.unique_fmpz()) for v in P]
def modeltrace(j,D):
    if D==-4:a,b=1,0
    else:
        k=j*pow(j-1728,-1,q)%q;a,b=-3*k,-2*k
    return -sum(-1 if (t:=pow((x**3+a*x+b)%q,(q-1)//2,q))==q-1 else t for x in range(q))
def main():
    cases=[]
    expected={-4:(143,-22),-11:(200,27),-16:(294,-22),-67:(84,-14)}
    for D,H in f.items():
        assert pow(D%p,(p-1)//2,p)==p-1
        for prec in (192,384):ctx.prec=prec;assert coeffs(D)==H
        Q=nmod_poly(H,q);assert Q.gcd(Q.derivative())==1
        roots=[j for j in range(q) if int(Q(j))==0];assert roots==[expected[D][0]]
        fac=[]
        for j in roots:
            t=modeltrace(j,D);assert t==expected[D][1]
            assert pow((t*t-4)%p,(p-1)//2,p)==p-1
            assert (t*t-4*q)%D==0 and isqrt((t*t-4*q)//D)**2==(t*t-4*q)//D
            fac.append([[-j%q,1],t])
        cases.append([D,1,-1,H,fac]);print(D,'forms',list(forms(D)),'j,t',fac,flush=True)
    tmp=here/'cases.tmp.json';tmp.write_text(json.dumps(cases,separators=(',',':')),encoding='ascii');os.replace(tmp,here/'cases.json')
    print('PASS class polynomials and ordinary models',flush=True)
if __name__=='__main__':main()
