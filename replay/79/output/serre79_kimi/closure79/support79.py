from math import gcd,isqrt
from pathlib import Path
from flint import acb,arb,ctx,nmod_poly
import json,os,sys
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent;p,q=79,317
Ds=[-20,-23,-31,-32,-40,-44,-48,-52,-55,-56,-64]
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
def main():
    out={}
    for D in Ds:
        chi=pow(D%p,(p-1)//2,p);assert chi in (1,p-1)
        if D in (-20,-23,-31,-32,-40,-44,-52,-55,-64):assert chi==p-1
        for prec in (256,384):ctx.prec=prec;H=coeffs(D);assert H==coeffs(D)
        P=nmod_poly(H,q);assert P.gcd(P.derivative())==1
        fac=[(len(f)-1,int(m)) for f,m in P.factor()[1]]
        assert all(m==1 for d,m in fac)
        out[str(D)]=dict(class_number=len(H)-1,class_polynomial=H,q_factor_degrees=fac,q_split=pow(D%q,(q-1)//2,q)==1)
        print(D,'class',len(H)-1,'q factors',fac,'q split',out[str(D)]['q_split'],flush=True)
    out['stage']='fixed_support_class_polynomials';out['missing']='marked points, outer Frobenius orbits and logarithms'
    tmp=here/'support_packets.tmp.json';tmp.write_text(json.dumps(out,separators=(',',':')),encoding='ascii');os.replace(tmp,here/'support_packets.json')
    print('PASS class polynomials; marked support still pending',flush=True)
if __name__=='__main__':main()
