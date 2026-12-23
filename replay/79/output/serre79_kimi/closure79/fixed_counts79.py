from math import isqrt,gcd
from pathlib import Path
import json,os
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent
def h(d):
    return sum(1 for a in range(1,isqrt(d//3)+1) for b in range(-a,a+1)
        if (b*b+d)%(4*a)==0 for c in [(b*b+d)//(4*a)]
        if a<=c and gcd(a,b,c)==1 and (b>=0 or abs(b)<a<c))
def main():
    out={}
    expected={12:[('O',-48,1),('Y',-44,2),('Y',-32,2),('Y',-23,2)],14:[('O',-56,1),('Y',-55,2),('Y',-52,2),('Y',-40,2),('Y',-31,2),('Y',-20,2)],16:[('Y',-64,1),('O',-64,1),('Y',-55,2),('C',0,2)]}
    for n,t0 in [(12,-23),(14,-67),(16,-60)]:
        total=0;terms=[];rows=[]
        for t in range(0,isqrt(4*n-1)+1):
            for f in range(1,isqrt(4*n-t*t)+1):
                d,r=divmod(4*n-t*t,f*f)
                if r or (-d)%4>1:continue
                a=t-((-d)%2)*f;assert a%2==0
                if gcd(f,a//2)>1:continue
                inert=pow(-d,39,79)==78
                if t and not inert:continue
                assert d not in (3,4) and 79%d and d%79
                if t:
                    mult=2*h(d);terms.append(('Y',-d,2))
                elif inert:
                    mult=41*h(d);terms.extend([('Y',-d,1),('O',-d,1)])
                else:
                    mult=39*h(d);terms.append(('O',-d,1))
                rows.append(dict(trace=t,index=f,D=-d,inert=inert,class_number=h(d),degree=mult))
                total+=mult
        at_infinity=sum(1 for a in range(1,n+1) if a*a==n for b in range(a) if gcd(a,b)==1)
        cusps=39*at_infinity
        if cusps:terms.append(('C',0,cusps//39))
        def compact(items):
            z={}
            for kind,D,m in items:z[kind,D]=z.get((kind,D),0)+m
            return [[k,D,m] for (k,D),m in z.items()]
        got=compact(terms);want=compact(expected[n]);assert got==want,(n,got,want)
        assert total+cusps==2*(24-t0)
        out[str(n)]=dict(trace=t0,fixed_degree=total+cusps,cm_degree=total,cusp_degree=cusps,terms=got,enumeration=rows)
        print(n,'degree',total+cusps,'CM',total,'cusps',cusps,'terms',got,flush=True)
    out['stage']='fixed_divisor_counts';out['q']=317;out['p']=79
    tmp=here/'fixed_divisors.tmp.json';tmp.write_text(json.dumps(out,separators=(',',':')),encoding='ascii')
    os.replace(tmp,here/'fixed_divisors.json')
    print('PASS exact CM and cusp counts',flush=True)
if __name__=='__main__':main()
