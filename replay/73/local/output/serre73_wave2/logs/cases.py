"""Ordinary class polynomials from the PARI/GP output in serre73_wave1/loops.out."""
from pathlib import Path
import json
p,q=73,293
f={-43:[884736000,1],-31:[1566028350940383,-58682638134,39491307,1],
   -83:[549755813888000000000,-41490055168000000,2691907584000,1]}
def modeltrace(j):
    k=j*pow(j-1728,-1,q)%q
    def symbol(x):
        t=pow(x%q,(q-1)//2,q)
        return -1 if t==q-1 else t
    return -sum(symbol(x**3-3*k*x-2*k) for x in range(q))
def main():
    cases=[]
    for D,H in f.items():
        assert pow(D%p,(p-1)//2,p)==p-1
        roots=[j for j in range(q) if sum(v*pow(j,k,q) for k,v in enumerate(H))%q==0]
        assert len(roots)==len(H)-1
        fac=[]
        for j in roots:
            t=modeltrace(j)
            assert t and (4*q-t*t) in (-D,-4*D,-16*D)
            assert pow((t*t-4)%p,(p-1)//2,p)==p-1
            print('D,j,t',D,j,t)
            fac.append([[-j%q,1],t])
        cases.append([D,1,-1,H,fac])
    Path(__file__).with_name('cases.json').write_text(json.dumps(cases))
if __name__=='__main__':main()
