"""Independent prime-power progression counts, no ideal filtering and no factoring."""
from math import isqrt
from pathlib import Path
assert __debug__
p,q=73,293
def rows(s,header=1):
    for line in Path(s).read_text().splitlines()[header:]:yield list(map(int,line.split()))
horizontal={tuple(r[:4]):r[4] for r in rows('mixed.log')}
counts={tuple(r[:4]):r[4] for r in rows('unmarked.log')}
for a,b in ((43,31),(43,83),(31,83)):
    for row in rows(f'direct{a}_{b}.log',0):counts[tuple(row[:4])]=row[4]
for a,b in ((43,31),(43,83),(31,83)):
    d=a*b;r=next(i for i in range(1,p) if i*i%p==d%p)
    for e in range(1,8):
        k=p**e
        if e>1:r=next(r+t*(k//p) for t in range(p) if (r+t*(k//p))**2%k==d%k)
        c=[0]*3
        for m in range(2,230):
            if m%73==0 or isqrt(m)**2==m:continue
            for j in range(3):
                n=m*q**j;h=isqrt(d*n*n)
                z=n*(r+(1-r%2)*k)%(2*k)
                lo=(-h-1-z)//(2*k)+1;hi=(h-z)//(2*k)
                c[j]+=hi-lo+1
                if e<=2:assert hi-lo+1==(counts if e==1 else horizontal)[a,b,m,j]
                if (j==0 and e==3) or e>=6:
                    for i in range(lo,hi+1):
                        x=abs(z+2*k*i);M=(d*n*n-x*x)//4
                        assert x%2==n%2 and M%k==0
                        print('candidate at exponent',e,'m j n x M M/p^e',m,j,n,x,M,M//k)
        print(a,b,'power',e,'counts',c)
        if e==7:assert sum(c)==0
