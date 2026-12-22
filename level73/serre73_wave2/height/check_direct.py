"""Direct factorizations, independent of the C# progression sieve."""
from flint import fmpz
from pathlib import Path
from functools import cache
from math import isqrt,gcd
p,q=73,293
if not __debug__:raise RuntimeError("Enable assertions")
here=Path(__file__).resolve().parent
@cache
def chi(d,l):
    t=pow(l,(d-1)//2,d)
    return t if t<2 else -1
def calc(a,b,n):
    # Solve independently for all square roots in the two parity classes.
    N=a*b*n*n
    u=N%(4*p*p)
    h=isqrt(N)
    total=atp=0
    for t in range(1,2*p*p,2):
        r=t-1+n%2
        if (r*r-u)%(4*p*p):continue
        for x in range(r,h+1,2*p*p):
            M=(N-x*x)//4
            y=gcd((x-n)//2,n)
            odd=[]; mult=1
            for l,e in fmpz(M).factor():
                l,e=int(l),int(e)
                i,j=chi(a,l),chi(b,l)
                if i*j==-1:
                    assert e%2==0
                    mult*=e//2+1
                else:
                    if i*j==0:
                        vals=[e];sign=i+j
                    else:
                        k=0;v=y
                        while v%l==0:k+=1;v//=l
                        assert 2*k<=e
                        vals=[k,e-k];sign=i
                    for z in vals:
                        if sign==1:mult*=z+1
                        elif z%2:odd.append((l,z))
            assert len(odd)%2==1
            if len(odd)==1:
                l,e=odd[0]
                assert l!=q
                length=(e+1)//2-int(l==p)
                if l==p:atp+=mult*length
                total+=mult*length*((pow(l,q-1,q*q)-1)//q)
    return total%q,atp
def main():
    bad={}
    for s in (here.parent/'local73'/'horizontal73.out').read_text().splitlines():
        if not s.startswith('-'):continue
        a,b,m,x,y,z,h=map(int,s.split())
        assert h==138*(x-2*y+z)%q
        bad[-a,-b,m]=[x,y,z]
    num=matches=0
    for a,b in [(43,31),(43,83),(31,83)]:
        for s in (here/f'h{a}_{b}.out').read_text().splitlines():
            m,x,y,z,h=map(int,s.split())
            for k,v in enumerate([x,y,z]):
                if k==2 and m not in (2,3,5,6,7,8,10,13,20,28):continue
                r,t=calc(a,b,m*q**k)
                assert v==r,(a,b,m,k,r,v)
                num+=1
                if (a,b,m) in bad:
                    assert bad[a,b,m][k]==t
                    matches+=1
        print('pair',a,b,'cumulative total and bad place comparisons',num,matches,flush=True)
    assert num==3*(211*2+10) and matches==3*(193*2+10)
    print('PASS direct integer factorizations',num,'and bad place lengths',matches)
if __name__=='__main__':main()
