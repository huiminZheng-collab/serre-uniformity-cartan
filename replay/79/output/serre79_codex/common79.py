"""Small cyclic correspondences. Read Kimi modular-symbol input only for the Hecke checks."""
from pathlib import Path
import sys
from math import gcd,isqrt
from collections import Counter
if not __debug__:raise RuntimeError('assertions required')
q=317
cm={-4:1728,-8:8000,-11:-32768,-16:287496,-19:-884736,-67:-5280**3,-163:-640320**3}
ch=Counter(x*x%q for x in range(q))
def trace(j):
    if j==1728%q:a,b=1,0
    else:
        r=j*pow(1728-j,-1,q)%q
        a,b=3*r,2*r
    return q-sum(ch[(x**3+a*x+b)%q] for x in range(q))
print('D, j, trace',[(D,j%q,trace(j%q)) for D,j in cm.items()])
assert {D for D,j in cm.items() if not trace(j%q)}=={-8,-19,-163}
assert cm[-8]%q==cm[-163]%q
assert max(8,19)*16<q
assert cm[-16]%q!=1728%q
common=set(range(2,17))
for d in [4,8,11,16,19,67]:
    # 4 Norm = (2*x+e*y)^2+d*y^2. Cyclic iff gcd(x,y)=1.
    e=d%2
    norms=set()
    for y in range(-isqrt(64//d),isqrt(64//d)+1):
        for a in range(-8,9):
            if (a-e*y)%2:continue
            x=(a-e*y)//2
            if gcd(x,y)!=1:continue
            n=(a*a+d*y*y)//4
            if 2<=n<=16:norms.add(n)
    print(-d,'primitive norms',sorted(norms))
    common-=norms
print('common cyclic loop-free degrees',sorted(common))
assert common=={12,14,16}
print('PASS norm test')
if '--norms' in sys.argv:sys.exit()
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'serre79_kimi'/'rank79'))
from screen79 import projection
from krylov import obtain,mod,I,N,g
def check(l):
    Y,cut=projection(l)
    assert Y.ncols()==g==228
    U,V,W=[cut(mod(obtain(i),l)) for i in (2,3,7)]
    assert U*V==V*U and U*W==W*U and V*W==W*V
    Z=mod(I(g),l)
    X=U*U
    ops=[(X-3*Z)*V,U*W,X*X-7*X+6*Z]
    vals=[sum(int(M[i,i]) for i in range(g))%l for M in ops]
    M=N([list(map(int,A.entries())) for A in [Z]+ops],l)
    assert M.rank()==4
    print('mod',l,'traces',vals,'rank with I',M.rank())
    return vals
r=check(65537)
t=[min((x,x-65537),key=abs) for x in r]
assert max(map(abs,t))<=24*g and 2*24*g<65537
assert check(317)==[i%317 for i in t]
print('cyclic traces',t,'fixed degrees',[2*(24-a) for a in t])
print('PASS conditional on rank79 Hecke input, purity and projection')
