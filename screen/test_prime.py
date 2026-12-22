"""Conditional fixed-level numerical test. See README_zh.md for the geometric inputs.
python -B test_prime.py 73 389 397 463
python -B test_prime.py --scan --bits 256
"""
import argparse
from fractions import Fraction as Q
from math import comb,factorial,isqrt,ceil
from functools import cache
from flint import arb as R,ctx
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('levels',nargs='*',type=int)
cli.add_argument('--scan',action='store_true',help='scan primes 373 through 647 plus 73')
cli.add_argument('--bits',type=int,default=144)
cli.add_argument('--plain',action='store_true',help='omit all gains at 2,3 for the modular relation')
cli.add_argument('--base',action='store_true',help='use original height rows, omit extra cusp factors and 2,3')
args=cli.parse_args()
ctx.prec=args.bits
pi=R.pi()
L4=(4*pi).log()
gam=R('0.577216')
def must(cond,*args):
    if not cond: raise ArithmeticError(args)
def sh(z):
    return z.str(12)
def sq(x):return x.sqrt()
def log(x):return x.log()
def exp(x):return x.exp()
def maxi(a,b):return a.max(b)
def mini(a,b):return a.min(b)
def pos(a):return a.max(R(0))
def primes(n):
    sieve=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if sieve[i]:sieve[i*i::i]=bytes(1+(n-i*i)//i)
    return [k for k in range(5,n+1) if sieve[k]]
ps=primes(653)
@cache
def LL(l):return log(R(l))


def isp(n):return n>1 and all(n%k for k in range(2,isqrt(n)+1))
def minq(p):return next(n for m in range(1,500) for n in (2*m*p-1,2*m*p+1) if isp(n))

def check_positive(coeff,points):
    def shift(x):return [sum(coeff[i]*comb(i,k)*x**(i-k) for i in range(k,len(coeff))) for k in range(len(coeff))]
    for x,y in zip(points,points[1:]):
        c=shift(x);n=len(c)-1
        for j in range(n+1):
            # Bernstein coefficients on [x,y].
            must(sum(c[k]*(y-x)**k*Q(comb(j,k),comb(n,k)) for k in range(j+1))>0,x,y,j)
    must(all(y>=0 for y in shift(points[-1])) and shift(points[-1])[0]>0)
def arb(q):return R(q.numerator)/q.denominator
def make_weights():
    b=list(map(Q,['1','.04336','-.00522','-.12913','.064495']))
    c=[(-1)**k*sum(b[i]*comb(i+1,k+1) for i in range(k,5)) for k in range(5)]
    for v in [b,c]:
        a=[x/factorial(i) for i,x in enumerate(v)]
        check_positive(a,list(map(Q,[0,3,'5.9748','7.225',10,16,32])))
        check_positive([Q(1 if v==c else 2,2**i*factorial(i))-(a[i] if i<=4 else 0) for i in range(9)],list(map(Q,[0,1,2,4,8,16,32])))
    return list(map(arb,b)),list(map(arb,c))
B,C=make_weights()
def weight(x,a):
    return (a[0]+x*(a[1]+x*(a[2]/2+x*(a[3]/6+x*a[4]/24))))*exp(-x)
def moment(s):
    t=h=R(1)
    for k in range(1,5):
        t=t*(s+k-1)/k;h+=t*B[k]
    return h
P1=sum(B[j]/j for j in range(1,5))
P2=sum(B[j]*(j+1)*sum(R(1)/i for i in range(2,j+2)) for j in range(1,5))
def budget(p,rr):
    r=R(rr)/1000
    must(73<=p<=647 and 40<=rr<=160)
    R1,R2,R3,R4=[exp(t*log(r))*moment(t) for t in [R(1)/2,R(1),R(3)/2,R(2)]]
    mass=1+R4
    def G(k):return r*r*weight(2*pi*r*k/p,C)
    def F(k):return weight(2*pi*k/(r*p),B)
    # G(n^2/p) <= .026 exp(-.00019 n^2). F(p*n^2) <= 2 exp(-1400 n^2).
    vals=[G(i*i) for i in range(1,800)]
    Sc=R4+2*sum(vals)+R('1e-24')
    m=12*(Sc-R4)+R('1e-24')
    delta=24*sum(i*v for i,v in enumerate(vals,1))/p
    if not args.base:delta+=48*sum(a*G(a*(p+a)) for a in range(1,41))/p
    alpha=mass-6*R2/(pi*p)
    slope=2*alpha+m/6-delta
    must(slope>0)
    norm=12*p*mass*LL(p)/(p*p-1)
    K=6*(log(p/r)-P1+R4*log(p*r)+r*r*P2)
    t=1/sq(r)
    disc=12*(p-r*r*(1+8*t/5)**3*(1+4*t*(R(5)/8)**3/p))/(p+1)
    G0=6*(sq(R(p)/2)*R1-1)
    X=p*R2/2-Sc
    rempos=4*X-R('1.4')*G0
    if not (rempos>0 and G0>0):return None
    reserve=R(0)
    wild=R(0)
    for l in [2,3]+ps:
        if l>=p:break
        neg=pos(6*(p*R2/(2*sq(R(l)))-Sc))
        dat=24*sum(F(n*n*l) for n in range(1,11))
        dat+=12*pos(sq(R(p)/2)/sq(R(l))*R1-Sc)
        if l<5:wild+=LL(l)*mini(dat,mini(neg,2*X))
        else:reserve+=LL(l)*mini(dat,mini(neg,rempos))
    common=K+norm-disc*LL(p)-reserve
    if not (args.plain or args.base):common-=wild
    def high(v,z,err):
        e=6*(gam-L4)-12*log((v+sq(v*v-z*z))/2)+err
        coeff=LL(p)-log(4*pi*z)+(2*pi*v+R('.001'))/6
        must(coeff>0)
        return common+mass*(4*pi*v+e)+m*coeff-slope*(2*pi*v-R('.001'))
    def low(a):return common+R('5.5')*mass+m*(LL(p)+R(7)/6)+a*delta
    return G0,slope,low(91),high(R(14),R(10),R('.002')),low(18),high(R('2.7'),R('1.7'),R('.1'))
def compare(z,case,u,c,fee,p):
    gain,slope,*costs=z
    t=gain/R(u)
    return t*(1-R(fee)/(p*p))-slope,t*(R(c)+LL(1728))+costs[case]
def denominator(p,H,q):
    if H<p*LL(q):return 'none'
    if H>=2*p*LL(q):return 'possibly multiple factors'
    if H>p*LL(10**7):return 'single prime, range too large'
    out=[]
    for i in range(1,100000):
        a=2*p*i-1
        if H<p*LL(a):return ','.join(map(str,out))
        for x in [a,a+2]:
            if isp(x) and not H<p*LL(x):out.append(x)
    return 'single prime, enumeration cutoff'
def test(p):
    if not(73<=p<=647 and isp(p)):cli.error('Expected a prime between 73 and 647')
    q=minq(p);floor=p*LL(q)
    # Each comparison is of the form d*h <= b.
    z1=budget(p,40)
    z2=budget(p,(90 if p>=439 else 93 if p>=431 else 100 if p>=419 else 108 if p>=397 else 126))
    z3=budget(p,142)
    if any(z is None for z in [z1,z2,z3]):
        print(p,'OPEN (insufficient reserve)',q);return False
    dl,bl=compare(z1,0,'7.951','161.876',0,p)
    dh,bh=compare(z2,1,'7.951','161.876',0,p)
    il=mini(R(0),91*dl)-bl
    ih=87*dh-bh
    if args.base:
        rows=[(k,'8.022','247.1',165) for k in (2,3)]
    else:
        rows=[(2,'7.328','376.91',165),(3,'7.328','442.02',165),(3,'7.705','310.16',0)]
    tests=[compare(z3,*row,p) for row in rows]
    margins=[d*floor-b for d,b in tests]
    goodI=il>0 and dh>0 and ih>0
    positive=all(d>0 for d,b in tests)
    goodN=positive and all(m>0 for m in margins)
    bout='unbounded'
    if positive:
        H=tests[0][1]/tests[0][0]
        for d,b in tests[1:]:H=maxi(H,b/d)
        bout=sh(H)+' q_candidates='+denominator(p,H,q)
    print(p,'PASS' if goodI and goodN else 'OPEN','int='+str(goodI),'frac='+str(goodN),'qmin='+str(q),
          'floor='+sh(floor),'int_margins='+','.join(map(sh,[il,ih])),'d_int_hi='+sh(dh),
          'frac_margins='+','.join(map(sh,margins)),'d_frac_min='+sh(min([d for d,b in tests])),'Hfrac='+bout)
    return goodI and goodN
if __name__=='__main__':
    from time import perf_counter
    levels=([73]+[p for p in ps if 373<=p<=647]) if args.scan else (args.levels or [389,397,463])
    print('Arb',ctx.prec,'bits. Conditional on the inputs in README_zh.md. plain:',args.plain,'base:',args.base)
    start=perf_counter()
    passed=[p for p in levels if test(p)]
    print('PASS',len(passed),'of',len(levels),passed)
    print('seconds excluding startup:',round(perf_counter()-start,3))
