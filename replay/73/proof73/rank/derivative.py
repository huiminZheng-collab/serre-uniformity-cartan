"""Directed dyadic enclosures. All bounds and decisions use Python integers."""
from math import factorial,isqrt
import json
from pathlib import Path
assert __debug__
N=1280
S=1<<N
G=193
eps=S>>704
source=Path('../evidence/source/level73/serre73_wave1/rank')
Z=json.loads((source/'integral73.json').read_bytes())
P=Z['P']
D=[i*c for i,c in enumerate(P)][1:]
B={int(k):u for k,u in Z['T'].items()}
assert len(P)==G+1 and P[-1]==1
def up(a,b):return -((-a)//b)
def value(f,x,k=N):
    # floor after each multiplication. Error, scaled by S, bounded by 5^193.
    v=0
    for b in f[::-1]:v=((v*x)>>k)+(b<<N)
    return v
er=5**G
def sign(x,k=N):
    v=value(P,x,k)
    if abs(v)>er:return (v>0)-(v<0)
    # Ambiguous sign, including exact roots. Evaluate the homogenization.
    a=0
    for i,c in enumerate(P[::-1]):a=a*x+(c<<(k*i))
    return (a>0)-(a<0)
def roots():
    for k in range(10,22):
        bounds=[]
        a=-(5<<k);sa=sign(a,k)
        for b in range(a+1,(5<<k)+1):
            sb=sign(b,k)
            if sb==0:bounds.append((b,b,0))
            elif sa*sb<0:bounds.append((a,b,sa))
            a,sa=b,sb
        print('grid exponent',k,'count',len(bounds),flush=True)
        if len(bounds)==G:break
    assert len(bounds)==G
    xs=[]
    for a,b,sa in bounds:
        l,r=a<<(N-k),b<<(N-k)
        if a==b:
            assert sign(l)==0
            xs.append(l);continue
        x=(l+r)//2
        for _ in range(128):
            v=value(P,x)
            if abs(v)<er*er:
                if l<x-eps and x+eps<r and sign(x-eps)*sign(x+eps)==-1:break
            d=value(D,x)
            z=x-(v*S//d) if d else l
            sx=sign(x)
            if sx==0:break
            if sx==sa:l=x
            else:r=x
            x=z if l<z<r else (l+r)//2
        else:
            while r-l>eps:
                x=(l+r)//2
                sx=sign(x)
                if sx==sa:l=x
                elif sx:r=x
                else:l=r=x
            x=(l+r)//2
        xs.append(x)
    assert len(xs)==G and xs[0]>-5*S+eps and xs[-1]<5*S-eps
    assert all(x+eps<y-eps for x,y in zip(xs,xs[1:]))
    signs=[(sign(x-eps),sign(x+eps)) for x in xs]
    assert all(a*b==-1 for a,b in signs)
    print('all disjoint root brackets certified, radius 2^-704',flush=True)
    return xs,signs
# Closed interval [lo/S,hi/S]. Use a common denominator in every operation.
class I:
    def __init__(self,l,r=None):
        self.l=l;self.r=l if r is None else r
        assert type(self.l)==type(self.r)==int and self.l<=self.r
    def __neg__(self):return I(-self.r,-self.l)
    def __add__(self,v):return I(self.l+v.l,self.r+v.r)
    def __sub__(self,v):return self+(-v)
    def __mul__(self,v):
        w=[x*y for x in self.tup() for y in v.tup()]
        return I(min(w)//S,up(max(w),S))
    def scale(self,n):
        if n<0:return -self.scale(-n)
        return I(self.l*n,self.r*n)
    def over(self,n):
        assert n>0
        return I(self.l//n,up(self.r,n))
    def __truediv__(self,v):
        if v.r<0:return (-self)/(-v)
        assert v.l>0
        return self*I(S*S//v.r,up(S*S,v.l))
    def tup(self):return self.l,self.r
    def decimal(self,d=16):
        m=10**d
        def F(x):return ('-' if x<0 else '')+str(abs(x)//m)+'.'+str(abs(x)%m).rjust(d,'0')
        return F(self.l*m//S),F(up(self.r*m,S))
one=I(S)
def radius(b):return I(-b,b)
def evalroot(f,x):
    der=sum(i*abs(a)*5**(i-1) for i,a in enumerate(f) if i)
    return I(value(f,x))+radius(er+eps*der)
def ataninv(d):
    K=86
    val=sum((one.over((2*i+1)*d**(2*i+1)).scale((-1)**i) for i in range(K)),I(0))
    return val+radius(up(S,d**(2*K+1)))
def logunit(y):
    # log y=2 atanh((y-1)/(y+1)), 1<=y<=2
    assert S<=y.l<=y.r<=2*S
    z=(y-one)/(y+one)
    K=102;a=z*z;t=z;val=I(0)
    for i in range(K):
        val=val+t.over(2*i+1)
        t=t*a
    return val.scale(2)+I(0,up(3*S,3**(2*K+1)))
log2=logunit(one.scale(2))
def logpos(y):
    k=y.l.bit_length()-S.bit_length()
    assert k>=0
    return logunit(y.over(1<<k))+log2.scale(k)
def expneg(x):
    K=128
    assert 0<=x.l<=x.r<7*S
    t=one;val=t
    for i in range(1,K+1):
        t=(t*(-x)).over(i)
        val=val+t
    return val+radius(up(S*7**(K+1),factorial(K+1)))
def E1(x):
    # Integrate Taylor polynomial for exp(-t) / t from x to 80, enclose both remainders.
    K=384
    assert 0<x.l<=x.r<7*S
    a=one;b=one
    val=logpos(one.scale(80)/x)
    for i in range(1,K+1):
        a=a.scale(-80).over(i)
        b=(b*(-x)).over(i)
        val=val+(a-b).over(i)
    rem=up(S*80**(K+1),(K+1)*factorial(K+1))
    return val+radius(rem)+I(0,up(S,80*2**80))
def run():
    xs,signs=roots()
    c=(ataninv(5).scale(16)-ataninv(239).scale(4)).scale(2).over(73)
    print('c',c.decimal(36),flush=True)
    t=c.scale(73)
    tail=expneg(t).scale(4)/(t*(one-expneg(c)))
    print('tail upper factor',tail.decimal(24))
    assert tail.r*10**9<14415392*S
    weights={n:E1(c.scale(n)).scale(2).over(n) for n in range(1,73)}
    assert all(u.l>0 for u in weights.values())
    small={n:next(l for l in range(2,n+1) if n%l==0) for n in range(2,73)}
    vals=[]
    tr={l:I(0) for l in (2,5,13,20)}
    cert={'bits':N,'radius_num':eps,'c':c.tup(),'tail':tail.tup(),'weights':{n:w.tup() for n,w in weights.items()},'roots':[]}
    for x,sg in zip(xs,signs):
        d=evalroot(D,x)
        a={1:one}
        for n in range(2,73):
            l=small[n];m=n//l
            if m==1:a[n]=evalroot(B[n],x)/d
            else:a[n]=a[m]*a[l]-(a[m//l].scale(l) if m%l==0 else I(0))
            assert -2*n*S<=a[n].l<=a[n].r<=2*n*S
        for l in tr:tr[l]=tr[l]+(a[l] if l!=20 else a[20]-a[5])
        val=sum((a[n]*w for n,w in weights.items()),I(0))
        vals.append(val.l-tail.r)
        cert['roots'].append({'x_num':x,'signs':sg,'main':val.tup(),'Lprime_lower_num':vals[-1]})
    j=vals.index(min(vals))
    print('least lower bound',j,I(vals[j]).decimal(20))
    print('integral traces', {l:w.decimal(10) for l,w in tr.items()})
    assert min(vals)*10**9>326573832*S
    for l,t0 in ((2,-16),(5,-33),(13,-27),(20,-46)):
        w=tr[l]
        assert (t0-1)*S<w.l<=t0*S<=w.r<(t0+1)*S
    cert['trace_intervals']={l:w.tup() for l,w in tr.items()}
    Path('logs/derivative-bounds.json').write_text(json.dumps(cert))
    print('PASS')
if __name__=='__main__':run()
