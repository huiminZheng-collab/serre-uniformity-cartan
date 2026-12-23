"""Outward interval replay of the two numerical tables for 293 <= p <= 359.
Standard library only. The specialization hypotheses are external inputs.
"""
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import cache
from math import isqrt, gcd, comb, factorial
import sys

if not __debug__:
    raise SystemExit("Enable assertions and rerun.")
DIG = 80
SCALE = 10**DIG
getcontext().prec = DIG + 30


class Ball:
    """Closed interval [a,b] / SCALE with exact integer endpoints."""
    __slots__ = ("a", "b")

    def __init__(self, a, b):
        assert a <= b
        self.a, self.b = a, b

    def __add__(self, y):
        y = I(y)
        return Ball(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return Ball(-self.b, -self.a)

    def __sub__(self, y):
        return self + (-I(y))

    def __rsub__(self, y):
        return I(y) + (-self)

    def __mul__(self, y):
        if type(y) is int:
            return Ball(self.a*y, self.b*y) if y >= 0 else -self * (-y)
        y = I(y)
        if self.a >= 0 and y.a >= 0:
            return Ball(self.a*y.a//SCALE, -((-self.b*y.b)//SCALE))
        w = (self.a*y.a, self.a*y.b, self.b*y.a, self.b*y.b)
        return Ball(min(w)//SCALE, -((-max(w))//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int and y > 0:
            return Ball(self.a//y, -((-self.b)//y))
        y = I(y)
        assert y.a > 0
        return self * Ball(SCALE**2//y.b, -((-SCALE**2)//y.a))

    def __rtruediv__(self, y):
        return I(y)/self

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        x, z = self, I(1)
        while n:
            if n & 1:
                z = z*x
            n //= 2
            if n:
                x = x*x
        return z

    def __lt__(self, y):
        return self.b < I(y).a

    def __gt__(self, y):
        return self.a > I(y).b

    def __str__(self):
        def endpoint(a):
            d, f = divmod(abs(a), 10**10)
            return ("-" if a < 0 else "") + f"{d}.{f:010d}"
        k = SCALE//10**10
        return "["+endpoint(self.a//k)+","+endpoint(-((-self.b)//k))+"]"


def I(x):
    if isinstance(x, Ball):
        return x
    if type(x) is int:
        return Ball(x*SCALE, x*SCALE)
    assert isinstance(x, (str, Fraction))
    return exact(Fraction(x))


@cache
def exact(x):
    n, d = x.numerator*SCALE, x.denominator
    return Ball(n//d, -((-n)//d))


def maximum(*xs):
    return Ball(max(I(v).a for v in xs), max(I(v).b for v in xs))


def minimum(*xs):
    return -maximum(*(-I(v) for v in xs))


def sqrt(x):
    x = I(x)
    assert x.a >= 0
    return Ball(isqrt(x.a*SCALE), isqrt(x.b*SCALE)+1)


def increasing(x, method):
    # Decimal ln and exp are correctly rounded. Widen by one decimal ulp
    # on each side before converting back to fixed point.
    x = I(x)
    def value(a):
        v = Decimal(a).scaleb(-DIG)
        assert Fraction(v) == Fraction(a, SCALE)
        return method(v)
    l, h = value(x.a).next_minus(), value(x.b).next_plus()
    return Ball(I(Fraction(l)).a, I(Fraction(h)).b)


def log(x):
    return increasing(x, Decimal.ln)


def exp(x):
    x = I(x)
    if x.b < -300*SCALE:
        # exp(3) > 10 from its first four terms, hence exp(-300) < 10^-100.
        return Ball(0, 1)
    return increasing(x, Decimal.exp)


def atan_inv(a):
    n = 82
    v = sum(Fraction((-1)**k, (2*k+1)*a**(2*k+1)) for k in range(n))
    return Ball(I(v).a, I(v+Fraction(1, (2*n+1)*a**(2*n+1))).b)


pi = 16*atan_inv(5)-4*atan_inv(239)
u = I("7.314")
c = log(1728)
eta, J = I("1.03888"), I("823055/800000")
TINY = I("1e-8")


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def poly(a, x):
    z = I(0)
    for t in reversed(a):
        z = z*x+t
    return z


def W(x):
    return poly((100000, 9480, 480, -1820, 182), x)*exp(-x)/100000


def quartic(p, r):
    A, B = p*r, p/r
    m = 6*J*sqrt(2*p*r**3)+I(".001")
    k = 6*eta*r/pi
    z = I("2.001")+I("1.4144")*J*sqrt(p*r**3)
    sigma = 12*p*(1+r*r)*log(p)/(p*p-1)
    t = 4*10**9*exp(-pi*B/4)
    assert B > 1900 and t < TINY
    assert 12*r*r*sqrt(B/2)*t+96*exp(-3*pi*B/2) < ".001"
    assert 6*r < 12*eta/pi and 2+m/6 < z < 4 and z > k
    assert 4*pi*(1-k/p)-sigma > 12+I(".02")*(1+r*r)
    hw = -4*I(".0249")+28*I(".00273")/3
    E = 6*(log(B)+r*r*log(A)+hw)+I("1.5")*(1+r*r)-12
    E += m*(log(p)-I("3.44"))+22*k
    return z-k, E


# Integer coefficients of the degree twenty functional in the paper.
BW = (10000000000000000, -2274173445604068, -817385622785824,
      31917811682097, 725960490461210, -850649019053974,
      2711630439565206, -6763225592389301, 12541842190805264,
      -19409277479203300, 24888810267799597, -28306755080715278,
      34634985941558969, -49048702596228848, 67403939900575196,
      -75385951450882107, 62622314636513172, -36483050437551889,
      13980828675900969, -3152684549726431, 316627747874625)


def degree20(p, r):
    b = [Fraction(i, 10**16) for i in BW]
    q = r*r
    d = [(-1)**j*sum(comb(i+1,j+1)*b[i] for i in range(j,21)) for j in range(21)]
    def weight(a, v):
        coeff = [I(y/factorial(i)) for i,y in enumerate(a)]
        return lambda n: poly(coeff,v*n)*exp(-v*n)
    f = weight(b,2*pi/(p*r))
    h = weight(d,2*pi*r/p)
    g = lambda n: q*h(n)
    a, B = p*r, p/r
    assert 4*q*exp(-pi*801**2/B)/(1-exp(-pi*1603/B)) < "1e-24"
    assert 72*exp(-pi*B)/(1-exp(-3*pi*B)) < "1e-24"
    vals = [g(i*i) for i in range(1,801)]
    m = 12*(2*sum(vals)+I("1e-24"))+I("1e-24")
    M = 1+g(0)
    slope = 2*(M-6*r*I(sum(b))/(pi*p))+m/6
    slope -= 24*sum(j*x for j,x in enumerate(vals,1))/p
    K = log(B)+g(0)*log(a)
    for i in range(1,21):
        K += I(b[i])*(q*(i+1)*I(sum(Fraction(1,t) for t in range(2,i+2)))-I(1)/i)
    v, y = I("2.7"), I("1.7")
    E = M*(4*pi*v+6*(I(".577216")-log(4*pi))-12*log((v+sqrt(v*v-y*y))/2)+I(".1"))
    E += m*(log(p/(4*pi*y))+(2*pi*v+I(".001"))/6)
    E += 6*K+12*p*M*log(p)/(p*p-1)
    assert E < "107.383" and 0 < slope < "3.259170"
    return f, g, slope, E

# Pole coefficient times 10^7, first possible pole prime, candidate orders,
# ordinary comparison primes, worst discriminant, manuscript lower/upper.
CASES = {
    293: (4308313,587,(3,7,8,11,12,19,27,28,163),(587,1759,3517,5861),3,"1045.310","850.963"),
    307: (2654810,613,(4,7,11,16,19,28),(1229,),28,"753.501","744.355"),
    311: (2197491,1867,(3,4,7,8,12,16,27,28,67,163),(1867,),163,"703.804","694.299"),
    313: (1971188,1877,(7,28,43,67),(1879,),67,"693.255","676.350"),
    317: (1523146,1901,(3,8,12,19,27,163),(8243,9511),163,"719.428","639.719"),
    331: (0,661,(4,16,19,43,67,163),(1987,7283),163,"588.080","571.750"),
}
EXTRA = {(311,3):(47,), (311,67):(47,83), (311,163):(47,83,89,113),
         (313,43):(83,), (313,67):(83,103)}


def marked(p):
    w, pole, orders, places, worst, lower, upper = CASES[p]
    assert pole == next(i for i in range(2,pole+1) if i % p in (1,p-1) and prime(i))
    assert all(prime(l) and l % p == 1 for l in places)
    tau = I(w)/(p*10**7)
    if p == 293:
        r = I(".225")
        F,G,lam,E = degree20(p,r)
    else:
        r = I(".135" if p==331 else ".16")
        lam,E = quartic(p,r)
        F = lambda n: W(2*pi*n/(p*r))
        G = lambda n: r*r*W(2*pi*r*n/p)
    count = {293:16,331:6}.get(p,8)
    anti = [12*F(j*j) for j in range(1,count+1)]
    g = sum(anti)
    loss = sum(log(l)*sum(anti[l-1::l]) for l in range(5,count+1) if prime(l))
    if p==331:
        assert g > "23.17" and loss < ".51" and lam < "3.047" and E < 61
        g,loss,lam,E = map(I,("23.17",".51","3.047","61"))
    s = g/u-lam
    ds = s-tau*g/u
    assert ds > 0 and s > 0
    L = p*log(pole)
    caps = [E+lam*(160+c)]
    if p==293:
        caps = [E+lam*(I("220.2")/(1-tau)+c)]
    elif p==331:
        caps.append(E+lam*I("242.2")-s*(L-I("220.2")))
    else:
        caps += [E+lam*228+s*206-ds*L,
                 E+lam*(I("220.2")+c)+s*I("192.2")-ds*L]
    cap = maximum(*caps)+loss
    print("p",p,"g",g,"lambda",lam,"E",E,"loss",loss,"adjusted slope",ds)
    print(" bounds before loss",*caps)
    if p in (293,311,313):
        test, big = (24,22),(68,48)
    elif p==331:
        test, big = (14,14),(55,45)
    else:
        test, big = (25,25),(90,59)

    @cache
    def coeff(n):
        return 24*G(n)

    @cache
    def box(D, dims):
        X,Y = dims
        assert D % 4 in (0,3)
        a = D % 2
        M = Counter(x*x+a*x*y+((D+a)//4)*y*y
                    for y in range(1,Y+1) for x in range(-X,X+1))
        limit = 1987 if p==331 else p*p if p in (293,311,313) else max(M)+1
        assert min(M)>0
        return {n:k*coeff(n) for n,k in M.items() if n % p and n < limit}

    charge = g if p==331 else 7*g/5
    for D,e in ((3,3),(4,2)):
        if D==3 and (2*(p+1))%3:
            continue
        data = box(D,test)
        base = sum(data.values())
        lost = [I(0)]
        for l in range(5,max(data)+1):
            if prime(l) and l!=p:
                lost.append(sum(data.get(n,0) for n in range(l,max(data)+1,l)))
        inertia = (base-maximum(*lost))/e
        assert inertia > charge, (p,D,inertia,charge)
        print("  inertia D",D,"minimum",inertia)

    def price(l,D,dims):
        amt = sum(v for n,v in box(D,dims).items() if n%l)
        if D in (3,4):
            amt = amt/(3 if D==3 else 2)-charge
        return amt*log(l)

    @cache
    def ordinary(l):
        assert prime(l) and l%p not in (0,1,p-1) and 4*l<p*p
        return minimum(*(price(l,4*l-t*t,(36,12)) for t in range(1,isqrt(4*l)+1)
                         if pow(t*t-4*l,p//2,p)==p-1))

    earned = {}
    for D in orders:
        assert pow(-D,p//2,p)==p-1
        take = places
        if p==293 and D!=163:
            take = places[:2]
        if (p==317 and D!=163) or (p==331 and D==4):
            take = places[:1]
        extra = EXTRA.get((p,D),())
        earned[D] = sum(price(l,D,big) for l in take)
        earned[D] += sum(minimum(ordinary(l),price(l,D,(36,12))) for l in extra)
        print("  D",D,"places",take,"extra",extra,"lower",earned[D])
    assert all(earned[worst]<v for D,v in earned.items() if D!=worst)
    gap = earned[worst]-cap
    print(" comparison",p,"D",worst,"minimum",earned[worst],"upper",cap,"gap",gap,flush=True)
    assert earned[worst]>lower and cap<upper and I(lower)>I(upper), (p,lower,upper)

MARGINS = {337:("11.985",".794","3.972"),
           347:("3.979","42.812","45.755"),
           349:("5.363","62.343","65.395"),
           353:("8.133","101.985","105.255"),
           359:("12.287","162.887","166.481")}


def tangency(l, r):
    a = (823055,57840,-11448,-11648,1456)
    x = 2*pi*r*sqrt(l)/sqrt(3)
    t = minimum(maximum(x,"3.6"),I(16)/3)
    factor = exp(-t)/800000
    value = factor*poly(a,t)
    deriv = factor*poly([j*a[j] for j in range(1,5)],t)-value
    bend = 72*(value-t**3*deriv/2*(1/(x*x)-1/(t*t)))
    return maximum(0,minimum(bend,24*exp(-2)*poly(a,I(2))/800000))


def unmarked(p,r):
    A, B = r*p, p/r
    lam, E = quartic(p,r)
    g = 6*(J*sqrt(A/2)-1)
    assert B > 2400 and 256*exp(3*pi*r/8)/(9*pi*pi)<"3.4"
    assert 12*(p-I("3.4"))/(p+1)>"11.8"
    if p==337:
        assert gcd((p+1)//2,12)==1
    z = r*r*sqrt(B/2)
    D = 12*z*(eta*sqrt(B/2)-J-TINY)
    reserve = I(0)
    for l in range(2,p):
        if not prime(l):
            continue
        h = sqrt(l)
        x = J*sqrt(A/(2*l))-1
        y = 12*z*(J/(r*h)-J-TINY)
        if l!=5:
            args = [2*pi*l*j*j/A for j in range(1,6)]
            assert all(t>7 or t<7 for t in args)
            x = maximum(x,2*sum(W(t) for t in args if t<7))
            y = maximum(y,z*(tangency(l,r)-72*TINY))
        mass = 12*maximum(x,0)+maximum(y,0)
        other = 6*z*(eta*sqrt(B/2)/h-J-TINY)
        assert other>0
        b = minimum(mass,other)
        if l<5 and p!=337:
            b = minimum(b,D/6)
        if l>=5:
            assert D/3-b>7*(g+6)/5
        assert b.a>=0
        reserve += b*log(l)
    X = reserve-E+I("11.8")*log(p)
    slope = g/u-lam
    assert slope>0
    print("p",p,"r",r,"reserve",reserve,"lambda",lam,"slope",slope)
    return X,lam,slope


def split(p):
    X,lam,_ = unmarked(p,I(".102" if p==337 else ".10"))
    first = X-lam*(I("155.531")+c)
    X,lam,s = unmarked(p,I(".138" if p==337 else ".12"))
    L = p*log(2*p-1)
    second = X-lam*228+s*(L-206)
    third = X-lam*(I("220.2")+c)+s*(L-I("192.2"))
    print(" margins",p,first,second,third,flush=True)
    for x,target in zip((first,second,third),MARGINS[p]):
        assert x>target and I(target)>0, (p,x,target)


def run():
    assert set(CASES)|set(MARGINS)=={n for n in range(293,360) if prime(n)}
    assert I("9.649") < 7*u/5 and 160-c>152
    assert 1728*(exp(28)-1)>exp(22)
    for p in CASES:
        marked(p)
    for p in MARGINS:
        split(p)
    print("PASS: 11 conditional numerical comparisons. No geometric inputs proved.")


if __name__=="__main__":
    try:
        run()
    except Exception as exc:
        print("FAIL:",type(exc).__name__,str(exc),file=sys.stderr,flush=True)
        raise
