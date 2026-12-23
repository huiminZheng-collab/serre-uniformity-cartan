"""Finite comparison at p=283, conditional on the marked fibres and the cover bounds.
Run with python -B example.py (python-flint). No network or external data files.
"""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, gcd, isqrt
from flint import arb as R, ctx, nmod_poly

if not __debug__:
    raise RuntimeError("Use ordinary Python, without -O")
ctx.prec = 220
ctx.threads = 1
p = 283
main = (1699, 6793, 9623)
extra = (521, 1087, 1459)

# Assumed full intersection with its projected fibres, not a sample of a proof
# of exhaustiveness.  Value = (j at 1699, fibre at each of the three primes).
# Tuples of integers give ordinary traces. Strings are trace-zero anti-axis IDs.
hits = {
    (170, 79, 237): (29, "A40 A88", (-134, 96, 134, -96), "A63 A29"),
    (43, 8, 197): (23, "A22", "A29", "A94"),
    (268, 88, 7): (1212, (80,), "A77", (171,)),
    (121, 263, 50): (365, "A1", (-134,), "A55"),
    (198, 99, 113): (834, "A33", "A72", "A28"),
    (271, 175, 85): (1250, (73,), "A59", (-137,)),
}
# Assumed unique full marked preimages for the indicated pair at each place.
# Entries: (first weight, second weight), target pair, j, fibre, new readout.
more = {
    521: ((2, 8), (271, 85), 232, "A113", {14: 31}),
    1087: ((2, 14), (271, 31), 7, "A93", {}),
    1459: ((2, 8), (271, 85), 365, (-72,), {}),
}
# Rational CM j-values indexed by the absolute discriminant.
CM = {4: 1728, 7: -15**3, 11: -32**3, 16: 66**3, 28: 255**3, 163: -640320**3}

def prime(q):
    return q >= 2 and all(q % i for i in range(2, isqrt(q)+1))

def units(q):
    """Compute H(k) = sum i^k log_z((1-z^i)^((q^m-1)/p))."""
    m = 1 if q in main else 3
    assert prime(q) and q > p and 4*q < p*p and pow(q, m, p) == 1
    if m == 1:
        e = (q-1)//p
        z = next(pow(i, e, q) for i in range(2, q) if pow(i, e, q) != 1)
        log = {pow(z, i, q): i for i in range(p)}
        vals = [log[pow(1-pow(z, i, q), e, q)] for i in range(1, p)]
        keys = (2, 4, 8, 16)
    else:
        assert q % p != 1
        X = nmod_poly([0, 1], q)
        f = next(f for a in range(1, q) if (f := X**3+X+a).gcd(X.pow_mod(q, X**3+X+a)-X).degree() == 0)
        e = (q**3-1)//p
        z = next(t for i in range(q) if (t := (X+i).pow_mod(e, f)) != 1)
        assert z.pow_mod(p, f) == 1
        powers = [z.pow_mod(i, f) for i in range(p)]
        log = {tuple(map(int, t.coeffs())): i for i, t in enumerate(powers)}
        vals = [log[tuple(map(int, (1-t).pow_mod(e, f).coeffs()))] for t in powers[1:]]
        keys = (2, 8, 14)
    assert len(log) == p
    H = {k: sum(pow(i, k, p)*a for i, a in enumerate(vals, 1)) % p for k in keys}
    if m == 1:
        assert all(H[k] for k in (2, 4, 8))
        cusps = {tuple(pow(a, k, p)*(pow(2, -2*k, p)-4)*H[2*k]*pow(H[k], -1, p) % p
                       for k in (2, 4, 8)) for a in range(1, (p+1)//2)}
        assert len(cusps) == p//2 and cusps.isdisjoint(hits)
    else:
        assert H[2] and H[14] and (H[8] == 0) == (q == 1087)
    print("q", q, "H", H)
    return H

def check_fibre(q, D, fibre):
    """Check reductions by point counting. Axis names only identify the input rows."""
    j = CM[D] % q
    assert j and (j == 1728 % q) == (D == 4)
    if D == 4:
        e = gcd(4, q-1)
        models = {pow(a, (q-1)//e, q): (a, 0) for a in range(1, q)}
        assert len(models) == e
    else:
        t = j*pow(1728-j, -1, q) % q
        models = {0: (3*t, 2*t)}
    sq = {x*x % q for x in range(1, q)}
    traces = []
    for a, b in models.values():
        assert (4*a**3+27*b*b) % q
        traces.append(sum(0 if t == 0 else (-1 if t in sq else 1)
                          for t in ((x**3+a*x+b) % q for x in range(q))))
    if isinstance(fibre, str):
        axes = fibre.split()
        assert all(v[0] == "A" and 0 <= int(v[1:]) < 142 for v in axes)
        assert len(axes) == len(traces) and not any(traces) and (-D) % q not in sq
    else:
        assert sorted(fibre) == sorted(traces) and (-D) % q in sq
        for t in traces:
            c = isqrt((4*q-t*t)//D)
            assert t and c % p and 4*q-t*t == D*c*c

def identify():
    assert prime(p) and all(pow(-D, p//2, p) == p-1 for D in CM)
    H = {q: units(q) for q in main+extra}
    by_j = {j % main[0]: D for D, j in CM.items()}
    assert len(by_j) == len(hits) == len(CM)
    assert {row[0] for row in hits.values()} == set(by_j)
    for v, (j0, *fibres) in hits.items():
        D = by_j[j0]
        rho = dict(zip((2, 4, 8), v, strict=True))
        places = dict(zip(main, fibres, strict=True))
        if D == 163:
            for q in extra:
                keys, wanted, j, fibre, added = more[q]
                assert tuple(rho[k] for k in keys) == wanted and j == CM[D] % q
                assert all(H[q][k] for k in (*keys, *added))
                assert not rho.keys() & added.keys()
                rho.update(added)
                places[q] = fibre
        for q, fibre in places.items():
            check_fibre(q, D, fibre)
        yield D, rho, tuple(places)

# Exact W20 coefficients in the manuscript's order.
b = [Q(i, 10**16) for i in (
    10000000000000000, -2274173445604068, -817385622785824,
    31917811682097, 725960490461210, -850649019053974,
    2711630439565206, -6763225592389301, 12541842190805264,
    -19409277479203300, 24888810267799597, -28306755080715278,
    34634985941558969, -49048702596228848, 67403939900575196,
    -75385951450882107, 62622314636513172, -36483050437551889,
    13980828675900969, -3152684549726431, 316627747874625)]
d = [(-1)**j*sum(comb(i+1, j+1)*b[i] for i in range(j, 21)) for j in range(21)]

def real(x):
    return R(x.numerator)/x.denominator

r, pi = R(232)/1000, R.pi()
A, B = p*r, p/r
x = (p*r/2).sqrt()*real(sum(c*Q(comb(2*i, i), 4**i) for i, c in enumerate(b)))
G0 = 6*(x-1)

def make_weight(coefficients, scale, multiplier):
    poly = [real(c/factorial(i)) for i, c in enumerate(coefficients)]
    @cache
    def value(n):
        y = 2*pi*n/scale
        t = poly[-1]
        for c in reversed(poly[:-1]):
            t = t*y+c
        v = multiplier*t*(-y).exp()
        assert v > 0
        return v
    return value

F, G = make_weight(b, A, 1), make_weight(d, B, r*r)

def cap():
    """Apply the short bound and the three assumed spectral lines."""
    g = G(0)
    M, eta = 1+g, r*real(sum(b))
    h = sum(real(c)*(-R(1)/i + r*r*(i+1)*sum(R(1)/j for j in range(2, i+2)))
            for i, c in enumerate(b) if i)
    K = 6*(B.log()+g*A.log()+h)
    sigma = 12*p*M*R(p).log()/(p*p-1)
    assert 4*r*r*(-pi*801**2/B).exp()/(1-(-pi*1603/B).exp()) < R("1e-28")
    assert 72*(-pi*B).exp()/(1-(-3*pi*B).exp()) < R("1e-28")
    sc = g+2*sum(G(i*i) for i in range(1, 801))+R("1e-24")
    m = 12*(sc-g)+R("1e-24")
    delta = 24*sum(i*G(i*i) for i in range(1, 801))/p
    lam = 2*(M-6*eta/(pi*p))+m/6-delta
    reserve = R(0)
    for l in range(5, p):
        if prime(l):
            y = R(l).sqrt()
            z = 24*sum(F(i*i*l) for i in range(1, 11))+12*(x/y-sc).max(0)
            reserve += z.min(6*(p*eta/(2*y)-sc).max(0)).min(4*(p*eta/2-sc)-7*G0/5)*R(l).log()
    base = K+sigma-reserve
    v, a = R("2.7"), R("1.7")
    E0 = R("5.5")*M+m*(R(p).log()+R(7)/6)+18*delta
    E1 = M*(4*pi*v+6*(R(".577216")-(4*pi).log())-12*((v+(v*v-a*a).sqrt())/2).log()+R(".1"))
    E1 += m*((p/(4*pi*a)).log()+(2*pi*v+R(".001"))/6)-lam*(2*pi*v-R(".001"))
    short = base+E0+88*lam
    print("G0", G0.str(15), "Lambda", lam.str(15), "short bound", short.str(15))
    # Input intervals, including a separate 2.4 allowance on each sextic row.
    u6 = R("[7.2315186383914463 +/- 5e-17]")
    profiles = (
        ("d <= 10", E0, 154, u6, R("[398.94719479803608 +/- 6e-15]")+R("2.4")),
        ("10 <= d <= 14", E1, 154, u6, R("[515.91884974329220 +/- 3e-15]")+R("2.4")),
        ("d >= 14", E1, 0, R("[7.2273901737413856 +/- 5e-17]"), R("[522.748345169347 +/- 9e-13]")))
    bound = short
    for name, err, f, u, C in profiles:
        slope = G0/u*(1-R(f)/(p*p))-lam
        cost = base+err+G0/u*(C+R(1728).log())
        assert slope > 0
        print(name, "slope", slope.str(10), "bound", cost.str(15))
        bound = bound.max(cost)
    assert bound < R("1583.596873")
    return bound

def charge(D, q):
    e = 2 if CM[D] % q == 1728 % q else 1
    count, total = 0, R(0)
    for y in range(1, isqrt(8192//D)+1):
        a = isqrt(8192-D*y*y)
        for u in range(-a, a+1):
            if (u-D*y) % 2:
                continue
            n, remainder = divmod(u*u+D*y*y, 4)
            assert not remainder
            if 2 <= n <= 2048 and gcd(n, p*q) == 1:
                count += 1
                total += G(n)
    return count, (24*total/e-(7*G0/5 if e == 2 else 0))*R(q).log()

if __name__ == "__main__":
    upper = cap()
    for D, rho, places in identify():
        print("discriminant", -D, "coordinates", rho)
        counts, total = [], R(0)
        for q in places:
            n, pay = charge(D, q)
            counts.append(n)
            total += pay
            print("   q", q, "j", CM[D] % q, "count", n, "charge", pay.str(14))
        print("   sum", total.str(15), "margin", (total-upper).str(12))
        if D == 163:
            assert counts == [459, 461, 461, 461, 461, 459]
            assert total > R("1641.7417")
        else:
            assert total > 2541
        assert total-upper > R("58.1449")
    print("PASS conditional on the inputs in README.md")
