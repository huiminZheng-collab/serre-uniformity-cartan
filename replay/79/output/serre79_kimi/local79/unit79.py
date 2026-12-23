"""Cyclotomic unit channels at p=79; adapted independently from the level-73 formulas."""
from math import factorial
from flint import nmod_poly as P

if not __debug__:
    raise RuntimeError("run with assertions enabled")

p = 79
nu = 3
K = tuple(range(2, p - 1, 2))


def units():
    t = P([0, 1], p)
    z = t + 1
    E = {}
    for i in range(1, p // 2 + 1):
        a = (z**i - 1) // t
        E[i] = (a * a * pow(i, -2, p)).mul_low(z.pow_trunc(p + 1 - i, p - 1), p - 1)
        assert E[i][0] == 1
    C = {}
    for k in K:
        d = p - 1 - k
        R = P([1], p)
        for i, A in E.items():
            R = R.mul_low(A.pow_trunc(pow(i, k, p), p - 1), p - 1)
        assert R.truncate(d) == 1
        C[k] = int(R[d])
        if not C[k]:
            assert R == 1
    return C


def bernoulli():
    B = P([pow(factorial(i + 1), -1, p) for i in range(p - 1)], p).inverse_series_trunc(p - 1)
    return {d: int(B[d]) * factorial(d) % p for d in K}


def rho(k, C):
    m = (p + 1) * (p - 1 - k)
    if C[k]:
        return pow(4 * nu, k // 2, p) * pow(m * C[k], -1, p) % p
    return None
