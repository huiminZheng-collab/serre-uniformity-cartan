from fractions import Fraction
from math import gcd, isqrt
from functools import cache
from pathlib import Path
from collections import Counter
import json
import sys
from flint import fmpz
if not __debug__:
    raise RuntimeError('assertions required')

PAIRS79 = [(-4, -11), (-4, -67), (-11, -67)]

def chi(D, r):
    if r == 2:
        if D % 2 == 0:
            return 0
        if D % 8 == 1:
            return 1
        if D % 8 == 5:
            return -1
        raise AssertionError((D, r))
    D %= r
    if not D:
        return 0
    z = pow(D, (r - 1) // 2, r)
    return 1 if z == 1 else -1 if z == r - 1 else 0

def content_index(D, n, x):
    if D % 4 == 1:
        assert (x - n) % 2 == 0
        return (x - n) // 2
    s = isqrt(D)
    while s > 1 and D % (s * s):
        s -= 1
    d = D // (s * s)
    assert d % 4 in (2, 3) and s % 2 == 0 and x % 2 == 0
    assert all(e == 1 for _, e in fmpz(d).factor())
    return x // 2

def valuation(n, r):
    e = 0
    while n % r == 0:
        e += 1
        n //= r
    return e

def fermat(r, q):
    assert r % q
    return ((pow(r, q - 1, q * q) - 1) // q) % q

@cache
def term(D1, D2, n, x, p, q, direct_bad_place):
    D = D1 * D2
    M = (D * n * n - x * x) // 4
    assert 4 * M == D * n * n - x * x > 0 and M % p == 0
    pure_vertical = M % (p * p) != 0
    if not direct_bad_place:
        assert not pure_vertical
    ideals = []
    product = 1
    for R, e in fmpz(M).factor():
        r = int(R)
        assert R.is_prime()
        product *= r**e
        a, b = chi(D1, r), chi(D2, r)
        if a * b == -1:
            assert e % 2 == 0
            ideals.append((r, e // 2, 1))
        elif a * b == 0:
            ideals.append((r, e, a + b))
        else:
            u = valuation(gcd(n, content_index(D, n, x)), r)
            assert 2 * u <= e
            ideals.extend([(r, u, a), (r, e - u, a)])
    assert product == M
    blocked = [(r, e) for r, e, sign in ideals if sign < 0 and e % 2]
    assert len(blocked) % 2 == 1
    if len(blocked) != 1:
        return None
    r, e = blocked[0]
    if pure_vertical and r != p:
        return None
    assert r != q, ('good-prime obstruction requires separate treatment', D1, D2, n, x, r)
    weight = 1
    for _, exponent, sign in ideals:
        if sign > 0:
            weight *= exponent + 1
    if r == p:
        assert e % 2 == 1
        radius = (e + 1) // 2
        length = Fraction(radius - 1, 1) + Fraction(1, p - 1) if direct_bad_place else Fraction(radius - 1, 1)
    else:
        length = Fraction((e + 1) // 2, 1)
    unit_factor = (4 if D1 == -4 else 2) * (4 if D2 == -4 else 2) // 4
    return r, unit_factor * weight * length, (D1, D2, n, x, e)

def calc(D1, D2, n, p=79, q=317, direct_bad_place=True, stats=None):
    D = D1 * D2
    modulus = 4 * p * p
    bound = isqrt(D * n * n)
    total = Fraction(0)
    used = 0
    parity = (n * D) % 2
    for root in range(parity, 2 * modulus, 2):
        residue = D * n * n - root * root
        if direct_bad_place:
            if residue % (4 * p):
                continue
        elif residue % modulus:
            continue
        for x in range(root, bound + 1, 2 * modulus):
            answer = term(D1, D2, n, x, p, q, direct_bad_place)
            if answer is None:
                continue
            r, length, key = answer
            total += length * fermat(r, q)
            used += 1
            if stats is not None:
                stats[str(r)] += 1
    assert total.denominator == 1 or (q % total.denominator) != 0
    return int(total.numerator * pow(total.denominator, -1, q) % q), used

def main():
    values = {}
    stats = Counter()
    for D1, D2 in PAIRS79:
        for n in map(int, sys.argv[1:] or [2, 3, 5, 7]):
            value, used = calc(D1, D2, n, stats=stats)
            values[f'{D1},{D2},{n}'] = {'value_mod_317': value, 'obstructed_x_count': used}
            print(D1, D2, n, values[f'{D1},{D2},{n}'], flush=True)
    out = Path(__file__).resolve().parent / 'sample79.json'
    tmp = out.with_suffix('.tmp')
    tmp.write_text(json.dumps({'values': values, 'prime_factors': stats}, separators=(',', ':')), encoding='ascii')
    tmp.replace(out)
    print('PASS direct79 samples', flush=True)

if __name__ == '__main__':
    main()
