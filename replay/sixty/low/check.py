"""Verify the supplied residue-disc obstructions with standard Python."""
import json
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O so that assertions are enabled.")

DISCRIMINANTS = (3, 4, 7, 8, 11, 12, 16, 19, 27, 28, 43, 67, 163)
AGGREGATE = {89, 97, 101, 109, 113}


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i * v * det([r[:i] + r[i+1:] for r in rows[1:]])
               for i, v in enumerate(rows[0]))


def project(p, data, row):
    """Recover L and Q on allowed rows. Check the displayed constraints."""
    q = data["q"]
    nu, h, quadratic = (row[key] for key in ("nu", "H", "Q"))
    n = len(h)
    assert n == len(quadratic) and n >= 2
    assert all(0 <= x < q for x in h + quadratic)
    if p <= 71 or p == 149:
        assert n == len(nu) == 2
        return [(x-y) % q for x, y in zip(nu, h)], quadratic
    constraints = row.get("B", data.get("B"))
    rows = row.get("A", data.get("A"))
    if p == 107:
        scales = data["scales"]
        assert len(scales) == n and all(x % q for x in scales)
        assert constraints == [[1]*4]
        assert [2*s for s in scales] == [2, 2, 2*28, 3*(-34)]
    assert rows and len(constraints) == {163: 2, 173: 3, 179: 2, 181: 3, 193: 2}.get(p, 1)
    assert all(len(r) == n for r in constraints + rows)
    m = len(constraints)
    assert any(det([[r[j] for j in ix] for r in constraints]) % q
               for ix in combinations(range(n), m))
    for a in rows:
        for j, b in enumerate(constraints):
            if j and p in (173, 179):
                assert dot(a, b) % q == 0
            else:
                assert dot(a, b) == 0
    if p in AGGREGATE:
        assert type(nu) is int and len(rows) == 1
        values = [nu]
    else:
        assert len(nu) == n
        values = [dot(a, nu) for a in rows]
    L = [(x-dot(a, h)) % q for x, a in zip(values, rows)]
    Q = [dot(a, quadratic) % q for a in rows]
    return L, Q


def check_disc(p, d, data, row):
    q = data["q"]
    L, Q = project(p, data, row)
    # Zero correction. Divide by the full nonzero local parameter first.
    assert all(any((x+s*y) % q for x, y in zip(L, Q)) for s in range(q))
    if p == 41 and d == 7:
        u, v, *fractions = data["vertical"]
        assert sorted(u+v) == [0, 3, 28, 32]
        w = [Fraction(*f) for f in fractions]
        a = [1, 2]
        assert dot(a, w) == 0
        sols = [s for s in range(q) if (dot(a, L)+s*dot(a, Q)) % q == 0]
        assert sols == [57]
        s = sols[0]
        f = (pow(p, q-1, q*q)-1)//q
        assert f == 36
        for sign, target in [(1, [27, 28]), (0, [62, 52])]:
            c = [sign*f*z.numerator*pow(z.denominator, -1, q) % q for z in w]
            assert [(s*(x+s*y)+z) % q for x, y, z in zip(L, Q, c)] == target
            assert any(target)
    if p == 61 and d != 7:
        w = row["w"]
        assert len(w) == len(L) and any(z % q for z in w)
        for sign in (-1, 1):
            assert all(any((s*(x+s*y)+sign*z) % q for x, y, z in zip(L, Q, w))
                       for s in range(q))
    if p in (103, 107, 167, 197, 211):
        t = [(u-h) % q for u, h in zip(row["nu"], row["H"])]
        pairs = list(zip(t, row["Q"]))
        minors = [det([[1, *a], [1, *b], [1, *c]]) % q
                  for a, b, c in combinations(pairs, 3)]
        assert any(minors) if p in (103, 107) else all(minors)
    if p in (73, 79, 83, 127, 131, 137, 139, 179) or p in AGGREGATE:
        assert all(x and not y for x, y in zip(L, Q))
        return L[0]
    witness = det([L[:2], Q[:2]]) % q
    assert witness
    return witness


def main():
    data = json.loads(Path(__file__).with_name("discs.json").read_bytes())
    levels = [p for p in range(41, 212) if prime(p)]
    assert sorted(map(int, data)) == levels
    total = 0
    print("level  prime  count  first witnesses in increasing D")
    for p in levels:
        g = data[str(p)]
        q = g["q"]
        assert prime(q) and q % p == 1
        ds = [d for d in DISCRIMINANTS if pow(-d, (p-1)//2, p) == p-1]
        assert sorted(map(int, g["discs"])) == ds
        witnesses = [check_disc(p, d, g, g["discs"][str(d)]) for d in ds]
        total += len(ds)
        print(f"{p:5d}  {q:5d}  {len(ds):5d} ", *witnesses)
    assert (len(levels), total) == (35, 230)
    print("PASS 35 levels, 230 centres including the vertical tests at 41 and 61")


if __name__ == "__main__":
    main()
