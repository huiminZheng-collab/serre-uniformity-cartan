from pathlib import Path
from math import isqrt
import json
import os
from flint import nmod_poly, nmod_mat
if not __debug__:
    raise RuntimeError('assertions required')
here = Path(__file__).resolve().parent
root = here.parent
q, g, p = 317, 228, 79
Z = json.loads((root / 'rank79' / 'integral79.json').read_bytes())
P = nmod_poly([x % q for x in Z['P']], q)
dP = P.derivative()
unit, inv, _ = dP.xgcd(P)
assert unit == 1
primes = [n for n in range(2, p) if all(n % r for r in range(2, isqrt(n) + 1))]
T = {1: nmod_poly([1], q)}
for n in range(2, 2001):
    if n % p == 0:
        continue
    r = next(i for i in range(2, n + 1) if n % i == 0)
    if r >= p:
        continue
    if n == r:
        T[n] = nmod_poly(Z['T'][str(n)], q) * inv % P
    elif n // r in T:
        w = n // r
        T[n] = (T[w] * T[r] - (r * T[w // r] if w % r == 0 else 0)) % P

def matrix(L):
    return nmod_mat([[int(T[n][j]) for j in range(g)] for n in L], q)
for limit in (100, 200, 300, 500, 1000, 2000):
    ns = [n for n in range(2, limit + 1) if n in T and isqrt(n)**2 != n]
    R = matrix(ns)
    rank = R.rank()
    print('limit', limit, 'smooth indices', len(ns), 'rank', rank, flush=True)
    if rank == g and len(ns) >= g + 20:
        rr, d = R.transpose().rref()
        piv = [next(j for j in range(rr.ncols()) if rr[i, j]) for i in range(d)]
        selected = [ns[i] for i in piv]
        det = int(matrix(selected).det())
        assert det
        out = dict(stage='smooth_hecke_indices', limit=limit, ns=ns, selected=selected, extra=[n for n in ns if n not in selected], pivot_determinant=det, coordinates={str(n): list(map(int, T[n].coeffs())) for n in ns})
        tmp = here / 'smooth_indices79.tmp.json'
        tmp.write_text(json.dumps(out, separators=(',', ':')), encoding='ascii')
        os.replace(tmp, here / 'smooth_indices79.json')
        print('PASS smooth full rank, det', det, flush=True)
        break
else:
    raise AssertionError('smooth indices did not span')
