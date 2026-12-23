from pathlib import Path
from array import array
import json
import os
import sys
import time

if not __debug__:
    raise RuntimeError('enable assertions')

work = Path(__file__).resolve().parent
closure = work.parent / 'closure79'
sys.path.insert(0, str(closure))
from forms79 import base, po, mat, piv, q, p, g, h, c, vec, table, kernel, mdeg
import core79

N = 3 * mdeg + 1
_basis = json.loads((closure / 'basis.json').read_bytes())
C, A = mat(_basis['C']), _basis['A']
start = time.monotonic()


def note(*args):
    print(round(time.monotonic() - start, 2), *args, flush=True)


def get(path):
    return json.loads(Path(path).read_bytes())


def put(path, obj):
    path = work / path
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, path)


def load(name):
    return get(work / name)


def source(name):
    return get(closure / name)


def lin(v, W):
    return sum((int(a) * f for a, f in zip(v, W) if a), po([]))


def dot(u, v):
    return sum(int(a) * int(b) for a, b in zip(u, v)) % q


def rows(F, n):
    out = []
    for f in F:
        v = list(map(int, f.truncate(n).coeffs()))
        out.append(v + [0] * (n - len(v)))
    return mat(out).transpose()


cols = rows


def pick(X, indices):
    return mat([X[i] for i in indices])


def left(A):
    indices = piv(A.transpose())
    assert len(indices) == A.ncols()
    return indices, pick(A.tolist(), indices).inv()


def solve(left_inverse, B):
    return left_inverse[1] * pick(B.tolist(), left_inverse[0])


def cached(path, n):
    if not path.is_file():
        return None
    size = path.stat().st_size
    assert size % (2 * h) == 0
    full = size // (2 * h)
    if full < n:
        return None
    buf = array('H')
    with path.open('rb') as fd:
        buf.fromfile(fd, h * full)
    assert sys.byteorder == 'little'
    return [po(list(buf[i * full:i * full + n])) for i in range(h)]


def cusp(b, n):
    assert 1 <= b <= c and n > 0
    local = work / 'cusps' / f'cusp{b}.bin'
    F = cached(local, n)
    if F is not None:
        return F
    F = cached(closure / f'cusp{b}.bin', n)
    if F is not None:
        return F
    note('fresh cusp', b, n)
    F = base(b, n)
    assert len(F) == h
    local.parent.mkdir(parents=True, exist_ok=True)
    tmp = local.with_name(local.name + f'.{os.getpid()}.tmp')
    with tmp.open('wb') as fd:
        for f in F:
            coefficients = array('H', map(int, f.coeffs()))
            coefficients.extend([0] * (n - len(coefficients)))
            coefficients.tofile(fd)
    assert tmp.stat().st_size == 2 * h * n
    os.replace(tmp, local)
    stage = {'stage': 'cusp_cache', 'cusp': b, 'terms': n, 'complete': True}
    put(f'cusps/stage{b}.json', stage)
    return F


def setup(cubic=True, verify_base=False):
    global W, U, V, R2, R3, P, T, C, A
    dat = source('basis.json')
    C, A = mat(dat['C']), dat['A']
    if verify_base:
        core79.setup()
        W, U, V, P, T = core79.W, core79.U, core79.V, core79.P, core79.T
        R2, R3 = core79.R2, core79.R3
    else:
        assert (closure / 'cusp1.bin').stat().st_size >= 2 * h * N
        W = cached(closure / 'cusp1.bin', N)
        assert W is not None and rows(W, mdeg + 1).rank() == h
        P, T = source('powers.json')
        U = [W[i].mul_low(W[j], N) for i, j in P]
        R2 = left(rows(U, 2 * mdeg + 1))
        V = None
        R3 = None
        if cubic:
            V = [W[i].mul_low(U[j], N) for i, j in T]
            R3 = left(rows(V, N))
    assert len(W) == h and len(P) == 2 * mdeg + 1 - g and len(U) == len(P)
    assert len(T) == 3 * mdeg + 1 - g
    if cubic:
        assert len(V) == len(T)
    note('M,2M,3M ready', len(W), len(U), 0 if V is None else len(V))
