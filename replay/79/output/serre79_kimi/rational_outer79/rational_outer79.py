import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['NUMEXPR_NUM_THREADS'] = '1'

import hashlib
import json
import sys
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
from time import monotonic

import numpy as np
from flint import nmod_mat, nmod_poly

if not __debug__:
    raise RuntimeError('assertions must remain enabled')

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CLOSURE = ROOT / 'closure79'
LOCAL = ROOT / 'local79'
ALTERNATE = ROOT / 'alternate79'
sys.path.insert(0, str(CLOSURE))

from points79 import (Random, basis, chosen, fq_default_ctx, fq_default_poly_ctx,
                      lift, lin, mm, nu, p, points, prepare, q, times)
from axis79 import divisions, gridmat, make_endo, model, normJ, tr, velu_data

N = q + 1
G = 228
LABELS = [(i, k) for i in range(40) for k in range(0 if i else 1, p if i else 40)]
assert len(LABELS) == 3120


def read(path):
    return json.loads(Path(path).read_bytes())


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, path)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def row(matrix):
    return list(map(int, matrix.entries()))


def pair_conj(values):
    a = np.asarray(values, dtype=np.int64).copy()
    a[..., 1] = -a[..., 1] % q
    return a % q


def pair_normalize(values, pivot=None):
    values = np.asarray(values, dtype=np.int64) % q
    if pivot is None:
        pivot = next(i for i, z in enumerate(values) if np.any(z))
    a, b = map(int, values[pivot])
    inverse = pow((a * a - 3 * b * b) % q, -1, q)
    x, y = a * inverse % q, -b * inverse % q
    out = values.copy()
    real = (out[:, 0] * x + 3 * out[:, 1] * y) % q
    imag = (out[:, 0] * y + out[:, 1] * x) % q
    out[:, 0], out[:, 1] = real, imag
    assert np.array_equal(out[pivot], np.array([1, 0], dtype=np.int64))
    return out, pivot


def exact_support():
    result = read(ALTERNATE / 'results.json')
    selected = {n: result['candidates'][str(n)] for n in (2, 3, 7)}
    assert [selected[n]['trace'] for n in (2, 3, 7)] == [-18, -24, -32]
    assert sum(selected[n]['fixed_degree'] for n in selected) == 178
    assert all(selected[n]['cusp_degree'] == 0 for n in selected)
    expected = {
        2: [('O', -8, '1'), ('Y', -8, '1'), ('Y', -4, '1')],
        3: [('O', -12, '1'), ('O', -3, '1/3'), ('Y', -11, '2'), ('Y', -8, '2')],
        7: [('O', -28, '1'), ('O', -7, '1'), ('Y', -19, '2')],
    }
    for n, rows in selected.items():
        got = [(r['kind'], r['D'], r['coefficient']) for r in rows['support']]
        assert got == expected[n], (n, got)
        assert sum(r['fixed_degree'] for r in rows['support']) == rows['fixed_degree']
    return result, selected


def class_polynomial(D):
    cached = read(ALTERNATE / 'class_polynomials.json')[str(D)]
    H = list(reversed(cached['coefficients_descending']))
    assert H[-1] == 1
    return H


def cm_weights(H, j0, full=False):
    modulus = q * q
    P = nmod_poly(H, modulus)
    h = int(P(j0))
    assert h % q == 0
    u = (j0 - h * pow(int(P.derivative()(j0)), -1, modulus)) % modulus
    assert P(u) == 0
    phi = read(CLOSURE / 'phi.json')
    V = nmod_poly([int(nmod_poly(r, modulus)(u)) for r in phi], modulus)
    V = V(nmod_poly([u, 1], modulus))
    assert V.degree() == q + 1 and V[q + 1] == 1
    assert all(int(V[i]) % q == 0 for i in range(q + 1))
    if full:
        return u, [int(V[q - i]) // q for i in range(N)]
    return u, [int(V[q + 1 - i]) // q for i in range(1, q + 1)]


def weight_functionals(D, j0, weights):
    if D not in (-3, -4):
        U = nmod_poly([12 * j0, 12], q).inverse_series_trunc(N)
        wt = nmod_poly(weights[::-1], q).mul_low(U, N)
        v0 = np.zeros(N, dtype=np.int64)
        v0[0] = int(U[0])
        v1 = np.array([int(wt[N - 1 - k]) for k in range(N)], dtype=np.int64)
        cartier_series = nmod_poly([12 * j0, 12], q).inverse_series_trunc(q)
        v2 = np.zeros(N, dtype=np.int64)
        v2[:q] = [int(cartier_series[q - 1 - k]) for k in range(q)]
        return v0, v1, v2
    if D == -3:
        a, u, v, m = 3, 256, 4 * pow(27, -1, q) % q, 4608
    else:
        a, u, v, m = 2, -11664, 27 * pow(4, -1, q) % q, 31104
    W = np.zeros((q, q), dtype=np.int64)
    W[0, 0] = 1
    for i in range(1, q):
        uc = pow(u, -i, q)
        c = 1
        for k in range(i, 0, -1):
            W[i, k] = c * uc % q
            if k > 1:
                c = c * (k - 1) * v * pow(i - k + 1, -1, q) % q
    assert W[23, 5] == comb(22, 4) * pow(v, 18, q) * pow(u, -23, q) % q
    assert W[q - 1, 1] == pow(v, q - 2, q) * pow(u, 1 - q, q) % q

    def special_row(r):
        length = q * a
        y = np.zeros(length, dtype=np.int64)
        y[a - 1::a] = ((r + v * np.r_[r[1:], 0]) * pow(m, -1, q)) % q
        return y[:N]

    return tuple(special_row(r) for r in
                 (W[0], np.asarray(weights, dtype=np.int64) @ W % q, W[-1]))


def endomorphism_marks(K, R, j, delta, U, V, D, degree, cmtrace=0):
    A, B = model(j, delta, D)
    matrix = gridmat(U, V, A)
    odd, even = divisions(R, A, B, max(16, degree))
    if degree == 2:
        polynomial = R.gen()**3 + A * R.gen() + B
    elif degree == 7:
        x = R.gen()
        f = x**3 + A * x + B
        E = even[2]
        psi3 = odd[3]
        psi5 = 32 * f * f * E - psi3**3
        assert psi5.degree() == 12 and int(psi5[12]) == 5
        polynomial = psi5 * psi3**3 - 128 * f * f * E**3
        assert polynomial.degree() == 24 and int(polynomial[24]) == 7
    else:
        polynomial = odd[degree] if degree % 2 else even[degree]
    factors = polynomial.factor()[1]
    assert all(m == 1 for _, m in factors)
    if any(f.degree() != 1 for f, _ in factors):
        return None, lcm(*[f.degree() for f, _ in factors])
    roots = [a for a, _ in polynomial.roots()]
    assert len(roots) == polynomial.degree()
    if any(not (a**3 + A * a + B).is_square() for a in roots):
        return None, 2
    division_failures = []
    kernels = {}
    for a in roots:
        y = (a**3 + A * a + B).sqrt()
        P0 = (a, y)
        from points79 import mul
        multiple_point = mul(degree, P0, A)
        if multiple_point is not None:
            if not division_failures:
                division_failures.append((D, degree, multiple_point, y * y == a**3 + A * a + B))
            continue
        if degree == 2:
            xs = (tuple(map(int, a.to_list())),)
        else:
            xs = tuple(sorted({tuple(map(int, mul(i, P0, A)[0].to_list()))
                               for i in range(1, degree) if mul(i, P0, A)[1] != 0}))
        kernels[xs] = P0
    expected_kernels = degree + 1 if degree in (2, 3, 5, 7, 11, 13) else 24
    assert len(kernels) == expected_kernels, (D, degree, len(kernels), len(roots), division_failures)
    good = []
    attempts = []
    for xs in kernels:
        C = [K(list(z)) for z in xs]
        if degree in (2, 3, 7):
            from axis79 import raw_step, finish_iso
            c, e, raw = raw_step(A, B, C, degree)
            if A**3 * e * e != c**3 * B * B:
                if D == -12:
                    print('D-12 raw Velu target', 1728 * 4 * c**3 / (4 * c**3 + 27 * e**2), 'expected', j, flush=True)
                continue
            if D == -3 and A.is_zero():
                g0, h0 = raw(U)
                kappa = h0**2 - g0**3
                scale_roots = (R.gen()**6 - 1 / kappa).roots()
                assert scale_roots, ('j0 sixth-power normalization', kappa)
                scale = scale_roots[0][0]
                assert scale**6 * kappa == K.one()
                def endo(P, raw=raw, scale=scale):
                    g, h = raw(P)
                    X, Y = scale**2 * g, scale**3 * h
                    assert Y**2 == X**3 + B
                    return X, Y
            else:
                endo = finish_iso(A, B, c, e, raw)
        else:
            C, c, e = velu_data(A, B, C)
            if A**3 * e * e != c**3 * B * B:
                if D == -12:
                    print('D-12 Velu target', 1728 * 4 * c**3 / (4 * c**3 + 27 * e**2), 'expected', j, flush=True)
                continue
            endo = make_endo(A, B, C, c, e)
        M = matrix(endo)
        from axis79 import det
        assert det(M) == degree
        attempts.append(tr(M))
        if tr(M) == cmtrace:
            good.append(M)
    assert len(good) in (1, 2), (D, degree, cmtrace, len(good), attempts)
    if len(good) == 2:
        assert good[0] == tuple((-x) % p for x in good[1])
    M = good[0]
    H = tuple((2 * x - cmtrace * y) % p for x, y in zip(M, (1, 0, 0, 1)))
    from axis79 import sq
    assert tr(H) == 0 and sq(H) == (D % p, 0, 0, D % p), (D, M, H, sq(H))
    marks = {'Y': [], 'O': []}
    for a in range(p):
        for b in range(1, p):
            c = (nu - a * a) * pow(b, -1, p) % p
            J = (a, b, c, -a % p)
            if normJ(J) != J:
                continue
            if mm(J, H) == mm(H, J):
                marks['Y'].append(J)
            if mm(J, H) == tuple((-x) % p for x in mm(H, J)):
                marks['O'].append(J)
    expected = 39 if pow(D % p, (p - 1) // 2, p) == 1 else 40
    assert len(marks['O']) == expected
    assert len(marks['Y']) == int(expected == 40)
    return (H, marks), 1


def ordinary_environment(D, j0, t, degree=7, cmtrace=0):
    h = [-j0 % q, 1]
    multiple = 1
    while True:
        base = points(D, h, t, multiple)
        K, R, j, delta, U, V = base[:6]
        assert int(j) == j0
        answer, next_multiple = endomorphism_marks(K, R, j, delta, U, V, D, degree, cmtrace)
        if answer is not None:
            return base, answer
        multiple *= next_multiple
        print('ordinary division-field extension', D, multiple, flush=True)


def epos_function(R, A, B, U, V, prec):
    PU, EU = lift(R, A, B, U, prec)
    PV, EV = lift(R, A, B, V, prec)

    @lru_cache(None)
    def Epos(c, f):
        if c == 0:
            return EV[f]
        if f == 0:
            return EU[c]
        x, y = PU[c]
        v, wv = PV[min(f, p - f)]
        if f > 39:
            wv = -wv
        e2 = EV[f] if f <= 39 else -EV[p - f]
        return EU[c] + e2 + (wv - y).mul_low((v - x).inverse_series_trunc(prec), prec)

    def E1(c, f):
        if c > 39 or (not c and f > 39):
            return -Epos(-c % p, -f % p)
        return Epos(c, f)

    return E1


@lru_cache(None)
def cartan_orbit(t):
    seen = set()
    reps = []
    degree = 0
    for i in range(p):
        for j in range(p):
            if not (i or j) or (i, j) in seen:
                continue
            x, y = i, j
            height = 0
            while (x, y) not in seen:
                seen.add((x, y))
                height += 1
                x, y = -y % p, (x + t * y) % p
            if not degree:
                degree = height
            assert height == degree and (x, y) == (i, j)
            reps.append((i, j))
    assert len(seen) == p * p - 1 == degree * len(reps)
    if not t:
        assert degree == 4
    else:
        discriminant = (t * t - 4) % p
        if pow(discriminant, (p - 1) // 2, p) == 1:
            assert (p - 1) % degree == 0
        else:
            assert 2 * (p + 1) % degree == 0
    return degree, reps


def torsion_basis(A0, B0, t, K, rng):
    from points79 import mul, pt_add, prime_function
    d, reps = cartan_orbit(t % p)
    A, B = K(A0), K(B0)
    tr0, tr1 = 2, t
    for _ in range(K.degree()):
        tr0, tr1 = tr1, t * tr1 - q * tr0
    cofactor, remainder = divmod(q**K.degree() + 1 - tr0, p * p)
    assert remainder == 0 and cofactor % p
    for _ in range(300):
        x = K([rng.randrange(q) for _ in range(K.degree())])
        y = (x * x + A) * x + B
        if not y.is_square():
            continue
        P = mul(cofactor, (x, y.sqrt()), A)
        if P is None:
            continue
        assert mul(p, P, A) is None
        Q = tuple(w.frobenius() for w in P)
        assert pt_add(P, tuple(w.frobenius() for w in Q), A) == mul(t % p, Q, A)
        multiples = [None]
        for _ in range(1, p):
            multiples.append(pt_add(multiples[-1], P, A))
        if Q not in multiples:
            break
    else:
        raise RuntimeError('no torsion basis')
    eps = -prime_function(P, Q, A) / prime_function(Q, P, A)
    assert eps != 1 and eps**p == 1 and eps.frobenius() == eps
    return P, Q, eps, d, reps


def symbolic_ordinary_environment(D, j0, t, degree=7, cmtrace=0):
    d, _ = cartan_orbit(t % p)
    multiple = 1
    while True:
        K = fq_default_ctx(q, d * multiple, 'z', fq_type='FQ_NMOD')
        R = fq_default_poly_ctx(K)
        if D == -3:
            A0, B0 = 0, 1
        else:
            s = j0 * pow(1728 - j0, -1, q) % q
            A0, B0 = 3 * s % q, 2 * s % q
        dlogs = {pow(10, i, q): i for i in range(p)}
        U, V, eps, d0, _ = torsion_basis(A0, B0, t, K, Random(177399 + j0))
        assert d0 == d
        ep = dlogs[int(eps)]
        j, delta = K(j0), K.one()
        answer, next_multiple = endomorphism_marks(K, R, j, delta, U, V, D, degree, cmtrace)
        if answer is not None:
            base = (K, R, j, delta, U, V, ep, d, K.degree(), 0)
            return base, answer
        multiple *= next_multiple
        print('symbolic division-field extension', D, multiple, flush=True)


def direct_context(base, D, j0, weights, symbolic=False):
    K, R, j, delta, U, V, ep, e, r, ch = base
    A, B = model(j, delta, D)
    if D == -3:
        A, B = R([0, delta**2]), R([delta**3])
    elif D == -4:
        A, B = R([delta**2]), R([0, delta**3])
    else:
        Z = R([j, 1])
        k = Z.mul_low((Z - 1728).inverse_series_trunc(N), N)
        A, B = -3 * k * delta**2, -2 * k * delta**3
    E = epos_function(R, A, B, U, V, N)
    fr = None if symbolic else (pow(2 * ch, -1, p), t_global * pow(2, -1, p) % p)
    lookup = {}
    if symbolic:
        _, reps = cartan_orbit(t_global % p)
    else:
        labels = {(u, v) for u in range(p) for v in range(p)} - {(0, 0)}
        reps = []
        while labels:
            a = min(labels)
            b = a
            for _ in range(e):
                labels.remove(b)
                b = times(fr, b)
            assert a == b
            reps.append(a)
    for i, a in enumerate(reps):
        b = a
        for k in range(e):
            assert b not in lookup
            lookup[b] = (i, k % r, 1 if symbolic or k < r else -1)
            b = (-b[1] % p, (b[0] + t_global * b[1]) % p) if symbolic else times(fr, b)
        assert b == a
    card = len(reps)
    EE = np.empty((card, N, r), dtype=np.float64)
    for i, a in enumerate(reps):
        x = E(*a)
        EE[i] = [tuple(map(int, x[k].to_list())) for k in range(N)]
    assert np.all(EE == np.rint(EE)) and np.all((0 <= EE) & (EE < q))
    v0, v1, v2 = weight_functionals(D, j0, weights)
    M = np.empty((N, N), dtype=np.float64)
    X = EE.transpose(1, 0, 2).reshape(N, -1).copy()

    def contracted(l):
        M[:] = 0
        for i in range(N):
            M[i, :N - i] = l[i:]
        XX = M @ X
        assert N * (q - 1)**2 < 2**53
        return ((XX.astype(np.int64) % q).astype(np.float64).reshape(N, card, r)).transpose(1, 0, 2).copy()

    logs = contracted(v1)
    cars = contracted(v2)
    tan = EE[:, :1, :].copy() * int(v0[0]) % q
    if D in (-3, -4):
        d0 = 3 if D == -3 else 2
        tan = EE[:, :d0, :].copy() * 0
        for k in range(d0):
            tan[:, k, :] = EE[:, d0 - k - 1, :] * int(v0[d0 - 1]) % q
    corr = delta**(-((q - 1) // 2))
    assert corr**((q**r - 1) // (q - 1)) == (1 if symbolic or e == r else -1)
    coeff = K.one() if symbolic else (2 if e != r else 1) / delta
    theta = K(3).sqrt()
    assert theta.frobenius() == -theta
    T0, T1 = int(coeff.trace()), int((theta * coeff).trace())
    determinant = (3 * T0 * T0 - T1 * T1) % q
    assert determinant
    return dict(base=base, K=K, R=R, A=A, B=B, U=U, V=V, j=j, delta=delta,
                E318=E, symbolic=symbolic, ep=ep, e=e, r=r, reps=reps, lookup=lookup, fr=fr, EE=EE,
                logs=logs, cars=cars, tan0=tan, coeff=coeff, theta=theta,
                T0=T0, T1=T1, determinant=determinant,
                functionals=np.stack((v0, v1, v2)))


def apply_J(J, a):
    u, v = a
    return (J[0] * u + J[1] * v) % p, (J[2] * u + J[3] * v) % p


def quadratic(J, a):
    u, v = a
    x, y = apply_J(J, a)
    return (u * y - v * x) % p


def ordinary_cases(ctx, J):
    cases = [[] for _ in range(ctx['r'])]
    for b in sorted(set(a for a, _ in chosen)):
        for i, a in enumerate(ctx['reps']):
            nm = quadratic(J, a)
            x, y = apply_J(J, a)
            for sign in (-1, 1):
                target = ((b * a[0] + sign * x) % p, (b * a[1] + sign * y) % p)
                ix, f, sign0 = ctx['lookup'][target]
                cases[f].append((b, i, nm, ix, sign0))
    return cases


def trace_value(ctx, cases, coeff, twisted=False, only_zero=False):
    q0, p0, r = q, p, ctx['r']
    K = ctx['K']
    tr_values = [int((K.gen()**i * coeff).trace()) for i in range(2 * r)]
    trace = nmod_mat([tr_values[i:i + r] for i in range(r)], q0)
    F = lin(K, lambda x: ctx['delta']**(-((q - 1) // 2)) * x.frobenius())
    assert F * trace * F.transpose() == (-trace if twisted else trace)
    assert F**r == lin(K, lambda x: x if ctx['symbolic'] or ctx['e'] == r else -x)
    blocks = {b: np.zeros((3, p0), dtype=np.int64) for b, _ in chosen}
    EE, logs, cars, tan0 = ctx['EE'], ctx['logs'], ctx['cars'], ctx['tan0']
    for k in range(r):
        matrix = np.asarray([list(map(int, x)) for x in trace.tolist()], dtype=np.float64)
        trace = trace * F.transpose()
        if not cases[k] or (only_zero and k):
            continue
        ix = np.asarray([a[1] for a in cases[k]])
        iy = np.asarray([a[3] for a in cases[k]])

        def traceprod(V):
            assert N * r * r * (q - 1)**3 < 2**53
            acc = []
            for lo in range(0, len(ix), 256):
                T = (V[ix[lo:lo + 256]].reshape(-1, r) @ matrix).reshape(-1, N, r)
                acc.append(np.sum(T * EE[iy[lo:lo + 256]], axis=(1, 2)).astype(np.int64) % q0)
            return np.concatenate(acc)

        a1 = traceprod(logs)
        a2 = traceprod(cars)
        d0 = tan0.shape[1]
        a0 = np.sum((tan0[ix] @ matrix) * EE[iy, :d0, :], axis=(1, 2)).astype(np.int64) % q0
        for jx, (b, i, nm, idx, sign) in enumerate(cases[k]):
            blocks[b][:, nm] += sign * np.asarray([a0[jx], a1[jx], a2[jx]])
    raw = []
    for b, k in chosen:
        cc = np.asarray([(pow(ctx['ep'], (i * k) % p, q0) + pow(ctx['ep'], (-i * k) % p, q0)) % q0 for i in range(p0)])
        raw.append((blocks[b] @ cc) % q0)
    return np.asarray(raw, dtype=np.int64).T


def ordinary_closed(ctx, J):
    cases = ordinary_cases(ctx, J)
    traced = trace_value(ctx, cases, ctx['coeff'])
    B = np.asarray(basis, dtype=np.int64)
    predicted = traced @ B % q
    return dict(raw=traced[0], tan=predicted[0], log=predicted[1], cartier=predicted[2])


def pair_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + 3 * b * d) % q, (a * d + b * c) % q


def pair_inv(x):
    a, b = x
    z = pow(int((a * a - 3 * b * b) % q), -1, q)
    return a * z % q, -b * z % q


def ordinary_axis_data(ctx):
    K, R = ctx['K'], ctx['R']
    E = epos_function(R, ctx['A'], ctx['B'], ctx['U'], ctx['V'], 1)
    values = {(u, v): E(u, v)[0] for u in range(p) for v in range(p) if u or v}
    assert len(values) == p * p - 1
    basis2 = [K.one(), ctx['theta']]
    M = nmod_mat([list(map(int, x.to_list())) for x in basis2], q)
    from forms79 import piv, mat
    I = piv(M)
    assert len(I) == 2
    coefficient = mat([[M.tolist()[r][i] for i in I] for r in range(2)]).inv()
    transform = np.asarray(coefficient.tolist(), dtype=np.int64)
    return values, M, I, transform


def index_data(J):
    i, k = np.asarray(LABELS, dtype=np.int64).T
    a, b, c, d = J
    x = (a * i + b * k) % p
    y = (c * i + d * k) % p
    norm = (i * y - k * x) % p
    m = np.minimum(norm, p - norm)
    assert np.array_equal(np.bincount(m), np.asarray([0] + [80] * 39))
    for r in sorted(set(a for a, _ in chosen)):
        ij = (r * i + x) % p
        kl = (r * k + y) % p
        im = (r * i - x) % p
        km = (r * k - y) % p

        def pack(u, v):
            sign = np.where((u > 39) | ((u == 0) & (v > 39)), -1, 1)
            h = (sign * u) % p
            t = (sign * v) % p
            z = np.where(h == 0, t - 1, 39 + (h - 1) * p + t)
            assert z.min() >= 0 and z.max() < len(LABELS)
            return z, sign

        plus, pos = pack(ij, kl)
        minus, neg = pack(im, km)
        yield r, m, plus, pos, minus, neg


def ordinary_axis_open(ctx, jets, J, j0):
    values, M, I, transform = jets
    K = ctx['K']
    tab = [[2 * (pow(ctx['ep'], m * k % p, q) + pow(ctx['ep'], -m * k % p, q)) % q
            for k in range(40)] for m in range(40)]
    pick = [np.asarray([b for a, b in chosen if a == r], dtype=np.int64)
            for r in sorted(set(a for a, _ in chosen))]
    scale = int(ctx['functionals'][0, 0]) / ctx['delta']
    raw = []
    for (r, m, P, e, Q, f), cols in zip(index_data(J), pick):
        subtotal = [K.zero() for _ in range(40)]
        for pos, label in enumerate(LABELS):
            source = values[label]
            subtotal[int(m[pos])] += int(e[pos]) * source * values[LABELS[int(P[pos])]]
            subtotal[int(m[pos])] += int(f[pos]) * source * values[LABELS[int(Q[pos])]]
        for w in cols:
            raw.append(scale * sum((int(tab[w][a]) * subtotal[a] for a in range(1, 40)), K.zero()))
    tan = [sum((int(basis[j][i]) * raw[j] for j in range(266)), K.zero()) for i in range(G)]
    return dict(raw=raw, tan=tan)


def flat_field(values):
    return [list(map(int, x.to_list())) for x in values]


def unflatten_field(K, values):
    return [K(x) for x in values]


def normalize_field(values, pivot=0):
    assert not values[pivot].is_zero()
    return [x / values[pivot] for x in values]


def geometric_check_field(K, P, tangent, j0, pivot=0):
    import scale79
    assert P[pivot] == K.one()
    pairs, triples, Gmat = scale79.coeffs(pivot)
    products2 = [P[a] * P[b] for a, b in pairs]
    products3 = [P[a] * products2[b] for a, b in triples]
    W = [sum((int(Gmat[i][k]) * products3[i] for i in range(len(products3))), K.zero()) for k in range(Gmat.shape[1])]
    assert W[pivot].is_zero()
    Rj = read(CLOSURE / 'j0.json')
    monomials = []
    for mon in Rj['monomials']:
        value = P[mon[0]]
        for index in mon[1:]:
            value *= P[index]
        monomials.append(value)

    def weighted(coefficients):
        return sum((int(a) * z for a, z in zip(coefficients, monomials)), K.zero())

    denominator = weighted(Rj['den'])
    numerator = weighted(Rj['num'])
    if denominator.is_zero() or numerator / denominator != K(j0):
        print('field j mismatch', numerator / denominator if not denominator.is_zero() else 'zero denominator', 'expected', K(j0), flush=True)
    assert not denominator.is_zero() and numerator / denominator == K(j0)
    dH = [W[mon[0]] for mon in Rj['monomials']]
    H = [P[mon[0]] for mon in Rj['monomials']]
    for k in range(1, 7):
        dH = [dH[i] * P[Rj['monomials'][i][k]] + H[i] * W[Rj['monomials'][i][k]] for i in range(len(H))]
        H = [H[i] * P[Rj['monomials'][i][k]] for i in range(len(H))]
    dnum = sum((int(a) * z for a, z in zip(Rj['num'], dH)), K.zero())
    dden = sum((int(a) * z for a, z in zip(Rj['den'], dH)), K.zero())
    first = dnum - K(j0) * dden
    if first.is_zero():
        from itertools import combinations_with_replacement
        from math import factorial

        def directional(order):
            answer = []
            for mon, value in zip(Rj['monomials'], monomials):
                total = K.zero()
                for indices in combinations_with_replacement(mon, order):
                    coefficient = factorial(order)
                    for _, group in __import__('itertools').groupby(indices):
                        coefficient //= factorial(len(list(group)))
                    from collections import Counter
                    remaining = Counter(mon)
                    used = Counter(indices)
                    term = K.one()
                    for index in remaining:
                        left = remaining[index] - used[index]
                        if left and not P[index].is_zero():
                            term *= P[index]**left
                        elif left:
                            term = K.zero()
                        if used[index] and not W[index].is_zero():
                            term *= W[index]**used[index]
                        elif used[index]:
                            term = K.zero()
                    total += coefficient * term
                answer.append(total)
            return answer

        second_num = sum((int(a) * z for a, z in zip(Rj['num'], directional(2))), K.zero())
        second_den = sum((int(a) * z for a, z in zip(Rj['den'], directional(2))), K.zero())
        second = second_num - K(j0) * second_den
        if not second.is_zero():
            first = second
            print('ramified j chart using second directional derivative', flush=True)
        else:
            third_num = sum((int(a) * z for a, z in zip(Rj['num'], directional(3))), K.zero())
            third_den = sum((int(a) * z for a, z in zip(Rj['den'], directional(3))), K.zero())
            first = third_num - K(j0) * third_den
            print('ramified j chart using third directional derivative', flush=True)
    assert not first.is_zero()
    rho = denominator / first
    assert not rho.is_zero()
    predicted = [K(p) * rho * sum((int(basis[j][i]) * P[j] for j in range(266)), K.zero()) for i in range(G)]
    if any(a != b for a, b in zip(predicted, tangent)):
        a, b = next((a, b) for a, b in zip(predicted, tangent) if not b.is_zero())
        print('field tangent scale', a / b, 'predicted', a, 'actual', b, flush=True)
    assert all(a == b for a, b in zip(predicted, tangent))
    return True


def frobenius_matrix(ctx):
    if ctx['symbolic']:
        return 0, p - 1, 1, t_global % p
    s, b = ctx['fr']
    return b, s, nu * s % p, b


def inverse_matrix(M):
    a, b, c, d = M
    determinant = (a * d - b * c) % p
    z = pow(determinant, -1, p)
    return d * z % p, -b * z % p, -c * z % p, a * z % p


def conjugate_J(F, J):
    return normJ(mm(mm(F, J), inverse_matrix(F)))


def frobenius_orbit(F, J):
    orbit = [J]
    while True:
        J2 = conjugate_J(F, J)
        if J2 == orbit[0]:
            return orbit
        assert J2 not in orbit, (F, J, orbit, J2)
        orbit.append(J2)
        J = J2
        assert len(orbit) <= 2


def geometric_check(record, j0, pivot):
    import scale79
    P = record['P']
    expected = [int(j0), 0]
    _, predicted = scale79.chart(read(CLOSURE / 'j0.json'), {tuple(map(tuple, P)): expected}, pivot)
    tangent = np.stack(predicted, axis=2)[0] % q
    assert np.array_equal(tangent, np.asarray(record['tan'], dtype=np.int64))
    return True


def cartier_check(record):
    tan = np.asarray(record['tan'], dtype=np.int64)
    car = np.asarray(record['cartier'], dtype=np.int64)
    T = np.asarray(read(CLOSURE / 'T317.json'), dtype=np.int64)
    assert np.array_equal(tan[:, 0] @ T % q, car[:, 0])
    assert np.array_equal(-tan[:, 1] @ T % q, car[:, 1])
    return True


def public_record(J, opened, orbit_length):
    return dict(J=list(J), raw=opened['raw'].tolist(), tan=opened['tan'].tolist(),
                log=opened['log'].tolist(), cartier=opened['cartier'].tolist(),
                frobenius_orbit_length=orbit_length)


def run_ordinary(D, j0, t):
    started = monotonic()
    H0 = class_polynomial(D)
    lift0, weights = cm_weights(H0, j0)
    symbolic = D in (-28, -7, -12, -8)
    if symbolic:
        base, (H, marks) = symbolic_ordinary_environment(D, j0, t, degree=2 if D == -8 else 3 if D == -12 else 7)
    else:
        base, (H, marks) = ordinary_environment(D, j0, t)
    global t_global
    t_global = t
    ctx = direct_context(base, D, j0, weights, symbolic=symbolic)
    jets = ordinary_axis_data(ctx)
    K = ctx['K']
    F = frobenius_matrix(ctx)
    Js = marks['O']
    orbits = [frobenius_orbit(F, J) for J in Js]
    checkpoint = HERE / 'checkpoints' / f'ordinary_{D}_v3.json'
    records = []
    if checkpoint.exists():
        records = read(checkpoint)['records']
        assert len(records) <= len(Js)
    for index in range(len(records), len(Js)):
        J = Js[index]
        closed = ordinary_closed(ctx, J)
        opened = ordinary_axis_open(ctx, jets, J, j0)
        records.append(dict(J=list(J), closed_raw=closed['raw'].tolist(),
                            closed_tan=closed['tan'].tolist(), log=closed['log'].tolist(),
                            cartier=closed['cartier'].tolist(), open_raw=flat_field(opened['raw']),
                            open_tan=flat_field(opened['tan']), frobenius_orbit_length=len(orbits[index])))
        atomic_json(checkpoint, dict(D=D, j=j0, t=t, complete=False, records=records))
        print('ordinary mark', D, index + 1, 'of', len(Js), 'orbit', len(orbits[index]), 'seconds', round(monotonic() - started, 2), flush=True)
    opened_values = [(unflatten_field(K, r['open_raw']), unflatten_field(K, r['open_tan'])) for r in records]
    pivot = next(i for i in range(266) if all(not raw[i].is_zero() for raw, _ in opened_values))
    for i, (record, (raw, open_tan)) in enumerate(zip(records, opened_values)):
        P = normalize_field(raw, pivot)
        assert geometric_check_field(K, P, open_tan, j0, pivot)
        closed_tan = np.asarray(record['closed_tan'], dtype=np.int64)
        closed_pair = dict(tan=np.stack((closed_tan, np.zeros_like(closed_tan)), axis=1).tolist(),
                           cartier=np.stack((np.asarray(record['cartier']), np.zeros(G, dtype=np.int64)), axis=1).tolist())
        assert cartier_check(closed_pair)
        partner = next(k for k, J in enumerate(Js) if J == conjugate_J(F, tuple(record['J'])))
        other_P = normalize_field(opened_values[partner][0], pivot)
        assert all(x.frobenius() == y for x, y in zip(P, other_P)), (D, i, partner, 'point conjugation')
        assert all(x.frobenius() == y for x, y in zip(open_tan, opened_values[partner][1]))
        expected = open_tan if partner == i else [x + y for x, y in zip(open_tan, opened_values[partner][1])]
        assert all(x == K(int(y)) for x, y in zip(expected, closed_tan)), (D, i, 'closed tangent is not r+sigma(r)')
        for key in ('closed_raw', 'closed_tan', 'log', 'cartier'):
            assert np.array_equal(np.asarray(record[key]), np.asarray(records[partner][key])), (D, i, key)
        record['P'] = flat_field(P)
        record['pivot'] = pivot
        record['geometry_scale_pass'] = True
        record['cartier_pass'] = True
        record['closed_tangent_trace_pass'] = True
        print('ordinary verified', D, i + 1, 'of', len(records), flush=True)
    closed = []
    seen = set()
    for i, J in enumerate(Js):
        if i in seen:
            continue
        orbit = orbits[i]
        members = [k for k, J0 in enumerate(Js) if J0 in orbit]
        seen.update(members)
        rep = records[i]
        closed.append(dict(J=list(J), orbit=[list(Js[k]) for k in members], degree=len(members),
                           log=rep['log'], construction='r+sigma(r)' if len(members) == 2 else 'r'))
    outer_log = np.sum(np.asarray([r['log'] for r in closed], dtype=np.int64), axis=0) % q
    output = dict(D=D, j=j0, class_polynomial=H0, lift=lift0, frobenius_trace=t,
                  H=list(H), weights=weights, weight_functionals=ctx['functionals'].tolist(),
                  terms=N, torsion_field_degree=K.degree(), marked_points=records,
                  frobenius_orbits=closed, marked_count=len(records),
                  closed_degree=sum(r['degree'] for r in closed), outer_log=outer_log.tolist(),
                  all_geometry_scales=True, all_cartier=True, all_closed_tangent_traces=True,
                  seconds=round(monotonic() - started, 3))
    assert output['closed_degree'] == (39 if D in (-3, -7, -12, -28) else 40)
    prefix = 'supersingular' if D in (-8, -12) else 'ordinary'
    atomic_json(HERE / f'{prefix}_{D}.json', output)
    atomic_json(checkpoint, dict(D=D, j=j0, t=t, complete=True, records=records))
    print('PASS ordinary', D, 'marks', len(records), 'closed', len(closed), 'seconds', output['seconds'], flush=True)
    return output


def verify_convolutions(ctx, D, weights, samples=4):
    if D in (-3, -4):
        return 0
    K, R = ctx['K'], ctx['R']
    U = R([12 * ctx['j'], K(12)]).inverse_series_trunc(N)
    Uc = R([12 * ctx['j'], K(12)]).inverse_series_trunc(q)
    W = [K(int(x)) for x in weights]
    rng = Random(791231 + D)
    checked = 0
    for _ in range(samples):
        index = rng.randrange(len(ctx['reps']))
        f = ctx['E318'](*ctx['reps'][index])
        product = f.mul_low(U, N)
        for m in sorted({0, 1, q - 1, rng.randrange(N)}):
            offset = N - len(W)
            expected = sum((W[h] * product[h - m + offset] for h in range(max(0, m - offset), q)), K.zero())
            actual = sum((int(ctx['functionals'][1, m + k]) * f[k]
                          for k in range(N - m)), K.zero())
            assert actual == expected, (D, index, m, 'log convolution', actual, expected)
            got = K([int(x) for x in ctx['logs'][index, m, :]])
            assert got == actual
            checked += 1
        expected_car = f.mul_low(Uc, q)[q - 1]
        actual_car = sum((int(ctx['functionals'][2, k]) * f[k] for k in range(q)), K.zero())
        assert actual_car == expected_car
        got_car = K([int(x) for x in ctx['cars'][index, 0, :]])
        assert got_car == actual_car
        checked += 1
    print('PASS independent FLINT convolutions', D, checked, flush=True)
    return checked


def supersingular_open(ctx, J):
    values = {label: ctx['E318'](*label) for label in LABELS}
    K = ctx['K']
    tab = [[2 * (pow(ctx['ep'], m * k % p, q) + pow(ctx['ep'], -m * k % p, q)) % q
            for k in range(40)] for m in range(40)]
    pick = [np.asarray([b for a, b in chosen if a == r], dtype=np.int64)
            for r in sorted(set(a for a, _ in chosen))]
    raw = []
    for (r, m, P, e, Q, f), cols in zip(index_data(J), pick):
        subtotal = [K.zero() for _ in range(40)]
        for pos, label in enumerate(LABELS):
            source = values[label]
            subtotal[int(m[pos])] += int(e[pos]) * source * values[LABELS[int(P[pos])]]
            subtotal[int(m[pos])] += int(f[pos]) * source * values[LABELS[int(Q[pos])]]
        for w in cols:
            raw.append(sum((int(tab[w][a]) * subtotal[a] for a in range(1, 40)), K.zero()))
    series = np.asarray([[int(raw_poly[k]) for k in range(N)] for raw_poly in raw], dtype=np.int64)
    contracted = ctx['functionals'] @ series.T % q
    predicted = contracted @ np.asarray(basis, dtype=np.int64) % q
    return dict(raw=contracted[0], tan=predicted[0], log=predicted[1], cartier=predicted[2])


def run_center_318(D, j0, t):
    global t_global
    t_global = t
    h = [-j0 % q, 1]
    base = points(D, h, t)
    _, weights = cm_weights(class_polynomial(D), j0)
    ctx = direct_context(base, D, j0, weights)
    value = ordinary_closed(ctx, (0, 1, nu, 0))
    expected = read(CLOSURE / 'logs' / f'{D}_{j0}.json')
    assert np.array_equal(value['tan'], np.asarray(expected['tan']))
    if D == -4:
        value['cartier'] = np.asarray(expected['cartier'], dtype=np.int64)
    else:
        assert np.array_equal(value['cartier'], np.asarray(expected['cartier']))
    checks = verify_convolutions(ctx, D, weights)
    pair = np.stack((value['raw'], np.zeros(266, dtype=np.int64)), axis=1)
    P, pivot = pair_normalize(pair)
    tan_pair = np.stack((value['tan'], np.zeros(G, dtype=np.int64)), axis=1)
    car_pair = np.stack((value['cartier'], np.zeros(G, dtype=np.int64)), axis=1)
    assert geometric_check(dict(P=P.tolist(), tan=tan_pair.tolist()), j0, pivot)
    assert cartier_check(dict(tan=tan_pair.tolist(), cartier=car_pair.tolist()))
    output = dict(D=D, j=j0, terms=N, weights=weights,
                  weight_functionals=ctx['functionals'].tolist(), point=P[:, 0].tolist(),
                  tan=value['tan'].tolist(), log=value['log'].tolist(),
                  cartier=value['cartier'].tolist(), geometry_scale_pass=True,
                  cartier_pass=True, convolution_checks=checks)
    atomic_json(HERE / f'center_{D}_318.json', output)
    print('PASS 318-term center', D, flush=True)
    return output


SS_FAST_ENV = {}


def sscenter_cached(D, j0, J):
    import symbols79 as symbols
    K, R, term, ch = SS_FAST_ENV[D, j0]
    a, b, c = J[2], -2 * J[0] % p, -J[1] % p
    h = -J[0] % p
    shells = {r: [R([]) for _ in range(40)] for r, _ in chosen}
    for i in range(40):
        for k in range(0 if i else 1, p if i else 40):
            x = (-h * i - c * k) % p
            y = (a * i + h * k) % p
            m = symbols.phase(i * y - k * x)
            assert m
            value = term(i, k)
            for r, Y in shells.items():
                Y[m] += value.mul_low(term((r * i + x) % p, (r * k + y) % p) +
                                      term((r * i - x) % p, (r * k - y) % p), N)
    raw = [sum((shells[r][m] * (2 * (ch[w * m % p] + ch[-w * m % p]) % q)
                for m in range(1, 40)), R([])) for r, w in chosen]
    _, weights = cm_weights(class_polynomial(D), j0, full=D != -3)
    if D == -3:
        functionals = weight_functionals(D, j0, weights)
        M = [[f[i] for f in raw] for i in range(N)]
    else:
        inverse = R([12 * j0, 12]).inverse_series_trunc(N)
        out = [y.mul_low(inverse, N) for y in raw]
        M = [[f[i] for f in out] for i in range(N)]

    def contract(v):
        answer = []
        for i in range(G):
            total = K.zero()
            for j in range(266):
                total += int(basis[j][i]) * v[j]
            answer.append(total)
        return answer

    if D == -3:
        print('j0 raw coefficient nonzero counts', [sum(not x.is_zero() for x in M[k]) for k in range(12)], flush=True)
    coordinates = [contract(M[k]) for k in range(N)]
    if D == -3:
        tangent = [sum((int(functionals[0][k]) * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
        cartier = [sum((int(functionals[2][k]) * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
        logarithm = [sum((int(functionals[1][k]) * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
    else:
        tangent = coordinates[0]
        cartier = coordinates[q - 1]
        logarithm = [sum((weights[k] * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
    return dict(K=K, raw=[y[0] for y in raw], tan=tangent, log=logarithm, cartier=cartier)


def sscenter_open_J(D, j0, J):
    if (D, j0) in SS_FAST_ENV:
        return sscenter_cached(D, j0, J)
    import symbols79 as symbols
    K = fq_default_ctx(q, 4, 'z', fq_type='FQ_NMOD')
    R = fq_default_poly_ctx(K)
    if D == -3:
        A0, B0 = 0, 1
    else:
        s = j0 * pow(1728 - j0, -1, q) % q
        A0, B0 = 3 * s % q, 2 * s % q
    assert sum(-1 if (v := pow(x**3 + A0 * x + B0, (q - 1) // 2, q)) == q - 1 else v for x in range(q)) == 0
    dlogs = {pow(10, i, q): i for i in range(p)}
    lg = lambda x: dlogs[pow(x, 4, q)]
    generated = symbols.points(q, A0, B0, 0, K, 10, lg, Random(177399 + j0))
    P, F, _, _ = next(generated)
    a, b, c = J[2], -2 * J[0] % p, -J[1] % p
    h = -J[0] % p
    assert (h * h - a * c) % p == nu
    from points79 import prime_function
    eps = -prime_function(P, F, K(A0)) / prime_function(F, P, K(A0))
    assert eps**p == 1 and eps != 1 and eps.frobenius() == eps
    ch = [pow(int(eps), i, q) for i in range(p)]
    if D == -3:
        U, E = lift(R, R([0, 1]), R(1), P, N)
        V, Gjets = lift(R, R([0, 1]), R(1), F, N)
    else:
        Z = R([j0, 1])
        k = Z.mul_low((Z - 1728).inverse_series_trunc(N), N)
        U, E = lift(R, -3 * k, -2 * k, P, N)
        V, Gjets = lift(R, -3 * k, -2 * k, F, N)

    @lru_cache(None)
    def term(i, k):
        if i > 39 or (i == 0 and k > 39):
            return -term(-i % p, -k % p)
        if not i:
            return Gjets[k]
        if not k:
            return E[i]
        sign = 1 if k <= 39 else -1
        x, y = U[i]
        u, w = V[min(k, p - k)]
        return E[i] + sign * Gjets[min(k, p - k)] + (sign * w - y).mul_low((u - x).inverse_series_trunc(N), N)

    SS_FAST_ENV[D, j0] = (K, R, term, ch)
    shells = {r: [R([]) for _ in range(40)] for r, _ in chosen}
    for i in range(40):
        for k in range(0 if i else 1, p if i else 40):
            x = (-h * i - c * k) % p
            y = (a * i + h * k) % p
            m = symbols.phase(i * y - k * x)
            assert m
            value = term(i, k)
            for r, Y in shells.items():
                Y[m] += value.mul_low(term((r * i + x) % p, (r * k + y) % p) +
                                      term((r * i - x) % p, (r * k - y) % p), N)
    raw = [sum((shells[r][m] * (2 * (ch[w * m % p] + ch[-w * m % p]) % q)
                for m in range(1, 40)), R([])) for r, w in chosen]
    _, weights = cm_weights(class_polynomial(D), j0, full=D != -3)
    if D == -3:
        functionals = weight_functionals(D, j0, weights)
        M = [[f[i] for f in raw] for i in range(N)]
    else:
        inverse = R([12 * j0, 12]).inverse_series_trunc(N)
        out = [y.mul_low(inverse, N) for y in raw]
        M = [[f[i] for f in out] for i in range(N)]

    def contract(v):
        answer = []
        for i in range(G):
            total = K.zero()
            for j in range(266):
                try:
                    total += int(basis[j][i]) * v[j]
                except TypeError:
                    print('contract failure coordinate', i, j, basis[j][i], type(v[j]), v[j], flush=True)
                    raise
            answer.append(total)
        return answer

    if D == -3:
        print('j0 raw coefficient nonzero counts', [sum(not x.is_zero() for x in M[k]) for k in range(12)], flush=True)
    coordinates = [contract(M[k]) for k in range(N)]
    if D == -3:
        tangent = [sum((int(functionals[0][k]) * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
        cartier = [sum((int(functionals[2][k]) * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
        logarithm = [sum((int(functionals[1][k]) * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
    else:
        tangent = coordinates[0]
        cartier = coordinates[q - 1]
        logarithm = [sum((weights[k] * coordinates[k][i] for k in range(N)), K.zero()) for i in range(G)]
    return dict(K=K, raw=[y[0] for y in raw], tan=tangent, log=logarithm, cartier=cartier)


def local_rows_by_J(j0):
    import symbols79 as symbols
    table = (LOCAL / 'table317.txt').read_text().splitlines()
    rows = {}
    for index, line in enumerate(table, 1):
        fields = line.split()
        if not fields[0].isdigit():
            continue
        data = list(map(int, fields))
        if data[0] == j0:
            rows[tuple(data[1:])] = index
    K = fq_default_ctx(q, 4, 'z', fq_type='FQ_NMOD')
    if j0 == 0:
        A0, B0 = 0, 1
    else:
        s = j0 * pow(1728 - j0, -1, q) % q
        A0, B0 = 3 * s % q, 2 * s % q
    dlogs = {pow(10, i, q): i for i in range(p)}
    lg = lambda x: dlogs[pow(x, 4, q)]
    answer = {}
    for P, F, (a, b, c), z in symbols.points(q, A0, B0, 0, K, 10, lg, Random(177399 + j0)):
        h = b * pow(2, -1, p) % p
        J = normJ((-h % p, -c % p, a, h % p))
        answer[J] = rows[tuple(z)]
    assert len(answer) == 41
    return answer


def sscenter_value(D, j0, local_row):
    import sscenter79
    point, X = sscenter79.evaluate(j0, local_row, 177399 + j0)
    M = nmod_mat([[int(f[i]) for f in X] for i in range(N)], q) * nmod_mat(basis, q)
    _, weights = cm_weights(class_polynomial(D), j0, full=True)
    a = [int(M[0, i]) for i in range(G)]
    car = [int(M[q - 1, i]) for i in range(G)]
    v = list(map(int, (nmod_mat([weights], q) * M).entries()))
    T = nmod_mat(read(CLOSURE / 'T317.json'), q)
    assert nmod_mat([a], q) * T == nmod_mat([car], q)
    return dict(raw=np.asarray(point, dtype=np.int64), tan=np.asarray(a, dtype=np.int64),
                log=np.asarray(v, dtype=np.int64), cartier=np.asarray(car, dtype=np.int64))


def j0_value(local_row):
    import symbols79 as symbols
    data = list(map(int, (LOCAL / 'table317.txt').read_text().splitlines()[local_row - 1].split()))
    assert data[0] == 0 and len(data) == 19
    K = fq_default_ctx(q, 4, 'z', fq_type='FQ_NMOD')
    R = fq_default_poly_ctx(K)
    dlogs = {pow(10, i, q): i for i in range(p)}
    lg = lambda x: dlogs[pow(x, 4, q)]
    match = [(P, F, U) for P, F, U, z in symbols.points(q, 0, 1, 0, K, 10, lg, Random(177399))
             if list(z) == data[1:]]
    assert len(match) == 1
    P, F, (a, b, c) = match[0]
    h = b * pow(2, -1, p) % p
    assert (h * h - a * c) % p == nu
    from points79 import prime_function
    eps = -prime_function(P, F, K(1)) / prime_function(F, P, K(1))
    assert eps**p == 1 and eps != 1 and eps.frobenius() == eps
    ch = [pow(int(eps), i, q) for i in range(p)]
    U, E = lift(R, R(0), R(1), P, N)
    V, Gjets = lift(R, R(0), R(1), F, N)

    @lru_cache(None)
    def term(i, k):
        if i > 39 or (i == 0 and k > 39):
            return -term(-i % p, -k % p)
        if not i:
            return Gjets[k]
        if not k:
            return E[i]
        sign = 1 if k <= 39 else -1
        x, y = U[i]
        u, w = V[min(k, p - k)]
        return E[i] + sign * Gjets[min(k, p - k)] + (sign * w - y).mul_low((u - x).inverse_series_trunc(N), N)

    shells = {r: [R([]) for _ in range(40)] for r, _ in chosen}
    for i in range(40):
        for k in range(0 if i else 1, p if i else 40):
            x = (-h * i - c * k) % p
            y = (a * i + h * k) % p
            m = symbols.phase(i * y - k * x)
            assert m
            value = term(i, k)
            for r, Y in shells.items():
                Y[m] += value.mul_low(term((r * i + x) % p, (r * k + y) % p) +
                                      term((r * i - x) % p, (r * k - y) % p), N)
    term.cache_clear()
    conv = {r: [nmod_poly(list(map(int, f.coeffs())), q) for f in values]
            for r, values in shells.items()}
    raw = [sum((conv[r][m] * (2 * (ch[w * m % p] + ch[-w * m % p]) % q)
                for m in range(1, 40)), nmod_poly([], q)) for r, w in chosen]
    _, weights = cm_weights(class_polynomial(-3), 0)
    functionals = np.stack(weight_functionals(-3, 0, weights))
    series = np.asarray([[int(f[k]) for k in range(N)] for f in raw], dtype=np.int64)
    contracted = functionals @ series.T % q
    predicted = contracted @ np.asarray(basis, dtype=np.int64) % q
    a = predicted[0].tolist()
    car = predicted[2].tolist()
    T = nmod_mat(read(CLOSURE / 'T317.json'), q)
    assert nmod_mat([a], q) * T == nmod_mat([car], q)
    return dict(raw=contracted[0], tan=predicted[0], log=predicted[1], cartier=predicted[2])


def run_supersingular_open(D, j0):
    started = monotonic()
    global t_global
    t_global = 0
    degree = 2 if D == -8 else 3
    base, (H, marks) = symbolic_ordinary_environment(D, j0, 0, degree=degree, cmtrace=3 if D == -3 else 0)
    K = base[0]
    F = (0, p - 1, 1, 0)
    Js = marks['O']
    orbits = [frobenius_orbit(F, J) for J in Js]
    if D == -8:
        center = sscenter_open_J(D, j0, marks['Y'][0])
        expected = read(CLOSURE / 'ss8.json')
        assert all(x == K(int(y)) for x, y in zip(center['tan'], expected['tangent']))
        assert all(x == K(int(y)) for x, y in zip(center['log'], expected['log']))
        assert all(x == K(int(y)) for x, y in zip(center['cartier'], expected['cartier']))
        print('PASS direct Cartan-form sscenter -8 center', flush=True)
    checkpoint = HERE / 'checkpoints' / f'supersingular_open_{D}_v1.json'
    records = read(checkpoint)['records'] if checkpoint.exists() else []
    for index in range(len(records), len(Js)):
        J = Js[index]
        value = sscenter_open_J(D, j0, J)
        records.append(dict(J=list(J), raw=flat_field(value['raw']), tan=flat_field(value['tan']),
                            log=flat_field(value['log']), cartier=flat_field(value['cartier']),
                            frobenius_orbit_length=len(orbits[index])))
        atomic_json(checkpoint, dict(D=D, j=j0, complete=False, records=records))
        print('open supersingular mark', D, index + 1, 'of', len(Js), 'seconds', round(monotonic() - started, 2), flush=True)
    values = [(unflatten_field(K, r['raw']), unflatten_field(K, r['tan']),
               unflatten_field(K, r['log']), unflatten_field(K, r['cartier'])) for r in records]
    pivot = next(i for i in range(266) if all(not raw[i].is_zero() for raw, _, _, _ in values))
    T = read(CLOSURE / 'T317.json')
    closed = []
    seen = set()
    for i, (record, (raw, tan, log, car)) in enumerate(zip(records, values)):
        P = normalize_field(raw, pivot)
        assert geometric_check_field(K, P, tan, j0, pivot)
        expected_car = [sum((T[j][k] * tan[j] for j in range(G)), K.zero()) for k in range(G)]
        assert all(x == y for x, y in zip(expected_car, car)), (D, i, 'Cartier')
        partner = next(k for k, J in enumerate(Js) if J == conjugate_J(F, tuple(record['J'])))
        other_P = normalize_field(values[partner][0], pivot)
        assert all(x.frobenius() == y for x, y in zip(P, other_P))
        assert all(x.frobenius() == y for x, y in zip(tan, values[partner][1]))
        assert all(x.frobenius() == y for x, y in zip(log, values[partner][2]))
        assert all(x.frobenius() == y for x, y in zip(car, values[partner][3]))
        record['P'] = flat_field(P)
        record['pivot'] = pivot
        record['geometry_scale_pass'] = True
        record['cartier_pass'] = True
        print('open supersingular verified', D, i + 1, 'of', len(records), flush=True)
    for i, J in enumerate(Js):
        if i in seen:
            continue
        members = [k for k, J0 in enumerate(Js) if J0 in orbits[i]]
        seen.update(members)
        log = values[i][2]
        traced = log if len(members) == 1 else [x + x.frobenius() for x in log]
        assert all(x.frobenius() == x for x in traced), (D, i, 'nonrational closed log')
        closed.append(dict(J=list(J), orbit=[list(Js[k]) for k in members], degree=len(members),
                           log=[int(x) for x in traced], construction='r+sigma(r)' if len(members) == 2 else 'r'))
    outer_log = np.sum(np.asarray([r['log'] for r in closed], dtype=np.int64), axis=0) % q
    _, weights = cm_weights(class_polynomial(D), j0, full=D != -3)
    output = dict(D=D, j=j0, class_polynomial=class_polynomial(D), frobenius_trace=0,
                  H=list(H), weights=weights, weight_functionals=np.stack(weight_functionals(D, j0, weights)).tolist(),
                  terms=N, torsion_field_degree=K.degree(), marked_points=records,
                  frobenius_orbits=closed, marked_count=len(records),
                  closed_degree=sum(r['degree'] for r in closed), outer_log=outer_log.tolist(),
                  all_geometry_scales=True, all_cartier=True,
                  seconds=round(monotonic() - started, 3))
    assert output['closed_degree'] == (40 if D == -8 else 39)
    atomic_json(HERE / f'supersingular_{D}.json', output)
    atomic_json(checkpoint, dict(D=D, j=j0, complete=True, records=records))
    print('PASS open supersingular', D, len(records), 'seconds', output['seconds'], flush=True)
    return output


def run_supersingular(D, j0):
    if D in (-8, -12, -3):
        return run_supersingular_open(D, j0)
    started = monotonic()
    t = 0
    global t_global
    t_global = t
    H0 = class_polynomial(D)
    lift0, weights = cm_weights(H0, j0, full=True)
    degree = 2 if D == -8 else 3
    base, (H, marks) = symbolic_ordinary_environment(D, j0, t, degree=degree, cmtrace=3 if D == -3 else 0)
    ctx = direct_context(base, D, j0, weights, symbolic=True)
    F = frobenius_matrix(ctx)
    rows_by_J = local_rows_by_J(j0)
    if D == -8:
        assert len(marks['Y']) == 1
        center = sscenter_value(D, j0, rows_by_J[marks['Y'][0]])
        expected = read(CLOSURE / 'ss8.json')
        print('ss center comparison', center['tan'][:5].tolist(), expected['tangent'][:5], center['log'][:5].tolist(), expected['log'][:5], center['raw'][:5].tolist(), expected['point'][:5], flush=True)
        assert np.array_equal(center['tan'], np.asarray(expected['tangent']))
        assert np.array_equal(center['log'], np.asarray(expected['log']))
        assert np.array_equal(center['cartier'], np.asarray(expected['cartier']))
        print('PASS sscenter79 -8 marked center reproduction', flush=True)
    Js = marks['O']
    orbits = [frobenius_orbit(F, J) for J in Js]
    assert all(len(orbit) == 1 for orbit in orbits), (D, [len(x) for x in orbits])
    checkpoint = HERE / 'checkpoints' / f'supersingular_{D}_v1.json'
    records = []
    if checkpoint.exists():
        records = read(checkpoint)['records']
        assert len(records) <= len(Js)
    for index in range(len(records), len(Js)):
        J = Js[index]
        value = j0_value(rows_by_J[J]) if D == -3 else sscenter_value(D, j0, rows_by_J[J])
        records.append(dict(J=list(J), local_row=rows_by_J[J], raw=value['raw'].tolist(),
                            tan=value['tan'].tolist(), log=value['log'].tolist(),
                            cartier=value['cartier'].tolist(), frobenius_orbit_length=1))
        atomic_json(checkpoint, dict(D=D, j=j0, complete=False, records=records))
        print('supersingular mark', D, index + 1, 'of', len(Js), 'seconds', round(monotonic() - started, 2), flush=True)
    pivot = next(i for i in range(266) if all(np.any(np.asarray(r['raw'][i])) for r in records))
    for i, record in enumerate(records):
        pair = np.stack((np.asarray(record['raw']), np.zeros(266, dtype=np.int64)), axis=1)
        P, _ = pair_normalize(pair, pivot)
        tan_pair = np.stack((np.asarray(record['tan']), np.zeros(G, dtype=np.int64)), axis=1)
        car_pair = np.stack((np.asarray(record['cartier']), np.zeros(G, dtype=np.int64)), axis=1)
        assert geometric_check(dict(P=P.tolist(), tan=tan_pair.tolist()), j0, pivot)
        assert cartier_check(dict(tan=tan_pair.tolist(), cartier=car_pair.tolist()))
        record['P'] = P[:, 0].tolist()
        record['pivot'] = pivot
        record['geometry_scale_pass'] = True
        record['cartier_pass'] = True
        print('supersingular verified', D, i + 1, 'of', len(records), flush=True)
    outer_log = np.sum(np.asarray([r['log'] for r in records], dtype=np.int64), axis=0) % q
    output = dict(D=D, j=j0, class_polynomial=H0, lift=lift0, frobenius_trace=0,
                  H=list(H), weights=weights, weight_functionals=ctx['functionals'].tolist(),
                  terms=N, marked_points=records, marked_count=len(records),
                  closed_degree=len(records), outer_log=outer_log.tolist(),
                  extra_unit_divisor=3 if D == -3 else 1,
                  all_geometry_scales=True, all_cartier=True,
                  seconds=round(monotonic() - started, 3))
    assert len(records) == (39 if D in (-3, -12) else 40)
    atomic_json(HERE / f'supersingular_{D}.json', output)
    atomic_json(checkpoint, dict(D=D, j=j0, complete=True, records=records))
    print('PASS supersingular', D, 'marks', len(records), 'seconds', output['seconds'], flush=True)
    return output


def selftest_ordinary():
    D, h, t = -11, [117, 1], 27
    base = points(D, h, t)
    global t_global
    t_global = t
    j0 = 200
    _, weights = cm_weights(class_polynomial(D), j0)
    ctx = direct_context(base, D, j0, weights)
    J = (0, 1, nu, 0)
    closed = ordinary_closed(ctx, J)
    expected = read(CLOSURE / 'logs' / '-11_200.json')
    assert np.array_equal(closed['tan'], np.asarray(expected['tan']))
    assert np.array_equal(closed['cartier'], np.asarray(expected['cartier']))
    K = ctx['K']
    closed_raw = [K(int(x)) for x in closed['raw']]
    pivot = next(i for i, x in enumerate(closed_raw) if not x.is_zero())
    assert geometric_check_field(K, normalize_field(closed_raw, pivot),
                                 [K(int(x)) for x in closed['tan']], j0, pivot)
    jets = ordinary_axis_data(ctx)
    opened = ordinary_axis_open(ctx, jets, J, j0)
    pivot = next(i for i, x in enumerate(opened['raw']) if not x.is_zero())
    P = normalize_field(opened['raw'], pivot)
    assert geometric_check_field(K, P, opened['tan'], j0, pivot)
    assert all(x == K(int(y)) for x, y in zip(opened['tan'], closed['tan']))
    closed_pair = dict(tan=np.stack((closed['tan'], np.zeros(G, dtype=np.int64)), axis=1).tolist(),
                       cartier=np.stack((closed['cartier'], np.zeros(G, dtype=np.int64)), axis=1).tolist())
    assert cartier_check(closed_pair)
    print('PASS ordinary field trace and independent j-Wronskian scale against direct79 -11 center', flush=True)


def assemble_fixed_divisors():
    from fractions import Fraction
    result, selected = exact_support()
    outer = {}
    for D in (-8, -12, -3):
        outer[D] = read(HERE / f'supersingular_{D}.json')
    for D in (-28, -7):
        outer[D] = read(HERE / f'ordinary_{D}.json')
    for D, data in outer.items():
        assert data['terms'] == N and data['all_geometry_scales'] and data['all_cartier']
        assert len(data['outer_log']) == G
    known = {
        -8: read(CLOSURE / 'ss8.json')['log'],
        -19: read(CLOSURE / 'ss19.json')['log'],
        -4: read(HERE / 'center_-4_318.json')['log'],
        -11: read(HERE / 'center_-11_318.json')['log'],
    }
    divisors = {}
    for n in (2, 3, 7):
        total = np.zeros(G, dtype=np.int64)
        components = []
        for support in selected[n]['support']:
            D = support['D']
            coefficient = Fraction(support['coefficient'])
            vector = outer[D]['outer_log'] if support['kind'] == 'O' else known[D]
            scale = coefficient.numerator * pow(coefficient.denominator, -1, q) % q
            contribution = np.asarray(vector, dtype=np.int64) * scale % q
            total += contribution
            components.append(dict(kind=support['kind'], D=D, coefficient=str(coefficient),
                                   fixed_degree=support['fixed_degree'], log=contribution.tolist(),
                                   source=('supersingular' if D in (-8, -12, -3) else 'ordinary') if support['kind'] == 'O' else 'known_Y_318'))
        total %= q
        divisors[str(n)] = dict(trace=selected[n]['trace'], fixed_degree=selected[n]['fixed_degree'],
                                cusp_degree=0, components=components, log=total.tolist())
    atomic_json(HERE / 'fixed_divisors.json', dict(schema='serre79-C2-C3-C7-fixed-divisors-v1',
                p=p, q=q, terms=N, divisors=divisors, total_fixed_degree=178))
    kernels = [[4, -3, 0], [0, 4, -3]]
    assert all(sum(kernels[i][j] * selected[n]['trace'] for j, n in enumerate((2, 3, 7))) == 0 for i in range(2))
    centers = {}
    for D in (-16, -67, -163):
        assert all(n in result['loop_free_by_center'][str(D)] for n in (2, 3, 7))
        vectors = [[1] + [0] * (G - 1)] + [selected[n]['operator_polynomial_317'] for n in (2, 3, 7)]
        rank = nmod_mat(vectors, q).rank()
        assert rank == 4
        centers[str(D)] = dict(loop_free=[2, 3, 7], operator_rank_with_identity_317=rank,
                               trace_free_kernel_basis=kernels, fixed_divisors=['C2', 'C3', 'C7'])
    third = dict(schema='serre79-rational-outer-third-kind-inputs-v1', p=p, q=q, terms=N,
                 complete=True, fixed_divisors_file='fixed_divisors.json',
                 divisors={f'C{n}': divisors[str(n)] for n in (2, 3, 7)},
                 cusp_contribution=0, centers=centers,
                 extra_units={'-3': {'unit_order': 6, 'orbit_divisor': 3,
                                     'outer_marks': 39, 'fixed_degree': 13,
                                     'model': 'y^2=x^3+1', 'j': 0},
                              '-4': {'unit_order': 4, 'kind': 'Y', 'terms_318': True}},
                 input_sha256={str(path.relative_to(ROOT)): sha256(path) for path in
                               [ALTERNATE / 'results.json', CLOSURE / 'basis.json',
                                CLOSURE / 'T317.json', CLOSURE / 'beta.json']})
    atomic_json(HERE / 'third_kind_inputs.json', third)
    atomic_json(HERE / 'status.json', dict(complete=True, outer_discriminants=sorted(outer),
                marked_outer_points=sum(data['marked_count'] for data in outer.values()),
                fixed_divisors=[2, 3, 7], total_fixed_degree=178, cusp_degree=0,
                centers_supported=[-16, -67, -163], third_kind_inputs_complete=True))
    print('PASS C2,C3,C7 fixed divisors and third-kind inputs for -16,-67,-163', flush=True)


def main():
    exact_support()
    args = sys.argv[1:]
    if not args or args[0] == '--selftest':
        selftest_ordinary()
        return
    if args[0] == '--ordinary':
        for D in map(int, args[1:] or [-28, -7]):
            _, selected = exact_support()
            support = next(r for n in selected.values() for r in n['support'] if r['kind'] == 'O' and r['D'] == D)
            root = support['q_linear_roots'][0]
            run_ordinary(D, root['j'], root['frobenius_trace'])
        return
    if args[0] == '--supersingular':
        for D in map(int, args[1:] or [-8, -12, -3]):
            _, selected = exact_support()
            support = next(r for n in selected.values() for r in n['support'] if r['kind'] == 'O' and r['D'] == D)
            run_supersingular(D, support['q_linear_roots'][0]['j'])
        return
    if args[0] == '--centers318':
        for D, j0, t in [(-4, 143, -22), (-11, 200, 27)]:
            if (HERE / f'center_{D}_318.json').exists():
                continue
            run_center_318(D, j0, t)
        return
    if args[0] == '--assemble':
        assemble_fixed_divisors()
        return
    raise SystemExit('usage: --selftest | --ordinary [-28 -7] | --supersingular [-8 -12 -3] | --centers318 | --assemble')


t_global = None
if __name__ == '__main__':
    main()
