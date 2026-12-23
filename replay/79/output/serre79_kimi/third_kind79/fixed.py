from random import Random
from flint import fq_default_ctx, fmpz_mod_poly_ctx
import core as m
from core import *

F2 = fq_default_ctx(q, 2, 's', modulus=fmpz_mod_poly_ctx(q)([-3, 0, 1]), fq_type='FQ_NMOD')
assert F2.gen() ** 2 == 3


def key(r):
    return tuple(tuple(map(int, v.to_list())) for v in r)


def bar(r):
    return [v.frobenius() for v in r]


def norm(r):
    v = next(z for z in r if z != 0)
    return [z / v for z in r]


def rrow(v):
    return norm([F2(x) for x in v])


def closed_row(v):
    return norm([F2(int(x[0])) + F2.gen() * int(x[1]) for x in v])


class Point:
    def __init__(self, r, name):
        self.r = r
        self.h = next(i for i, v in enumerate(r) if v != 0)
        self.name = name
        assert r[self.h] == 1
        self.d = 1 if r == bar(r) else 2
        self.v2 = [r[i] * r[j] for i, j in m.P]
        self.v3 = [r[i] * self.v2[j] for i, j in m.T]

    def ev(self, v):
        coefficients = list(zip(*(z.to_list() for z in v)))
        return [list(map(int, t)) for t in coefficients[:self.d]]


def support_points():
    points = []
    seen = set()

    def include(r, name):
        k, conjugate = key(r), key(bar(r))
        assert k not in seen and conjugate not in seen, name
        points.append(Point(r, name))
        seen.update([k, conjugate])

    cert = source('closed48_certificate.json')
    assert cert['complete'] and cert['cartier_all'] and cert['scale_all']
    assert cert['closed_points'] == len(cert['records']) == 39
    for record in cert['records']:
        r = closed_row(record['P'])
        rc = closed_row(record['conjugateP'])
        assert bar(r) == rc and r != rc
        include(r, 'O-48')
    for j, v in source('inners.json')['-23']:
        r = rrow(v)
        assert r == bar(r)
        include(r, 'Y-23')
    counts = {name: sum(pt.d for pt in points if pt.name == name) for name in ('O-48', 'Y-23')}
    assert counts == {'O-48': 78, 'Y-23': 3}
    assert len(points) == 42 and len(seen) == 81
    note('supports', counts, 'geometric points', len(seen))
    return points


def solve_remainder(points, seed=791248):
    rr = sum(pt.d for pt in points)
    assert rr == 81
    vanishing = kernel(mat([row for pt in points for row in pt.ev(pt.r)]))
    rng = Random(seed)

    def draw():
        return vec(vanishing * mat([[rng.randrange(q)] for _ in range(vanishing.ncols())]))

    for attempt in range(25):
        s, t = draw(), draw()
        if not all(dot(s, a) for a in A):
            continue
        sf, tf = lin(s, m.W), lin(t, m.W)

        def wr(f):
            theta = lambda z: z.derivative() * po([0, 1])
            w = theta(sf).mul_low(f, N) - sf.mul_low(theta(f), N)
            a = vec(solve(m.R3, rows([w], N)))
            assert lin(a, m.V) == w
            return a

        pivots = {pt.h for pt in points}
        wrs = {i: wr(m.W[i]) for i in pivots}
        dh = [sum((int(x) * z for x, z in zip(wrs[pt.h], pt.v3) if x), F2.zero()) for pt in points]
        if not all(z != 0 for z in dh):
            continue
        equation = rows([tf.mul_low(b, N) for b in m.U] + [(-sf).mul_low(b, N) for b in m.U], N)
        K = kernel(equation)
        note('remainder base kernel', K.ncols(), 'expected', h + rr, 'attempt', attempt)
        if K.ncols() == h + rr:
            break
        if attempt >= 3:
            raise ArithmeticError('extra base point in remainder denominator')
    else:
        raise ArithmeticError('no remainder denominator')
    Ucoeff = mat(K.tolist()[:len(m.U)])
    evaluation = [row for pt, d in zip(points, dh) for row in pt.ev([x / d for x in pt.v2])]
    evaluation += [[(a[i] * a[j] * pow(dot(s, a), -1, q)) % q for i, j in m.P] for a in A]
    E = mat(evaluation) * Ucoeff
    assert E.rank() == rr + c - 1, (E.rank(), rr)
    weights = {'O-48': 1, 'Y-23': 2}
    degree = sum(pt.d * weights[pt.name] for pt in points)
    assert degree == 84
    rhs = []
    for pt in points:
        rhs.extend([weights[pt.name]] + [0] * (pt.d - 1))
    rhs += [(-degree * pow(c, -1, q)) % q] * c
    b = mat([[v] for v in rhs])
    indices = piv(E)
    assert len(indices) == rr + c - 1
    square = mat([[row[i] for i in indices] for row in E.tolist()])
    z = solve(left(square), b)
    assert square * z == b
    solution = mat([[row[i] for i in indices] for row in K.tolist()]) * z
    assert not (equation * solution).rank()
    u, v = vec(solution)[:len(m.U)], vec(solution)[len(m.U):]
    assert tf.mul_low(lin(u, m.U), N) == sf.mul_low(lin(v, m.U), N)
    note('remainder residue rank', E.rank(), 'degree', degree)
    return {'s': s, 't': t, 'u': u, 'v': v, 'degree': degree, 'support_degree': rr}


def solve_center(y, seed):
    rng = Random(seed)
    pivot = next(i for i, v in enumerate(y) if v)

    def random_v():
        v = [rng.randrange(q) for _ in range(12)] + [0] * (h - 12)
        v[pivot] = (v[pivot] - dot(v, y) * pow(y[pivot], -1, q)) % q
        assert not dot(v, y)
        return v

    B = m.U
    for trial in range(12):
        s, t = random_v(), random_v()
        if not all(dot(s, cusp_row) for cusp_row in A):
            continue
        sf, tf = lin(s, m.W), lin(t, m.W)
        equation = rows([tf.mul_low(b, N) for b in B] + [(-sf).mul_low(b, N) for b in B], N)
        K = kernel(equation)
        if K.ncols() != h + 1:
            continue
        assert not (equation * K).rank()
        Ucoeff = mat(K.tolist()[:len(m.U)])
        R = mat([[v[i] * v[j] % q for i, j in m.P] for v in A])
        target = mat([[(-dot(s, v) * pow(c, -1, q)) % q] for v in A])
        V = R * Ucoeff
        indices = piv(V)
        assert len(indices) == c
        X = mat([[row[i] for i in indices] for row in V.tolist()]).solve(target)
        solution = mat([[row[i] for i in indices] for row in K.tolist()]) * X
        assert not (equation * solution).rank()
        u, v = vec(solution)[:len(m.U)], vec(solution)[len(m.U):]
        assert R * mat([u]).transpose() == target
        assert tf.mul_low(lin(u, m.U), N) == sf.mul_low(lin(v, m.U), N)
        return {'s': s, 't': t, 'u': u, 'v': v, 'degree': 1, 'support_degree': 1}
    raise RuntimeError('center denominator failed')


def main():
    m.setup(cubic=True, verify_base=True)
    path = work / 'raw.json'
    raw = load('raw.json') if path.exists() else {}
    if 'remainder' not in raw:
        raw['remainder'] = solve_remainder(support_points())
        put('raw.json', raw)
        put('stage_raw_remainder.json', {'stage': 'raw_residue_interpolation', 'part': 'O-48+2Y-23', 'complete': True, 'support_degree': 81, 'residue_degree': 84})
    for D, record in source('tangents.json').items():
        name = 'center' + D
        if name in raw:
            continue
        raw[name] = solve_center(record['point'], 791200 + int(D))
        put('raw.json', raw)
        put(f'stage_raw_{-int(D)}.json', {'stage': 'raw_single_pole', 'D': int(D), 'complete': True, 'kernel_dimension': h + 1})
        note('raw center', D)
    expected = {'remainder'} | {'center' + D for D in source('tangents.json')}
    assert set(raw) == expected
    put('stage_raw.json', {'stage': 'raw_differentials', 'centers': 7, 'remainder_complete': True, 'complete': True})
    note('PASS raw remainder and seven centers')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        put('failure_raw.json', {'stage': 'raw_differentials', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
