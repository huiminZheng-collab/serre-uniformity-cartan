from random import Random
import core as m
from core import dot, lin, rows, kernel, mat, vec, solve, q, h, c, N, A
from fixed import F2


def solve_support(points, weights, seed):
    rr = sum(pt.d for pt in points)
    degree = sum(pt.d * weights[pt.name] for pt in points)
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
            theta = lambda z: z.derivative() * m.po([0, 1])
            w = theta(sf).mul_low(f, N) - sf.mul_low(theta(f), N)
            a = vec(solve(m.R3, rows([w], N)))
            assert lin(a, m.V) == w
            return a

        wrs = {i: wr(m.W[i]) for i in {pt.h for pt in points}}
        dh = [sum((int(x) * z for x, z in zip(wrs[pt.h], pt.v3) if x), pt.r[0]*0) for pt in points]
        if not all(z != 0 for z in dh):
            continue
        equation = rows([tf.mul_low(b, N) for b in m.U] + [(-sf).mul_low(b, N) for b in m.U], N)
        K = kernel(equation)
        m.note('support base kernel', K.ncols(), 'expected', h + rr, 'attempt', attempt)
        if K.ncols() == h + rr:
            break
        if attempt >= 3:
            raise ArithmeticError('extra base point in support denominator')
    else:
        raise ArithmeticError('no support denominator')
    Ucoeff = mat(K.tolist()[:len(m.U)])
    evaluation = [row for pt, d in zip(points, dh) for row in pt.ev([x / d for x in pt.v2])]
    evaluation += [[(a[i] * a[j] * pow(dot(s, a), -1, q)) % q for i, j in m.P] for a in A]
    E = mat(evaluation) * Ucoeff
    assert E.rank() == rr + c - 1, (E.rank(), rr)
    rhs = []
    for pt in points:
        rhs.extend([weights[pt.name]] + [0] * (pt.d - 1))
    rhs += [(-degree * pow(c, -1, q)) % q] * c
    b = mat([[v] for v in rhs])
    indices = m.piv(E)
    assert len(indices) == rr + c - 1
    square = mat([[row[i] for i in indices] for row in E.tolist()])
    z = solve(m.left(square), b)
    assert square * z == b
    solution = mat([[row[i] for i in indices] for row in K.tolist()]) * z
    assert not (equation * solution).rank()
    u, v = vec(solution)[:len(m.U)], vec(solution)[len(m.U):]
    assert tf.mul_low(lin(u, m.U), N) == sf.mul_low(lin(v, m.U), N)
    m.note('support residue rank', E.rank(), 'degree', degree, 'support degree', rr)
    return {'s': s, 't': t, 'u': u, 'v': v, 'degree': degree, 'support_degree': rr}

