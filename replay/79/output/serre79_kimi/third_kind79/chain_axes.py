import sys
import core
from axis_driver79 import factor_for, ordinary_trace
from axis79 import (det, divisions, finish_iso, flat, gridmat, mm, model, normJ,
                    points, raw_step, split_torsion, sq, tr)
from points79 import fq_default_ctx, fq_default_poly_ctx


def initial(D, h, trace, multiple=1):
    if pow(D % core.q, (core.q - 1) // 2, core.q) == core.q - 1:
        assert len(h) == 3 and h[2] == 1 and trace == 0
        K = fq_default_ctx(core.q, 4 * multiple, 'z', fq_type='FQ_NMOD')
        R = fq_default_poly_ctx(K)
        a = -h[1] * pow(2, -1, core.q) % core.q
        b = next(j for j in range(1, (core.q + 1) // 2) if (3 * j * j - a * a + h[0]) % core.q == 0)
        j = K(a) + K(3).sqrt() * b
        delta = K(3).sqrt()
        A, B = model(j, delta, D)
        U, V, ep, matrix = split_torsion(K, A, B, 20261222 - D)
        return K, R, j, delta, U, V, ep, matrix
    K, R, j, delta, U, V, ep, e, r, ch = points(D, h, trace, 1)
    A, B = model(j, delta, D)
    return K, R, j, delta, U, V, ep, gridmat(U, V, A)


def velu_endomorphisms(R, A, B, matrix, cmtrace, sequences):
    good = []
    attempts = 0
    needed = set()
    returned = []

    def visit(A0, B0, sequence, raw_maps, path):
        nonlocal attempts
        if not sequence:
            attempts += 1
            if A0 ** 3 * B * B != A ** 3 * B0 * B0:
                return
            steps = tuple(raw_maps)
            def raw(P):
                for step in steps:
                    P = step(P)
                return P
            endo = finish_iso(A, B, A0, B0, raw)
            M = matrix(endo)
            returned.append((tr(M), det(M)))
            expected_degree = 14 if len(path) == 2 else 16
            if abs(tr(M)) == abs(cmtrace) and det(M) == expected_degree:
                if tr(M) == -cmtrace:
                    M = tuple((-x) % core.p for x in M)
                good.append((M, endo, path))
            return
        ell = sequence[0]
        if ell == 2:
            polynomial = R.gen() ** 3 + A0 * R.gen() + B0
            factors = polynomial.factor()[1]
            roots = [a for a, multiplicity in polynomial.roots()]
            if not roots:
                needed.update(f.degree() for f, multiplicity in factors)
            kernels = [(a,) for a in roots]
        else:
            odd, even = divisions(R, A0, B0, 16)
            polynomial = odd[ell] if ell % 2 else even[ell]
            factors = polynomial.factor()[1]
            if any(f.degree() != 1 for f, multiplicity in factors):
                needed.update(f.degree() for f, multiplicity in factors)
                return
            roots = [a for a, multiplicity in polynomial.roots()]
            assert len(roots) == polynomial.degree()
            kernels = [tuple(roots)]
        for kernel in kernels:
            A1, B1, step = raw_step(A0, B0, kernel, ell)
            raw_maps.append(step)
            visit(A1, B1, sequence[1:], raw_maps, path + [[flat(a) for a in kernel]])
            raw_maps.pop()

    visit(A, B, sequences[0], [], [])
    if len(sequences) > 1:
        visit(A, B, sequences[1], [], [])
    core.note('Velu attempts', attempts, 'good', len(good), 'needed', sorted(needed), 'returned', returned)
    return good, needed


def run_factor(D, h, trace, cmtrace, index):
    n = 16 if D == -64 else 14
    sequences = [(2, 7), (7, 2)] if n == 14 else [(2, 2, 2, 2)]
    multiples = [1]
    seen = {1}
    good = None
    while multiples:
        multiple = multiples.pop(0)
        core.note('chain field multiple', D, multiple)
        K, R, j, delta, U, V, ep, matrix = initial(D, h, trace, multiple)
        A, B = model(j, delta, D)
        candidate, needed = velu_endomorphisms(R, A, B, matrix, cmtrace, sequences)
        if candidate:
            good = candidate
            break
        for degree in sorted(needed):
            following = multiple * degree
            if following <= 2610 and following not in seen:
                seen.add(following)
                multiples.append(following)
        multiples.sort()
    assert good is not None and len(good) in ((1,) if cmtrace == 0 else (1, 2)), (D, 0 if good is None else len(good))
    Hs = []
    for M, endo, path in good:
        H = tuple((2 * x - cmtrace * y) % core.p for x, y in zip(M, (1, 0, 0, 1)))
        assert tr(H) == 0 and sq(H) == (D % core.p, 0, 0, D % core.p)
        Hs.append(H)
    H = Hs[0]
    if len(Hs) == 2:
        assert Hs[0] == tuple((-x) % core.p for x in Hs[1])
    marks = {'Y': [], 'O': []}
    for a in range(core.p):
        for b in range(1, core.p):
            c0 = (3 - a * a) * pow(b, -1, core.p) % core.p
            J = (a, b, c0, -a % core.p)
            if normJ(J) != J:
                continue
            if mm(J, H) == mm(H, J):
                marks['Y'].append(J)
            if mm(J, H) == tuple((-x) % core.p for x in mm(H, J)):
                marks['O'].append(J)
    expected = 39 if pow(D % core.p, (core.p - 1) // 2, core.p) == 1 else 40
    assert len(marks['O']) == expected and len(marks['Y']) == int(expected == 40)
    info = dict(D=D, n=n, cmtrace=cmtrace, class_factor=h, frobenius_trace=trace,
                j=flat(j), delta=flat(delta), U=list(map(flat, U)), V=list(map(flat, V)),
                pair=ep, H=H, marks=marks, degree=K.degree(), velu_chains=[x[2] for x in good])
    core.put(f'axis_{-D}_{index}.json', info)
    core.put(f'stage_axis_{-D}_{index}.json', {'stage': 'support_axis_velu_chain', 'D': D, 'factor_index': index, 'field_degree': K.degree(), 'marks': {k: len(v) for k, v in marks.items()}, 'complete': True})
    core.note('PASS chain axis', D, index, 'field', K.degree(), 'H', H)


def run(D):
    cm = {-56: 0, -55: 1, -52: 2, -40: 4, -31: 5, -20: 6, -64: 0}[D]
    for index, (h, multiplicity) in enumerate(factor_for(D)):
        assert multiplicity == 1
        trace = 0 if pow(D % core.q, (core.q - 1) // 2, core.q) == core.q - 1 else ordinary_trace(D, h)
        run_factor(D, h, trace, cm, index)


if __name__ == '__main__':
    for value in sys.argv[1:] or ['-64', '-55']:
        D = int(value)
        try:
            run(D)
        except Exception as exc:
            core.put(f'failure_axis_{-D}.json', {'stage': 'support_axis_velu_chain', 'D': D, 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
            raise
