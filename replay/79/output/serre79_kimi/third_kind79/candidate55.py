import numpy as np
import core
import chain_axes
from axis_driver79 import factor_for
from axis79 import mm, normJ
from outer_log79 import idx, labels
from points79 import lift, chosen
from axis79 import model


def raw_point(env, J):
    K, R, j, delta, U, V, ep, matrix = env
    Z = R([j, 1])
    k = Z.mul_low((Z - 1728).inverse_series_trunc(1), 1)
    A, B = -3 * k * delta ** 2, -2 * k * delta ** 3
    X, E = lift(R, A, B, U, 1)
    Y, G = lift(R, A, B, V, 1)

    def term(i, k):
        if not i:
            return G[k]
        if not k:
            return E[i]
        t = 1 if k <= 39 else -1
        x, y = X[i]
        u, v = Y[min(k, core.p - k)]
        return E[i] + t * G[min(k, core.p - k)] + (t * v - y).mul_low((u - x).inverse_series_trunc(1), 1)

    terms = [term(i, k)[0] for i, k in labels]
    sel = sorted(set(a for a, b in chosen))
    pick = [np.asarray([b for a, b in chosen if a == r], dtype=np.int64) for r in sel]
    tab = np.array([[2 * (pow(ep, m * k, core.q) + pow(ep, -m * k, core.q)) % core.q for k in range(40)] for m in range(40)], dtype=np.int64)
    chunks = []
    for (r, m, P, e, Q, f), cols in zip(idx(J), pick):
        subtotal = [K.zero() for _ in range(40)]
        for ix, mm0, sign in ((P, m, e), (Q, m, f)):
            for pos in range(len(labels)):
                subtotal[int(mm0[pos])] += terms[int(ix[pos])] * int(sign[pos])
        for w in cols:
            chunks.append(sum((subtotal[a] * int(tab[w, a]) for a in range(1, 40)), K.zero()))
    pivot = next(i for i, z in enumerate(chunks) if z)
    P = [z / chunks[pivot] for z in chunks]
    Rj = core.source('j0.json')
    nums, dens = [], []
    for mon in Rj['monomials']:
        z = P[mon[0]]
        for u in mon[1:]:
            z = z * P[u]
        nums.append(z)
        dens.append(z)
    num = sum((c * z for c, z in zip(Rj['num'], nums)), K.zero())
    den = sum((c * z for c, z in zip(Rj['den'], dens)), K.zero())
    return num == j * den


def marks_for(H):
    marks = {'Y': [], 'O': []}
    for a in range(core.p):
        for b in range(1, core.p):
            c = (3 - a * a) * pow(b, -1, core.p) % core.p
            J = (a, b, c, -a % core.p)
            if normJ(J) != J:
                continue
            if mm(J, H) == mm(H, J):
                marks['Y'].append(J)
            if mm(J, H) == tuple((-x) % core.p for x in mm(H, J)):
                marks['O'].append(J)
    return marks


def run_factor(h, index):
    K, R, j, delta, U, V, ep, matrix = chain_axes.initial(-55, h, 0, 1)
    F2 = matrix(lambda P: tuple(x.frobenius(2) for x in P))
    env = K, R, j, delta, U, V, ep, matrix
    D = -55 % core.p
    tested = 0
    for a in range(core.p):
        for b in range(core.p):
            for c in range(core.p):
                if (a * a + b * c - D) % core.p:
                    continue
                H = (a, b, c, -a % core.p)
                if mm(H, F2) != mm(F2, H):
                    continue
                marks = marks_for(H)
                if len(marks['Y']) != 1 or len(marks['O']) != 40:
                    continue
                tested += 1
                if tested % 25 == 0:
                    core.note('candidate progress', index, tested, H)
                if not raw_point(env, marks['Y'][0]):
                    continue
                core.note('candidate accepted', index, H, 'tested', tested)
                info = dict(D=-55, n=14, cmtrace=1, class_factor=h, frobenius_trace=0,
                            j=list(map(int, j.to_list())), delta=list(map(int, delta.to_list())),
                            U=[list(map(int, x.to_list())) for x in U], V=[list(map(int, x.to_list())) for x in V],
                            pair=ep, H=H, marks=marks, degree=K.degree(), candidate_tested=tested,
                            construction='q2 Frobenius centralizer plus j0 evaluation')
                core.put(f'axis_55_{index}.json', info)
                core.put(f'stage_axis_55_{index}.json', {'stage': 'support_axis_candidate', 'D': -55, 'factor_index': index, 'field_degree': K.degree(), 'marks': {'Y': 1, 'O': 40}, 'complete': True})
                return info
    raise ArithmeticError(('no H candidate', index, tested))


def main():
    for index, (h, multiplicity) in enumerate(factor_for(-55)):
        assert multiplicity == 1
        run_factor(h, index)
    core.note('PASS both Y55 axes')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        core.put('failure_axis_55.json', {'stage': 'support_axis_candidate', 'D': -55, 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
