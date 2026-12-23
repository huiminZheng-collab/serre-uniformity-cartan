import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import gc
import sys
import numpy as np
from flint import nmod_mat, nmod_poly
import core
sys.path.insert(0, str(core.work.parent / 'rational_outer79'))
import rational_outer79 as rr
from axis_driver79 import factor_for, ordinary_trace
from axis79 import model, normJ, mm
from outer_log79 import make_h, root_lift, labels, normalize
from points79 import points, times
from closed_log48 import N, basis
from forms79 import piv, mat

D = -64
TRACE = 150


def weights_at_lift(lift):
    modulus = core.q * core.q
    phi = core.source('phi.json')
    u, v = lift
    f = []
    for row in phi:
        a = b = 0
        for t in row[::-1]:
            a, b = (a * u - 3 * b * v + t) % modulus, (b * u - a * v) % modulus
        f.append((a, b))
    from math import comb
    gp = [(0, 0)] * (N + 1)
    gp[0] = f[-1]
    for i, r in enumerate(f[-2::-1]):
        for k in range(i + 1, -1, -1):
            x, y = gp[k - 1] if k else r
            a, b = gp[k]
            gp[k] = (x + a * u + 3 * b * v) % modulus, (y + a * v + b * u) % modulus
    powers = [(1, 0)]
    for i in range(N):
        x, y = powers[-1]
        powers.append(((u * x + 3 * y * v) % modulus, (v * x + u * y) % modulus))
    for i in range(N + 1):
        a = b = 0
        for k in range(i, N + 1):
            x, y = powers[k - i]
            c, d = f[k]
            e = comb(k, i)
            a += e * (x * c + 3 * y * d)
            b += e * (x * d + y * c)
        assert gp[i] == (a % modulus, b % modulus)
    assert gp[-1] == (1, 0) and all(not (a % core.q or b % core.q) for a, b in gp[:-1])
    wt = [(a // core.q, b // core.q) for a, b in gp[-2::-1]]
    assert any(a or b for a, b in wt)
    return wt


def lift_pair(x):
    return x[0] + core.q * x[1]


def make_context(base, j0, wt):
    K, R, j, delta, U, V, ep, e, r, ch = base
    rr.t_global = TRACE
    A, B = model(j, delta, D)
    Z = R([j, 1])
    k = Z.mul_low((Z - 1728).inverse_series_trunc(N), N)
    A, B = -3 * k * delta ** 2, -2 * k * delta ** 3
    E = rr.epos_function(R, A, B, U, V, N)
    fr = (pow(2 * ch, -1, core.p), TRACE * pow(2, -1, core.p) % core.p)
    labels_left = {(u, v) for u in range(core.p) for v in range(core.p)} - {(0, 0)}
    reps = []
    while labels_left:
        a = min(labels_left)
        b = a
        for _ in range(e):
            labels_left.remove(b)
            b = times(fr, b)
        assert a == b
        reps.append(a)
    lookup = {}
    for i, a in enumerate(reps):
        b = a
        for k in range(e):
            assert b not in lookup
            lookup[b] = (i, k % r, 1 if k < r else -1)
            b = times(fr, b)
        assert b == a
    card = len(reps)
    EE = np.empty((card, N, K.degree()), dtype=np.float64)
    for i, a in enumerate(reps):
        x = E(*a)
        EE[i] = [tuple(map(int, x[k].to_list())) for k in range(N)]
    assert np.all(EE == np.rint(EE)) and np.all((0 <= EE) & (EE < core.q))
    corr = delta ** (-((core.q - 1) // 2))
    assert corr ** ((core.q ** K.degree() - 1) // (core.q - 1)) == (1 if e == r else -1)
    coeff = (2 if e != r else 1) / delta
    theta = K(3).sqrt()
    assert theta.frobenius() == -theta
    T0, T1 = int(coeff.trace()), int((theta * coeff).trace())
    assert (3 * T0 * T0 - T1 * T1) % core.q
    h0 = make_h(j0, (1, 0), [(1, 0)])[0]
    wl = make_h(j0, (1, 0), wt)
    wc = make_h(j0, (1, 0), [(0, 0)] * (core.q - 1) + [(1, 0), (0, 0)])
    return dict(base=base, K=K, R=R, A=A, B=B, U=U, V=V, j=j, delta=delta,
                E318=E, symbolic=False, ep=ep, e=e, r=r, d=K.degree(), ch=ch, reps=reps,
                lookup=lookup, fr=fr, EE=EE, coeff=coeff, theta=theta,
                functionals=(h0, wl, wc))


def contracted(ctx, values):
    N0 = N
    r = ctx['d']
    card = len(ctx['reps'])
    M = np.zeros((N0, N0), dtype=np.float64)
    for i in range(N0):
        M[i, :N0 - i] = values[i:]
    X = ctx['EE'].transpose(1, 0, 2).reshape(N0, -1)
    XX = M @ X
    assert N0 * (core.q - 1) ** 2 < 2 ** 53
    return ((XX.astype(np.int64) % core.q).astype(np.float64).reshape(N0, card, r)).transpose(1, 0, 2).copy()


def trace_value(ctx, cases, kind):
    q0, p0, r, d = core.q, core.p, ctx['r'], ctx['d']
    K = ctx['K']
    tr_values = [int((K.gen() ** i * ctx['coeff']).trace()) for i in range(2 * d)]
    trace = nmod_mat([tr_values[i:i + d] for i in range(d)], q0)
    F = rr.lin(K, lambda x: ctx['delta'] ** (-((core.q - 1) // 2)) * x.frobenius())
    assert F * trace * F.transpose() == trace
    assert F ** d == rr.lin(K, lambda x: x if ctx['e'] == r else -x)
    blocks = {b: np.zeros((2, p0), dtype=np.int64) for b, _ in rr.chosen}
    EE, values, tan0 = ctx['EE'], ctx[kind], ctx['tan0']
    for k in range(d):
        matrix = np.asarray([list(map(int, x)) for x in trace.tolist()], dtype=np.float64)
        trace = trace * F.transpose()
        case = cases[k % r]
        if not case:
            continue
        ix = np.asarray([a[1] for a in case])
        iy = np.asarray([a[3] for a in case])
        acc = []
        for lo in range(0, len(ix), 256):
            T = (values[ix[lo:lo + 256]].reshape(-1, d) @ matrix).reshape(-1, N, d)
            acc.append(np.sum(T * EE[iy[lo:lo + 256]], axis=(1, 2)).astype(np.int64) % q0)
        a1 = np.concatenate(acc)
        a0 = np.sum((tan0[ix] @ matrix) * EE[iy, :1, :], axis=(1, 2)).astype(np.int64) % q0
        for jx, (b, i, nm, idx, sign) in enumerate(case):
            blocks[b][0, nm] += sign * int(a0[jx])
            blocks[b][1, nm] += sign * int(a1[jx])
    raw = []
    for b, k in rr.chosen:
        cc = np.asarray([(pow(ctx['ep'], (i * k) % p0, q0) + pow(ctx['ep'], (-i * k) % p0, q0)) % q0 for i in range(p0)])
        raw.append((blocks[b] @ cc) % q0)
    return np.asarray(raw, dtype=np.int64).T


def direct_records(ctx, Js):
    records = [dict(J=list(J)) for J in Js]
    h0, wl, wc = ctx['functionals']
    B = np.asarray(basis, dtype=np.int64)
    for component in (0, 1):
        core.note('direct component', component, 'marks', len(Js))
        ctx['tan0'] = ctx['EE'][:, :1, :].copy() * int(h0[component]) % core.q
        for kind, key, weights in (('logs', 'log', wl), ('cars', 'cartier', wc)):
            core.note('contract', component, kind)
            ctx[kind] = contracted(ctx, weights[:, component].astype(np.float64))
            for index, J in enumerate(Js):
                raw = trace_value(ctx, rr.ordinary_cases(ctx, J), kind)
                predicted = raw @ B % core.q
                record = records[index]
                record.setdefault('projective', [[0, 0] for _ in range(266)])
                for i, x in enumerate(raw[0]):
                    record['projective'][i][component] = int(x)
                for name, value in zip(('tan', key), predicted):
                    record.setdefault(name, [[0, 0] for _ in range(core.g)])
                    for i, x in enumerate(value):
                        record[name][i][component] = int(x)
            del ctx[kind]
            gc.collect()
        del ctx['tan0']
        gc.collect()
    return records


def geometric_field(K, P, tangent, j0, pivot):
    import scale79
    assert P[pivot] == K.one()
    pairs, triples, Gmat = scale79.coeffs(pivot)
    products2 = [P[a] * P[b] for a, b in pairs]
    products3 = [P[a] * products2[b] for a, b in triples]
    W = [sum((int(Gmat[i][k]) * products3[i] for i in range(len(products3))), K.zero()) for k in range(Gmat.shape[1])]
    assert W[pivot].is_zero()
    Rj = core.source('j0.json')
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
    assert not denominator.is_zero() and numerator / denominator == j0
    dH = [W[mon[0]] for mon in Rj['monomials']]
    H = [P[mon[0]] for mon in Rj['monomials']]
    for k in range(1, 7):
        dH = [dH[i] * P[Rj['monomials'][i][k]] + H[i] * W[Rj['monomials'][i][k]] for i in range(len(H))]
        H = [H[i] * P[Rj['monomials'][i][k]] for i in range(len(H))]
    dnum = sum((int(a) * z for a, z in zip(Rj['num'], dH)), K.zero())
    dden = sum((int(a) * z for a, z in zip(Rj['den'], dH)), K.zero())
    rho = denominator / (dnum - j0 * dden)
    assert not rho.is_zero()
    predicted = [K(core.p) * rho * sum((int(basis[j][i]) * P[j] for j in range(266)), K.zero()) for i in range(core.g)]
    assert all(a == b for a, b in zip(predicted, tangent))
    return True


def axis_records(ctx, Js, j0):
    jets = rr.ordinary_axis_data(ctx)
    h0 = ctx['functionals'][0]
    scale = (ctx['K'](int(h0[0])) + ctx['theta'] * int(h0[1])) / ctx['delta']
    values, M, I, transform = jets
    K = ctx['K']
    tab = [[2 * (pow(ctx['ep'], m * k % core.p, core.q) + pow(ctx['ep'], -m * k % core.p, core.q)) % core.q for k in range(40)] for m in range(40)]
    pick = [np.asarray([b for a, b in rr.chosen if a == r], dtype=np.int64) for r in sorted(set(a for a, _ in rr.chosen))]
    records = []
    for J in Js:
        raw = []
        for (r, m, P, e, Q, f), cols in zip(rr.index_data(J), pick):
            subtotal = [K.zero() for _ in range(40)]
            for pos, label in enumerate(labels):
                source = values[label]
                subtotal[int(m[pos])] += int(e[pos]) * source * values[labels[int(P[pos])]]
                subtotal[int(m[pos])] += int(f[pos]) * source * values[labels[int(Q[pos])]]
            for w in cols:
                raw.append(scale * sum((int(tab[w][a]) * subtotal[a] for a in range(1, 40)), K.zero()))
        tan = [sum((int(basis[j][i]) * raw[j] for j in range(266)), K.zero()) for i in range(core.g)]
        records.append(dict(J=list(J), raw=raw, open_tan=tan))
    pivot = next(i for i in range(266) if all(not record['raw'][i].is_zero() for record in records))
    for record in records:
        P = rr.normalize_field(record['raw'], pivot)
        assert geometric_field(K, P, record['open_tan'], j0, pivot)
        record['P'] = P
        record['pivot'] = pivot
    return records


def pair_map(ctx, values):
    K = ctx['K']
    theta = ctx['theta']
    one = list(map(int, K.one().to_list()))
    th = list(map(int, theta.to_list()))
    M = nmod_mat([one, th], core.q)
    indices = piv(M)
    assert len(indices) == 2
    square = mat([[one[i], th[i]] for i in indices])
    out = []
    for x in values:
        v = list(map(int, x.to_list()))
        target = mat([[v[i]] for i in indices])
        ab = square.solve(target)
        a, b = int(ab[0, 0]), int(ab[1, 0])
        assert K(a) + theta * b == x and x.frobenius(2) == x
        out.append([a, b])
    return out


def ext(ctx, pair):
    return ctx['K'](pair[0]) + ctx['theta'] * pair[1]


def run():
    h = factor_for(D)[0][0]
    j0, lift0 = root_lift(D, h)
    wt0 = weights_at_lift(lift0)
    j1 = [j0[0], -j0[1] % core.q]
    lift1 = [lift0[0], -lift0[1] % (core.q * core.q)]
    wt1 = weights_at_lift(lift1)
    base0 = points(D, h, TRACE, 1)
    K, R, j, delta, U, V, ep, e, r, ch = base0
    base1 = (K, R, j.frobenius(), delta.frobenius(), tuple(x.frobenius() for x in U), tuple(x.frobenius() for x in V), ep, e, r, ch)
    results = []
    for index, (base, jj, wt) in enumerate(((base0, j0, wt0), (base1, j1, wt1))):
        core.note('environment', index, 'degree', base[0].degree())
        ctx = make_context(base, jj, wt)
        Js = core.load('axis_64_0.json')['marks']['O']
        open_path = work = core.work / f'ordinary64_open_env{index}.json'
        if open_path.exists():
            saved = core.load(open_path.name)['records']
            opened = []
            for record in saved:
                raw = rr.unflatten_field(ctx['K'], record['raw'])
                open_tan = rr.unflatten_field(ctx['K'], record['open_tan'])
                P = rr.unflatten_field(ctx['K'], record['P'])
                opened.append(dict(J=record['J'], raw=raw, open_tan=open_tan, P=P, pivot=record['pivot']))
            core.note('reused open geometry', index, len(opened))
        else:
            opened = axis_records(ctx, Js, ctx['j'])
            core.put(open_path.name, {'complete': True, 'records': [{**record, 'raw': rr.flat_field(record['raw']), 'open_tan': rr.flat_field(record['open_tan']), 'P': rr.flat_field(record['P'])} for record in opened]})
        direct_path = core.work / f'ordinary64_r20_env{index}.json'
        if direct_path.exists():
            saved_direct = core.load(direct_path.name)['records']
            if saved_direct and 'projective' in saved_direct[0]:
                direct = [{key: record[key] for key in ('J', 'tan', 'log', 'cartier', 'projective')} for record in saved_direct]
                core.note('reused direct records', index, len(direct))
            else:
                direct = direct_records(ctx, Js)
        else:
            direct = direct_records(ctx, Js)
        for a, b in zip(opened, direct):
            a.update({k: b[k] for k in ('tan', 'log', 'cartier', 'projective')})
        results.append((ctx, opened))
        core.put(f'ordinary64_r20_env{index}.json', {'complete': True, 'contraction_degree': ctx['r'], 'records': [{**record, 'raw': rr.flat_field(record['raw']), 'open_tan': rr.flat_field(record['open_tan']), 'P': rr.flat_field(record['P'])} for record in opened]})
        del ctx['EE']
        gc.collect()
    ctx0, rows0 = results[0]
    ctx1, rows1 = results[1]
    assert len(rows0) == len(rows1) == 40
    lookup = {tuple(record['J']): record for record in rows1}
    Tq = np.asarray(core.source('T317.json'), dtype=np.int64)
    records = []
    for r0 in rows0:
        r1 = lookup[tuple(r0['J'])]
        P0 = normalize(np.asarray(r0['projective'], dtype=np.int64))
        P1 = normalize(np.asarray(r1['projective'], dtype=np.int64))
        assert [[a, -b % core.q] for a, b in P1] == P0
        for open_record in (r0, r1):
            open_tan = np.asarray(open_record['tan'], dtype=np.int64)
            open_car = np.asarray(open_record['cartier'], dtype=np.int64)
            assert np.array_equal(open_tan[:, 0] @ Tq % core.q, open_car[:, 0]), ('real Cartier', open_record['J'])
            assert np.array_equal(-open_tan[:, 1] @ Tq % core.q, open_car[:, 1]), ('semilinear Cartier', open_record['J'])
        tan = (np.asarray(r0['tan']) + np.asarray(r1['tan'])) % core.q
        log = (np.asarray(r0['log']) + np.asarray(r1['log'])) % core.q
        car = (np.asarray(r0['cartier']) + np.asarray(r1['cartier'])) % core.q
        assert not tan[:, 1].any() and not log[:, 1].any() and not car[:, 1].any()
        expected = [x + y for x, y in zip(r0['open_tan'], r1['open_tan'])]
        assert all(x == ctx0['K'](int(y)) for x, y in zip(expected, tan[:, 0]))
        assert np.array_equal(tan[:, 0] @ Tq % core.q, car[:, 0])
        import scale79
        pivot = next(i for i, x in enumerate(P0) if any(x))
        rho0, predicted0 = scale79.chart(core.source('j0.json'), {tuple(map(tuple, P0)): j0}, pivot)
        rho1, predicted1 = scale79.chart(core.source('j0.json'), {tuple(map(tuple, P1)): j1}, pivot)
        geo = np.stack(predicted0, axis=2)[0] + np.stack(predicted1, axis=2)[0]
        assert np.array_equal(geo % core.q, tan)
        records.append(dict(J=r0['J'], P=P0, conjugateP=P1, tan=tan.tolist(), log=log[:, 0].tolist(), cartier=car[:, 0].tolist(), geometry_scale_pass=True, cartier_pass=True))
        core.put('stage_O64_progress.json', {'stage': 'ordinary_O64', 'complete': False, 'records': len(records)})
        core.note('O64 verified', len(records))
    assert len(records) == 40
    v = np.sum(np.asarray([r['log'] for r in records], dtype=np.int64), axis=0) % core.q
    core.put('O64_certificate.json', {'D': D, 'closed_points': 40, 'complete': True, 'cartier_all': True, 'scale_all': True, 'records': records, 'v': v.tolist()})
    core.put('stage_O64.json', {'stage': 'ordinary_O64', 'complete': True, 'closed_points': 40})
    core.note('PASS O64', v[:8].tolist())


if __name__ == '__main__':
    try:
        run()
    except Exception as exc:
        core.put('failure_O64.json', {'stage': 'ordinary_O64', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
