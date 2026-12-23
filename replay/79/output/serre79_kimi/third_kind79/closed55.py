import numpy as np
import core
import chain_axes
from axis_driver79 import factor_for
from outer_log79 import root_lift
from ordinary64 import weights_at_lift
from closed_log48 import (conj_point, coeff_jets, make_h, bilinear, evaluate,
                          normalize, verify, geometric_scale, ns, N, mul2, invj, basis)
from axis79 import split_torsion


def open_support(env, h, conjugate):
    K, R, j, delta, U, V, ep, info = env
    j0, lift = root_lift(-55, h)
    if conjugate:
        j0 = [j0[0], -j0[1] % core.q]
        lift = [lift[0], -lift[1] % (core.q * core.q)]
    wt = weights_at_lift(lift)
    assert K(j0[0]) + K(3).sqrt() * j0[1] == j
    info = dict(info)
    info['j'] = j0
    info['lift'] = lift
    env = K, R, j, delta, U, V, ep, info
    E, d = coeff_jets(env, N)
    d = mul2(d, invj(0, 1))
    h0 = make_h(j0, d, [(1, 0)])[0]
    wl = make_h(j0, d, wt)
    wc = make_h(j0, d, [(0, 0)] * (core.q - 1) + [(1, 0), (0, 0)])
    logs = bilinear(E, wl)
    cars = bilinear(E, wc)
    verify(env, wt, E, d, logs, cars)
    a, b = E[:, 0, :].T
    ids = np.arange(ns)

    def con(P):
        v, t = E[P, 0, :].T
        T = np.stack(mul2(mul2((a, b), (v, t)), h0), axis=1)
        return np.hstack((T, logs[ids, P], cars[ids, P]))

    rows = []
    B = np.asarray(basis, dtype=np.int64)
    for kind, J, values in evaluate(env, con):
        assert kind == 'Y'
        P = normalize(values[:, :2])
        TR, TI, LR, LI, CR, CI = (values.T @ B) % core.q
        rows.append(dict(J=J, P=P, tan=np.stack((TR, TI), axis=1).tolist(), log=np.stack((LR, LI), axis=1).tolist(), cartier=np.stack((CR, CI), axis=1).tolist()))
    assert len(rows) == 1
    return dict(j=j0, rows=rows)


def run_factor(h, index):
    info = core.load(f'axis_55_{index}.json')
    assert info['class_factor'] == h
    multiple = info['degree'] // 4
    K, R, j, delta, U, V, ep, matrix = chain_axes.initial(-55, h, 0, multiple)
    assert K.degree() == info['degree']
    inner_only = dict(info)
    inner_only['marks'] = {'Y': info['marks']['Y'], 'O': []}
    env0 = (K, R, j, delta, U, V, ep, inner_only)
    env1 = (K, R, j.frobenius(), delta.frobenius(), tuple(x.frobenius() for x in U), tuple(x.frobenius() for x in V), ep, inner_only)
    z0 = open_support(env0, h, False)
    z1 = open_support(env1, h, True)
    r, s = z0['rows'][0], z1['rows'][0]
    assert conj_point(s['P']) == r['P']
    tan = (np.asarray(r['tan']) - np.asarray(conj_point(s['tan']))) % core.q
    log = (np.asarray(r['log']) - np.asarray(conj_point(s['log']))) % core.q
    car = (np.asarray(r['cartier']) - np.asarray(conj_point(s['cartier']))) % core.q
    tan[:, 1] = 0
    log[:, 1] = 0
    car[:, 1] = 0
    Tq = np.asarray(core.source('T317.json'), dtype=np.int64)
    assert np.array_equal(tan[:, 0] @ Tq % core.q, car[:, 0])
    pivot = next(i for i, x in enumerate(r['P']) if any(x))
    rho0, pred0 = geometric_scale.chart(core.source('j0.json'), {tuple(map(tuple, r['P'])): z0['j']}, pivot)
    rho1, pred1 = geometric_scale.chart(core.source('j0.json'), {tuple(map(tuple, s['P'])): z1['j']}, pivot)
    geo = np.stack(pred0, axis=2)[0]
    assert np.array_equal(np.asarray(r['tan']), geo) and np.array_equal(tan[:, 0], 2 * geo[:, 0] % core.q)
    record = dict(J=r['J'], P=r['P'], conjugateP=s['P'], tan=tan.tolist(), log=log[:, 0].tolist(), cartier=car[:, 0].tolist(), geometry_scale_pass=True, cartier_pass=True)
    core.put(f'Y55_factor{index}.json', {'D': -55, 'factor_index': index, 'complete': True, 'record': record, 'v': record['log']})
    return record


def main():
    records = [run_factor(h, index) for index, (h, multiplicity) in enumerate(factor_for(-55))]
    v = np.sum(np.asarray([r['log'] for r in records], dtype=np.int64), axis=0) % core.q
    core.put('Y55_certificate.json', {'D': -55, 'closed_points': 2, 'complete': True, 'cartier_all': True, 'scale_all': True, 'records': records, 'v': v.tolist()})
    core.put('stage_Y55.json', {'stage': 'closed_Y55', 'complete': True, 'closed_points': 2})
    core.note('PASS Y55', v[:8].tolist())


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        core.put('failure_Y55.json', {'stage': 'closed_Y55', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
