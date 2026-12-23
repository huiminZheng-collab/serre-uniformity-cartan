import core as m
from core import work, note, source, load, put, lin, mat, pick, piv, q, c, C
from fixed import Point, closed_row, key, bar
from fixed_common import solve_support
from join79 import trace_series

CARTIER_ORDER = 6
N_CUSP = CARTIER_ORDER * q + 1


def support_points():
    points = []
    seen = set()
    for name, filename, expected in (('O-64', 'O64_certificate.json', 40), ('Y-55', 'Y55_certificate.json', 2)):
        cert = load(filename)
        assert cert['complete'] and cert['cartier_all'] and cert['scale_all']
        assert cert['closed_points'] == len(cert['records']) == expected
        for record in cert['records']:
            r = closed_row(record['P'])
            rc = closed_row(record['conjugateP'])
            assert bar(r) == rc and r != rc
            k, conjugate = key(r), key(bar(r))
            assert k not in seen and conjugate not in seen
            points.append(Point(r, name))
            seen.update([k, conjugate])
    assert len(points) == 42 and len(seen) == 84
    note('F16 support', len(points), 'representatives', len(seen), 'geometric points')
    return points


def raw_remainder():
    path = work / 'raw16.json'
    if path.exists():
        return load('raw16.json')
    points = support_points()
    raw = solve_support(points, {'O-64': 1, 'Y-55': 2}, 79165564)
    assert raw['degree'] == 88 and raw['support_degree'] == 84
    put('raw16.json', raw)
    put('stage_raw16.json', {'stage': 'F16_remainder_interpolation', 'complete': True, 'support_degree': 84, 'residue_degree': 88, 'cusp_fixed_multiplicity': 2, 'cusp_degree': 78, 'fixed_degree_with_cusps': 166, 'cusp_constant_numerator': -88})
    return raw


def raw_expansions(raw):
    for b in range(1, c + 1):
        path = work / 'rawjets16' / f'cusp{b}.json'
        if path.exists():
            continue
        F = m.cusp(b, N_CUSP)
        Q = [F[i].mul_low(F[j], N_CUSP) for i, j in m.P]
        den = lin(raw['s'], F)
        assert den[0]
        eta = lin(raw['u'], Q).mul_low(den.inverse_series_trunc(N_CUSP), N_CUSP)
        assert eta.mul_low(lin(raw['t'], F), N_CUSP) == lin(raw['v'], Q)
        assert (int(eta[0]) * c + 88) % q == 0
        coefficients = list(map(int, eta.coeffs()))
        coefficients += [0] * (N_CUSP - len(coefficients))
        difference = [(int(eta[i * q]) - int(eta[i])) % q for i in range(1, 7)]
        put(f'rawjets16/cusp{b}.json', {'cusp': b, 'terms': N_CUSP, 'eta': coefficients, 'difference': difference})
        note('F16 raw jets', b)


def correction():
    low, high, rhs = [], [], []
    for b in range(1, c + 1):
        previous = load(f'rawjets/cusp{b}.json')
        current = load(f'rawjets16/cusp{b}.json')
        low.extend(previous['low'])
        high.extend(previous['high'])
        rhs.extend(current['difference'])
    Tq = mat(source('T317.json'))
    X, Y = mat(low) * C, mat(high) * C
    assert Y == X * Tq
    Z = X - Y
    assert Z.rank() == 228
    indices = piv(Z.transpose())
    square = pick(Z.tolist(), indices)
    target = pick(rhs, indices)
    x = square.solve(target)
    assert Z * x == mat(rhs)
    result = list(map(int, (C * x).entries()))
    put('cartier_correction16.json', result)
    put('stage_cartier16.json', {'stage': 'F16_cartier_correction', 'rows': Z.nrows(), 'rank': Z.rank(), 'complete': True})
    return result


def normalized(raw, gamma):
    centers = {}
    for b in range(1, c + 1):
        record = load(f'normalized/cusp{b}.json')
        centers[b] = record['jets']
    for b in range(1, c + 1):
        path = work / 'normalized16' / f'cusp{b}.json'
        if path.exists():
            continue
        F = m.cusp(b, N_CUSP)
        raw_eta = m.po(load(f'rawjets16/cusp{b}.json')['eta'])
        remainder = raw_eta + lin(gamma, F)
        for i in range(1, 7):
            assert int(remainder[i]) == int(remainder[i * q])
        transported = trace_series(lambda j: centers[j]['center-16'], b, 2, 3 * q + 1)
        y4 = centers[b]['center-4']
        full = [(int(remainder[i]) + int(transported[i]) - int(y4[i])) % q for i in range(3 * q + 1)]
        assert (c * full[0] + 90) % q == 0
        for i in range(1, 4):
            assert full[i] == full[i * q], (b, i)
        put(f'normalized16/cusp{b}.json', {'cusp': b, 'terms': N_CUSP, 'remainder': list(map(int, remainder.coeffs())), 'F16': full})
        note('F16 normalized', b)
    put('stage_normalize16.json', {'stage': 'F16_normalized_third_kind', 'complete': True, 'cusp_fixed_multiplicity': 2, 'cusp_degree': 78, 'fixed_degree': 168, 'cm_degree': 90, 'cusp_constant_numerator': -90, 'definition': 'O-64 + 2Y-55 + 2C + (C2 eta_-16 - eta_-4)'})


def main():
    m.setup(cubic=True, verify_base=True)
    raw = raw_remainder()
    raw_expansions(raw)
    gamma = correction()
    normalized(raw, gamma)
    note('PASS F16 normalized differential')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        put('failure_F16.json', {'stage': 'F16_third_kind', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
