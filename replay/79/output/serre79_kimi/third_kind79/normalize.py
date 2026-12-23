import core as m
from core import work, note, source, load, put, lin, rows, pick, piv, mat, q, p, g, h, c, C, A

CARTIER_ORDER = 6
N_CUSP = CARTIER_ORDER * q + 1


def names(raw):
    expected = ['remainder'] + ['center' + D for D in source('tangents.json')]
    assert set(raw) == set(expected)
    return expected


def raw_expansions(raw, labels):
    for b in range(1, c + 1):
        path = work / 'rawjets' / f'cusp{b}.json'
        if path.exists():
            continue
        F = m.cusp(b, N_CUSP)
        assert [int(f[0]) for f in F] == A[b - 1]
        Q = [F[i].mul_low(F[j], N_CUSP) for i, j in m.P]
        jets = {}
        difference = [[] for _ in range(CARTIER_ORDER)]
        for name in labels:
            item = raw[name]
            den = lin(item['s'], F)
            assert den[0]
            eta = lin(item['u'], Q).mul_low(den.inverse_series_trunc(N_CUSP), N_CUSP)
            assert eta.mul_low(lin(item['t'], F), N_CUSP) == lin(item['v'], Q)
            assert (int(eta[0]) * c + item['degree']) % q == 0
            coefficients = list(map(int, eta.coeffs()))
            jets[name] = coefficients + [0] * (N_CUSP - len(coefficients))
            for i in range(1, CARTIER_ORDER + 1):
                difference[i - 1].append((int(eta[i * q]) - int(eta[i])) % q)
        low = [[int(f[i]) for f in F] for i in range(1, CARTIER_ORDER + 1)]
        high = [[int(f[i * q]) for f in F] for i in range(1, CARTIER_ORDER + 1)]
        put(f'rawjets/cusp{b}.json', {'cusp': b, 'terms': N_CUSP, 'names': labels, 'jets': jets, 'difference': difference, 'low': low, 'high': high})
        put('stage_normalize_progress.json', {'stage': 'raw_cusp_expansions', 'last_cusp': b, 'complete': False})
        note('raw jets', b)


def solve_correction(raw, labels):
    low, high, difference = [], [], []
    for b in range(1, c + 1):
        record = load(f'rawjets/cusp{b}.json')
        assert record['names'] == labels and record['terms'] == N_CUSP
        low.extend(record['low'])
        high.extend(record['high'])
        difference.extend(record['difference'])
    Tq = mat(source('T317.json'))
    X, Y = mat(low) * C, mat(high) * C
    assert Y == X * Tq
    Z = X - Y
    R = mat(difference)
    assert Z.rank() == g
    indices = piv(Z.transpose())
    assert len(indices) == g
    square = pick(Z.tolist(), indices)
    correction = square.solve(pick(R.tolist(), indices))
    assert Z * correction == R
    assert (C * correction).nrows() == h
    adjusted = (C * correction).transpose()
    out = {name: list(map(int, row)) for name, row in zip(labels, adjusted.tolist())}
    put('cartier_correction.json', out)
    put('stage_cartier_solve.json', {'stage': 'cartier_correction', 'rows': Z.nrows(), 'rank': Z.rank(), 'differentials': len(labels), 'complete': True})
    note('Cartier rank', Z.rank(), 'rows', Z.nrows())
    return out


def normalized_expansions(raw, labels, corrections):
    for b in range(1, c + 1):
        path = work / 'normalized' / f'cusp{b}.json'
        if path.exists():
            continue
        record = load(f'rawjets/cusp{b}.json')
        F = m.cusp(b, N_CUSP)
        jets = {}
        for name in labels:
            raw_eta = m.po(record['jets'][name])
            eta = raw_eta + lin(corrections[name], F)
            assert eta - raw_eta == lin(corrections[name], F)
            assert (int(eta[0]) * c + raw[name]['degree']) % q == 0
            for i in range(1, CARTIER_ORDER + 1):
                assert int(eta[i]) == int(eta[i * q]), (b, name, i)
            coefficients = list(map(int, eta.coeffs()))
            jets[name] = coefficients + [0] * (N_CUSP - len(coefficients))
        put(f'normalized/cusp{b}.json', {'cusp': b, 'terms': N_CUSP, 'names': labels, 'jets': jets, 'cartier_checked_rows': CARTIER_ORDER})
        put('stage_normalized_progress.json', {'stage': 'normalized_cusp_expansions', 'last_cusp': b, 'complete': False})
        note('normalized', b)
    put('stage_normalize.json', {'stage': 'cartier_normalized_third_kind', 'cusps': c, 'rows_per_cusp': CARTIER_ORDER, 'differentials': labels, 'complete': True})


def main():
    m.setup(cubic=False, verify_base=False)
    raw = load('raw.json')
    labels = names(raw)
    raw_expansions(raw, labels)
    corrections = solve_correction(raw, labels)
    normalized_expansions(raw, labels, corrections)
    note('PASS Cartier normalization')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        put('failure_normalize.json', {'stage': 'cartier_normalization', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
