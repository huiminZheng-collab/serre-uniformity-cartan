from pathlib import Path
from itertools import combinations
from math import gcd
import json
import os

from flint import nmod_mat

if not __debug__:
    raise RuntimeError('enable assertions')

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
Q = 317


def get(path):
    return json.loads(path.read_bytes())


def save(name, obj):
    path = HERE / name
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(obj, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, path)


def main():
    data = get(HERE / 'results.json')
    candidates = {int(n): value for n, value in data['candidates'].items()}
    beta_data = get(ROOT / 'closure79' / 'beta.json')
    beta = nmod_mat(beta_data['beta'] if isinstance(beta_data, dict) else beta_data, Q)
    T7 = nmod_mat(get(ROOT / 'closure79' / 'T7.json'), Q).transpose()
    tangents = get(ROOT / 'closure79' / 'tangents.json')
    qvalues = {}
    moments = {}
    for D, packet in tangents.items():
        e = nmod_mat([packet['tangent']], Q)
        w = e * beta
        row = []
        for i in range(228):
            row.append(int((w * e.transpose())[0, 0]))
            w = w * T7
        moments[D] = row
        qvalues[D] = {}
        for n, value in candidates.items():
            polynomial = value['operator_polynomial_317']
            qvalues[D][n] = sum(a * b for a, b in zip(polynomial, row)) % Q
        expected = get(ROOT / 'closure79' / 'quadratic.json')[D]['Q']
        assert [qvalues[D][n] for n in (12, 14, 16)] == expected
        print('Hecke moments', D, flush=True)

    by_center = {}
    for D, degrees in data['loop_free_by_center'].items():
        pairs = []
        for a, b in combinations(sorted(map(int, degrees)), 2):
            ta, tb = candidates[a]['trace'], candidates[b]['trace']
            divisor = gcd(abs(ta), abs(tb))
            weights = (-tb // divisor, ta // divisor)
            assert weights[0] * ta + weights[1] * tb == 0
            qz = (weights[0] * qvalues[D][a] + weights[1] * qvalues[D][b]) % Q
            if qz:
                continue
            pairs.append({'n': [a, b], 'traces': [ta, tb], 'kernel': weights,
                          'Q_Z': qz, 'fixed_degree_sum': candidates[a]['fixed_degree'] + candidates[b]['fixed_degree'],
                          'cusp_degree_sum': candidates[a]['cusp_degree'] + candidates[b]['cusp_degree']})
        pairs.sort(key=lambda row: (row['fixed_degree_sum'], row['n']))
        by_center[D] = pairs
        print('zero-Q pairs', D, len(pairs), pairs[:3], flush=True)
    common = []
    for pair in by_center['-4']:
        key = tuple(pair['n'])
        if all(any(tuple(row['n']) == key for row in by_center[D]) for D in by_center):
            common.append(pair)
    e = nmod_mat([tangents['-4']['tangent']], Q)
    T3 = nmod_mat(get(ROOT / 'closure79' / 'T3.json'), Q)
    T7_direct = nmod_mat(get(ROOT / 'closure79' / 'T7.json'), Q)
    direct7 = int((e * beta * (e * T7_direct).transpose())[0, 0])
    direct21 = int((e * beta * (e * (T3 * T7_direct)).transpose())[0, 0])
    assert direct7 == qvalues['-4'][7] and direct21 == qvalues['-4'][21]
    assert (61 * direct7 - 32 * direct21) % Q == 0
    save('pair_zero_results.json', {'complete': True, 'range': [2, 60], 'projection_prime': Q,
                                    'criterion': 'Primitive trace-free pair with Q_Z=0; a subsequent nonzero L_Z would suffice.',
                                    'pairs_by_center': by_center, 'common_pairs': common,
                                    'direct_minus4_check': {'Q7': direct7, 'Q21': direct21,
                                                            'combination': [61, -32], 'Q_Z': 0},
                                    'scope': 'Height/tangent scan only; no fixed-support logarithm or third-kind certificate is implied.'})
    print('PASS pair zero-Q scan', flush=True)


if __name__ == '__main__':
    main()
