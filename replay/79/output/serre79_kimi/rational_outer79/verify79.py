import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import nmod_mat

if not __debug__:
    raise RuntimeError('assertions must remain enabled')

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
Q = 317
G = 228


def read(path):
    return json.loads(Path(path).read_bytes())


def main():
    selected = read(ROOT / 'alternate79/results.json')
    assert [selected['candidates'][str(n)]['trace'] for n in (2, 3, 7)] == [-18, -24, -32]
    T = np.asarray(read(ROOT / 'closure79/T317.json'), dtype=np.int64)
    for D, prefix in [(-8, 'supersingular'), (-12, 'supersingular'), (-3, 'supersingular'),
                      (-28, 'ordinary'), (-7, 'ordinary')]:
        data = read(HERE / f'{prefix}_{D}.json')
        assert data['terms'] == 318 and data['all_geometry_scales'] and data['all_cartier']
        assert np.asarray(data['weight_functionals']).shape == (3, 318)
        assert len(data['marked_points']) == data['marked_count']
        for record in data['marked_points']:
            assert record['geometry_scale_pass'] and record['cartier_pass']
            tan = np.asarray(record['tan'] if prefix == 'supersingular' else record['closed_tan'], dtype=np.int64)
            car = np.asarray(record['cartier'], dtype=np.int64)
            assert tan.shape[0] == G and car.shape[0] == G
            if prefix == 'ordinary':
                assert np.array_equal(tan @ T % Q, car), (D, record['J'])
        for orbit in data['frobenius_orbits']:
            assert len(orbit['log']) == G
            assert orbit['construction'] in ('r', 'r+sigma(r)')
    fixed = read(HERE / 'fixed_divisors.json')
    assert fixed['total_fixed_degree'] == 178
    for n in (2, 3, 7):
        divisor = fixed['divisors'][str(n)]
        assert divisor['cusp_degree'] == 0
        total = np.zeros(G, dtype=np.int64)
        for component in divisor['components']:
            coefficient = Fraction(component['coefficient'])
            scale = coefficient.numerator * pow(coefficient.denominator, -1, Q) % Q
            total += scale * np.asarray(component['log'], dtype=np.int64)
        assert np.array_equal(total % Q, np.asarray(divisor['log']))
    third = read(HERE / 'third_kind_inputs.json')
    assert third['complete'] and third['cusp_contribution'] == 0
    for center in ('-16', '-67', '-163'):
        row = third['centers'][center]
        assert row['operator_rank_with_identity_317'] == 4
        for kernel in row['trace_free_kernel_basis']:
            assert sum(a * selected['candidates'][str(n)]['trace'] for a, n in zip(kernel, (2, 3, 7))) == 0
    status = read(HERE / 'status.json')
    assert status['complete'] and status['centers_supported'] == [-16, -67, -163]
    print('PASS rational_outer79 delivered JSON, Cartier rows, fixed degrees, and center kernels', flush=True)


if __name__ == '__main__':
    main()
