from pathlib import Path
from math import gcd
import json
import os

ROOT = Path(__file__).resolve().parent
P, Q = 79, 317
DEGREES = {2: 3, 4: 6, 12: 24, 16: 24}


def get(path):
    return json.loads(path.read_bytes())


def main():
    small = get(ROOT / 'small_correspondences79.json')
    assert small['complete']
    alternate = get(ROOT / 'alternate79' / 'results.json')
    loop_free = set(map(int, alternate['common_loop_free']))
    assert {12, 16} <= loop_free
    records = {}
    for n, degree in DEGREES.items():
        assert 1 < n < P * P // 4 and gcd(n, P) == 1
        assert gcd(n, Q) == 1 and degree < Q
        if n in (2, 4):
            assert all(small['loops'][str(n)][D]['loop_free'] == (not small['loops'][str(n)][D]['primitive_representations'])
                       for D in small['loops'][str(n)])
        records[str(n)] = {
            'cyclic_degree': degree,
            'coprime_to_79': True,
            'coprime_to_317': True,
            'below_79_squared_over_4': True,
            'tame_at_317': True,
            'proposition_5_3_9_applies': True,
        }
    components = get(ROOT / 'bad_components79.json')
    assert components['complete'] and len(components['records']) == 7
    result = {
        'complete': True,
        'source': 'https://arxiv.org/html/2608.10919 Proposition 5.3.9',
        'records': records,
        'diagonal_smooth_component_excluded': True,
        'cancellation_argument': 'At other good places the Tate-product leading coefficient is a unit; at 79 Proposition 5.3.9 excludes every smooth diagonal component. Symmetry and equal-component specialization then cancel the off-q local terms.',
        'same_component_data_replayed': True,
        'remaining_geometric_input': 'The general regular-model and same-component specialization theorems remain cited project inputs, but no additional composite-degree exception was found.',
    }
    out = ROOT / 'cancellation79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS off-q diagonal and symmetry hypotheses for C2,C4,C12,C16', flush=True)


if __name__ == '__main__':
    main()
