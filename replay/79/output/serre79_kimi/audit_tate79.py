from pathlib import Path
from math import gcd
import json
import os

from flint import nmod_mat

if not __debug__:
    raise RuntimeError('enable assertions')

ROOT = Path(__file__).resolve().parent
MAIN = ROOT / 'review1722' / 'main79'
P, Q, C = 79, 317, 39


def get(path):
    return json.loads(path.read_bytes())


def branches(n):
    all_branches, fixed = [], []
    for a in range(1, n + 1):
        if n % a:
            continue
        e = n // a
        for b in range(e):
            if gcd(gcd(a, b), e) != 1:
                continue
            all_branches.append([a, b, e])
            if a == e:
                fixed.append({'a': a, 'b': b, 'e': e,
                              'multiplier_mod_79': [b * pow(a, -1, P) % P]})
    return all_branches, fixed


def main():
    branch_data = {}
    for n, expected in ((2, 0), (4, 1), (12, 0), (16, 2)):
        all_branches, fixed = branches(n)
        assert len(fixed) == expected
        branch_data[str(n)] = {'cyclic_degree': len(all_branches), 'fixed_cusp_branches': fixed}
    assert branch_data['2']['cyclic_degree'] == 3
    assert branch_data['4']['cyclic_degree'] == 6
    assert branch_data['12']['cyclic_degree'] == 24
    assert branch_data['16']['cyclic_degree'] == 24
    i = next(x for x in range(2, Q) if x * x % Q == Q - 1)
    multipliers = {'4': [(-1) % Q], '16': [i, -i % Q]}
    assert multipliers['4'][0] ** P % Q == Q - 1
    assert multipliers['16'][0] ** P % Q == -i % Q
    assert multipliers['16'][1] ** P % Q == i
    assert all(x != 1 for values in multipliers.values() for x in values)

    closure = ROOT / 'closure79'
    Tq = nmod_mat(get(closure / 'T317.json'), Q)
    determinant = int((Tq ** 0 - Tq).det())
    assert determinant == 137
    auxiliary = (ROOT / 'rank79' / 'aux317.out').read_text(encoding='utf-8')
    assert '317 q prime to #J(F_q) True' in auxiliary

    checks = {}
    for n, cm_degree, cartier_order in ((2, 42, 6), (4, 41, 6), (16, 90, 3)):
        values = []
        for b in range(1, C + 1):
            if n == 16:
                series = get(MAIN / 'normalized16' / f'cusp{b}.json')['F16']
            else:
                series = get(MAIN / f'fixed{n}.json')[str(b)]
            assert (C * series[0] + cm_degree) % Q == 0
            assert all(series[k] == series[k * Q] for k in range(1, cartier_order + 1))
            values.append(series[0])
        checks[str(n)] = {'cusps_checked': C, 'cartier_conditions_per_cusp': cartier_order,
                          'constant_numerator': -cm_degree, 'constant_terms': values}
    vf16 = get(MAIN / 'vF16.json')
    assert vf16['complete'] and vf16['fixed_cusp_degree'] == 78 and vf16['fixed_cusp_log'] == 0

    result = {
        'complete': True,
        'branch_data': branch_data,
        'multipliers_mod_317': multipliers,
        'all_fixed_tate_local_multiplicities': 1,
        'cartier_correction_unique': True,
        'det_I_minus_T317': determinant,
        'cusp_log_argument': 'Manin-Drinfeld torsion and 317 not dividing the good-reduction group order',
        'differential_checks': checks,
        'analytic_input_not_reproved_here': 'The project third-kind reduction theorem (Proposition 2.6 and Lemma 2.8), integral Tate-model interpretation, and finite-flat specialization.',
    }
    out = ROOT / 'tate_normalization79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS Tate branches, multipliers and normalized Cartier inputs', flush=True)


if __name__ == '__main__':
    main()
