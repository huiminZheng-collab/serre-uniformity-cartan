from hashlib import sha256

import core as m
from core import load, source, put, note, mat, q, g, c


KERNEL = [[2, 2, -3], [-19, 11, -5]]
CENTERS = ['-4', '-8', '-11', '-16', '-19', '-67', '-163']


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def evaluate():
    fixed = source('fixed_divisors.json')
    traces = [fixed[str(n)]['trace'] for n in (12, 14, 16)]
    assert traces == [-23, -67, -60]
    assert [fixed[str(n)]['fixed_degree'] for n in (12, 14, 16)] == [94, 182, 168]
    assert fixed['16']['cusp_degree'] == 78
    for weights in KERNEL:
        assert sum(a * t for a, t in zip(weights, traces)) == 0

    packets = {}
    for n in (12, 14, 16):
        packet = load(f'f{n}_results.json')
        assert packet['stage'] == f'F{n}_third_kind_and_height'
        if n != 12:
            assert packet['complete'] is True
        packets[n] = packet['results']
        logarithm = source('vF12.json') if n == 12 else load(f'vF{n}.json')
        if n == 12:
            assert logarithm['cartier_verified_on_complete_orbits'] and logarithm['scale_verified']
        else:
            assert logarithm['complete'] is True
        assert len(logarithm[f'vF{n}']) == g
    assert packets[16] and load('vF16.json')['fixed_cusp_degree'] == 78
    assert load('stage_normalize16.json')['cusp_fixed_multiplicity'] == 2

    for b in range(1, c + 1):
        eta16 = load(f'normalized16/cusp{b}.json')['F16']
        assert (c * eta16[0] + 90) % q == 0

    results = {}
    for D in CENTERS:
        nu = [packets[n][D][f'nu_{n}'] for n in (12, 14, 16)]
        heights = [packets[n][D][f'H_{n}'] for n in (12, 14, 16)]
        ell = [(a - b) % q for a, b in zip(nu, heights)]
        for n, value in zip((12, 14, 16), ell):
            assert value == packets[n][D][f'L_{n}']
        quadratic = source('quadratic.json')[D]['Q']
        assert quadratic == packets[12][D]['Q']
        rows = [traces, quadratic, ell]
        matrix = mat(rows)
        determinant = int(matrix.det())
        rank = matrix.rank()
        combinations = []
        saved_qz = source('quadratic.json')[D]['Q_Z']
        for index, weights in enumerate(KERNEL):
            value = sum(a * x for a, x in zip(weights, ell)) % q
            q_value = sum(a * x for a, x in zip(weights, quadratic)) % q
            assert q_value == saved_qz[index]
            assert rank != 3 or value != 0
            combinations.append({'weights': weights, 'nu_Z': sum(a * x for a, x in zip(weights, nu)) % q,
                                 'H_Z': sum(a * x for a, x in zip(weights, heights)) % q,
                                 'Q_Z': q_value, 'L_Z': value})
        results[D] = {'nu': nu, 'H': heights, 'L': ell, 'trace_row': traces,
                      'Q_row': quadratic, 'rank_trace_Q_L': rank,
                      'determinant_mod_317': determinant, 'kernel_combinations': combinations}
        note(D, 'L', ell, 'rank', rank, 'det', determinant)

    complete = all(results[D]['rank_trace_Q_L'] == 3 for D in CENTERS)
    inputs = {}
    for name in ('f12_results.json', 'f14_results.json', 'f16_results.json',
                 'vF14.json', 'vF16.json', 'stage_normalize16.json'):
        inputs[name] = file_hash(m.work / name)
    for name in ('fixed_divisors.json', 'quadratic.json', 'beta.json', 'vF12.json'):
        inputs['closure79/' + name] = file_hash(m.closure / name)
    put('common_results.json', {'stage': 'common_trace_Q_L', 'q': q,
                                'complete': complete, 'kernel': KERNEL,
                                'criterion': 'rank of the three rows (trace, Q, nu-H) is three at each center',
                                'results': results, 'input_sha256': inputs})
    put('stage_common.json', {'stage': 'common_trace_Q_L', 'centers': len(CENTERS),
                              'complete': complete,
                              'seven_centers_first_order_rank3_under_project_inputs': complete})
    assert complete, 'at least one center has rank below three'
    note('PASS common trace/Q/L rank three at all seven centers')


if __name__ == '__main__':
    try:
        evaluate()
    except Exception as exc:
        put('failure_common.json', {'stage': 'common_trace_Q_L', 'complete': False,
                                    'error_type': type(exc).__name__, 'error': str(exc)})
        raise
