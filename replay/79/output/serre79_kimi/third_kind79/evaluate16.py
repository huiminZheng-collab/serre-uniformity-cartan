import numpy as np
import core as m
from core import source, load, put, note, mat, vec, dot, rows, solve, kernel, po, q, c, h, g, C
from join79 import (N_EVAL, TERMS, trace_series, validate_regular_trace,
                    prepare, center_log)

TRACE16 = -60
DEGREE16 = 24
CM_DEGREE16 = 90
CUSP_DEGREE16 = 78


def formal_vector():
    aux = (m.closure.parent / 'rank79' / 'aux317.out').read_text(encoding='utf-8')
    assert '317 q prime to #J(F_q) True' in aux
    cusp = [0] * g
    o64 = load('O64_certificate.json')
    y55 = load('Y55_certificate.json')
    assert o64['complete'] and y55['complete']
    y64 = source('transport_verified.json')['Y64']
    total = [(a + 2 * b + c0 + 2 * d) % q for a, b, c0, d in zip(o64['v'], y55['v'], y64, cusp)]
    components = {'O-64': o64['v'], 'Y-55': y55['v'], 'Y-64': y64, '2C': [0] * g, 'C_once': cusp}
    put('vF16.json', {'complete': True, 'components': components, 'vF16': total, 'cusp_log_argument': 'All cusp differences are torsion by Manin-Drinfeld; 317 is prime to #J(F_317), so their mod-317 logarithms vanish. The zero vector is included explicitly in the height contraction.', 'fixed_cusp_degree': CUSP_DEGREE16})
    return total


def evaluate():
    m.setup(cubic=False, verify_base=False)
    for b in (1, 2, 39):
        validate_regular_trace(m.cusp(b, N_EVAL), b)
    centers = {b: load(f'normalized/cusp{b}.json')['jets'] for b in range(1, c + 1)}
    fixed = {b: load(f'normalized16/cusp{b}.json')['F16'] for b in range(1, c + 1)}
    forms, products, Q0, Qleft, unused_f12 = prepare(centers)
    vfixed = formal_vector()
    beta = mat(source('beta.json'))
    Tq = mat(source('T317.json'))
    I = Tq ** 0
    scales = {str(row[0]): row[3] for row in source('scales.json')}
    previous = load('f12_results.json')['results']
    results, certificates = {}, {}
    image_jets, z_jets = {}, {}
    for D, tangent in source('tangents.json').items():
        geometric_pivot = 0 if tangent['point'][0] else 1
        y = [v * pow(tangent['point'][geometric_pivot], -1, q) % q for v in tangent['point']]
        y2 = [y[i] * y[j] % q for i, j in m.P]
        regular_tangent = vec(mat([y]) * C)
        pivot = next(i for i, value in enumerate(regular_tangent) if value)
        rho = tangent['tangent'][pivot] * pow(m.p * regular_tangent[pivot], -1, q) % q
        assert rho and scales[D] == [rho, 0]
        matrix_rows = []
        center_images, center_z = {}, {}
        for b in range(1, c + 1):
            image = trace_series(lambda j: centers[j]['center' + D], b, 16, N_EVAL)
            z = [(fixed[b][i] - 2 * image[i]) % q for i in range(N_EVAL)]
            assert (c * z[0] - (2 * TRACE16 + CUSP_DEGREE16)) % q == 0
            center_images[b], center_z[b] = image, z
            matrix_rows.extend(rows([f.mul_low(po(z), N_EVAL) for f in forms[b]], N_EVAL).tolist())
        image_jets[D], z_jets[D] = center_images, center_z
        M = mat(matrix_rows)
        numerator_matrix = solve(Qleft, M)
        K = kernel(M - Q0 * numerator_matrix)
        assert K.ncols() > 0
        evaluation = vec(mat([y]) * K)
        pivot = next(i for i in range(len(evaluation) - 1, -1, -1) if evaluation[i])
        w = mat([[row[pivot]] for row in K.tolist()]) * pow(evaluation[pivot], -1, q)
        assert M * w == Q0 * (numerator_matrix * w)
        denominator, numerator = vec(w), vec(numerator_matrix * w)
        assert dot(denominator, y) == 1
        value = rho * dot(numerator, y2) % q
        R = mat([tangent['tangent']]) * beta * (I - Tq).inv().transpose()
        center_height = previous[D]['center_heights'][2]
        fixed_height = int((R * mat([vfixed]).transpose())[0, 0])
        height = (center_height + fixed_height) % q
        obstruction = (value - height) % q
        results[D] = {'nu_16': value, 'center_height_16': center_height, 'fixed_height_16': fixed_height, 'H_16': height, 'L_16': obstruction}
        certificates[D] = {'lambda_coeff': denominator, 'num': numerator, 'kernel_dimension': K.ncols(), 'value': value, 'rho': rho}
        note(D, 'nu16', value, 'H16', height, 'L16', obstruction, 'kernel', K.ncols())
        put('stage_evaluate16_progress.json', {'stage': 'F16_C16_evaluation', 'last_center': int(D), 'complete': False})
    assert len(results) == 7
    put('c16_z16_jets.json', {'stage': 'normalized_C16_images_and_Z16', 'terms': N_EVAL, 'cusps': c, 'definition': 'Z16 = eta_F16 - 2*C16(eta_y), including 2C in eta_F16', 'C16_images': image_jets, 'Z16': z_jets})
    put('f16_certificates.json', certificates)
    put('f16_results.json', {'stage': 'F16_third_kind_and_height', 'complete': True, 'results': results, 'fixed_cusp_degree': CUSP_DEGREE16, 'fixed_cusp_log_included': True})
    put('stage_evaluate16.json', {'stage': 'F16_C16_complete', 'centers': 7, 'complete': True, 'common_Z_complete': False, 'reason': 'F14 input remains pending'})
    note('PASS F16 and C16 at seven centers')


if __name__ == '__main__':
    try:
        evaluate()
    except Exception as exc:
        put('failure_evaluate16.json', {'stage': 'F16_C16_evaluation', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
