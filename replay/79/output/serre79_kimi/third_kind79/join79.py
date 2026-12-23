import core as m
from core import work, note, source, load, put, lin, dot, rows, pick, left, solve, kernel, mat, vec, po, q, p, g, h, c, C, mdeg

N_EVAL = 32
TRACE12 = -23
DEGREE12 = 24
FIXED_DEGREE12 = 94
TERMS = {2: [(2, 1)], 12: [(12, 1), (3, -1)], 14: [(14, 1)], 16: [(16, 1), (4, -1)]}


def trace_series(source_at, b, n, length):
    out = [0] * length
    for m0, sign in TERMS[n]:
        for a in range(1, m0 + 1):
            if m0 % a:
                continue
            e = m0 // a
            j = min(b * a * pow(e, -1, p) % p, (-b * a * pow(e, -1, p)) % p)
            src = source_at(j)
            for i in range(length):
                if i % a == 0:
                    k = e * i // a
                    assert k < len(src)
                    out[i] = (out[i] + sign * a * src[k]) % q
    return out


def validate_regular_trace(F, b):
    T2, T3, T7 = mat(source('T2.json')), mat(source('T3.json')), mat(source('T7.json'))
    I = T2 ** 0
    operators = {2: T2, 12: (T2 * T2 - 3 * I) * T3, 14: T2 * T7, 16: T2 ** 4 - 7 * T2 * T2 + 6 * I}
    for column in (0, g - 1):
        regular = [int(C[i, column]) for i in range(h)]
        def regular_at(j):
            source_form = lin(regular, m.cusp(j, 16 * (N_EVAL - 1) + 1))
            src = list(map(int, source_form.coeffs()))
            return src + [0] * (16 * (N_EVAL - 1) + 1 - len(src))
        for n, operator in operators.items():
            expected_regular = mat([[int(operator[j, column])] for j in range(g)])
            expected = vec(C * expected_regular)
            got = trace_series(regular_at, b, n, N_EVAL)
            want = lin(expected, F).truncate(N_EVAL)
            assert got == list(map(int, want.coeffs())) + [0] * (N_EVAL - want.length()), (b, column, n)


def load_jets():
    jets = {}
    for b in range(1, c + 1):
        record = load(f'normalized/cusp{b}.json')
        assert record['cartier_checked_rows'] == 6
        jets[b] = record['jets']
    return jets


def f12_at_cusp(jets, b, length):
    remainder = jets[b]['remainder']
    y8 = jets[b]['center-8']
    transported8 = trace_series(lambda j: jets[j]['center-8'], b, 2, length)
    transported11 = trace_series(lambda j: jets[j]['center-11'], b, 2, length)
    out = [(remainder[i] + 2 * (transported8[i] - y8[i]) + 2 * transported11[i]) % q for i in range(length)]
    assert (c * out[0] + FIXED_DEGREE12) % q == 0
    return out


def prepare(jets):
    forms, products, f12 = {}, {}, {}
    qrows = []
    for b in range(1, c + 1):
        F = m.cusp(b, N_EVAL)
        Q = [F[i].mul_low(F[j], N_EVAL) for i, j in m.P]
        forms[b], products[b] = F, Q
        qrows.extend(rows(Q, N_EVAL).tolist())
        checked = f12_at_cusp(jets, b, 3 * q + 1)
        for i in range(1, 4):
            assert checked[i] == checked[i * q], (b, i)
        f12[b] = checked[:N_EVAL]
    Q0 = mat(qrows)
    Qleft = left(Q0)
    assert Q0.rank() == len(m.P)
    assert c * N_EVAL > 2 * mdeg + FIXED_DEGREE12 + 2 * DEGREE12
    note('2M cusp rank', Q0.rank(), 'rows', Q0.nrows())
    return forms, products, Q0, Qleft, f12


def center_log(D):
    D0 = int(D)
    if D0 in (-4, -11, -16, -67):
        record = source(f'logs/{D0}_{source("tangents.json")[D]["j"]}.json')
    else:
        record = source(f'ss{-D0}.json')
    assert len(record['log']) == g
    return record['log']


def formal_f12():
    record = source('vF12.json')
    assert record['cartier_verified_on_complete_orbits'] and record['scale_verified']
    cert = source('closed48_certificate.json')
    residual = source('fixed_residual_logs.json')['12_minus_O-48']
    rebuilt = [(a + b) % q for a, b in zip(residual, (x[0] for x in cert['v']))]
    assert rebuilt == record['vF12'] and all(x[1] == 0 for x in cert['v'])
    return record['vF12']


def evaluate():
    m.setup(cubic=False, verify_base=False)
    jets = load_jets()
    for b in (1, 2, 39):
        validate_regular_trace(m.cusp(b, N_EVAL), b)
    note('regular trace matrices verified at cusps 1,2,39')
    forms, products, Q0, Qleft, f12 = prepare(jets)
    put('f12_jets.json', {'stage': 'normalized_F12', 'terms': N_EVAL, 'cusps': c, 'cartier_rows_per_cusp': 3, 'residue_degree': FIXED_DEGREE12, 'definition': 'remainder + 2*(C2(eta_-8)-eta_-8) + 2*C2(eta_-11)', 'jets': f12})
    beta = mat(source('beta.json'))
    T2, T3, T7, Tq = (mat(source(name)) for name in ('T2.json', 'T3.json', 'T7.json', 'T317.json'))
    I = T2 ** 0
    operators = [(T2 * T2 - 3 * I) * T3, T2 * T7, T2 ** 4 - 7 * T2 * T2 + 6 * I]
    scales = {str(row[0]): row[3] for row in source('scales.json')}
    vfixed = formal_f12()
    results, certificates = {}, {}
    image_jets, z_jets = {}, {}
    for D, tangent in source('tangents.json').items():
        geometric_pivot = 0 if tangent['point'][0] else 1
        y = [v * pow(tangent['point'][geometric_pivot], -1, q) % q for v in tangent['point']]
        assert y[geometric_pivot] == 1
        y2 = [y[i] * y[j] % q for i, j in m.P]
        tangent_row = mat([tangent['tangent']])
        regular_tangent = vec(mat([y]) * C)
        pivot = next(i for i, value in enumerate(regular_tangent) if value)
        rho = tangent['tangent'][pivot] * pow(p * regular_tangent[pivot], -1, q) % q
        assert rho and scales[D] == [rho, 0]
        assert [p * rho * v % q for v in regular_tangent] == tangent['tangent']
        matrix_rows = []
        center_images, center_z = {}, {}
        for b in range(1, c + 1):
            image = trace_series(lambda j: jets[j]['center' + D], b, 12, N_EVAL)
            z = [(f12[b][i] - 2 * image[i]) % q for i in range(N_EVAL)]
            assert (c * z[0] - 2 * TRACE12) % q == 0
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
        denominator = vec(w)
        numerator = vec(numerator_matrix * w)
        assert dot(denominator, y) == 1
        value = rho * dot(numerator, y2) % q
        R = tangent_row * beta * (I - Tq).inv().transpose()
        v = mat([center_log(D)])
        centers = [int((-2 * R * op.transpose() * v.transpose())[0, 0]) for op in operators]
        fixed_height = int((R * mat([vfixed]).transpose())[0, 0])
        height = (centers[0] + fixed_height) % q
        obstruction = (value - height) % q
        for saved in source('center_terms.json')[D]['kernels']:
            expected = sum(a * x for a, x in zip(saved['kernel'], centers)) % q
            assert expected == saved['center_term']
        certificates[D] = {'lambda_coeff': denominator, 'num': numerator, 'kernel_dimension': K.ncols(), 'value': value, 'rho': rho}
        results[D] = {'nu_12': value, 'center_height_12': centers[0], 'fixed_height_12': fixed_height, 'H_12': height, 'L_12': obstruction, 'center_heights': centers, 'Q': source('quadratic.json')[D]['Q'], 'nu_Z': None, 'H_Z': None, 'L_Z': None}
        note(D, 'nu12', value, 'H12', height, 'L12', obstruction, 'kernel', K.ncols())
        put(f'f12_certificate_{-int(D)}.json', certificates[D])
        put('stage_join_progress.json', {'stage': 'F12_minus_2C12_evaluation', 'last_center': int(D), 'complete': False})
    assert len(results) == 7
    put('c12_z12_jets.json', {'stage': 'normalized_C12_images_and_Z12', 'terms': N_EVAL, 'cusps': c, 'definition': 'Z12 = eta_F12 - 2*C12(eta_y)', 'C12_images': image_jets, 'Z12': z_jets})
    put('f12_certificates.json', certificates)
    put('f12_results.json', {'stage': 'F12_third_kind_and_height', 'q': q, 'p': p, 'trace_12': TRACE12, 'fixed_degree_12': FIXED_DEGREE12, 'results': results, 'scope': 'F12 and C12 complete; common-kernel nu_Z and L_Z require F14 and F16', 'kernel_nu_Z_complete': False, 'kernel_L_Z_complete': False})
    missing = {
        'stage': 'remaining_common_kernel_inputs',
        'complete': False,
        'F12_complete': True,
        'missing_for_nu_Z': ['normalized third-kind differential eta_F14', 'normalized third-kind differential eta_F16', 'C14 and C16 images at the seven centers'],
        'missing_for_L_Z': ['formal logarithm vector vF14', 'formal logarithm vector vF16'],
        'missing_support_geometry': {
            'F14': ['O-56', 'Y-55', 'Y-52', 'Y-40', 'Y-31', 'Y-20'],
            'F16': ['O-64', 'Y-55']
        },
        'F16_required_cusp_residue': '2C, total degree 78 over the 39 cusps; it must remain in both residue interpolation and height contraction',
        'kernel_formulas': [[2, 2, -3], [-19, 11, -5]],
        'F12_values_not_substitutes_for_common_kernel_values': True
    }
    put('remaining_failures.json', missing)
    put('stage_join.json', {'stage': 'F12_third_kind', 'centers': 7, 'complete': True, 'common_Z_complete': False, 'reason': 'F14/F16 differential and logarithm inputs are absent'})
    note('PASS F12 and C12 at seven centers; common-kernel Z remains incomplete')


if __name__ == '__main__':
    try:
        evaluate()
    except Exception as exc:
        put('failure_join.json', {'stage': 'F12_join', 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
        raise
