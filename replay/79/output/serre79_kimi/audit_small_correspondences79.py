from pathlib import Path
from math import gcd, isqrt
import json
import os

from flint import nmod_mat

if not __debug__:
    raise RuntimeError('enable assertions')

ROOT = Path(__file__).resolve().parent
P = 79
Q = 317
CENTERS = (-4, -8, -11, -16, -19, -67, -163)


def primitive_representations(D, n):
    d = -D
    epsilon = d % 2
    out = []
    for y in range(-2 * n, 2 * n + 1):
        for x in range(-2 * n, 2 * n + 1):
            if gcd(x, y) != 1:
                continue
            if (2 * x + epsilon * y) ** 2 + d * y * y == 4 * n:
                out.append([x, y])
    return out


def legendre79(D):
    value = pow(D % P, (P - 1) // 2, P)
    assert value in (1, P - 1)
    return value


def reduced_forms(d):
    forms = []
    for a in range(1, isqrt(d // 3) + 1):
        for b in range(-a, a + 1):
            if (b * b + d) % (4 * a):
                continue
            c = (b * b + d) // (4 * a)
            if a > c or gcd(gcd(a, b), c) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            assert b * b - 4 * a * c == -d
            forms.append([a, b, c])
    return forms


def fixed_support(n):
    grouped = {}
    for t in range(isqrt(4 * n) + 1):
        for f in range(1, isqrt(4 * n - t * t) + 1):
            numerator = 4 * n - t * t
            if numerator % (f * f):
                continue
            D = -numerator // (f * f)
            if numerator % (f * f) or D % 4 not in (0, 1):
                continue
            x = (t - ((-D) % 2) * f) // 2
            if 2 * x + ((-D) % 2) * f != t or gcd(x, f) != 1:
                continue
            if t and legendre79(D) == 1:
                continue
            chi = legendre79(D)
            if t:
                internal, external = 2, 0
            else:
                internal = 1 if chi == P - 1 or D in CENTERS else 0
                external = 40 if chi == P - 1 or D in CENTERS else 39
            divisor = 2 if D == -4 else 3 if D == -3 else 1
            class_number = len(reduced_forms(-D))
            for kind, degree in (('Y', internal), ('O', external)):
                if degree:
                    key = kind + str(D)
                    grouped[key] = grouped.get(key, 0) + class_number * (degree // divisor)
    cusp = 39 * (1 if n == 4 else 2 if n == 16 else 0)
    return {'terms': grouped, 'noncuspidal_degree': sum(grouped.values()), 'cusp_degree': cusp}


def main():
    loops = {}
    for n in (2, 4):
        loops[str(n)] = {}
        for D in CENTERS:
            representations = primitive_representations(D, n)
            loops[str(n)][str(D)] = {'primitive_representations': representations,
                                      'loop_free': not representations}
    assert [D for D in CENTERS if loops['2'][str(D)]['loop_free']] == [-11, -16, -19, -67, -163]
    assert [D for D in CENTERS if loops['4'][str(D)]['loop_free']] == [-4, -8, -11, -19, -67, -163]
    supports = {str(n): fixed_support(n) for n in (2, 4, 16)}
    assert supports['2'] == {'terms': {'O-8': 40, 'Y-8': 1, 'Y-4': 1},
                             'noncuspidal_degree': 42, 'cusp_degree': 0}
    assert supports['4'] == {'terms': {'O-16': 40, 'Y-16': 1},
                             'noncuspidal_degree': 41, 'cusp_degree': 39}
    assert supports['16'] == {'terms': {'O-64': 80, 'Y-64': 2, 'Y-55': 8},
                              'noncuspidal_degree': 90, 'cusp_degree': 78}
    closure = ROOT / 'closure79'
    T2 = nmod_mat(json.loads((closure / 'T2.json').read_bytes()), Q)
    operators = {2: T2, 4: T2 * T2 - 3 * T2 ** 0,
                 16: T2 ** 4 - 7 * T2 * T2 + 6 * T2 ** 0}
    traces = {n: sum(int(operators[n][i, i]) for i in range(228)) % Q for n in operators}
    assert traces == {2: -18 % Q, 4: -34 % Q, 16: -60 % Q}
    cyclic_degrees = {2: 3, 4: 6, 16: 24}
    for n in (2, 4, 16):
        fixed_degree = supports[str(n)]['noncuspidal_degree'] + supports[str(n)]['cusp_degree']
        trace_integer = {2: -18, 4: -34, 16: -60}[n]
        assert fixed_degree == 2 * cyclic_degrees[n] - 2 * trace_integer
    out = ROOT / 'small_correspondences79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps({'complete': True, 'loops': loops, 'supports': supports,
                               'traces_mod_317': traces,
                               'scope': 'Primitive-norm and fixed-degree arithmetic using the localized CM centers and independently replayed outer certificates for D=-8,-16; the small-norm marked specialization criterion remains a project input.',
                               'trace_zero_known_centers': ['Y-8', 'Y-16'],
                               'trace_zero_replayed_outer_counts': {'O-8': 40, 'O-16': 40}},
                              separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS independent C2/C4 loops, fixed supports and degree identities', flush=True)


if __name__ == '__main__':
    main()
