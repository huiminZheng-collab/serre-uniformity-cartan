from pathlib import Path
import json
import os

if not __debug__:
    raise RuntimeError('enable assertions')

ROOT = Path(__file__).resolve().parent
WORK = ROOT / 'third_kind79'
Q = 317
CENTERS = ('-4', '-8', '-11', '-16', '-19', '-67', '-163')
KERNEL = ((2, 2, -3), (-19, 11, -5))


def get(path):
    return json.loads(path.read_bytes())


def det3(rows):
    a, b, c = rows[0]
    d, e, f = rows[1]
    g, h, i = rows[2]
    return (a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)) % Q


def main():
    common = get(WORK / 'common_results.json')
    assert common['complete'] and common['criterion'].startswith('rank of the three rows')
    packets = {n: get(WORK / f'f{n}_results.json')['results'] for n in (12, 14, 16)}
    quadratic = get(ROOT / 'closure79' / 'quadratic.json')
    output = {}
    for D in CENTERS:
        nu = [packets[n][D][f'nu_{n}'] for n in (12, 14, 16)]
        height = [packets[n][D][f'H_{n}'] for n in (12, 14, 16)]
        ell = [(x - y) % Q for x, y in zip(nu, height)]
        trace = [-23, -67, -60]
        quad = quadratic[D]['Q']
        determinant = det3([trace, quad, ell])
        assert determinant and determinant == common['results'][D]['determinant_mod_317']
        values = []
        for weights in KERNEL:
            assert sum(a * t for a, t in zip(weights, trace)) == 0
            value = sum(a * x for a, x in zip(weights, ell)) % Q
            assert value
            values.append(value)
        output[D] = {'determinant': determinant, 'L_Z': values}
    path = ROOT / 'common79_main_replay.json'
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps({'complete': True, 'results': output}, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, path)
    print('PASS independent seven determinant and trace-kernel replay', flush=True)


if __name__ == '__main__':
    main()
