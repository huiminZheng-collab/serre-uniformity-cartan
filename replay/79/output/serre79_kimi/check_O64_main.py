from hashlib import sha256
from pathlib import Path
import json
import os
import sys

import numpy as np

if not __debug__:
    raise RuntimeError('enable assertions')

ROOT = Path(__file__).resolve().parent
WORK = ROOT / 'third_kind79'
sys.path.insert(0, str(WORK))
sys.path.insert(0, str(ROOT / 'closure79'))
import core
from axis_driver79 import factor_for
from outer_log79 import root_lift
from fixed import closed_row, bar
import scale79


def load(path):
    return json.loads(path.read_bytes())


def save(name, obj):
    path = ROOT / name
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(obj, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, path)


def main():
    cert = load(WORK / 'O64_certificate.json')
    assert cert['complete'] and cert['cartier_all'] and cert['scale_all']
    assert cert['D'] == -64 and cert['closed_points'] == len(cert['records']) == 40
    env = [load(WORK / f'ordinary64_r20_env{i}.json')['records'] for i in range(2)]
    assert len(env[0]) == len(env[1]) == 40
    lookup = [{tuple(r['J']): r for r in rows} for rows in env]
    Tq = np.asarray(core.source('T317.json'), dtype=np.int64)
    h = factor_for(-64)[0][0]
    j0, unused_lift = root_lift(-64, h)
    j1 = [j0[0], -j0[1] % core.q]
    records = []
    seen = set()
    for record in cert['records']:
        J = tuple(record['J'])
        r0, r1 = lookup[0][J], lookup[1][J]
        P0 = np.asarray(record['P'], dtype=np.int64)
        P1 = np.asarray(record['conjugateP'], dtype=np.int64)
        assert P0.shape == P1.shape == (266, 2)
        assert np.array_equal(np.asarray(r0['projective'], dtype=np.int64), P0)
        assert np.array_equal(np.asarray(r1['projective'], dtype=np.int64), P1)
        point = closed_row(record['P'])
        conjugate = closed_row(record['conjugateP'])
        assert point != conjugate and bar(point) == conjugate
        key = tuple(tuple(map(int, x.to_list())) for x in point)
        other = tuple(tuple(map(int, x.to_list())) for x in conjugate)
        assert key not in seen and other not in seen
        seen.update((key, other))

        for environment_record in (r0, r1):
            environment_tan = np.asarray(environment_record['tan'], dtype=np.int64)
            environment_car = np.asarray(environment_record['cartier'], dtype=np.int64)
            assert np.array_equal(environment_tan[:, 0] @ Tq % core.q, environment_car[:, 0])
            assert np.array_equal(-environment_tan[:, 1] @ Tq % core.q, environment_car[:, 1])
        tan = (np.asarray(r0['tan'], dtype=np.int64) + np.asarray(r1['tan'], dtype=np.int64)) % core.q
        log = (np.asarray(r0['log'], dtype=np.int64) + np.asarray(r1['log'], dtype=np.int64)) % core.q
        car = (np.asarray(r0['cartier'], dtype=np.int64) + np.asarray(r1['cartier'], dtype=np.int64)) % core.q
        assert tan.shape == log.shape == car.shape == (core.g, 2)
        assert not tan[:, 1].any() and not log[:, 1].any() and not car[:, 1].any()
        assert np.array_equal(tan, np.asarray(record['tan'], dtype=np.int64))
        assert np.array_equal(log[:, 0], np.asarray(record['log'], dtype=np.int64))
        assert np.array_equal(car[:, 0], np.asarray(record['cartier'], dtype=np.int64))
        assert np.array_equal(tan[:, 0] @ Tq % core.q, car[:, 0])

        pivot = next(i for i, x in enumerate(P0.tolist()) if any(x))
        unused_rho0, predicted0 = scale79.chart(core.source('j0.json'), {tuple(map(tuple, P0.tolist())): j0}, pivot)
        unused_rho1, predicted1 = scale79.chart(core.source('j0.json'), {tuple(map(tuple, P1.tolist())): j1}, pivot)
        geometric = (np.stack(predicted0, axis=2)[0] + np.stack(predicted1, axis=2)[0]) % core.q
        assert np.array_equal(geometric, tan)
        records.append({'J': list(J), 'conjugate_pair': True, 'environment_log_merge': True,
                        'cartier': True, 'geometric_scale': True})
        print('O64 replay', len(records), flush=True)

    assert len(seen) == 80
    total = np.sum(np.asarray([r['log'] for r in cert['records']], dtype=np.int64), axis=0) % core.q
    assert np.array_equal(total, np.asarray(cert['v'], dtype=np.int64))
    names = ['O64_certificate.json', 'ordinary64_r20_env0.json', 'ordinary64_r20_env1.json']
    hashes = {name: sha256((WORK / name).read_bytes()).hexdigest() for name in names}
    save('O64_main_replay.json', {'complete': True, 'closed_points': 40, 'geometric_points': 80,
                                  'checks': records, 'v': cert['v'], 'input_sha256': hashes})
    print('PASS O64 independent conjugate/log/Cartier/scale replay', flush=True)


if __name__ == '__main__':
    main()
