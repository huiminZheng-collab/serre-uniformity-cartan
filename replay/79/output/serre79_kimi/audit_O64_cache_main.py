from pathlib import Path
import json
import os
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
WORK = ROOT / 'third_kind79'
sys.path.insert(0, str(WORK))
sys.path.insert(0, str(ROOT / 'rational_outer79'))
import core
import rational_outer79 as rr
from points79 import points
from ordinary64 import D, TRACE
from axis_driver79 import factor_for
Q = 317


def get(path):
    return json.loads(path.read_bytes())


def main():
    T = np.asarray(get(ROOT / 'closure79' / 'T317.json'), dtype=np.int64)
    environments = [get(WORK / f'ordinary64_env{i}.json')['records'] for i in range(2)]
    assert len(environments[0]) == len(environments[1]) == 40
    results = []
    K = points(D, factor_for(D)[0][0], TRACE, 1)[0]
    for index, (r0, r1) in enumerate(zip(*environments)):
        assert r0['J'] == r1['J']
        row = {'J': r0['J']}
        combined = []
        for label, records in (('env0', [r0]), ('env1', [r1])):
            r = records[0]
            tan = np.asarray(r['tan'], dtype=np.int64)
            car = np.asarray(r['cartier'], dtype=np.int64)
            assert tan.shape == car.shape == (228, 2)
            row[label] = {
                'real_mismatches': int(np.count_nonzero(tan[:, 0] @ T % Q != car[:, 0])),
                'semilinear_mismatches': int(np.count_nonzero(-tan[:, 1] @ T % Q != car[:, 1])),
            }
            combined.append((tan, car))
        tan = (combined[0][0] + combined[1][0]) % Q
        car = (combined[0][1] + combined[1][1]) % Q
        row['direct_sum_imaginary_tan_nonzero'] = int(np.count_nonzero(tan[:, 1]))
        row['direct_sum_imaginary_cartier_nonzero'] = int(np.count_nonzero(car[:, 1]))
        row['direct_sum_real_mismatches'] = int(np.count_nonzero(tan[:, 0] @ T % Q != car[:, 0]))
        twisted_tan = (combined[0][0] + combined[1][0] * np.asarray([1, -1], dtype=np.int64)) % Q
        row['twisted_imaginary_tan_nonzero'] = int(np.count_nonzero(twisted_tan[:, 1]))
        open0 = rr.unflatten_field(K, r0['open_tan'])
        open1 = rr.unflatten_field(K, r1['open_tan'])
        row['open_direct_tangent_mismatches'] = sum(
            (a + b) != K(int(x)) for a, b, x in zip(open0, open1, tan[:, 0]))
        results.append(row)
    out = ROOT / 'O64_cache_audit_main.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps({'complete': True, 'certificate_valid': False,
                               'reason': 'Saved environment records fail the elementary Cartier identities before geometric merging.',
                               'records': results}, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('real mismatch totals', [sum(r[f'env{e}']['real_mismatches'] for r in results) for e in (0, 1)])
    print('semilinear mismatch totals', [sum(r[f'env{e}']['semilinear_mismatches'] for r in results) for e in (0, 1)])
    print('direct-sum imaginary tan/car', sum(r['direct_sum_imaginary_tan_nonzero'] for r in results),
          sum(r['direct_sum_imaginary_cartier_nonzero'] for r in results))
    print('twisted imaginary tan', sum(r['twisted_imaginary_tan_nonzero'] for r in results))
    print('direct-sum real mismatches', sum(r['direct_sum_real_mismatches'] for r in results))
    print('open/direct tangent mismatches', sum(r['open_direct_tangent_mismatches'] for r in results))
    print('REJECT saved O64 environments as certificates', flush=True)


if __name__ == '__main__':
    main()
