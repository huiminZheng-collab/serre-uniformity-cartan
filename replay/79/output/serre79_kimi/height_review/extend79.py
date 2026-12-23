from pathlib import Path
import json
import os
import sys

import audit79 as a

if not __debug__:
    raise RuntimeError('enable assertions')

HERE = Path(__file__).resolve().parent
NS = list(map(int, sys.argv[1:])) or [6, 7, 11]
TAG = 'extended_results' if NS == [6, 7, 11] else 'extended_results_' + '_'.join(map(str, NS))
RESULT = HERE / (TAG + '.json')


def save(records):
    tmp = RESULT.with_name(RESULT.name + '.tmp')
    tmp.write_text(json.dumps({'complete': len(records) == 3 * len(NS), 'new_indices': NS,
                               'records': records}, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, RESULT)


def main():
    records = RESULT and json.loads(RESULT.read_text(encoding='ascii'))['records'] if RESULT.exists() else []
    done = {(r['D1'], r['D2'], r['n']) for r in records}
    brandt = a.brandt_data()
    horizontal = a.closure_horizontal()
    moments = json.loads((a.CLOSURE / 'moments.json').read_text(encoding='ascii'))
    for d1, d2 in a.PAIRS:
        for n in NS:
            if (d1, d2, n) in done:
                continue
            triple = [n, n * a.Q, n * a.Q * a.Q]
            horizontal_details = [a.direct_local(d1, d2, m, False) for m in triple]
            direct_h = [row['value_mod_317'] for row in horizontal_details]
            horizontal_79 = [row['value_at_79_mod_317'] for row in horizontal_details]
            bad_details = [a.direct_local(d1, d2, m, True) for m in triple]
            full79 = [row['value_mod_317'] for row in bad_details]
            vertical = [(full - horizontal) % a.Q for full, horizontal in zip(full79, horizontal_79)]
            total = [(h + v) % a.Q for h, v in zip(direct_h, vertical)]
            record = {'D1': d1, 'D2': d2, 'n': n, 'triple': triple,
                      'direct_horizontal_A': direct_h, 'direct_full_79_g1_A': full79,
                      'direct_vertical_correction_A': vertical, 'direct_total_A': total,
                      'direct_horizontal_B2': a.combine(direct_h),
                      'direct_full_79_g1_B2': a.combine(full79),
                      'direct_vertical_correction_B2': a.combine(vertical),
                      'direct_total_B2': a.combine(total),
                      'brandt_vertical_B2': brandt['vertical'](d1, d2, n),
                      'closure_horizontal_B2': a.combine(horizontal[(d1, d2)][n]),
                      'closure_total_B2': moments[f'{-d1}_{-d2}']['h'][str(n)]}
            assert record['direct_horizontal_B2'] == record['closure_horizontal_B2']
            assert record['direct_vertical_correction_B2'] == record['brandt_vertical_B2']
            assert record['direct_total_B2'] == record['closure_total_B2']
            records.append(record)
            save(records)
            print('PASS extended', d1, d2, n, record['direct_horizontal_B2'],
                  record['direct_vertical_correction_B2'], record['direct_total_B2'], flush=True)
    assert len(records) == 3 * len(NS)
    print('PASS all', len(records), 'extended independent height comparisons', flush=True)


if __name__ == '__main__':
    main()
