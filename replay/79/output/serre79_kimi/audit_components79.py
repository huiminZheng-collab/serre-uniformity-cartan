from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parent
LOCAL = ROOT / 'local79'
sys.path.insert(0, str(LOCAL))
import direct79 as d

if not __debug__:
    raise RuntimeError('enable assertions')


def get(path):
    return json.loads(path.read_text(encoding='utf-8'))


def main():
    final = get(LOCAL / 'final_points.json')
    bad = get(LOCAL / 'bad.json')
    assert final['complete_local_intersection'] and len(final['points']) == 7
    assert bad['parameter_count'] == len(bad['parameters']) == 395 and bad['label_injective']
    labels = {tuple(values[str(k)] for k in bad['keys']) for values in bad['parameters'].values()}
    assert len(labels) == 395

    for h in range(79):
        a, b = d.model(d.SPECIAL, h)
        j = 1728 * 4 * a**3 * pow(4 * a**3 + 27 * b * b, -1, 79**3) % (79**3)
        assert j == d.special_j(h)
        assert (j // (79 * 79)) % 79 == 1728 * h % 79

    records = []
    seen_bad, seen_rows = set(), set()
    for point in final['points']:
        D = point['D']
        expected_s, expected_h = d.expected_branch(D)
        assert (point['bad_s'], point['bad_h']) == (expected_s, expected_h)
        branch = f'{expected_s},{expected_h}'
        recomputed = d.gammas(expected_s, expected_h)
        saved = {int(k): v for k, v in bad['parameters'][branch].items()}
        assert recomputed == saved == {int(k): v for k, v in point['bad_gamma'].items()}
        assert point['row'] not in seen_rows and (expected_s, expected_h) not in seen_bad
        seen_rows.add(point['row'])
        seen_bad.add((expected_s, expected_h))
        assert point['fiber']['fixed_count_sum'] == sum(point['fiber']['cartan_counts'])
        assert 0 < point['fiber']['distinct_moduli_points'] <= point['fiber']['fixed_count_sum']
        assert len(point['K']) == len(point['q_raw_in_K_order']) == 18
        assert len(point['q_normalized_all']) == 18
        records.append({'D': D, 'row': point['row'], 'bad_branch': [expected_s, expected_h],
                        'six_channels_recomputed': True, 'j_mod_317': point['j_mod_q']})
    assert len(seen_bad) == len(seen_rows) == 7
    minus4 = next(r for r in records if r['D'] == -4)
    assert minus4['bad_branch'] == [d.SPECIAL, 0]
    sharing = {}
    for record in records:
        sharing.setdefault(record['j_mod_317'], []).append(record['D'])
    assert sharing[75] == [-163, -8] or sharing[75] == [-8, -163]

    result = {'complete': True, 'bad_parameters': 395, 'distinct_bad_labels': 395,
              'special_depth_two_all_h': True, 'records': records,
              'same_component_theorem_input': 'The project bad-component and smooth-locus specialization theorem is retained; this certificate recomputes the actual branch and channel data.'}
    out = ROOT / 'bad_components79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS seven bad branches, six channels and special depth two', flush=True)


if __name__ == '__main__':
    main()
