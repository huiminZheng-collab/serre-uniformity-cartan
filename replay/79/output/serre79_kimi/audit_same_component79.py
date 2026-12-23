from pathlib import Path
import json
import os

ROOT = Path(__file__).resolve().parent


def get(path):
    return json.loads(path.read_text(encoding='utf-8'))


def main():
    audit = get(ROOT / 'local79' / 'audit.json')
    assert audit['seven_cm_unique_in_complete_local_intersection']
    final = get(ROOT / 'local79' / 'final_points.json')
    assert final['complete_local_intersection'] and len(final['points']) == 7
    components = get(ROOT / 'bad_components79.json')
    assert components['complete'] and len(components['records']) == 7
    by_discriminant = {r['D']: r for r in components['records']}
    for point in final['points']:
        record = by_discriminant[point['D']]
        assert point['row'] == record['row']
        assert [point['bad_s'], point['bad_h']] == record['bad_branch']
        assert record['six_channels_recomputed']
    assert by_discriminant[-4]['bad_branch'] == [69, 0]
    result = {
        'complete': True,
        'same_component_deduced_from_complete_localization': True,
        'proof': 'Every candidate rational point yields a pair consisting of a complete good-reduction moduli point and its bad-place component parameters. The complete intersection leaves exactly seven pairs. Each pair is realized by a known CM point, so the candidate has the same good reduction and the same bad-place component as that centre. The argument uses full moduli data, not only j.',
        'special_minus4_depth_two': True,
        'remaining_inputs': 'The project modular-unit descent, the integral component model, and the interpretation of the bad-place parameters are still required; no additional same-component hypothesis is needed after the complete localization.',
    }
    out = ROOT / 'same_component79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS same-component deduction from complete local pairs', flush=True)


if __name__ == '__main__':
    main()
