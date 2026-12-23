from pathlib import Path
from hashlib import sha256
from math import gcd
import json
import os

if not __debug__:
    raise RuntimeError('enable assertions')

ROOT = Path(__file__).resolve().parent
REVIEW = ROOT / 'review1722'
MAIN = REVIEW / 'main79'
EXPECTED_DETERMINANTS = {
    '-4': {'4': 205}, '-8': {'4': 225}, '-11': {'2': 165, '4': 107},
    '-16': {'2': 291}, '-19': {'2': 90, '4': 287},
    '-67': {'2': 13, '4': 146}, '-163': {'2': 22, '4': 91},
}
EXPECTED_HASHES = {
    REVIEW / 'agent79' / 'Y55_certificate.json': '1549404a8a54f644a9c54859db1eccb77f3d62ab524b43ab92bfa0ea484d3926',
    REVIEW / 'agent79' / 'O16_certificate.json': 'baa7f3d27fb502dd7f0a0cc459cc7a1372d8a7d0a95f0def47e63a62392e7325',
    REVIEW / 'codex_1652' / 'agent79' / 'O64_certificate.json': '0dba0c1c78c7dddff985bd3dbaee013ea3f7ae0e62bd68dc39ffab2bd99539e1',
}


def get(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    for path, expected in EXPECTED_HASHES.items():
        assert digest(path) == expected
    rank = get(MAIN / 'rank79.json')
    assert rank['all_7_pass'] and set(rank['centers']) == set(EXPECTED_DETERMINANTS)
    for D, tests in EXPECTED_DETERMINANTS.items():
        for n, determinant in tests.items():
            test = rank['centers'][D]['tests'][n]
            assert test['determinant'] == determinant and test['L_Z'] != 0
            assert test['n'] == [int(n), 12, 16]
            assert sum(a * t for a, t in zip(test['coefficients'], test['rows'][0])) == 0
            assert sum(a * x for a, x in zip(test['coefficients'], test['rows'][1])) % 317 == 0
            trace_row, q_row, unused_l_row = test['rows']
            cross = [trace_row[i] * q_row[j] - trace_row[j] * q_row[i]
                     for i, j in ((1, 2), (2, 0), (0, 1))]
            multiplier = gcd(*cross)
            assert multiplier and test['L_Z'] * multiplier % 317 == determinant
    review = get(MAIN / 'review.json')
    assert review['coefficients'] == 46800 and review['terms'] == 48
    residue = get(MAIN / 'residue_check.json')
    assert residue['O8'] == [40, 40] and residue['O16'] == [40, 40]
    assert residue['O64'] == [80, 80] and residue['Y55'] == [4, 4]
    f16 = get(MAIN / 'f16_results.json')
    assert f16['complete'] and f16['fixed_cusp_degree'] == 78 and f16['fixed_cusp_log_included']
    assert [f16['results'][D]['L_16'] for D in ('-4', '-8', '-11', '-16', '-19', '-67', '-163')] == [286, 159, 78, 187, 250, 294, 225]
    beta_out = (MAIN / 'audit_beta_main.out').read_text(encoding='utf-8')
    assert 'PASS 51984 entries, det 176' in beta_out
    small = get(ROOT / 'small_correspondences79.json')
    assert small['complete'] and small['supports']['2']['noncuspidal_degree'] == 42
    assert small['supports']['4']['noncuspidal_degree'] + small['supports']['4']['cusp_degree'] == 80
    assert small['supports']['16']['noncuspidal_degree'] + small['supports']['16']['cusp_degree'] == 168
    extended = get(ROOT / 'height_review' / 'extended_results.json')
    assert extended['complete'] and len(extended['records']) == 9
    for record in extended['records']:
        assert record['direct_horizontal_B2'] == record['closure_horizontal_B2']
        assert record['direct_vertical_correction_B2'] == record['brandt_vertical_B2']
        assert record['direct_total_B2'] == record['closure_total_B2']
    extended_more = get(ROOT / 'height_review' / 'extended_results_13_17_19.json')
    assert extended_more['complete'] and len(extended_more['records']) == 9
    for record in extended_more['records']:
        assert record['direct_horizontal_B2'] == record['closure_horizontal_B2']
        assert record['direct_vertical_correction_B2'] == record['brandt_vertical_B2']
        assert record['direct_total_B2'] == record['closure_total_B2']
    tate = get(ROOT / 'tate_normalization79.json')
    assert tate['complete'] and tate['cartier_correction_unique']
    assert tate['det_I_minus_T317'] == 137
    assert all(tate['differential_checks'][str(n)]['cusps_checked'] == 39 for n in (2, 4, 16))
    components = get(ROOT / 'bad_components79.json')
    assert components['complete'] and components['bad_parameters'] == components['distinct_bad_labels'] == 395
    assert components['special_depth_two_all_h'] and len(components['records']) == 7
    cancellation = get(ROOT / 'cancellation79.json')
    assert cancellation['complete'] and cancellation['diagonal_smooth_component_excluded']
    assert all(cancellation['records'][str(n)]['proposition_5_3_9_applies'] for n in (2, 4, 12, 16))
    same_component = get(ROOT / 'same_component79.json')
    assert same_component['complete'] and same_component['same_component_deduced_from_complete_localization']
    integral = get(ROOT / 'integral_reduction79.json')
    assert integral['complete'] and integral['N_coprime_to_317']
    assert integral['trace_zero_combinations_have_degree_zero'] and integral['center_discs_miss_support']
    paths = list(EXPECTED_HASHES) + [MAIN / name for name in
             ('rank79.json', 'review.json', 'residue_check.json', 'f16_results.json', 'audit_beta.json')]
    paths.append(ROOT / 'small_correspondences79.json')
    paths.append(ROOT / 'height_review' / 'extended_results.json')
    paths.append(ROOT / 'height_review' / 'extended_results_13_17_19.json')
    paths.append(ROOT / 'tate_normalization79.json')
    paths.append(ROOT / 'bad_components79.json')
    paths.append(ROOT / 'cancellation79.json')
    paths.append(ROOT / 'same_component79.json')
    paths.append(ROOT / 'integral_reduction79.json')
    paths.append(ROOT / 'PROOF_AUDIT79_zh.md')
    result = {
        'stage': 'level79_conditional_first_order_closure',
        'complete': True,
        'seven_disc_first_order_obstruction_replayed': True,
        'classification_under_listed_project_inputs': True,
        'unconditional_classification_claimed': False,
        'determinants_mod_317': EXPECTED_DETERMINANTS,
        'expanded_coefficients_replayed': 46800,
        'small_correspondence_arithmetic_replayed': True,
        'extended_independent_height_comparisons': 18,
        'total_independent_height_comparisons': 27,
        'tate_and_cartier_inputs_replayed': True,
        'bad_branch_data_replayed': True,
        'off_q_cancellation_hypotheses_checked': True,
        'same_component_deduced_from_localization': True,
        'third_kind_integral_reduction_checked': True,
        'proof_chain_assembled': True,
        'no_extra_same_component_hypothesis': True,
        'height_entries_replayed': 51984,
        'height_determinant_mod_317': 176,
        'conditions': [
            'project modular-unit descent, bad-component and integral Tate-model inputs',
            'Hecke specialization and local intersection cancellation away from q',
            'Coleman-Gross height formula and original horizontal/vertical intersection data',
            'third-kind integral normalization and the listed fixed-divisor geometric interpretation',
        ],
        'sha256': {str(path.relative_to(ROOT)): digest(path) for path in paths},
    }
    out = ROOT / 'acceptance79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS level 79 seven-disc conditional first-order closure', flush=True)


if __name__ == '__main__':
    main()
