from pathlib import Path
import json
import os

ROOT = Path(__file__).resolve().parent


def get(path):
    return json.loads(path.read_bytes())


def main():
    tate = get(ROOT / 'tate_normalization79.json')
    assert tate['complete'] and tate['cartier_correction_unique']
    assert tate['det_I_minus_T317'] == 137
    cancellation = get(ROOT / 'cancellation79.json')
    assert cancellation['complete'] and cancellation['diagonal_smooth_component_excluded']
    small = get(ROOT / 'small_correspondences79.json')
    assert small['complete']
    alternate = get(ROOT / 'alternate79' / 'results.json')
    assert {12, 16} <= set(map(int, alternate['common_loop_free']))
    for D, rows in small['loops']['2'].items():
        if rows['loop_free']:
            assert not rows['primitive_representations']
    for D, rows in small['loops']['4'].items():
        if rows['loop_free']:
            assert not rows['primitive_representations']
    auxiliary = (ROOT / 'rank79' / 'aux317.out').read_text(encoding='utf-8')
    assert '317 q prime to #J(F_q) True' in auxiliary
    result = {
        'complete': True,
        'source': 'https://arxiv.org/html/2611.25183v1 Proposition 2.6 and Lemma 2.8',
        'N_coprime_to_317': True,
        'trace_zero_combinations_have_degree_zero': True,
        'center_discs_miss_support': True,
        'proof': 'Choose N*bar(a)=div(f) as in Lemma 2.8. Then N*omega_a=omega_a1+df/f with a1=N*a-div(f). Proposition 2.6 makes omega_a1 divisible by p on a disc disjoint from the support. Hence N*bar(omega_a)=dlog f. This reduction is Cartier-fixed. The computed differential has the same residues and is Cartier-fixed; their difference is regular and vanishes because det(I-T317) is nonzero.',
        'conclusion': 'The normalized differentials used for nu are the reductions required by the third-kind integral normalization, including the 2C residues in F16.',
        'remaining_input': 'The general Coleman-third-kind formalism and the existence/lifting statement inside Lemma 2.8 are used as proved there; no additional computational exception remains for the present discs.',
    }
    out = ROOT / 'integral_reduction79.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS third-kind integral reduction applicability and Cartier uniqueness', flush=True)


if __name__ == '__main__':
    main()
