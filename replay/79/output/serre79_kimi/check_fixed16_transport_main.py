from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parent
WORK = ROOT / 'third_kind79'
sys.path.insert(0, str(WORK))
import core
from join79 import trace_series

Q = core.q
C = core.c


def main():
    centers = {b: core.load(f'normalized/cusp{b}.json')['jets'] for b in range(1, C + 1)}
    raw_constant = -88 * pow(C, -1, Q) % Q
    values = []
    for b in range(1, C + 1):
        transported = trace_series(lambda j: centers[j]['center-16'], b, 2, 1)[0]
        y4 = centers[b]['center-4'][0]
        full = (raw_constant + transported - y4) % Q
        assert (C * full + 90) % Q == 0
        values.append(full)
    out = ROOT / 'fixed16_transport_main.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps({'complete': True, 'cusps': C, 'raw_noncuspidal_degree': 88,
                               'transport': 'C2(eta_-16)-eta_-4', 'noncuspidal_degree': 90,
                               'cusp_degree': 78, 'fixed_degree': 168,
                               'constant_terms': values}, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS corrected F16 transport degree at all 39 cusps', flush=True)


if __name__ == '__main__':
    main()
