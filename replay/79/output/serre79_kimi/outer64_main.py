from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'closure79'))
from axis_driver79 import factor_for
from axis79 import setup
from outer_log79 import compute


def main():
    h = factor_for(-64)[0][0]
    env = setup(-64, h, 150, 0)[:8]
    result = compute(env)
    assert all(len(row['log']) == 228 for row in result['rows'])
    out = ROOT / 'third_kind79' / 'outer64_main.json'
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(result, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, out)
    print('PASS outer_log79 D=-64', len(result['rows']), result['v'].keys(), flush=True)


if __name__ == '__main__':
    main()
