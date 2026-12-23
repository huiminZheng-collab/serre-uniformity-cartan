from pathlib import Path
from math import isqrt
from collections import Counter
import json
import os
import sys
from hashlib import sha256
from direct79 import calc, PAIRS79
if not __debug__:
    raise RuntimeError('assertions required')
here = Path(__file__).resolve().parent
q = 317
smooth = here / 'smooth_indices79.json'
if smooth.exists():
    ns = json.loads(smooth.read_bytes())['ns']
else:
    ns = [n for n in range(2, 301) if n % 79 and isqrt(n)**2 != n]
pairs = PAIRS79 if len(sys.argv) == 1 else [(int(sys.argv[1]), int(sys.argv[2]))]
for a, b in pairs:
    target = here / f'h{-a}_{-b}.json'
    sources = {name: sha256((here / name).read_bytes()).hexdigest() for name in ['direct79.py', 'smooth_indices79.py', 'smooth_indices79.json']}
    if target.exists():
        prior = json.loads(target.read_bytes())
        if 'sources' in prior:
            assert prior['sources'] == sources, ('input hash changed; use a new directory', target)
        rows = prior['rows']
    else:
        rows = {}
    stats = Counter()
    for m in ns:
        if str(m) in rows:
            continue
        values = []
        for k in range(3):
            value, used = calc(a, b, m * q**k)
            values.append(value)
            stats[str(m * q**k)] += used
        rows[str(m)] = values
        tmp = target.with_suffix('.tmp')
        tmp.write_text(json.dumps({'D1': a, 'D2': b, 'q': q, 'ns': sorted(map(int, rows)), 'rows': rows, 'sources': sources}, separators=(',', ':')), encoding='ascii')
        os.replace(tmp, target)
        print(a, b, m, values, 'complete', len(rows), 'of', len(ns), flush=True)
    assert sorted(map(int, rows)) == ns
    print('PAIR_COMPLETE', a, b, 'nonzero_obstructions', sum(stats.values()), flush=True)
print('ALL_LOCAL_HEIGHTS_COMPLETE', flush=True)
