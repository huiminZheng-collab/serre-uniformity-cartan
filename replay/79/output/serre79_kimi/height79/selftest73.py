from pathlib import Path
from direct79 import calc
if not __debug__:
    raise RuntimeError('assertions required')
base = Path(__file__).resolve().parents[2] / 'serre73_wave2' / 'height'
count = 0
for a, b in [(43, 31), (43, 83), (31, 83)]:
    for line in (base / f'h{a}_{b}.out').read_text().splitlines():
        m, x, y, z, _ = map(int, line.split())
        for k, expected in enumerate((x, y, z)):
            if k == 2 and m not in (2, 3, 5, 6, 7, 8, 10, 13, 20, 28):
                continue
            value, _ = calc(-a, -b, m * 293**k, p=73, q=293, direct_bad_place=False)
            assert value == expected, (a, b, m, k, value, expected)
            count += 1
    print('pair', a, b, 'cumulative', count, flush=True)
assert count == 1296
print('PASS 1296 independent theorem evaluations agree with archived odd-discriminant data')
