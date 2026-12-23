from pathlib import Path
import json
if not __debug__:
    raise RuntimeError('assertions required')
root = Path(__file__).resolve().parent
cl = root / 'closure79'
codex = root.parent / 'codex_board_review_1222'
q = 317
def get(name):
    return json.loads((cl / name).read_bytes())
def phi2(x):
    return [x**3 - 162000*x*x + 8748000000*x - 157464000000000,
            1488*x*x + 40773375*x + 8748000000,
            -x*x + 1488*x - 162000, 1]
def root(h, x):
    return [a - b*x for a, b in zip([0] + h, h + [0], strict=True)]
H = get('support_packets.json')
for d, x, y in [(-32, 8000, 8000), (-44, -32768, None), (-64, 287496, 1728)]:
    h = H[str(d)]['class_polynomial']
    assert phi2(x) == (h if y is None else root(h, y))
assert phi2(1728) == root(root([-1728, 1], 287496), 287496)
M = get('T2.json')
def T(v):
    return [sum(i*j for i, j in zip(row, v, strict=True)) % q for row in zip(*M, strict=True)]
def combine(*terms):
    return [sum(k*x for (k, _), x in zip(terms, row, strict=True)) % q
            for row in zip(*(y for _, y in terms), strict=True)]
v4, v11, v16 = [get(f'logs/-{d}_{j}.json')['log'] for d, j in [(4, 143), (11, 200), (16, 294)]]
assert T(v4) == combine((1, v4), (2, v16))
v8 = get('ss8.json')['log']
v32 = combine((1, T(v8)), (-1, v8))
v44 = T(v11)
v64 = combine((1, T(v16)), (-1, v4))
old = get('known_support_logs.json')
assert old['-32'] == v32
assert old['-44'] != v44 and old['-64'] != v64
v23 = old['-23']
R = combine((2, v23), (2, v32), (2, v44))
o = json.loads((codex / 'O48_trial.json').read_bytes())['v']['O']
F = combine((1, o), (1, R))
out = Path(__file__).resolve().parent / 'transport79_main.json'
out.write_text(json.dumps({'Y32': v32, 'Y44': v44, 'Y64': v64, 'F12_minus_O48': R, 'F12': F}, separators=(',', ':')))
print('PASS class polynomial identities and T2 Y-4 = Y-4 + 2 Y-16')
print('v(F12) prefix', F[:10])
