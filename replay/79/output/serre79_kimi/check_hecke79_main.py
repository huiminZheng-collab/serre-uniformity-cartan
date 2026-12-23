from pathlib import Path
import json
from flint import nmod_mat, nmod_poly
if not __debug__:
    raise RuntimeError('assertions required')
root = Path(__file__).resolve().parent
q, g = 317, 228
curve = root / 'closure79'
def get(name):
    return nmod_mat(json.loads((curve / f'T{name}.json').read_bytes()), q)
I = nmod_mat(g, g, q)
for i in range(g):
    I[i, i] = 1
T2, T3, T7 = get(2), get(3), get(7)
assert T2 * T3 == T3 * T2 and T2 * T7 == T7 * T2 and T3 * T7 == T7 * T3
P = T7.charpoly()
expected = json.loads((root / 'rank79' / 'centralizer317.json').read_bytes())['P7']
assert [int(P[i]) for i in range(g + 1)] == [x % q for x in expected]
assert P.gcd(P.derivative()).degree() == 0
assert (I - T7).det() == 136
C = [(T2 * T2 - 3 * I) * T3, T2 * T7, T2**4 - 7 * T2 * T2 + 6 * I]
traces = [sum(int(A[i, i]) for i in range(g)) % q for A in C]
assert traces == [(-23) % q, (-67) % q, (-60) % q]
rows = [[int(A[i, j]) for i in range(g) for j in range(g)] for A in [I] + C]
R = nmod_mat(rows, q)
print('computed matrix rank', R.rank(), flush=True)
assert R.rank() == 4
u, v = (2, 2, -3), (-19, 11, -5)
assert sum(a * b for a, b in zip(u, (-23, -67, -60))) == 0
assert sum(a * b for a, b in zip(v, (-23, -67, -60))) == 0
print('T7 characteristic polynomial and simple spectrum OK')
print('cyclic traces', traces, 'rank with identity', R.rank())
print('fixed degrees', [2 * (24 - t) for t in (-23, -67, -60)])
print('CURVE_HECKE_OK')
