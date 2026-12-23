from pathlib import Path
import json
from flint import nmod_mat
if not __debug__:
    raise RuntimeError('assertions required')
root = Path(__file__).resolve().parent
q, g = 317, 228
T = nmod_mat(json.loads((root / 'closure79' / 'T7.json').read_bytes()), q)
answer = {}
for D, j in [(-4, 143), (-11, 200), (-16, 294), (-67, 84)]:
    data = json.loads((root / 'closure79' / 'logs' / f'{D}_{j}.json').read_bytes())
    v = nmod_mat([data['log']], q)
    rows = []
    for _ in range(g):
        rows.append(list(map(int, v.entries())))
        v = v * T
    V = nmod_mat(rows, q)
    det = int(V.det())
    assert V.rank() == g and det
    assert nmod_mat([data['tan']], q) * nmod_mat(json.loads((root / 'closure79' / 'T317.json').read_bytes()), q) == nmod_mat([data['cartier']], q)
    Tq = nmod_mat(json.loads((root / 'closure79' / 'T317.json').read_bytes()), q)
    tangent = nmod_mat([data['tan']], q)
    cartier = nmod_mat([data['cartier']], q)
    tangent_rows = []
    cartier_rows = []
    for _ in range(g):
        tangent_rows.append(list(map(int, tangent.entries())))
        cartier_rows.append(list(map(int, cartier.entries())))
        tangent = tangent * T
        cartier = cartier * T
    M = nmod_mat(tangent_rows, q)
    N = nmod_mat(cartier_rows, q)
    assert M.rank() == g and M.solve(N) == Tq
    answer[str(D)] = det
    print(D, 'log rank/det', V.rank(), det, 'tangent rank/det', M.rank(), int(M.det()), 'Cartier and T317 OK', flush=True)
print('LOG_RANKS_OK')
