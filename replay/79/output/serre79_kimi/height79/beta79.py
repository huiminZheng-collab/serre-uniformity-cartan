from pathlib import Path
import json
import os
from flint import nmod_mat, nmod_poly
if not __debug__:
    raise RuntimeError('assertions required')
here = Path(__file__).resolve().parent
root = here.parent
closure = root / 'closure79'
q, g = 317, 228
T = nmod_mat(json.loads((closure / 'T7.json').read_bytes()), q)
P = T.charpoly()
index_path = here / 'smooth_indices79.json'
if not index_path.exists():
    index_path = closure / 'hecke_indices.json'
indices = json.loads(index_path.read_bytes())
ns = indices['ns']
selected = indices['selected']
coords = {int(n): v for n, v in indices['coordinates'].items()}
def matrix(L):
    return nmod_mat([[int(coords[n][j]) if j < len(coords[n]) else 0 for j in range(g)] for n in L], q)
A = matrix(selected)
All = matrix(ns)
assert A.rank() == g
logs = {}
for D, j in [(-4, 143), (-11, 200), (-16, 294), (-67, 84)]:
    data = json.loads((closure / 'logs' / f'{D}_{j}.json').read_bytes())
    v = nmod_mat([data['log']], q)
    rows = []
    for _ in range(g):
        rows.append(list(map(int, v.entries())))
        v = v * T
    logs[D] = nmod_mat(rows, q)
    assert logs[D].rank() == g

def moments(a, b):
    data = json.loads((here / f'h{-a}_{-b}.json').read_bytes())
    assert data['D1'] == a and data['D2'] == b and data['q'] == q
    rows = {int(n): v for n, v in data['rows'].items()}
    assert sorted(rows) == ns
    h = {n: (v[0] - 2 * v[1] + v[2]) % q for n, v in rows.items()}
    rhs = nmod_mat(g, 1, q)
    for i, n in enumerate(selected):
        rhs[i, 0] = h[n]
    fcol = A.solve(rhs)
    assert All * fcol == nmod_mat([h[n] for n in ns], q).transpose()
    f = list(map(int, fcol.entries()))
    for _ in range(g - 1):
        f.append(-sum(int(P[j]) * f[-g + j] for j in range(g)) % q)
    H = nmod_mat([f[i:i + g] for i in range(g)], q)
    U = logs[a].inv() * H * logs[b].inv().transpose()
    assert logs[a] * U * logs[b].transpose() == H
    return U, {'h': h, 'powers': f}

betas = []
raw = {}
for a, b in [(-4, -11), (-4, -67), (-11, -67)]:
    U, data = moments(a, b)
    assert U == U.transpose() and T * U == U * T.transpose()
    assert U.rank() == g and U.det()
    betas.append(U)
    raw[f'{a}_{b}'] = data
    print('pair', a, b, 'det', int(U.det()), 'rank', U.rank(), 'initial', [int(U[0, j]) for j in range(6)], flush=True)
assert betas[0] == betas[1] == betas[2]
for n in (2, 3, 7, 317):
    Hecke = nmod_mat(json.loads((closure / f'T{n}.json').read_bytes()), q)
    assert Hecke * betas[0] == betas[0] * Hecke.transpose()
answer = [[int(betas[0][i, j]) for j in range(g)] for i in range(g)]
for name, obj in [('beta79.json', answer), ('moments79.json', raw)]:
    tmp = here / (name + '.tmp')
    tmp.write_text(json.dumps(obj, separators=(',', ':')), encoding='ascii')
    os.replace(tmp, here / name)
print('PASS three independent height reconstructions, all extra indices and Hecke self-adjointness', flush=True)
