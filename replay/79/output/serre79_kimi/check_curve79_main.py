from pathlib import Path
import json
from flint import nmod_mat
if not __debug__:
    raise RuntimeError('assertions required')
root = Path(__file__).resolve().parent / 'closure79'
q, g, h, c = 317, 228, 266, 39
chosen = json.loads((root / 'chosen.json').read_bytes())
basis = json.loads((root / 'basis.json').read_bytes())
assert len(chosen) == h and len({tuple(x) for x in chosen}) == h
A = nmod_mat(basis['A'], q)
C = nmod_mat(basis['C'], q)
assert (A.nrows(), A.ncols()) == (c, h)
assert (C.nrows(), C.ncols()) == (h, g)
assert A.rank() == c - 1 and C.rank() == g
assert A * C == nmod_mat(c, g, q)
idx = basis['idx']
assert len(idx) == g and len(set(idx)) == g
assert idx == sorted(idx) and min(idx) >= 1 and max(idx) == 228
assert basis['mdeg'] == 2 * g - 2 + c
assert pow(10, 79, q) == 1 and pow(3, 39, 79) == 78
print('chosen', len(chosen), 'A', A.nrows(), A.ncols(), 'rank', A.rank())
print('kernel', C.nrows(), C.ncols(), 'rank', C.rank(), 'last pivot', max(idx))
print('CURVE_BASIS_SHAPE_OK')
