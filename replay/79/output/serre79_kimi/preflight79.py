from flint import nmod_poly as P
from math import gcd
import json

if not __debug__:
    raise RuntimeError("enable assertions")


def roots(p):
    result = []
    for j in range(p):
        if j == 0:
            a, b = 0, 1
        elif j == 1728 % p:
            a, b = 1, 0
        else:
            u = j * pow(j - 1728, -1, p * p) % (p * p)
            a, b = -3 * u % p, -2 * u % p
        c = P([b, a, 0, 1], p) ** ((p - 1) // 2)
        if int(c[p - 1]) == 0:
            result.append(j)
    return result


assert roots(73) == [9, 56]
ss = roots(79)
print("PASS level-73 Hasse supersingular roots", [9, 56])
print("LEVEL-79 supersingular rational j", ss)
print("counts", len(ss), "0 included", 0 in ss, "1728 included", 1728 % 79 in ss)
cm = {-3: 0, -4: 1728, -7: -3375, -8: 8000, -11: -32768,
      -12: 54000, -16: 287496, -19: -884736, -27: -12288000,
      -28: 16581375, -43: -884736000, -67: -147197952000,
      -163: -262537412640768000}
inert = {d: j % 79 for d, j in cm.items() if pow(d, 39, 79) == 78}
expected = {-4, -8, -11, -16, -19, -67, -163}
assert set(inert) == expected
print("INERT CM", inert)
assert len({j for j in inert.values()}) == 5
print("shared j residues require full labels", {j: sorted(d for d, x in inert.items() if x == j) for j in set(inert.values())})
with open("preflight79.json", "w", encoding="utf-8") as f:
    json.dump({"p": 79, "nu": 3, "supersingular_j": ss, "inert_cm": {str(d): j for d, j in inert.items()}}, f, indent=2)
print("PASS preflight79")
