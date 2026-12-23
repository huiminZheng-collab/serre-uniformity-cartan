from math import gcd
import json

if not __debug__:
    raise RuntimeError("enable assertions")
p = 79


def data(q):
    assert q % p == 1 and all(q % d for d in range(2, int(q ** .5) + 1))
    g = next(a for a in range(2, q) if len({pow(a, i, q) for i in range(q - 1)}) == q - 1)
    z = next(a for a in range(2, q) if pow(a, p, q) == 1)
    assert len({pow(z, i, q) for i in range(p)}) == p
    logs = {pow(z, i, q): i for i in range(p)}
    eta = [0] + [logs[pow((1 - pow(z, i, q)) * (1 - pow(z, -i, q)) % q, (q - 1) // p, q)] for i in range(1, (p + 1) // 2)]
    def H(k):
        return sum(eta[i] * pow(i, k, p) for i in range(1, (p + 1) // 2)) % p
    rows = []
    for k in range(2, 40, 2):
        assert 2 * k + 1 < p - 1
        rows.append((k, H(k), H(2 * k), (pow(3, -2 * k, p) - 9) % p))
    print("q", q, "primitive root", g, "zeta", z)
    print("k,H(k),H(2k),cusp factor", rows)
    print("zero H", [k for k, h, h2, c in rows if not h], "zero H2", [k for k, h, h2, c in rows if not h2])
    return {"q": q, "primitive_root": g, "zeta": z,
            "channels": [{"k": k, "H": h, "H2": h2, "cusp_factor": c} for k, h, h2, c in rows]}


result = [data(q) for q in (317, 1423)]
with open("channels79.json", "w", encoding="utf-8") as f:
    json.dump(result, f, indent=2)
print("PASS channels79")
