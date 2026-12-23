"""Bad-place parameters at p=79, including the separate j=1728 disk."""
from pathlib import Path
import json
import traceback
from flint import nmod_poly as P
from io79 import ROOT, atomic_json, read_json
from unit79 import p, nu, K, units, bernoulli, rho

if not __debug__:
    raise RuntimeError("assertions are required")

KEYS = (2, 4, 6, 8, 10, 12)
SPECIAL = 1728 % p
CM = {
    -4: 1728,
    -8: 8000,
    -11: -32768,
    -16: 287496,
    -19: -884736,
    -67: -147197952000,
    -163: -(640320**3),
}
ALL_CM = (-3, -4, -7, -8, -11, -12, -16, -19, -27, -28, -43, -67, -163)


def model(s, h):
    assert 0 <= s < p and 0 <= h < p
    if s != SPECIAL:
        j = s + p * h
        u = j * pow(j - 1728, -1, p * p) % (p * p)
        return -3 * u, -2 * u
    u = 1 if h == 0 or pow(h, (p - 1) // 2, p) == 1 else nu
    v = next(t for t in range(p) if (t * t - u * h) % p == 0)
    return -3 * u, 2 * u * p * v


def special_j(h):
    return 1728 * pow(1 - h * p * p, -1, p**3) % (p**3)


def supersingular_roots():
    roots = []
    for s in range(p):
        if s in (0, SPECIAL):
            continue
        a, b = model(s, 0)
        if not (P([b, a, 0, 1], p) ** ((p - 1) // 2))[p - 1]:
            roots.append(s)
    a, b = model(SPECIAL, 0)
    assert b == 0 and not (P([b, a, 0, 1], p) ** ((p - 1) // 2))[p - 1]
    a0, b0 = 0, 1
    assert (P([b0, a0, 0, 1], p) ** ((p - 1) // 2))[p - 1]
    roots.append(SPECIAL)
    return tuple(sorted(roots))


def gammas(s, h, keys=KEYS):
    a, b = model(s, h)
    c = P([b, a, 0, 1], p) ** ((p - 1) // 2)
    B = int(c[p - 2])
    assert not c[p - 1] and B, (s, h, a, b)
    M = p * p
    D = P([1, 0, a, b], M)
    n = 1 + (p + 1) * (p - 1 - min(keys)) // 2
    H = D.pow_trunc((p**3 - 1) // 2, n)
    assert (H * H * D).truncate(n) == 1
    L = []
    for i in range(n):
        j = 2 * i + 1
        y = int(H[i])
        if j % p == 0:
            assert y % p == 0
            j //= p
            y //= p
        L.append(y * pow(j, -1, p) % p)
    A = P(L, p).inverse_series_trunc(n)
    Z = P([0, 1], p)
    Psi = P([3, 0, 6 * a, 12 * b, -a * a], p)
    D = P([1, 0, a, b], p)
    V = {
        3: (2 * Z * Psi.derivative() * Psi.inverse_series_trunc(n)).truncate(n) - 8,
        2: (Z * D.derivative() * D.inverse_series_trunc(n)).truncate(n) - 3,
    }
    out = {}
    for k in keys:
        m = (p + 1) * (p - 1 - k)
        r = m // 2
        U = A.pow_trunc(m, r + 1)
        value = lambda t: int(V[t].mul_low(U, r + 1)[r])
        g2, g3 = value(2), value(3)
        assert ((pow(3, -2 * k, p) - 9) * g2 - (pow(2, -2 * k, p) - 4) * g3) % p == 0
        out[k] = pow(B, k, p) * g3 % p
    return out


def expected_branch(D):
    j = CM[D]
    if D == -4:
        return SPECIAL, 0
    return j % p, (j // p) % p


def main():
    assert pow(nu, (p - 1) // 2, p) == p - 1
    inert = {D for D in ALL_CM if pow(D % p, (p - 1) // 2, p) == p - 1}
    assert inert == set(CM), (inert, set(CM))
    SS = supersingular_roots()
    assert SPECIAL in SS and 0 not in SS
    assert special_j(0) == 1728
    for h in range(p):
        a, b = model(SPECIAL, h)
        j = 1728 * 4 * a**3 * pow(4 * a**3 + 27 * b * b, -1, p**3) % (p**3)
        assert j == special_j(h)
        assert j % p == SPECIAL and (j // p) % p == (1728 // p) % p
        assert (j // (p * p)) % p == 1728 * h % p
    C = units()
    B = bernoulli()
    from math import factorial
    assert all(C[k] and (C[k] * (p - 1 - k) * factorial(p - 1 - k) + B[p - 1 - k]) % p == 0 for k in K)
    F = {k: rho(k, C) for k in KEYS}
    assert all(F.values())
    preflight = {
        "p": p,
        "nu": nu,
        "nu_legendre": pow(nu, (p - 1) // 2, p),
        "keys": list(KEYS),
        "all_unit_channels": {str(k): C[k] for k in K},
        "bernoulli_numerator_mod_p": {str(p - 1 - k): B[p - 1 - k] for k in K},
        "rho": {str(k): F[k] for k in KEYS},
        "supersingular_rational_roots": list(SS),
        "inert_cm_discriminants": sorted(inert),
        "cm_j": {str(D): CM[D] for D in sorted(CM)},
        "cm_bad_parameters": {str(D): expected_branch(D) for D in sorted(CM)},
        "special": {
            "s": SPECIAL,
            "coordinate": "j=1728/(1-h*p^2)",
            "nonsquare_class": nu,
            "automorphism_order_at_center": 4,
            "j0_status": "ordinary",
        },
    }
    atomic_json(ROOT / "preflight.json", preflight)
    print("preflight", json.dumps(preflight, ensure_ascii=False), flush=True)
    chunk_dir = ROOT / "bad_chunks"
    chunk_dir.mkdir(exist_ok=True)
    bad = {}
    for s in SS:
        path = chunk_dir / f"s{s}.json"
        if path.exists():
            chunk = read_json(path)
            assert chunk["p"] == p and chunk["nu"] == nu and chunk["keys"] == list(KEYS)
            assert chunk["s"] == s and len(chunk["parameters"]) == p
        else:
            parameters = {}
            try:
                for h in range(p):
                    parameters[str(h)] = {str(k): v for k, v in gammas(s, h).items()}
                    print("bad", s, h, flush=True)
            except BaseException as exc:
                atomic_json(ROOT / f"failure_bad_{s}.json", {
                    "s": s, "h": h, "model": model(s, h), "error": repr(exc),
                    "traceback": traceback.format_exc(), "meaning": "aborted computation; not an empty intersection",
                })
                raise
            chunk = {"p": p, "nu": nu, "s": s, "keys": list(KEYS), "parameters": parameters}
            atomic_json(path, chunk)
        for h in range(p):
            bad[s, h] = {int(k): v for k, v in chunk["parameters"][str(h)].items()}
    labels = {}
    for branch, values in bad.items():
        label = tuple(values[k] for k in KEYS)
        assert label not in labels, ("bad label collision", branch, labels.get(label), label)
        labels[label] = branch
    output = {
        "schema": "serre79-bad-v1",
        "p": p,
        "nu": nu,
        "keys": list(KEYS),
        "supersingular_roots": list(SS),
        "parameter_count": len(bad),
        "label_injective": True,
        "rho": {str(k): F[k] for k in KEYS},
        "special_disks": [SPECIAL],
        "parameters": {
            f"{s},{h}": {str(k): v for k, v in values.items()}
            for (s, h), values in sorted(bad.items())
        },
    }
    atomic_json(ROOT / "bad.json", output)
    print("BAD_OK", len(bad), "parameters", len(labels), "distinct labels", flush=True)


if __name__ == "__main__":
    main()
