"""Recompute every local79/bad.json value without importing local79 code."""
from pathlib import Path
import json
import sys

from flint import nmod_poly
from verify79 import bernoulli_channel, generic_ss_polynomial, unit_coefficients

if not __debug__:
    raise RuntimeError("run without -O")

p = 79
special = 1728 % p
nonsquare = 3
cm_j = {
    -4: 1728,
    -8: 8000,
    -11: -32768,
    -16: 287496,
    -19: -884736,
    -67: -147197952000,
    -163: -262537412640768000,
}


def model(s, h):
    assert 0 <= s < p and 0 <= h < p
    if s != special:
        jj = s + p * h
        u = jj * pow(jj - 1728, -1, p * p) % (p * p)
        return -3 * u, -2 * u
    u = 1 if h == 0 or pow(h, (p - 1) // 2, p) == 1 else nonsquare
    v = next(v for v in range(p) if (v * v - u * h) % p == 0)
    return -3 * u, 2 * u * p * v


def check_special_models():
    modulus = p ** 3
    for h in range(p):
        a, b = model(special, h)
        j = 1728 * 4 * a ** 3 * pow(4 * a ** 3 + 27 * b * b, -1, modulus) % modulus
        target = 1728 * pow(1 - h * p * p, -1, modulus) % modulus
        assert j == target
        delta = (j - 1728) % modulus
        assert delta % (p * p) == 0
        assert (delta // (p * p)) * pow(1728, -1, p) % p == h
        a2, b2 = model(special, h)[0], -model(special, h)[1]
        j2 = 1728 * 4 * a2 ** 3 * pow(4 * a2 ** 3 + 27 * b2 * b2, -1, modulus) % modulus
        assert j2 == j
    assert (nmod_poly([1, 0, 0, 1], p) ** 39)[78] != 0
    print("SPECIAL_79_MODELS_PASS", "j=1728/(1-h*p^2)",
          "depth=2", "automorphism_order=4", "j0=ordinary")


def readings(s, h, keys, negate_b=False):
    a, b = model(s, h)
    if negate_b:
        b = -b
    char = nmod_poly([b, a, 0, 1], p) ** 39
    leading = int(char[77])
    assert char[78] == 0 and leading != 0
    modulus = p * p
    cubic = nmod_poly([1, 0, a, b], modulus)
    n = 1 + (p + 1) * (p - 1 - min(keys)) // 2
    root = cubic.pow_trunc((p ** 3 - 1) // 2, n)
    assert (root * root * cubic).truncate(n) == 1
    logarithm = []
    for i in range(n):
        odd = 2 * i + 1
        coefficient = int(root[i])
        if odd % p == 0:
            assert coefficient % p == 0
            odd //= p
            coefficient //= p
        logarithm.append(coefficient * pow(odd, -1, p) % p)
    inverse_log = nmod_poly(logarithm, p).inverse_series_trunc(n)
    t = nmod_poly([0, 1], p)
    psi = nmod_poly([3, 0, 6 * a, 12 * b, -a * a], p)
    cubic_mod = nmod_poly([1, 0, a, b], p)
    v3 = (2 * t * psi.derivative() * psi.inverse_series_trunc(n)).truncate(n) - 8
    v2 = (t * cubic_mod.derivative() * cubic_mod.inverse_series_trunc(n)).truncate(n) - 3
    out = {}
    for k in keys:
        m = (p + 1) * (p - 1 - k)
        degree = m // 2
        u = inverse_log.pow_trunc(m, degree + 1)
        g2 = int(v2.mul_low(u, degree + 1)[degree])
        g3 = int(v3.mul_low(u, degree + 1)[degree])
        assert ((pow(3, -2 * k, p) - 9) * g2 -
                (pow(2, -2 * k, p) - 4) * g3) % p == 0
        out[k] = pow(leading, k, p) * g3 % p
    return out


def main(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["schema"] == "serre79-bad-v1" and data["p"] == p
    keys = tuple(data["keys"])
    assert keys == (2, 4, 6, 8, 10, 12)
    roots = sorted(int(r) for r, _ in generic_ss_polynomial(p).roots()) + [special]
    assert sorted(data["supersingular_roots"]) == roots == [15, 17, 21, 64, 69]
    parameters = data["parameters"]
    expected_keys = {f"{s},{h}" for s in roots for h in range(p)}
    assert set(parameters) == expected_keys and len(parameters) == data["parameter_count"] == 395
    coefficients = unit_coefficients()
    bernoulli = bernoulli_channel()
    from math import factorial
    rho = {}
    for k in keys:
        d = p - 1 - k
        assert (coefficients[k] * d * factorial(d) + bernoulli[d]) % p == 0
        m = (p + 1) * (p - 1 - k)
        rho[k] = pow(4 * nonsquare, k // 2, p) * pow(m * coefficients[k], -1, p) % p
    assert data["rho"] == {str(k): v for k, v in rho.items()}
    check_special_models()
    seen = {}
    for index, name in enumerate(sorted(parameters), 1):
        s, h = map(int, name.split(","))
        expected = readings(s, h, keys)
        actual = {int(k): v for k, v in parameters[name].items()}
        assert actual == expected, (name, actual, expected)
        label = tuple(actual[k] for k in keys)
        assert label not in seen, (name, seen.get(label), label)
        seen[label] = name
        if index % 79 == 0:
            print("RECOMPUTED_THROUGH_S", s, "rows", index, flush=True)
    assert data["label_injective"] and len(seen) == 395
    for h in (1, 40, 78):
        assert readings(special, h, keys, negate_b=True) == readings(special, h, keys)
    print("SPECIAL_SIGN_AUTOMORPHISM_SAMPLES_PASS", (1, 40, 78))
    for d, j in cm_j.items():
        branch = (special, 0) if d == -4 else (j % p, (j // p) % p)
        name = f"{branch[0]},{branch[1]}"
        print("CM_BAD_ROW", d, name, parameters[name])
    print("BAD79_FULL_RECOMPUTATION_PASS", len(parameters), "rows", len(seen), "distinct labels")


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "local79" / "bad.json"
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
