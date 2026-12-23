"""Standard-library-only readback and independent arithmetic audit."""
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import hashlib
import json
import traceback
from io79 import ROOT, atomic_json, read_json

if not __debug__:
    raise RuntimeError("run without -O")

p = 79
nu = 3
CM = {-4: 1728, -8: 8000, -11: -32768, -16: 287496,
      -19: -884736, -67: -147197952000, -163: -(640320**3)}
ALL_CM = (-3, -4, -7, -8, -11, -12, -16, -19, -27, -28, -43, -67, -163)


def exact_bernoulli():
    B = [Fraction(1)]
    for n in range(1, p - 1):
        B.append(-sum(comb(n + 1, k) * B[k] for k in range(n)) / (n + 1))
    return B


def mod_fraction(x):
    return x.numerator * pow(x.denominator, -1, p) % p


def polymul(a, b):
    out = [0] * min(p, len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < len(out):
                out[i + j] = (out[i + j] + x * y) % p
    return out


def supersingular_coefficient(a, b):
    base = [b % p, a % p, 0, 1]
    out = [1]
    n = 39
    while n:
        if n & 1:
            out = polymul(out, base)
        base = polymul(base, base)
        n //= 2
    return out[p - 1]


def newton_coefficients(values):
    a = list(values)
    for m in range(1, len(a)):
        for i in range(len(a) - 1, m - 1, -1):
            a[i] = (a[i] - a[i - 1]) * pow(m, -1, p) % p
    return a


def newton_eval(coefficients, x):
    out = 0
    for m in range(len(coefficients) - 1, -1, -1):
        out = (out * ((x - m) % p) + coefficients[m]) % p
    return out


def main(q):
    pre = read_json(ROOT / "preflight.json")
    bad = read_json(ROOT / "bad.json")
    good = read_json(ROOT / f"q{q}.json")
    inter = read_json(ROOT / f"q{q}_intersections.json")
    assert pre["p"] == bad["p"] == good["p"] == inter["p"] == p
    assert pre["nu"] == bad["nu"] == good["nu"] == nu
    assert pow(nu, 39, p) == p - 1
    assert {D for D in ALL_CM if pow(D % p, 39, p) == p - 1} == set(CM)
    print("independent non-square and seven inert CM: OK", flush=True)
    B = exact_bernoulli()
    C = {int(k): v for k, v in pre["all_unit_channels"].items()}
    saved_B = {int(k): v for k, v in pre["bernoulli_numerator_mod_p"].items()}
    assert set(C) == set(range(2, 78, 2))
    for k, value in C.items():
        d = p - 1 - k
        assert value and saved_B[d] == mod_fraction(B[d])
        assert (value * d * factorial(d) + saved_B[d]) % p == 0
    print("exact rational Bernoulli numbers and all 38 unit channels: OK", flush=True)
    roots = []
    for s in range(p):
        if s in (0, 69):
            continue
        u = s * pow(s - 1728, -1, p) % p
        if supersingular_coefficient(-3 * u, -2 * u) == 0:
            roots.append(s)
    assert supersingular_coefficient(-3, 0) == 0
    assert supersingular_coefficient(0, 1) != 0
    roots.append(69)
    assert sorted(roots) == pre["supersingular_rational_roots"] == bad["supersingular_roots"]
    assert len(bad["parameters"]) == bad["parameter_count"] == p * len(roots) == 395
    labels = [tuple(v[str(k)] for k in bad["keys"]) for v in bad["parameters"].values()]
    assert len(labels) == len(set(labels))
    for h in range(p):
        u = 1 if h == 0 or pow(h, 39, p) == 1 else nu
        assert pow(u * h, 39, p) in (0, 1)
        v = next(x for x in range(p) if (x * x - u * h) % p == 0)
        a, b = -3 * u, 2 * u * p * v
        j = 1728 * 4 * a**3 * pow(4 * a**3 + 27 * b * b, -1, p**3) % p**3
        assert j == 1728 * pow(1 - h * p * p, -1, p**3) % p**3
        assert (j % p, (j // p) % p, (j // p**2) % p) == (69, 21, 1728 * h % p)
    multiplicities = read_json(ROOT / "multiplicities.json")
    reduced = multiplicities["reduced_coefficients"]
    assert len(reduced) == 8 and multiplicities["reduced_degree"] == 7
    evaluate = lambda f, x: sum(v * pow(x, i, p) for i, v in enumerate(f)) % p
    derivative = [i * v % p for i, v in enumerate(reduced)][1:]
    product = [1]
    for s in roots:
        assert evaluate(reduced, s) == 0 and evaluate(derivative, s) != 0
        product = polymul(product, [-s % p, 1])
    quadratic = [62, 14, 1]
    assert pow(14 * 14 - 4 * 62, 39, p) == p - 1
    product = polymul(product, quadratic)
    assert product == reduced
    print("five rational supersingular roots, 395 injective labels, special j=1728 disk: OK", flush=True)
    print("reduced degree-seven supersingular polynomial; five rational roots and quadratic factor all multiplicity one: OK", flush=True)
    rho_bad = {int(k): v for k, v in bad["rho"].items()}
    special_caps = {}
    for k in bad["keys"]:
        values = [bad["parameters"][f"69,{h}"][str(k)] * rho_bad[k] % p for h in range(p)]
        cap = (k + 1) // 2
        coefficients = newton_coefficients(values[:cap + 1])
        assert all(newton_eval(coefficients, h) == values[h] for h in range(p)), ("special fit", k, cap)
        special_caps[str(k)] = cap
        for s in roots:
            if s == 69:
                continue
            general = [bad["parameters"][f"{s},{h}"][str(k)] * rho_bad[k] % p for h in range(p)]
            coefficients = newton_coefficients(general[:k + 2])
            assert all(newton_eval(coefficients, h) == general[h] for h in range(p)), ("general fit", s, k)
    print("extra-automorphism special-disk degree caps", special_caps, "; generic disks use k+1: OK", flush=True)
    table_path = ROOT / f"table{q}.txt"
    assert hashlib.sha256(table_path.read_bytes()).hexdigest() == good["table_sha256"]
    table = []
    for line in table_path.read_text(encoding="ascii").splitlines():
        label, *values = line.split()
        table.append({"label": label, "raw": list(map(int, values))})
    assert len(table) == good["counts"]["total_rows"] == len(good["rows"])
    for row, saved in zip(table, good["rows"], strict=True):
        assert row["label"] == saved["label"] and row["raw"] == saved["raw"]
        assert len(row["raw"]) == len(good["K"]) == 18
    assert len({tuple(r["raw"]) for r in table}) == len(table)
    z = good["zeta"]
    logs = {pow(z, i, q): i for i in range(p)}
    assert len(logs) == p
    lg = lambda x: logs[pow(x, (q - 1) // p, q)]
    eta = [0] + [lg((1 - pow(z, i, q)) * (1 - pow(z, -i, q))) for i in range(1, 40)]
    H = {k: sum(eta[i] * pow(i, k, p) for i in range(1, 40)) % p for k in range(2, 2 * p - 1, 2)}
    saved_H = {int(k): v for k, v in good["H"].items()}
    assert set(saved_H) == set(good["K"])
    assert all(H[k] == v for k, v in saved_H.items())
    assert all(H[k] for k in bad["keys"])
    phase = lambda x: min(x % p, -x % p)
    mult = lambda m, k: (pow(m, -2 * k, p) - m * m) % p
    by_label = {r["label"]: r for r in table}
    for u in range(1, 40):
        v = [mult(3, k) * pow(-nu * pow(u, -1, p), k, p) * H[2 * k] % p for k in good["K"]]
        assert by_label[f"c{u}"]["raw"] == v
    assert sum(label.startswith("c") for label in by_label) == 39
    print("raw table hash, distinct complete rows, unit normalization and 39 cusps: OK", flush=True)
    assert len(good["fibers"]) == q
    ch = [0] + [1 if pow(i, (q - 1) // 2, q) == 1 else -1 for i in range(1, q)]
    for j in range(q):
        f = good["fibers"][str(j)]
        traces = []
        for A, Bv in f["models"]:
            t = -sum(ch[(x**3 + A * x + Bv) % q] for x in range(q))
            traces.append(t)
        assert traces == f["traces"]
        assert f["q_status"] == ["supersingular" if t == 0 else "ordinary" for t in traces]
        types = []
        counts = []
        for t in traces:
            r = t % p
            if r == 0:
                types.append("anticommutative_trace_zero")
                counts.append(41)
            elif (r * r - 4) % p == 0:
                types.append("no_fixed_commutative_ramified")
                counts.append(0)
            elif pow(r * r - 4, 39, p) == 1:
                types.append("no_fixed_commutative_split")
                counts.append(0)
            else:
                types.append("commutative_irreducible")
                counts.append(1)
        assert types == f["cartan_types"] and counts == f["cartan_counts"]
        assert f["fixed_count_sum"] == sum(counts)
        assert f["distinct_moduli_points"] * f["twist_count"] == f["fixed_count_sum"]
        assert f["twist_count"] == len(f["models"])
    print("all 317 j-fibers, every twist, traces and Cartan marking counts: OK", flush=True)
    rows = []
    for row in good["rows"]:
        raw = dict(zip(good["K"], row["raw"], strict=True))
        rows.append((row["row"], row["label"], {k: raw[k] * pow(H[k], -1, p) % p for k in bad["keys"]}))
    by_row = {i: (label, values) for i, label, values in rows}
    branches = []
    for name, values in bad["parameters"].items():
        branches.append((name, {int(k): v for k, v in values.items()}))
    by_branch = dict(branches)
    rho = {int(k): v for k, v in bad["rho"].items()}
    pairs = [(i, name) for i, _, _ in rows for name, _ in branches]
    assert len(pairs) == inter["initial_count"] == 395 * len(rows)
    for n, k in enumerate(bad["keys"], 1):
        pairs = [(i, name) for i, name in pairs
                 if by_row[i][1][k] == by_branch[name][k] * rho[k] % p]
        saved = inter["rounds"][n]
        assert saved["keys"] == bad["keys"][:n] and saved["count"] == len(pairs)
        assert saved["pairs"] == [list(x) for x in pairs]
        print("readback intersection", bad["keys"][:n], len(pairs), flush=True)
    assert len(pairs) == inter["final_count"]
    for saved, pair in zip(inter["preimages"], pairs, strict=True):
        i, name = pair
        assert saved["row"] == i and saved["bad_branch"] == list(map(int, name.split(",")))
        saved_good = good["rows"][i - 1]
        assert saved_good["row"] == i and saved_good["label"] == saved["label"]
        assert saved["q_raw"] == {str(k): v for k, v in zip(good["K"], saved_good["raw"], strict=True)}
    expected = sorted((str(j % q), [69, 0] if D == -4 else [j % p, (j // p) % p]) for D, j in CM.items())
    actual = sorted((x["label"], x["bad_branch"]) for x in inter["preimages"])
    assert actual == expected and inter["seven_cm_exactly"]
    special = next(x for x in inter["preimages"] if x["bad_branch"] == [69, 0])
    assert special["fiber"]["twist_count"] == 4 and len(special["q_raw"]) == 18
    summary = {
        "q": q, "bad_parameters": len(bad["parameters"]),
        "special_automorphism_degree_caps": special_caps,
        "supersingular_factor_multiplicities": multiplicities["supersingular_factor_multiplicities"],
        "counts": good["counts"], "intersection_round_counts": [r["count"] for r in inter["rounds"]],
        "final_cm_pairs": actual, "seven_cm_unique_in_complete_local_intersection": True,
        "global_classification_proved": False,
        "remaining": "global quadratic-Chabauty/height closure is outside this local sieve certificate",
    }
    atomic_json(ROOT / "audit.json", summary)
    print("AUDIT_OK", json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    import sys
    try:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 317)
    except BaseException as exc:
        atomic_json(ROOT / "failure_audit.json", {"error": repr(exc), "traceback": traceback.format_exc(),
                    "meaning": "audit aborted; no empty-intersection conclusion"})
        raise
