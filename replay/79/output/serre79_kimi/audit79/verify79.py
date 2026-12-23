"""Independent finite-field, class-number, unit-line and twist audit for level 79."""
from collections import Counter
from functools import lru_cache
from math import comb, factorial, gcd, isqrt
from pathlib import Path
import json
import sys

from flint import nmod_poly

if not __debug__:
    raise RuntimeError("run without -O; assertions are part of the certificate")
sys.stdout.reconfigure(encoding="utf-8")

P = 79
NU = 39
I = range(1, 40)
KEYS = tuple(range(2, 39, 2))
CM_J = {
    -3: 0,
    -4: 1728,
    -7: -3375,
    -8: 8000,
    -11: -32768,
    -12: 54000,
    -16: 287496,
    -19: -884736,
    -27: -12288000,
    -28: 16581375,
    -43: -884736000,
    -67: -147197952000,
    -163: -262537412640768000,
}
EXPECTED = (-4, -8, -11, -16, -19, -67, -163)


def legendre(a, p):
    a %= p
    if not a:
        return 0
    v = pow(a, (p - 1) // 2, p)
    assert v in (1, p - 1)
    return 1 if v == 1 else -1


def squarefree(n):
    n = abs(n)
    return all(n % (q * q) for q in range(2, isqrt(n) + 1))


def fundamental(d):
    if d >= 0 or d % 4 not in (0, 1):
        return False
    if d % 4 == 1:
        return squarefree(d)
    return d % 16 in (8, 12) and squarefree(d // 4)


def split_order(d):
    for f in range(1, isqrt(-d) + 1):
        if d % (f * f) == 0 and fundamental(d // (f * f)):
            return d // (f * f), f
    raise AssertionError(d)


def reduced_forms(d):
    assert d < 0 and d % 4 in (0, 1)
    ans = []
    for a in range(1, isqrt((-d) // 3) + 1):
        for b in range(-a, a + 1):
            if (b * b - d) % (4 * a):
                continue
            c = (b * b - d) // (4 * a)
            if a > c or gcd(a, gcd(b, c)) != 1:
                continue
            if (a == c or abs(b) == a) and b < 0:
                continue
            assert b * b - 4 * a * c == d
            ans.append((a, b, c))
    return ans


def audit_cm():
    orders = []
    for d in range(-163, -2):
        if d % 4 not in (0, 1):
            continue
        h = len(reduced_forms(d))
        if h == 1:
            split_order(d)
            orders.append(d)
    assert tuple(orders) == tuple(sorted(CM_J))
    fundamentals = [d for d in orders if fundamental(d)]
    assert tuple(fundamentals) == (-163, -67, -43, -19, -11, -8, -7, -4, -3)
    print("CM_CLASS_NUMBER_ONE_ORDERS", orders)
    print("FUNDAMENTAL_H1", fundamentals)
    selected = []
    for d in sorted(CM_J, reverse=True):
        d0, f = split_order(d)
        h0 = len(reduced_forms(d0))
        h = len(reduced_forms(d))
        chi = legendre(d0, P)
        assert (h0, h) == (1, 1) and chi != 0
        if chi == -1:
            selected.append(d)
        s = CM_J[d] % P
        h = None if d == -4 else ((CM_J[d] - s) // P) % P
        print("CM", d, "fundamental", d0, "conductor", f,
              "h0", h0, "h", h, "chi79", chi, "j", CM_J[d],
              "jmod79", s, "ordinary_h", h)
    assert tuple(selected) == EXPECTED
    assert len({CM_J[d] % P for d in selected}) == 5
    return selected


def generic_ss_polynomial(p):
    nu = (p - 1) // 2
    j = nmod_poly([0, 1], p)
    pol = nmod_poly([0], p)
    for r in range(nu + 1):
        for u in range(nu - r + 1):
            if 3 * r + u != p - 1:
                continue
            v = nu - r - u
            c = comb(nu, r) * comb(nu - r, u) % p
            pol += c * (j - 1728) ** r * (-3 * j) ** u * (-2 * j) ** v
    while pol and pol[0] == 0:
        pol //= j
    while pol and pol(1728 % p) == 0:
        pol //= (j - 1728)
    return pol


def special_ss(j, p):
    nu = (p - 1) // 2
    if j == 0:
        return comb(nu, (p - 1) // 3) % p == 0 if (p - 1) % 3 == 0 else True
    if j == 1728 % p:
        return nu % 2 == 1 or comb(nu, nu // 2) % p == 0
    raise ValueError(j)


def audit_supersingular(selected):
    pol73 = generic_ss_polynomial(73)
    roots73 = sorted(int(r) for r, _ in pol73.roots())
    assert roots73 == [9, 56]
    print("CONTROL_P73_SS_POLYNOMIAL", pol73, "rational_roots", roots73)
    pol = generic_ss_polynomial(P)
    roots = sorted(int(r) for r, _ in pol.roots())
    ss = set(roots)
    for j in (0, 1728 % P):
        if special_ss(j, P):
            ss.add(j)
        else:
            assert j not in ss
    expected = {CM_J[d] % P for d in selected}
    assert ss == expected and len(ss) == 5
    assert pol.degree() == 6 and len(roots) == 4
    assert 0 not in ss and 1728 % P in ss
    mass12_aut = 12 * pol.degree()
    mass12_aut += 4 if special_ss(0, P) else 0
    mass12_aut += 6 if special_ss(1728 % P, P) else 0
    assert mass12_aut == P - 1 == 78
    unit, factors = pol.factor()
    print("SS_GENERIC_POLYNOMIAL", pol)
    print("SS_FACTORIZATION", factors)
    print("SS_RATIONAL_RESIDUES", sorted(ss), "mass_numerator_12_over_Aut", mass12_aut)
    print("SS_ALGEBRAIC_COUNT", pol.degree() + int(special_ss(0, P)) + int(special_ss(1728 % P, P)))
    print("SS_BRANCH_COUNT", len(ss) * P, "ordinary_depth1", 4 * P,
          "j1728_depth2", P, "j0_depth3", 0)
    for s in sorted(ss):
        depth = 2 if s == 1728 % P else 1
        print("BRANCH", s, "depth", depth,
              "coordinate", "(j-1728)/(1728*79^2)" if depth == 2 else "(j-s)/79")
    assert all(e == 1 for _, e in factors)
    return ss


def primitive_root(q):
    n = q - 1
    factors = set()
    for r in range(2, isqrt(n) + 1):
        while n % r == 0:
            factors.add(r)
            n //= r
    if n > 1:
        factors.add(n)
    return next(g for g in range(2, q)
                if all(pow(g, (q - 1) // r, q) != 1 for r in factors))


def unit_coefficients(p=P):
    t = nmod_poly([0, 1], p)
    z = t + 1
    e = {}
    for i in range(1, p // 2 + 1):
        a = (z ** i - 1) // t
        e[i] = (a * a * pow(i, -2, p)).mul_low(
            z.pow_trunc(p + 1 - i, p - 1), p - 1)
        assert e[i][0] == 1
    c = {}
    for k in range(2, p - 1, 2):
        d = p - 1 - k
        r = nmod_poly([1], p)
        for i, a in e.items():
            r = r.mul_low(a.pow_trunc(pow(i, k, p), p - 1), p - 1)
        assert r.truncate(d) == 1
        c[k] = int(r[d])
        if not c[k]:
            assert r == 1
    return c


def bernoulli_channel(p=P):
    b = nmod_poly([pow(factorial(i + 1), -1, p)
                   for i in range(p - 1)], p).inverse_series_trunc(p - 1)
    return {d: int(b[d]) * factorial(d) % p
            for d in range(2, p - 1, 2)}


def h_readings(q):
    assert (q - 1) % P == 0
    g = primitive_root(q)
    z = next(z for z in range(2, q) if pow(z, P, q) == 1)
    assert pow(z, P, q) == 1 and z != 1
    logs = {pow(z, i, q): i for i in range(P)}
    eta = [0]
    for i in I:
        v = (1 - pow(z, i, q)) * (1 - pow(z, -i, q)) % q
        eta.append(logs[pow(v, (q - 1) // P, q)])
    h = {k: sum(eta[i] * pow(i, k, P) for i in I) % P for k in KEYS}
    h_cusp = {2 * k: sum(eta[i] * pow(i, 2 * k, P) for i in I) % P
              for k in KEYS}
    return g, z, h, h_cusp


def audit_tate_channels():
    m = 3
    nu = 3
    terms = [(x * x - nu * y * y,
              m * (m - 1) // 2 * x - P * (m * x // P) * (m * x // P - 1) // 2
              - (m * x // P) * (m * x % P))
             for x in range(P) for y in range(P)]
    vanishing = [k for k in KEYS
                 if sum(w * pow(v, k, P) for v, w in terms) % P == 0]
    multipliers = {k: (pow(m, -2 * k, P) - m * m) % P for k in KEYS}
    usable = [k for k in vanishing if multipliers[k]]
    assert vanishing == list(KEYS)
    assert usable == list(range(2, 37, 2))
    assert multipliers[38] == 0
    print("TATE_VALUATION_CHANNELS", vanishing)
    print("TATE_MULTIPLIERS", multipliers)
    print("TATE_USABLE_CHANNELS", usable, "k38_multiplier_zero", True)


def audit_units():
    audit_tate_channels()
    c = unit_coefficients()
    b = bernoulli_channel()
    for k in range(2, P - 1, 2):
        d = P - 1 - k
        assert (c[k] * d * factorial(d) + b[d]) % P == 0
    irregular = [d for d, v in b.items() if not v]
    assert not irregular and all(c.values())
    assert KEYS == tuple(range(2, 39, 2))
    assert max(2 * k + 1 for k in KEYS) == 77 < P - 1 == 78
    assert 2 * 40 + 1 == 81 > 78
    print("UNIT_RANGE", KEYS, "count", len(KEYS), "2k+1_max", 77)
    print("BERNOULLI_IRREGULAR_EVEN_INDICES", irregular)
    print("CYCLOTOMIC_LEADING_COEFFICIENTS", c)
    print("BERNOULLI_B_d_MOD79", b)
    ans = {}
    for q in (317, 1423):
        g, z, h, hc = h_readings(q)
        zeros = [k for k, v in h.items() if not v]
        cusp_zeros = [2 * k for k in KEYS if not hc[2 * k]]
        ans[q] = h
        print("H_READINGS", q, "primitive_root", g, "zeta", z, h)
        print("H_ZEROS", q, zeros, "H_2k_CUSP_ZEROS", q, cusp_zeros)
    for k in KEYS:
        if not ans[317][k] or not ans[1423][k]:
            print("CROSS_RULE", "k", k, "H317", ans[317][k],
                  "H1423", ans[1423][k],
                  "R317*H1423=R1423*H317; never divide by zero")
    return ans


def curve_trace(q, a, b):
    return -sum(legendre((x * x + a) * x + b, q) for x in range(q))


@lru_cache(None)
def structure_count(t):
    t %= P
    if t:
        return int(legendre(t * t - 4, P) == -1)
    anti = sum((a * a + b * b - NU) % P == 0
               for a in range(P) for b in range(P))
    assert anti == P + 1 == 80
    return 1 + anti // 2


def models(q, j, g):
    if j == 0:
        return [(0, pow(g, k, q)) for k in range(gcd(6, q - 1))]
    if j == 1728 % q:
        return [(pow(g, k, q), 0) for k in range(gcd(4, q - 1))]
    h = j * pow(1728 - j, -1, q) % q
    return [(3 * h % q, 2 * h % q)]


def audit_twists_at(q, selected):
    g = primitive_root(q)
    observed_path = Path(__file__).resolve().parents[1] / "local79" / f"q{q}.json"
    observed = json.loads(observed_path.read_text(encoding="utf-8")) if observed_path.is_file() else None
    if observed is not None:
        assert observed["complete"] and observed["q"] == q and observed["p"] == P
    stats = Counter()
    special = {}
    cm_rows = {}
    total = 0
    for j in range(q):
        mm = models(q, j, g)
        counts = []
        traces = []
        for a, b in mm:
            assert (1728 * 4 * a ** 3 - (4 * a ** 3 + 27 * b * b) * j) % q == 0
            t = curve_trace(q, a, b)
            assert t * t <= 4 * q and abs(t) < P
            traces.append(t)
            counts.append(structure_count(t))
        fixed = sum(counts)
        assert fixed % len(mm) == 0, (q, j, counts)
        n = fixed // len(mm)
        stats[n] += 1
        total += n
        if observed is not None:
            f = observed["fibers"][str(j)]
            assert f["traces"] == traces and f["cartan_counts"] == counts
            assert f["fixed_count_sum"] == fixed and f["distinct_moduli_points"] == n
        if j in (0, 1728 % q):
            special[j] = (traces, counts, n)
        if j in {CM_J[d] % q for d in selected}:
            cm_rows[j] = (n, traces, counts)
    total += len(I)
    assert structure_count(0) == 41
    print("TWIST_COUNTS", q, "zero_trace_commuting", 1,
          "zero_trace_anticommuting_mod_sign", 40, "total", 41)
    print("SPECIAL_TWISTS", q, special)
    print("FIBER_SIZE_STATISTICS", q, sorted(stats.items()),
          "points_including_39_cusps", total)
    if observed is not None:
        assert observed["counts"]["total_rows"] == total
        assert observed["counts"]["fiber_size_statistics"] == {str(k): v for k, v in sorted(stats.items())}
        assert len(observed["rows"]) == total
        expected_h = h_readings(q)[2]
        assert all(observed["H"][str(k)] == expected_h[k] for k in expected_h if str(k) in observed["H"])
        assert len({tuple(row["raw"]) for row in observed["rows"]}) == total
        print("GOOD_Q_TRACE_METADATA_PASS", q, observed_path)
    for d in selected:
        j = CM_J[d] % q
        print("CM_Q_FIBER", q, d, "jmodq", j, "fiber", cm_rows[j])
    return total


def audit_costs(selected):
    totals = {q: audit_twists_at(q, selected) for q in (317, 1423)}
    bad = 5 * P
    print("COST_BAD_BRANCHES", bad)
    for q in (317, 1423):
        print("COST_Q", q, "j_affine_enumerations", q,
              "legendre_evaluations_generic_trace", q * q,
              "good_rows", totals[q], "raw_good_bad_pairs", totals[q] * bad)
    print("COST_1423_OVER_317_Q2_RATIO_NUM_DEN", 1423 * 1423, 317 * 317)
    print("COST_RAW_TWO_PRIME_TRIPLES", bad * totals[317] * totals[1423])
    print("COST_HASHED_ONE_COLUMN_WORK_PER_Q", {q: totals[q] + bad for q in totals})
    return totals


def optional_bad_shape():
    candidates = [
        Path(__file__).resolve().parents[1] / "local79" / "bad.json",
        Path(__file__).resolve().parents[1] / "local79" / "bad79.json",
    ]
    found = [p for p in candidates if p.is_file()]
    if not found:
        print("LOCAL79_BAD_JSON", "NOT_PRESENT")
        return
    for path in found:
        data = json.loads(path.read_text(encoding="utf-8"))
        if "parameters" in data:
            assert data["p"] == P and data["schema"] == "serre79-bad-v1"
            assert sorted(data["supersingular_roots"]) == sorted(SS)
            parameters = data["parameters"]
            assert set(map(int, data["keys"])).issubset(set(KEYS))
        else:
            parameters = data
        expected = {f"{s},{h}" for s in SS for h in range(P)}
        assert set(parameters) == expected
        for key, row in parameters.items():
            assert set(map(int, row)).issubset(set(KEYS))
            assert all(isinstance(v, int) and 0 <= v < P for v in row.values())
        print("LOCAL79_BAD_JSON_SHAPE_PASS", path, len(parameters),
              "use check_bad79.py for independent value recomputation")


def main():
    global SS
    selected = audit_cm()
    SS = audit_supersingular(selected)
    audit_units()
    audit_costs(selected)
    optional_bad_shape()
    print("VERIFY79_CORE_PASS")


if __name__ == "__main__":
    main()
