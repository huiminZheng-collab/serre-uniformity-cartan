from pathlib import Path
from fractions import Fraction
from math import gcd, isqrt
from functools import cache
from collections import Counter
import hashlib
import json
import os

from flint import fmpz

if not __debug__:
    raise RuntimeError("Run without -O: assertions are required")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CLOSURE = ROOT / "closure79"
DIRECT = ROOT / "height79"
P = 79
Q = 317
PAIRS = [(-4, -11), (-4, -67), (-11, -67)]
NS = [2, 3, 5]
RESULT = HERE / "results.json"
LOG = HERE / "replay.log"


def atomic_text(path, text):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def emit(message):
    print(message, flush=True)
    old = LOG.read_text(encoding="utf-8") if LOG.exists() else ""
    atomic_text(LOG, old + message + "\n")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mod_fraction(value, modulus=Q):
    assert value.denominator % modulus
    return int(value.numerator * pow(value.denominator, -1, modulus) % modulus)


def fermat_quotient(r):
    assert r % Q
    return ((pow(r, Q - 1, Q * Q) - 1) // Q) % Q


def chi(discriminant, r):
    if r == 2:
        if discriminant % 2 == 0:
            return 0
        residue = discriminant % 8
        assert residue in (1, 5)
        return 1 if residue == 1 else -1
    residue = discriminant % r
    if residue == 0:
        return 0
    value = pow(residue, (r - 1) // 2, r)
    assert value in (1, r - 1)
    return 1 if value == 1 else -1


def valuation(n, r):
    answer = 0
    while n % r == 0:
        n //= r
        answer += 1
    return answer


def content_index(discriminant_product, n, x):
    if discriminant_product % 4 == 1:
        assert (x - n) % 2 == 0
        return (x - n) // 2
    s = isqrt(discriminant_product)
    while discriminant_product % (s * s):
        s -= 1
    squarefree = discriminant_product // (s * s)
    assert s % 2 == 0 and squarefree % 4 in (2, 3) and x % 2 == 0
    assert all(exponent == 1 for _, exponent in fmpz(squarefree).factor())
    return x // 2


def obstruction_data(d1, d2, n, x):
    product_d = d1 * d2
    m = (product_d * n * n - x * x) // 4
    assert m > 0 and 4 * m == product_d * n * n - x * x
    radius_weight = 1
    blocked = []
    factored = 1
    for large_r, large_e in fmpz(m).factor():
        r, e = int(large_r), int(large_e)
        factored *= r**e
        a, b = chi(d1, r), chi(d2, r)
        if a * b == -1:
            assert e % 2 == 0
            radius_weight *= e // 2 + 1
        elif a * b == 0:
            sign = a + b
            assert sign in (-1, 1)
            if sign == 1:
                radius_weight *= e + 1
            elif e % 2:
                blocked.append((r, e))
        else:
            common = valuation(gcd(n, content_index(product_d, n, x)), r)
            assert 2 * common <= e
            exponents = (common, e - common)
            if a == 1:
                radius_weight *= (exponents[0] + 1) * (exponents[1] + 1)
            else:
                blocked.extend((r, exponent) for exponent in exponents if exponent % 2)
    assert factored == m
    assert len(blocked) % 2 == 1, (d1, d2, n, x, blocked)
    return m, radius_weight, blocked


def direct_local(d1, d2, n, bad_place):
    product_d = d1 * d2
    modulus = 4 * P if bad_place else 4 * P * P
    bound = isqrt(product_d * n * n)
    parity = (n * product_d) % 2
    unit_factor = (4 if d1 == -4 else 2) * (4 if d2 == -4 else 2) // 4
    total = Fraction(0)
    prime_totals = {}
    counts = Counter()
    examples = []
    for initial in range(parity, modulus, 2):
        if (product_d * n * n - initial * initial) % modulus:
            continue
        for x in range(initial, bound + 1, modulus):
            if x == 0:
                continue
            m, weight, blocked = obstruction_data(d1, d2, n, x)
            if len(blocked) != 1:
                continue
            r, exponent = blocked[0]
            if bad_place and r != P:
                continue
            assert exponent % 2 == 1
            radius = (exponent + 1) // 2
            if bad_place:
                length = Fraction(radius - 1) + Fraction(1, P - 1)
            else:
                length = Fraction(radius - 1 if r == P else radius)
            if r == Q:
                raise AssertionError(("good-prime obstruction needs the separate integrality argument", d1, d2, n, x))
            contribution = unit_factor * weight * length * fermat_quotient(r)
            total += contribution
            prime_totals[r] = prime_totals.get(r, Fraction(0)) + contribution
            counts[str(r)] += 1
            if len(examples) < 8:
                examples.append({
                    "x": x,
                    "M": m,
                    "obstructed_prime": r,
                    "b": exponent,
                    "R": weight,
                    "unit_factor": unit_factor,
                    "length": str(length),
                    "contribution_mod_317": mod_fraction(contribution),
                })
    return {
        "value_mod_317": mod_fraction(total),
        "value_at_79_mod_317": mod_fraction(prime_totals.get(P, Fraction(0))),
        "obstruction_counts": dict(sorted(counts.items())),
        "examples": examples,
    }


def combine(values):
    assert len(values) == 3
    return (values[0] - 2 * values[1] + values[2]) % Q


def identity():
    return [[int(i == j) for j in range(7)] for i in range(7)]


def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(7)) % Q for j in range(7)] for i in range(7)]


def sm(a, scalar):
    return [[scalar * x % Q for x in row] for row in a]


def add(*matrices):
    return [[sum(m[i][j] for m in matrices) % Q for j in range(7)] for i in range(7)]


def mv(a, v):
    return [sum(a[i][j] * v[j] for j in range(7)) % Q for i in range(7)]


def brandt_data():
    lines = (CLOSURE / "brandt.out").read_text(encoding="ascii").splitlines()
    assert lines[-1] == "DONE"
    weights = json.loads(next(line.split("=", 1)[1] for line in lines if line.startswith("E=")))
    bases = {entry[0]: entry[1] for entry in (json.loads(line.split("=", 1)[1]) for line in lines if line.startswith("BRANDT="))}
    cm = {d: vector for d, vector in (json.loads(line.split("=", 1)[1]) for line in lines if line.startswith("CM="))}
    assert weights == [1, 1, 1, 1, 2, 1, 1]
    assert sum(Fraction(1, w) for w in weights) == Fraction(P - 1, 12)
    for n, matrix in bases.items():
        for i in range(7):
            for j in range(7):
                assert matrix[j][i] * weights[j] == weights[i] * matrix[i][j]
        assert all(sum(matrix[j][i] for j in range(7)) == n + 1 for i in range(7))
    bases[1] = identity()
    bases = {n: sm(matrix, 1) for n, matrix in bases.items()}

    @cache
    def hecke(n):
        if n in bases:
            return bases[n]
        r = next(r for r in (2, 3, 5, Q) if n % r == 0)
        k = n // r
        result = mm(hecke(r), hecke(k))
        if k % r == 0:
            result = add(result, sm(hecke(k // r), -r))
        return result

    bq = hecke(Q)
    shifted = {}
    for d, vector in cm.items():
        shifted[d] = [(Q + 1) * vector[i] - sum(bq[i][j] * vector[j] for j in range(7)) for i in range(7)]
    eye = identity()
    for n in NS:
        left = mm(add(sm(eye, (Q + 1) ** 2), sm(bq, -2 * (Q + 1)), mm(bq, bq)), hecke(n))
        right = add(hecke(n), sm(hecke(n * Q), -2), hecke(n * Q * Q))
        assert left == right
    q79 = fermat_quotient(P)
    factor = q79 * pow(P - 1, -1, Q) % Q
    assert factor == 89 and factor * (P - 1) % Q == q79

    def vertical(d1, d2, n):
        v1, v2 = shifted[d1], shifted[d2]
        image = mv(hecke(n), v2)
        raw = sum(v1[i] * weights[i] * image[i] for i in range(7)) % Q
        return raw * factor % Q

    root_checks = {}
    for d, vector in shifted.items():
        assert sum(vector) % Q == 0
        root_checks[str(d)] = {
            "sum_of_coordinates": sum(vector) % Q,
            "IE_action": "12*u*u^T*E*v-(p-1)*v = -(p-1)*v",
            "eigenvalue": -(P - 1),
        }
    return {
        "weights": weights,
        "CM": {str(d): v for d, v in cm.items()},
        "B2": bases[2],
        "B317_sha256": hashlib.sha256(json.dumps(bases[Q], separators=(",", ":")).encode("ascii")).hexdigest(),
        "B_squared_action_checked_for_n": NS,
        "vertical_factor": factor,
        "q79": q79,
        "root_checks": root_checks,
        "vertical": vertical,
    }


def closure_horizontal():
    answer = {}
    for a, b in PAIRS:
        rows = {}
        for line in (CLOSURE / f"h{-a}_{-b}.out").read_text(encoding="ascii").splitlines():
            n, x, y, z, value = map(int, line.split())
            assert value == (x - 2 * y + z) % Q
            rows[n] = [x, y, z]
        answer[(a, b)] = rows
    return answer


def main():
    atomic_text(LOG, "")
    inputs = [Path(__file__).resolve(), CLOSURE / "brandt.out", CLOSURE / "moments.json"]
    inputs += [CLOSURE / f"h{-a}_{-b}.out" for a, b in PAIRS]
    inputs += [DIRECT / "direct79.py"]
    inputs += [DIRECT / f"h{-a}_{-b}.json" for a, b in PAIRS if (DIRECT / f"h{-a}_{-b}.json").exists()]
    brandt = brandt_data()
    horizontal = closure_horizontal()
    moments = json.loads((CLOSURE / "moments.json").read_text(encoding="ascii"))
    records = []
    for d1, d2 in PAIRS:
        for n in NS:
            triple = [n, n * Q, n * Q * Q]
            horizontal_details = [direct_local(d1, d2, m, False) for m in triple]
            direct_h = [row["value_mod_317"] for row in horizontal_details]
            horizontal_79 = [row["value_at_79_mod_317"] for row in horizontal_details]
            bad_details = [direct_local(d1, d2, m, True) for m in triple]
            direct_full_79 = [row["value_mod_317"] for row in bad_details]
            direct_v = [(full - horizontal) % Q for full, horizontal in zip(direct_full_79, horizontal_79)]
            direct_total = [(h + v) % Q for h, v in zip(direct_h, direct_v)]
            brandt_vertical = brandt["vertical"](d1, d2, n)
            closure_h = horizontal[(d1, d2)][n]
            saved = DIRECT / f"h{-d1}_{-d2}.json"
            original_direct = None
            if saved.exists():
                original_direct = json.loads(saved.read_text(encoding="ascii"))["rows"][str(n)]
                assert direct_total == original_direct
            record = {
                "D1": d1,
                "D2": d2,
                "n": n,
                "triple": triple,
                "direct_horizontal_A": direct_h,
                "direct_horizontal_79_A": horizontal_79,
                "direct_full_79_g1_A": direct_full_79,
                "direct_vertical_correction_A": direct_v,
                "direct_total_A": direct_total,
                "direct_horizontal_B2": combine(direct_h),
                "direct_full_79_g1_B2": combine(direct_full_79),
                "direct_vertical_correction_B2": combine(direct_v),
                "direct_total_B2": combine(direct_total),
                "brandt_vertical_B2": brandt_vertical,
                "closure_horizontal_B2": combine(closure_h),
                "closure_total_B2": moments[f"{-d1}_{-d2}"]["h"][str(n)],
                "original_direct_total_A": original_direct,
                "bad_place_examples": [{"n": m, **details} for m, details in zip(triple, bad_details)],
            }
            assert record["direct_horizontal_B2"] == record["closure_horizontal_B2"]
            assert record["direct_vertical_correction_B2"] == record["brandt_vertical_B2"]
            assert record["direct_total_B2"] == record["closure_total_B2"]
            assert (record["closure_horizontal_B2"] + record["brandt_vertical_B2"]) % Q == record["closure_total_B2"]
            records.append(record)
            emit(f"PASS pair=({d1},{d2}) n={n} horizontal={record['direct_horizontal_B2']} vertical={record['direct_vertical_correction_B2']} total={record['direct_total_B2']}")
    minimal = next(row for row in records if row["D1"] == -4 and row["D2"] == -11 and row["n"] == 2)
    assert minimal["direct_full_79_g1_A"] == [0, 58, 130]
    assert minimal["direct_horizontal_79_A"] == [0, 0, 250]
    assert minimal["direct_vertical_correction_A"] == [0, 58, 197]
    assert minimal["direct_vertical_correction_B2"] == minimal["brandt_vertical_B2"] == 81
    assert minimal["direct_total_A"] == [0, 58, 102]
    assert minimal["direct_total_B2"] == minimal["closure_total_B2"] == 303
    output = {
        "schema": "serre79-height-normalization-review-v1",
        "source": "Jaswal arXiv:2611.25183v1 Theorem 1.3, Sections 8 and 12, especially Proposition 12.7",
        "inputs_sha256": {path.name: sha256(path) for path in inputs},
        "convention": {
            "level": P,
            "good_prime": Q,
            "A(n)": "w1*w2/8 times the full signed-x local sum; positive-x code uses w1*w2/4",
            "height_B2": "A(n)-2*A(317*n)+A(317^2*n), using log_317(v)=-317*q_317(v) modulo 317^2 and p^{-1}h",
            "g1": "g1(r)=r-1+1/78; in particular g1(1)=1/78",
            "vertical_correction": "V(n)=G_79(n)-H_79(n), where G_79 is the full bad-place g1 sum and H_79 is the r=79 subsum already in the horizontal term; A(n)=H(n)+V(n)",
            "E_weights": "E_i=|Aut(A_i)/{+-1}| on the supersingular special fiber; these are distinct from the CM unit numbers w1,w2 in w1*w2/8",
            "brandt": "v(D)=((317+1)I-B_317)CM(D), vertical=v1^T*E*T_n*v2*q79/78; self-adjointness makes this the same B^2*T_n combination",
        },
        "brandt_audit": {k: v for k, v in brandt.items() if k != "vertical"},
        "records": records,
        "minimal_example": minimal,
        "conclusion": {
            "status": "no_normalization_discrepancy_in_the_audited_minimal_cases",
            "comparison_error": "A single direct A(n) or its bad-place summand is not comparable to closure's B-squared Hecke combination. Compare A(n)-2A(317n)+A(317^2n) component by component.",
            "horizontal": "All nine audited triples agree with Horizontal79.cs/Even79.cs.",
            "vertical": "All nine audited vertical corrections (full 79-place g1 sum minus the horizontal 79 subterm) agree with the E-weighted Brandt pairing, including the +1/78 root length and signs.",
            "determinant": "det(beta)=176 and three-way internal consistency were not used as evidence of correctness.",
            "scope": "Nine small indices across three pairs, each with its 317 and 317^2 multiples; no full table was rebuilt.",
        },
    }
    atomic_text(RESULT, json.dumps(output, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    emit("PASS all 27 indices (54 horizontal/79 sums) and 9 Brandt/closure comparisons")
    emit("CONCLUSION the reported discrepancy compared A(n) with the B-squared combination; normalized quantities agree in all audited cases")


if __name__ == "__main__":
    main()
