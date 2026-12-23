from pathlib import Path
from functools import cache
from math import gcd, isqrt
from fractions import Fraction
from collections import Counter
import hashlib
import itertools
import json
import os
import subprocess

from flint import nmod_poly, nmod_mat

if not __debug__:
    raise RuntimeError("Run without -O: assertions are required")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RANK = ROOT / "rank79"
CLOSURE = ROOT / "closure79"
P = 79
Q = 317
GENUS = 228
LIMIT = 60
CENTERS = (-4, -8, -11, -16, -19, -67, -163)
KNOWN_LOGS = {-4, -8, -11, -16, -19, -67, -163, -23, -32, -44, -64}
RESULT = HERE / "results.json"
CLASS_CACHE = HERE / "class_polynomials.json"
LOG = HERE / "replay.log"


def atomic_text(path, text):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def atomic_json(path, value):
    atomic_text(path, json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n")


def emit(message):
    print(message, flush=True)
    old = LOG.read_text(encoding="utf-8") if LOG.exists() else ""
    atomic_text(LOG, old + message + "\n")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mobius(n):
    factors = set()
    r = 2
    while r * r <= n:
        if n % r == 0:
            if n % (r * r) == 0:
                return 0
            factors.add(r)
            n //= r
        r += 1
    if n > 1:
        factors.add(n)
    return (-1) ** len(factors)


def divisor_sigmas(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def cyclic_data(n):
    terms = []
    degree = 0
    for d in range(1, isqrt(n) + 1):
        if d * d > n:
            break
        if n % (d * d) == 0 and mobius(d):
            terms.append((d, mobius(d)))
            degree += mobius(d) * divisor_sigmas(n // (d * d))
    return terms, degree


def primitive_norms(discriminant, limit):
    d = -discriminant
    epsilon = d % 2
    norms = set()
    for y in range(-isqrt(4 * limit // d), isqrt(4 * limit // d) + 1):
        for a in range(-isqrt(4 * limit), isqrt(4 * limit) + 1):
            if (a - epsilon * y) % 2:
                continue
            x = (a - epsilon * y) // 2
            if gcd(x, y) != 1:
                continue
            numerator = a * a + d * y * y
            assert numerator % 4 == 0
            norm = numerator // 4
            if 2 <= norm <= limit:
                norms.add(norm)
    return norms


@cache
def reduced_forms(d):
    forms = []
    for a in range(1, isqrt(d // 3) + 1):
        for b in range(-a, a + 1):
            if (b * b + d) % (4 * a):
                continue
            c = (b * b + d) // (4 * a)
            if a > c or gcd(gcd(a, b), c) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            assert b * b - 4 * a * c == -d
            forms.append([a, b, c])
    return forms


def legendre_79(discriminant):
    assert discriminant % P
    value = pow(discriminant % P, (P - 1) // 2, P)
    assert value in (1, P - 1)
    return 1 if value == 1 else -1


def tate_data(n):
    all_branches = []
    fixed = []
    for a in range(1, n + 1):
        if n % a:
            continue
        e = n // a
        for b in range(e):
            if gcd(gcd(a, b), e) == 1:
                all_branches.append([a, b, e])
                if a == e:
                    assert a > 1 and gcd(a, b) == 1 and (P * b) % a
                    fixed.append({"a": a, "b": b, "e": e, "multiplier": f"exp(2*pi*i*{b}/{a})", "width_79_multiplier_is_one": False, "local_multiplicity": 1})
    assert len(fixed) == (0 if isqrt(n) ** 2 != n or n == 1 else len([b for b in range(1, isqrt(n) + 1) if gcd(b, isqrt(n)) == 1]))
    return all_branches, fixed


def fixed_enumeration(n, fixed_degree, cyclic_degree):
    grouped = {}
    unsupported = []
    special_moduli = []
    for t in range(isqrt(4 * n - 1) + 1):
        for f in range(1, isqrt(4 * n - t * t) + 1):
            d, remainder = divmod(4 * n - t * t, f * f)
            if remainder or (-d) % 4 not in (0, 1):
                continue
            x_numerator = t - ((-d) % 2) * f
            assert x_numerator % 2 == 0
            if gcd(f, x_numerator // 2) != 1:
                continue
            discriminant = -d
            if discriminant % P == 0:
                unsupported.append({"reason": "ramified_at_79", "D": discriminant, "t": t, "f": f})
                continue
            chi = legendre_79(discriminant)
            if t and chi == 1:
                continue
            forms = reduced_forms(d)
            if t:
                internal, external = 2, 0
            elif chi == -1:
                internal, external = 1, 40
            else:
                internal, external = 0, 39
            if discriminant in (-3, -4):
                unit_order = 6 if discriminant == -3 else 4
                special_moduli.append({"reason": "extra_units", "D": discriminant, "t": t, "f": f, "unit_order": unit_order, "orbit_divisor": unit_order // 2, "coordinate_ramification_required": True})
            for kind, coefficient in (("Y", internal), ("O", external // 39 if external else 0)):
                if not coefficient:
                    continue
                key = (kind, discriminant)
                row = grouped.setdefault(key, {"kind": kind, "D": discriminant, "coefficient": 0, "degree": 0, "class_number": len(forms), "reduced_forms": forms, "sources": []})
                row["coefficient"] += coefficient
                row["degree"] += (internal if kind == "Y" else external) * len(forms)
                row["sources"].append({"t": t, "f": f, "chi_79": chi, "internal_per_j": internal, "external_per_j": external})
    all_branches, fixed_cusps = tate_data(n)
    assert len(all_branches) == cyclic_degree
    terms = sorted(grouped.values(), key=lambda row: (row["kind"], row["D"]))
    for row in terms:
        orbit_divisor = 3 if row["D"] == -3 else 2 if row["D"] == -4 else 1
        coefficient = Fraction(row["coefficient"], orbit_divisor)
        degree = Fraction(row["degree"], orbit_divisor)
        assert degree.denominator == 1, (n, row["kind"], row["D"], degree)
        row["coefficient"] = str(coefficient)
        row["degree"] = int(degree)
    cm_degree = sum(row["degree"] for row in terms)
    cusp_degree = 39 * len(fixed_cusps)
    reconciled = not unsupported
    if reconciled:
        assert cm_degree + cusp_degree == fixed_degree, (n, cm_degree, cusp_degree, fixed_degree, unsupported)
    return {
        "terms": terms,
        "cm_degree_nominal": cm_degree,
        "cusp_degree": cusp_degree,
        "cusp_fixed_branches": fixed_cusps,
        "cyclic_tate_branch_count": len(all_branches),
        "unsupported": unsupported,
        "special_moduli": special_moduli,
        "degree_reconciled": reconciled,
        "unreconciled_residual": fixed_degree - cm_degree - cusp_degree,
    }


def trace_table(limit):
    source = json.loads((RANK / "integral79.json").read_text(encoding="ascii"))
    primes = (65537, 131071, Q)
    residues = {}
    for modulus in primes:
        poly_p = nmod_poly([x % modulus for x in source["P"]], modulus)
        assert poly_p.degree() == GENUS
        elementary = [0] * (GENUS + 1)
        for k in range(1, GENUS + 1):
            elementary[k] = int(poly_p[GENUS - k]) % modulus
        powers = [GENUS % modulus]
        for m in range(1, GENUS):
            value = m * elementary[m]
            for k in range(1, m):
                value += elementary[k] * powers[m - k]
            powers.append((-value) % modulus)
        unit, derivative_inverse, _ = poly_p.derivative().xgcd(poly_p)
        assert unit == 1, ("T7 is not squarefree at projection modulus", modulus)
        operators = {1: nmod_poly([1], modulus)}
        for n in range(2, limit + 1):
            least = next(r for r in range(2, n + 1) if n % r == 0)
            if n == least:
                operators[n] = nmod_poly([x % modulus for x in source["T"][str(n)]], modulus) * derivative_inverse % poly_p
            else:
                k = n // least
                value = operators[least] * operators[k]
                if k % least == 0:
                    value -= least * operators[k // least]
                operators[n] = value % poly_p
        traces = {}
        polynomials = {}
        for n in range(2, limit + 1):
            terms, _ = cyclic_data(n)
            polynomial = nmod_poly([0], modulus)
            for d, mu in terms:
                polynomial += mu * operators[n // (d * d)]
            polynomial %= poly_p
            polynomials[n] = [int(polynomial[i]) for i in range(GENUS)]
            traces[n] = sum(int(polynomial[i]) * powers[i] for i in range(GENUS)) % modulus
        residues[modulus] = {"traces": traces, "polynomials": polynomials}
    answer = {}
    for n in range(2, limit + 1):
        _, degree = cyclic_data(n)
        bound = GENUS * degree
        modulus, remainder = 1, 0
        for prime in primes:
            value = residues[prime]["traces"][n]
            inverse = pow(modulus, -1, prime)
            remainder += modulus * ((value - remainder) * inverse % prime)
            modulus *= prime
        trace = remainder if remainder <= modulus // 2 else remainder - modulus
        assert abs(trace) <= bound and 2 * bound < 65537 * 131071, (n, trace, bound, residues[Q]["traces"][n])
        assert all(trace % prime == residues[prime]["traces"][n] for prime in primes)
        answer[n] = {
            "trace": trace,
            "cyclic_degree": degree,
            "fixed_degree": 2 * (degree - trace),
            "trace_absolute_bound": bound,
            "trace_residues": {str(prime): residues[prime]["traces"][n] for prime in primes},
            "operator_polynomial_317": residues[Q]["polynomials"][n],
        }
    assert [answer[n]["trace"] for n in (12, 14, 16)] == [-23, -67, -60]
    return answer


def class_polynomials(discriminants):
    cached = {}
    if CLASS_CACHE.exists():
        cached = json.loads(CLASS_CACHE.read_text(encoding="utf-8"))
    missing = sorted(set(discriminants) - set(map(int, cached)))
    if missing:
        commands = ["ds=" + str(missing) + ";", "for(k=1,#ds,d=ds[k];H=polclass(d);F=factor(Mod(1,317)*H);R=vector(#F[,1],i,[poldegree(F[i,1]),F[i,2],if(poldegree(F[i,1])==1,lift(-polcoeff(F[i,1],0)/pollead(F[i,1])),-1)]);print(\"CLASS=\",[d,Vec(H),R]));", "quit;"]
        run = subprocess.run(["gp", "-q", "-f", "-s", "256M"], input="\n".join(commands), text=True, capture_output=True, timeout=300)
        assert run.returncode == 0 and "stack overflow" not in run.stderr, run.stderr
        for line in run.stdout.splitlines():
            if line.startswith("CLASS="):
                d, coefficients, factors = json.loads(line.split("=", 1)[1])
                cached[str(d)] = {"coefficients_descending": coefficients, "factors": factors}
        assert all(str(d) in cached for d in missing), ("missing polclass output", [d for d in missing if str(d) not in cached], run.stderr)
        atomic_json(CLASS_CACHE, cached)
    answer = {}
    squares = Counter(x * x % Q for x in range(Q))
    for d in sorted(discriminants):
        row = cached[str(d)]
        factors = row["factors"]
        assert sum(degree * multiplicity for degree, multiplicity, _ in factors) == len(reduced_forms(-d))
        assert all(multiplicity == 1 for _, multiplicity, _ in factors)
        roots = []
        for degree, _, root in factors:
            if degree == 1:
                assert root >= 0
                j = root
                if j == 1728 % Q:
                    a, b = 1, 0
                else:
                    r = j * pow(1728 - j, -1, Q) % Q
                    a, b = 3 * r, 2 * r
                trace = Q - sum(squares[(x**3 + a * x + b) % Q] for x in range(Q))
                roots.append({"j": j, "frobenius_trace": trace, "ordinary": bool(trace)})
        row = dict(row)
        row["linear_roots"] = roots
        row["all_linear"] = all(degree == 1 for degree, _, _ in factors)
        row["ordinary_rational_j"] = bool(roots) and len(roots) == len(factors) and all(root["ordinary"] for root in roots)
        row["nonlinear_class_degree"] = 0 if row["all_linear"] else len(reduced_forms(-d))
        answer[d] = row
    return answer


def support_view(fixed, class_data):
    view = []
    for row in fixed["terms"]:
        d = row["D"]
        poly = class_data[d]
        view.append({
            "kind": row["kind"],
            "D": d,
            "coefficient": row["coefficient"],
            "fixed_degree": row["degree"],
            "class_number": row["class_number"],
            "q_factor_degrees": [[degree, multiplicity] for degree, multiplicity, _ in poly["factors"]],
            "q_linear_roots": poly["linear_roots"],
            "ordinary_rational_j": poly["ordinary_rational_j"],
            "known_log": d in KNOWN_LOGS and row["kind"] == "Y",
            "outer_unresolved": row["kind"] == "O",
            "extra_units": d in (-3, -4),
        })
    return view


def cost_for(terms, fixed_degrees, cusp_degrees):
    by_d = {}
    for row in terms:
        by_d.setdefault((row["kind"], row["D"]), row)
    outer = sorted({d for (kind, d), _ in by_d.items() if kind == "O"})
    extra_units = sorted({d for (kind, d), row in by_d.items() if row["extra_units"]})
    outer_nonlinear = sorted({d for (kind, d), row in by_d.items() if kind == "O" and any(degree > 1 for degree, _ in row["q_factor_degrees"])})
    outer_nonlinear_degree = sum(next(row["class_number"] for (kind, dd), row in by_d.items() if kind == "O" and dd == d) for d in outer_nonlinear)
    outer_linear_ordinary = sorted({d for (kind, d), row in by_d.items() if kind == "O" and row["ordinary_rational_j"]})
    new_nonlinear = sorted({d for (kind, d), row in by_d.items() if kind == "Y" and not row["known_log"] and not row["q_factor_degrees"] == [[1, 1]] * row["class_number"]})
    new_nonlinear = [d for d in new_nonlinear if any(degree > 1 for degree, _ in next(row["q_factor_degrees"] for (kind, dd), row in by_d.items() if kind == "Y" and dd == d))]
    new_nonordinary = []
    new_ordinary = []
    known = []
    for (kind, d), row in by_d.items():
        if kind != "Y":
            continue
        if row["known_log"]:
            known.append(d)
        elif row["q_factor_degrees"] == [[1, 1]] * row["class_number"]:
            (new_ordinary if row["ordinary_rational_j"] else new_nonordinary).append(d)
    new_nonlinear_degree = sum(next(row["class_number"] for (kind, dd), row in by_d.items() if kind == "Y" and dd == d) for d in new_nonlinear)
    new_nonordinary_degree = sum(next(row["class_number"] for (kind, dd), row in by_d.items() if kind == "Y" and dd == d) for d in new_nonordinary)
    new_ordinary_degree = sum(next(row["class_number"] for (kind, dd), row in by_d.items() if kind == "Y" and dd == d) for d in new_ordinary)
    all_j_linear = all(degree == 1 for row in by_d.values() for degree, _ in row["q_factor_degrees"])
    return {
        "all_j_linear": all_j_linear,
        "outer_discriminants": outer,
        "outer_nonlinear_discriminants": outer_nonlinear,
        "outer_nonlinear_class_degree": outer_nonlinear_degree,
        "outer_linear_ordinary_discriminants": outer_linear_ordinary,
        "extra_unit_discriminants": extra_units,
        "new_nonlinear_discriminants": new_nonlinear,
        "new_nonlinear_class_degree": new_nonlinear_degree,
        "new_nonordinary_linear_discriminants": sorted(new_nonordinary),
        "new_nonordinary_linear_class_degree": new_nonordinary_degree,
        "new_ordinary_rational_discriminants": sorted(new_ordinary),
        "new_ordinary_rational_class_degree": new_ordinary_degree,
        "known_log_discriminants": sorted(known),
        "cusp_degree_sum": sum(cusp_degrees),
        "fixed_degree_sum": sum(fixed_degrees),
        "lexicographic_cost": [len(outer), outer_nonlinear_degree, len(extra_units), new_nonlinear_degree, new_nonordinary_degree, new_ordinary_degree, sum(cusp_degrees), sum(fixed_degrees)],
    }


def operator_rank(candidates, triple):
    identity = [0] * GENUS
    identity[0] = 1
    vectors = [identity] + [candidates[n]["operator_polynomial_317"] for n in triple]
    return nmod_mat(vectors, Q).rank()


def triple_analysis(rows):
    metric_names = ["outer_count", "outer_nonlinear_degree", "extra_unit_count", "new_nonlinear_degree", "new_nonordinary_degree", "new_ordinary_degree", "cusp_degree", "fixed_degree"]

    def metrics(row):
        cost = row["cost"]
        return (len(cost["outer_discriminants"]), cost["outer_nonlinear_class_degree"], len(cost["extra_unit_discriminants"]), cost["new_nonlinear_class_degree"], cost["new_nonordinary_linear_class_degree"], cost["new_ordinary_rational_class_degree"], cost["cusp_degree_sum"], cost["fixed_degree_sum"])

    minima = {}
    for i, name in enumerate(metric_names):
        best = min((metrics(row)[i] for row in rows), default=None)
        minima[name] = {"minimum": best, "attained_by": [row["n"] for row in rows if metrics(row)[i] == best][:8]}
    frontier = []
    for row in sorted(rows, key=lambda item: (metrics(item), item["n"])):
        current = metrics(row)
        if any(all(a <= b for a, b in zip(other, current)) for other, _ in frontier):
            continue
        frontier = [(other, item) for other, item in frontier if not all(a <= b for a, b in zip(current, other))]
        frontier.append((current, row))
    required = {}
    for n in (2, 3, 4, 6, 12):
        selected = next((row for row in rows if n in row["n"]), None)
        if selected:
            required[str(n)] = selected
    zero_new = [row for row in rows if row["cost"]["new_nonlinear_class_degree"] == 0]
    zero_outer = [row for row in rows if row["cost"]["outer_nonlinear_class_degree"] == 0]
    both_zero = [row for row in rows if row["cost"]["all_j_linear"]]
    special_key = lambda row: (len(row["cost"]["extra_unit_discriminants"]), row["cost"]["new_nonordinary_linear_class_degree"], row["cost"]["cusp_degree_sum"], row["cost"]["fixed_degree_sum"], row["n"])
    zero_new.sort(key=lambda row: (row["cost"]["outer_nonlinear_class_degree"],) + special_key(row))
    zero_outer.sort(key=lambda row: (row["cost"]["new_nonlinear_class_degree"],) + special_key(row))
    both_zero.sort(key=special_key)
    return {"metric_minima": minima, "pareto_front": [row for _, row in frontier[:16]], "pareto_count": len(frontier), "best_containing_n": required, "best_zero_new_nonlinear": zero_new[:6], "best_zero_outer_nonlinear": zero_outer[:6], "best_all_j_linear": both_zero[:6]}


def main():
    atomic_text(LOG, "")
    source_paths = [RANK / "integral79.json", CLOSURE / "known_support_logs.json", Path(__file__).resolve()]
    loop_free = {d: sorted(set(range(2, LIMIT + 1)) - primitive_norms(d, LIMIT)) for d in CENTERS}
    common = sorted(set.intersection(*(set(loop_free[d]) for d in CENTERS)))
    emit(f"LOOP_FREE common through {LIMIT}: {common}")
    traces = trace_table(LIMIT)
    candidates = {}
    all_discriminants = set()
    for n in range(2, LIMIT + 1):
        if n % P == 0 or n % Q == 0:
            continue
        fixed = fixed_enumeration(n, traces[n]["fixed_degree"], traces[n]["cyclic_degree"])
        candidates[n] = {**traces[n], "fixed": fixed}
        all_discriminants.update(row["D"] for row in fixed["terms"])
    class_data = class_polynomials(all_discriminants)
    emit(f"CLASS_POLYNOMIALS computed/cached for {len(all_discriminants)} discriminants")
    for n, row in candidates.items():
        row["support"] = support_view(row["fixed"], class_data)
        row["cost_single"] = cost_for(row["support"], [row["fixed_degree"]], [row["fixed"]["cusp_degree"]])
        row["strict_fixed_certificate"] = not row["fixed"]["unsupported"]
        row["failure_reasons"] = sorted({entry["reason"] for entry in row["fixed"]["unsupported"]} | ({"outer_support"} if row["cost_single"]["outer_discriminants"] else set()))
        row["warnings"] = sorted({entry["reason"] for entry in row["fixed"]["special_moduli"]})
    for row in candidates.values():
        row["cusp_degree"] = row["fixed"]["cusp_degree"]
        row["special_moduli"] = row["fixed"]["special_moduli"]
        del row["fixed"]
    triples_by_center = {}
    analysis_by_center = {}
    for center in CENTERS:
        allowed = [n for n in loop_free[center] if n in candidates and candidates[n]["strict_fixed_certificate"]]
        accepted = []
        for triple in itertools.combinations(allowed, 3):
            trace_vector = [candidates[n]["trace"] for n in triple]
            if not any(trace_vector) or operator_rank(candidates, triple) != 4:
                continue
            terms = [row for n in triple for row in candidates[n]["support"]]
            cost = cost_for(terms, [candidates[n]["fixed_degree"] for n in triple], [candidates[n]["cusp_degree"] for n in triple])
            accepted.append({"n": list(triple), "traces": trace_vector, "trace_gcd": gcd(gcd(abs(trace_vector[0]), abs(trace_vector[1])), abs(trace_vector[2])), "trace_free_kernel_rank": 2, "operator_rank_with_identity_317": 4, "cost": cost})
        accepted.sort(key=lambda row: (row["cost"]["lexicographic_cost"], row["n"]))
        triples_by_center[str(center)] = accepted[:8]
        analysis_by_center[str(center)] = triple_analysis(accepted)
        emit(f"TRIPLES D={center} allowed={len(allowed)} ranked={len(accepted)} best={accepted[0]['n'] if accepted else None}")
    public_strict = []
    for triple in itertools.combinations(common, 3):
        if any(n not in candidates or not candidates[n]["strict_fixed_certificate"] for n in triple):
            continue
        trace_vector = [candidates[n]["trace"] for n in triple]
        if not any(trace_vector) or operator_rank(candidates, triple) != 4:
            continue
        terms = [row for n in triple for row in candidates[n]["support"]]
        cost = cost_for(terms, [candidates[n]["fixed_degree"] for n in triple], [candidates[n]["cusp_degree"] for n in triple])
        public_strict.append({"n": list(triple), "traces": trace_vector, "trace_free_kernel_rank": 2, "operator_rank_with_identity_317": 4, "cost": cost})
    public_strict.sort(key=lambda row: (row["cost"]["lexicographic_cost"], row["n"]))
    baseline_terms = [row for n in (12, 14, 16) for row in candidates[n]["support"]]
    baseline = cost_for(baseline_terms, [candidates[n]["fixed_degree"] for n in (12, 14, 16)], [candidates[n]["cusp_degree"] for n in (12, 14, 16)])
    output = {
        "schema": "serre79-alternate-cyclic-correspondences-v1",
        "range": {"n_min": 2, "n_max": LIMIT, "excluded_multiples": [P, Q]},
        "inputs_sha256": {path.name: sha256(path) for path in source_paths},
        "centers": list(CENTERS),
        "loop_free_by_center": loop_free,
        "common_loop_free": common,
        "known_log_discriminants": sorted(KNOWN_LOGS),
        "cost_model": "Lexicographic: outer count, outer nonlinear j class degree, extra-unit count, new non-log nonlinear Y/j class degree, new nonordinary linear class degree, new ordinary-rational class degree, cusp degree sum, fixed degree sum. Known Y supports have zero new-log cost; every O support remains an unresolved outer-log cost.",
        "candidates": candidates,
        "triples_by_center": triples_by_center,
        "triple_analysis_by_center": analysis_by_center,
        "public_strict_triples": public_strict[:12],
        "public_strict_count": len(public_strict),
        "public_analysis": triple_analysis(public_strict),
        "baseline_12_14_16": {"n": [12, 14, 16], "traces": [-23, -67, -60], "cost": baseline},
        "scope_warning": "Class polynomial factors give j-line closed-point degrees. Full Cartan/outer Frobenius orbits and center-specific Q/L determinants are not recomputed. Extra-unit counts are divided by w/2 and flagged for ramified coordinates; 79-ramified discriminants are excluded.",
    }
    atomic_json(RESULT, output)
    emit(f"PUBLIC strict triples={len(public_strict)} baseline cost={baseline['lexicographic_cost']}")
    emit("PASS candidates, costs, failures, and ranked triples written")


if __name__ == "__main__":
    main()
