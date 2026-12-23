from pathlib import Path
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt
import hashlib
import json
import os
import sys

from flint import fmpz_mat, fmpz_poly, nmod_mat

if not __debug__:
    raise RuntimeError("Run without -O: assertions are required")

HERE = Path(__file__).resolve().parent
RANK = HERE.parent / "rank79"
LOCAL = HERE.parent / "local79"
CHECKPOINT = HERE / "checkpoint.json"
RESULT = HERE / "results.json"
LOG = HERE / "replay.log"
Q = 317
DIM = 228
AMBIENT = 527
DEGREES = (12, 14, 16)
CM_J = {
    -4: 1728,
    -8: 8000,
    -11: -32768,
    -16: 287496,
    -19: -884736,
    -67: -147197952000,
    -163: -262537412640768000,
}


def atomic_text(path, text):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def atomic_json(path, value):
    atomic_text(path, json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def digest_rows(rows):
    return hashlib.sha256(json.dumps(rows, separators=(",", ":")).encode("ascii")).hexdigest()


def emit(message):
    print(message, flush=True)
    previous = LOG.read_text(encoding="utf-8") if LOG.exists() else ""
    atomic_text(LOG, previous + message + "\n")


def input_hashes():
    paths = [RANK / f"matrix{n}.txt" for n in (0, 2, 3, 7)]
    paths += [RANK / "old79.out", LOCAL / "final_points.json", Path(__file__).resolve()]
    return {str(path.relative_to(HERE.parent.parent)): sha256(path) for path in paths}


@lru_cache(None)
def raw_matrix(n):
    lines = (RANK / f"matrix{n}.txt").read_text(encoding="ascii").splitlines()
    assert len(lines) == 2 and lines[0] == "1"
    matrix = fmpz_mat(json.loads(lines[1].replace("~", ""))).transpose()
    assert matrix.nrows() == matrix.ncols() == AMBIENT
    return matrix


def identity(size, modulus):
    ans = nmod_mat(size, size, modulus)
    for i in range(size):
        ans[i, i] = 1
    return ans


def modular(matrix, modulus):
    return nmod_mat(matrix.tolist(), modulus)


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    pivots = []
    for i in range(rank):
        pivots.append(next(j for j in range(reduced.ncols()) if reduced[i, j]))
    assert len(pivots) == rank
    return pivots


def column_basis(matrix):
    pivots = pivot_columns(matrix)
    return nmod_mat([[row[j] for j in pivots] for row in matrix.tolist()], matrix.modulus()), pivots


def restriction_machine(basis):
    rows = pivot_columns(basis.transpose())
    selected = nmod_mat([basis.tolist()[i] for i in rows], basis.modulus())
    inverse = selected.inv()

    def restrict(operator):
        image = operator * basis
        coordinates = inverse * nmod_mat([image.tolist()[i] for i in rows], basis.modulus())
        assert basis * coordinates == image
        return coordinates

    return rows, restrict


def evaluate_polynomial(operator, coefficients):
    assert coefficients[-1] == 1
    ans = identity(operator.nrows(), operator.modulus())
    for coefficient in reversed(coefficients[:-1]):
        ans = ans * operator + int(coefficient) * identity(operator.nrows(), operator.modulus())
    return ans


def auxiliary_polynomial():
    values = {}
    for line in (RANK / "old79.out").read_text(encoding="ascii").splitlines():
        key, value = line.split(" ", 1)
        values[int(key)] = fmpz_poly(json.loads(value)[::-1])
    x = fmpz_poly([0, 1])
    previous, current = fmpz_poly([2]), x
    for _ in range(2, 79):
        previous, current = current, x * current - 7 * previous
    return values[7] * (current - (1 + 7**78))


def matrix_hash(matrix):
    return digest_rows([[int(x) for x in row] for row in matrix.tolist()])


def hecke_at(modulus):
    emit(f"HECKE begin modulus={modulus}")
    f = modular(raw_matrix(0), modulus)
    t2 = modular(raw_matrix(2), modulus)
    t3 = modular(raw_matrix(3), modulus)
    t7 = modular(raw_matrix(7), modulus)
    one = identity(AMBIENT, modulus)
    assert f * f == one
    assert sum(int(f[i, i]) for i in range(AMBIENT)) % modulus == 19 % modulus
    for operator in (t2, t3, t7):
        assert f * operator == operator * f
        assert t7 * operator == operator * t7
    plus, plus_columns = column_basis(f + one)
    assert plus.ncols() == 273
    _, restrict_plus = restriction_machine(plus)
    projected7 = evaluate_polynomial(restrict_plus(t7), [int(x) for x in auxiliary_polynomial().coeffs()])
    new_source = plus * projected7
    basis, new_columns = column_basis(new_source)
    assert basis.ncols() == DIM
    assert f * basis == basis
    new_rows, restrict = restriction_machine(basis)
    u, v, w = restrict(t2), restrict(t3), restrict(t7)
    assert u * v == v * u and u * w == w * u and v * w == w * v
    eye = identity(DIM, modulus)
    u2 = u * u
    operators = [(u2 - 3 * eye) * v, u * w, u2 * u2 - 7 * u2 + 6 * eye]
    traces = [sum(int(a[i, i]) for i in range(DIM)) % modulus for a in operators]
    vectorized = nmod_mat([[int(x) for x in a.entries()] for a in [eye] + operators], modulus)
    result = {
        "modulus": modulus,
        "ambient_dimension": AMBIENT,
        "fricke_plus_dimension": plus.ncols(),
        "new_dimension": basis.ncols(),
        "fricke_trace_modulus": 19 % modulus,
        "fricke_plus_source_columns": plus_columns,
        "new_source_columns_within_projected_space": new_columns,
        "new_basis_pivot_rows": new_rows,
        "basis_sha256": matrix_hash(basis),
        "operator_names": ["C12", "C14", "C16"],
        "operator_sha256": [matrix_hash(a) for a in operators],
        "operator_ranks": [a.rank() for a in operators],
        "span_with_identity_rank": vectorized.rank(),
        "traces_modulus": traces,
    }
    assert result["span_with_identity_rank"] == 4
    emit(f"HECKE end modulus={modulus} traces={traces} ranks={result['operator_ranks']}")
    return result


def combine_hecke(first, second):
    assert first["modulus"] == 65537 and second["modulus"] == Q
    bound = 24 * DIM
    assert 2 * bound < first["modulus"]
    traces = []
    for large, small in zip(first["traces_modulus"], second["traces_modulus"]):
        value = large if large <= first["modulus"] // 2 else large - first["modulus"]
        assert abs(value) <= bound and value % Q == small
        traces.append(value)
    assert traces == [-23, -67, -60]
    kernel = [[2, 2, -3], [-19, 11, -5]]
    assert all(sum(t * x for t, x in zip(traces, row)) == 0 for row in kernel)
    cross = [
        kernel[0][1] * kernel[1][2] - kernel[0][2] * kernel[1][1],
        kernel[0][2] * kernel[1][0] - kernel[0][0] * kernel[1][2],
        kernel[0][0] * kernel[1][1] - kernel[0][1] * kernel[1][0],
    ]
    assert cross == [-x for x in traces]
    assert gcd(gcd(abs(cross[0]), abs(cross[1])), abs(cross[2])) == 1
    assert nmod_mat(kernel, Q).rank() == 2
    return {
        "degree": 24,
        "dimension": DIM,
        "hecke_trace_absolute_bound": bound,
        "traces": dict(zip(("C12", "C14", "C16"), traces)),
        "fixed_degrees_from_trace": dict(zip(("C12", "C14", "C16"), (2 * (24 - x) for x in traces))),
        "trace_free_kernel_basis": kernel,
        "kernel_cross_product": cross,
        "kernel_saturated_reason": "The trace vector is primitive; its two displayed independent null vectors have cross product equal to the negative trace vector.",
        "moduli": {"65537": first, str(Q): second},
    }


def square_counts(modulus):
    return Counter(x * x % modulus for x in range(modulus))


def curve_trace(a, b, modulus, squares):
    assert (4 * a**3 + 27 * b * b) % modulus != 0
    return modulus - sum(squares[(x**3 + a * x + b) % modulus] for x in range(modulus))


def centers():
    squares = square_counts(Q)
    rows = []
    for d, j_integer in CM_J.items():
        j = j_integer % Q
        if j == 1728 % Q:
            a, b = 1, 0
        else:
            r = j * pow(1728 - j, -1, Q) % Q
            a, b = 3 * r, 2 * r
        assert (1728 * 4 * a**3 - j * (4 * a**3 + 27 * b * b)) % Q == 0
        trace = curve_trace(a, b, Q, squares)
        rows.append({
            "D": d,
            "j_integer": j_integer,
            "j_mod_317": j,
            "model_A_mod_317": a,
            "model_B_mod_317": b,
            "frobenius_trace": trace,
            "reduction": "ordinary" if trace else "supersingular",
        })
    by_d = {row["D"]: row for row in rows}
    assert {d for d, row in by_d.items() if row["reduction"] == "ordinary"} == {-4, -11, -16, -67}
    assert by_d[-8]["j_mod_317"] == by_d[-163]["j_mod_317"] == 75
    assert by_d[-16]["j_mod_317"] != by_d[-4]["j_mod_317"]
    saved = json.loads((LOCAL / "final_points.json").read_text(encoding="utf-8"))
    assert len(saved["points"]) == 7
    assert {row["D"]: row["j_mod_q"] for row in saved["points"]} == {d: row["j_mod_317"] for d, row in by_d.items()}
    generator = next(g for g in range(2, Q) if len({pow(g, i, Q) for i in range(1, Q)}) == Q - 1)
    fourth = {pow(x, 4, Q) for x in range(1, Q)}
    assert len(fourth) == (Q - 1) // 4
    quartic = []
    for exponent in range(4):
        a = pow(generator, exponent, Q)
        quartic.append({
            "exponent": exponent,
            "A": a,
            "B": 0,
            "trace": curve_trace(a, 0, Q, squares),
            "A_fourth_power_coset_representative": exponent,
        })
    assert len({row["A"] for row in quartic}) == 4
    for i, row in enumerate(quartic):
        for j, other in enumerate(quartic):
            if i < j:
                assert row["A"] * pow(other["A"], -1, Q) % Q not in fourth
    iota = next(x for x in range(Q) if x * x % Q == Q - 1)
    assert pow(iota, 2, Q) == Q - 1 and pow(iota, 4, Q) == 1
    return {
        "q": Q,
        "centers": rows,
        "D_minus_4": {
            "j_mod_317": 1728 % Q,
            "geometric_automorphism_group_order": 4,
            "automorphism_iota_mod_317": iota,
            "automorphism_on_y2_equals_x3_plus_Ax": "(x,y) maps to (-x,iota*y); iota^2=-1",
            "quartic_twists": quartic,
            "twist_count": 4,
            "distinct_j_count": 1,
            "interpretation": "Four rational quartic twist models occur in point counts; they are not four distinct CM centers or four j-values.",
        },
    }


def primitive_norms(d):
    epsilon = d % 2
    norms = {n: [] for n in range(2, 17)}
    for y in range(-isqrt(64 // d), isqrt(64 // d) + 1):
        for a in range(-8, 9):
            if (a - epsilon * y) % 2:
                continue
            x = (a - epsilon * y) // 2
            if gcd(x, y) != 1:
                continue
            numerator = a * a + d * y * y
            assert numerator % 4 == 0
            n = numerator // 4
            if 2 <= n <= 16:
                norms[n].append([x, y])
    return {str(n): reps for n, reps in norms.items() if reps}


def no_self_loops():
    reduction_selected = (-4, -8, -11, -16, -19, -67)
    reduction_norm_data = {str(d): primitive_norms(-d) for d in reduction_selected}
    characteristic_norm_data = {str(d): primitive_norms(-d) for d in CM_J}
    assert characteristic_norm_data["-163"] == {}
    present = {n for n in range(2, 17) if any(str(n) in values for values in characteristic_norm_data.values())}
    reduction_present = {n for n in range(2, 17) if any(str(n) in values for values in reduction_norm_data.values())}
    common = sorted(set(range(2, 17)) - present)
    reduction_common = sorted(set(range(2, 17)) - reduction_present)
    assert common == reduction_common == list(DEGREES)
    assert max(8, 19) * 16 < Q
    assert all(gcd(n, Q) == 1 for n in DEGREES)
    return {
        "enumeration": "alpha=x+y*omega, omega=(epsilon+sqrt(-d))/2, 4*N(alpha)=(2*x+epsilon*y)^2+d*y^2, gcd(x,y)=1",
        "characteristic_zero_orders": sorted(CM_J),
        "reduction_selected_orders": list(reduction_selected),
        "primitive_norm_representatives_characteristic_zero": characteristic_norm_data,
        "primitive_norm_representatives_at_317": reduction_norm_data,
        "primitive_norm_union_characteristic_zero": sorted(present),
        "primitive_norm_union_at_317": sorted(reduction_present),
        "common_absent_degrees_2_through_16": common,
        "ordinary_order_argument": {
            "maximal_orders": [-4, -11, -67],
            "conductor_two_order": -16,
            "D_minus_16_excludes_overorder": "294 != 143 mod 317, so reduction at j=294 cannot acquire the Z[i] overorder at j=1728.",
        },
        "supersingular_centralizer_argument": {
            "j_75_order": -8,
            "j_11_order": -19,
            "bound": "For n<=16, a noncommuting alpha would give a reduced discriminant strictly between 0 and at most d*n<=19*16=304, while it must be divisible by 317.",
            "maximum_bound": 304,
            "prime": Q,
        },
        "D_minus_4_units": "Multiplication by any of the four units preserves primitivity and norm, so the extra automorphisms do not alter the absent-norm conclusion.",
        "conclusion": "No cyclic self-isogeny of degree 12, 14, or 16 exists at any of the seven centers, in characteristic zero or after the verified reduction endomorphism-ring analysis at 317.",
    }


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
            forms.append([a, b, c])
            assert b * b - 4 * a * c == -d
    return forms


def legendre_79(discriminant):
    assert discriminant % 79
    value = pow(discriminant % 79, 39, 79)
    assert value in (1, 78)
    return 1 if value == 1 else -1


def cm_contributions(n):
    accepted = []
    excluded_split = []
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
            chi = legendre_79(discriminant)
            forms = reduced_forms(d)
            if t and chi == 1:
                excluded_split.append({"t": t, "f": f, "D": discriminant, "class_number": len(forms)})
                continue
            if t:
                assert chi == -1
                internal, external = 2, 0
            elif chi == -1:
                internal, external = 1, 40
            else:
                internal, external = 0, 39
            assert d not in (3, 4)
            accepted.append({
                "t": t,
                "f": f,
                "D": discriminant,
                "legendre_symbol_at_79": chi,
                "class_number": len(forms),
                "reduced_forms": forms,
                "internal_per_j": internal,
                "external_per_j": external,
                "degree": (internal + external) * len(forms),
            })
    return accepted, excluded_split


def tate_branches(n):
    branches = []
    for a in range(1, n + 1):
        if n % a:
            continue
        e = n // a
        for b in range(e):
            if gcd(gcd(a, b), e) == 1:
                branches.append({"a": a, "b": b, "e": e})
    fixed = [branch for branch in branches if branch["a"] == branch["e"]]
    for branch in fixed:
        exponent = branch["b"] % 4
        branch["bottom_parameter_multiplier"] = ["1", "i", "-1", "-i"][exponent]
        branch["width_79_parameter_multiplier"] = ["1", "i", "-1", "-i"][(79 * exponent) % 4]
        branch["width_79_multiplier_is_one"] = exponent * 79 % 4 == 0
        branch["local_fixed_multiplicity"] = 1
    assert all(not branch["width_79_multiplier_is_one"] for branch in fixed)
    return {"all_cyclic_tate_branches": branches, "fixed_at_infinity": fixed}


def fixed_divisors(hecke):
    output = {}
    expected_cm = {"C12": 94, "C14": 182, "C16": 90}
    for n in DEGREES:
        name = f"C{n}"
        accepted, excluded = cm_contributions(n)
        branches = tate_branches(n)
        cm_degree = sum(row["degree"] for row in accepted)
        cusp_degree = 39 * sum(row["local_fixed_multiplicity"] for row in branches["fixed_at_infinity"])
        assert cm_degree == expected_cm[name]
        assert cm_degree + cusp_degree == hecke["fixed_degrees_from_trace"][name]
        assert len(branches["all_cyclic_tate_branches"]) == 24
        output[name] = {
            "cm_contributions": accepted,
            "excluded_nonzero_trace_split_candidates": excluded,
            "cm_degree": cm_degree,
            "tate": branches,
            "cusp_count": 39,
            "cusp_fixed_branches_per_cusp": len(branches["fixed_at_infinity"]),
            "cusp_degree": cusp_degree,
            "trace_required_total_degree": hecke["fixed_degrees_from_trace"][name],
            "noncuspidal_divisor": {},
        }
        for row in accepted:
            d = row["D"]
            if row["internal_per_j"]:
                output[name]["noncuspidal_divisor"][f"Y_{d}"] = row["internal_per_j"]
            if row["external_per_j"]:
                coefficient = row["external_per_j"] // 39
                output[name]["noncuspidal_divisor"][f"O_{d}"] = coefficient
    assert output["C12"]["cusp_degree"] == output["C14"]["cusp_degree"] == 0
    assert output["C16"]["cusp_degree"] == 78
    assert [(x["a"], x["b"], x["e"]) for x in output["C16"]["tate"]["fixed_at_infinity"]] == [(4, 1, 4), (4, 3, 4)]
    return output


def stage(state, name, function):
    if name in state["stages"]:
        emit(f"CHECKPOINT load {name}")
        return state["stages"][name]
    value = function()
    state["stages"][name] = value
    atomic_json(CHECKPOINT, state)
    emit(f"CHECKPOINT save {name}")
    return value


def main():
    force = "--force" in sys.argv[1:]
    assert set(sys.argv[1:]) <= {"--force"}
    hashes = input_hashes()
    if not force and CHECKPOINT.exists():
        state = json.loads(CHECKPOINT.read_text(encoding="utf-8"))
        if state.get("inputs") != hashes:
            state = {"inputs": hashes, "stages": {}}
    else:
        state = {"inputs": hashes, "stages": {}}
    if force or not LOG.exists():
        atomic_text(LOG, "")
    atomic_json(CHECKPOINT, state)
    first = stage(state, "hecke_65537", lambda: hecke_at(65537))
    second = stage(state, "hecke_317", lambda: hecke_at(Q))
    hecke = stage(state, "hecke_combined", lambda: combine_hecke(first, second))
    center_data = stage(state, "centers", centers)
    loops = stage(state, "no_self_loops", no_self_loops)
    divisors = stage(state, "fixed_divisors", lambda: fixed_divisors(hecke))
    results = {
        "schema": "serre79-independent-correspondences-v1",
        "assertions_enabled": True,
        "inputs_sha256": hashes,
        "hecke": hecke,
        "centers": center_data,
        "no_self_loops": loops,
        "fixed_divisors": divisors,
        "proof_status": {
            "hecke_traces_and_mod_317_action": "verified",
            "trace_free_kernel_basis": "verified",
            "seven_center_j_reductions_and_quartic_twists": "verified",
            "common_cyclic_loop_free_degrees": "verified",
            "F12_and_F14_noncuspidal_fixed_divisors": "verified from primitive CM enumeration, reduced quadratic forms, and Cartan inner/outer counts; totals independently match the Hecke trace bound",
            "F16_noncuspidal_part": "verified: Y_-64 + O_-64 + 2 Y_-55",
            "F16_tate_branch_computation": "verified on the characteristic-zero Tate uniformization: branches (a,b,e)=(4,1,4),(4,3,4), multipliers i,-i, each has multiplicity one in the width-79 coordinate",
            "F16_integral_moduli_and_special_fiber_transport": "unresolved_here",
            "F16_full_divisor": "2*C is required by the Tate calculation and the trace total; final identification on the integral ns-normalizer model remains conditional on the unresolved moduli/transport step",
        },
        "not_computed": "Center Q/L discriminants and closure79 curve construction were outside this replay.",
    }
    atomic_json(RESULT, results)
    emit("FIXED degrees CM=" + str({name: value["cm_degree"] for name, value in divisors.items()}))
    emit("FIXED cusp degrees=" + str({name: value["cusp_degree"] for name, value in divisors.items()}))
    emit("LOOP common absent degrees=" + str(loops["common_absent_degrees_2_through_16"]))
    emit("PASS results.json written; F16 integral moduli/transport remains explicitly unresolved")


if __name__ == "__main__":
    main()
