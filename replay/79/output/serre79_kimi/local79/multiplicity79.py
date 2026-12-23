"""Supersingular polynomial factors and multiplicities at p=79."""
from math import factorial
from flint import nmod_poly as P
from io79 import ROOT, atomic_json
from direct79 import model, supersingular_roots, SPECIAL

if not __debug__:
    raise RuntimeError("run without -O")

p = 79
J = P([0, 1], p)
S = P([], p)
terms = []
for n3 in range(20, 27):
    n1 = 78 - 3 * n3
    n0 = 2 * n3 - 39
    coefficient = factorial(39) * pow(factorial(n3) * factorial(n1) * factorial(n0), -1, p) % p
    term = coefficient * (J - 1728)**n3 * (-3 * J)**n1 * (-2 * J)**n0
    S += term
    terms.append({"x3": n3, "x": n1, "constant": n0, "coefficient": coefficient})
assert S.degree() == 39
for s in range(p):
    if s in (0, SPECIAL):
        continue
    a, b = model(s, 0)
    top = int((P([b, a, 0, 1], p)**39)[78])
    assert int(S(s)) * pow(s - 1728, -39, p) % p == top
unit, factors = S.factor()
records = []
for factor, multiplicity in factors:
    roots = []
    if factor.degree() == 1:
        roots = [-int(factor[0]) * pow(int(factor[1]), -1, p) % p]
    records.append({
        "degree": factor.degree(), "multiplicity": multiplicity,
        "coefficients": list(map(int, factor.coeffs())), "rational_roots": roots,
        "monic": int(factor[factor.degree()]) == 1,
    })
print("raw unit", unit)
for record in records:
    print("raw factor", record)
reduced = S
for _ in range(13):
    reduced, remainder = divmod(reduced, J)
    assert not remainder
for _ in range(19):
    reduced, remainder = divmod(reduced, J - 1728)
    assert not remainder
assert reduced.degree() == 7 and reduced(0) and not reduced(SPECIAL)
reduced_unit, reduced_factors = reduced.factor()
reduced_records = []
for factor, multiplicity in reduced_factors:
    roots = []
    if factor.degree() == 1:
        roots = [-int(factor[0]) * pow(int(factor[1]), -1, p) % p]
    reduced_records.append({"degree": factor.degree(), "multiplicity": multiplicity,
                            "coefficients": list(map(int, factor.coeffs())), "rational_roots": roots})
SS = set(supersingular_roots())
ss_records = [r for r in reduced_records if set(r["rational_roots"]) & SS]
assert {s for r in ss_records for s in r["rational_roots"]} == SS
assert all(r["multiplicity"] == 1 for r in ss_records)
assert all(r["multiplicity"] == 1 for r in reduced_records)
assert sum(r["degree"] * r["multiplicity"] for r in records) == 39
assert sum(r["degree"] * r["multiplicity"] for r in reduced_records) == 7
out = {
    "p": p, "construction": "[x^78]((j-1728)x^3-3jx-2j)^39",
    "degree": S.degree(), "factor_unit": int(unit), "terms": terms,
    "raw_factors": sorted(records, key=lambda r: (r["degree"], r["coefficients"])),
    "removed_factors": {"j": 13, "j-1728": 19},
    "reduced_degree": reduced.degree(), "reduced_unit": int(reduced_unit),
    "reduced_coefficients": list(map(int, reduced.coeffs())),
    "reduced_factors": sorted(reduced_records, key=lambda r: (r["degree"], r["coefficients"])),
    "supersingular_factor_multiplicities": {str(s): 1 for s in sorted(SS)},
    "supersingular_component_degree_sum_including_nonrational": 7,
}
atomic_json(ROOT / "multiplicities.json", out)
print("raw unit", unit)
for record in records:
    print("raw", record)
print("reduced", reduced)
for record in reduced_records:
    print("reduced factor", record)
print("MULTIPLICITY_OK", sorted(SS))
