"""Intersect complete good-place moduli rows with all bad-place parameters."""
import json
import sys
import traceback
from direct79 import CM, expected_branch
from io79 import ROOT, atomic_json, read_json

if not __debug__:
    raise RuntimeError("run without -O")


def main(q):
    bad = read_json(ROOT / "bad.json")
    good = read_json(ROOT / f"q{q}.json")
    assert good["complete"] and good["q"] == q and bad["parameter_count"] == len(bad["parameters"])
    keys = bad["keys"]
    p = bad["p"]
    H = {int(k): v for k, v in good["H"].items()}
    assert all(H[k] for k in keys), (q, [k for k in keys if not H[k]])
    rho = {int(k): v for k, v in bad["rho"].items()}
    rows = []
    for row in good["rows"]:
        raw = dict(zip(good["K"], row["raw"], strict=True))
        normalized = {k: raw[k] * pow(H[k], -1, p) % p for k in keys}
        rows.append({"row": row["row"], "label": row["label"], "kind": row["kind"],
                     "raw": raw, "normalized": normalized})
    assert len(rows) == len({tuple(r["raw"][k] for k in good["K"]) for r in rows})
    branches = []
    for name, values in bad["parameters"].items():
        gamma = {int(k): v for k, v in values.items()}
        scaled = {k: gamma[k] * rho[k] % p for k in keys}
        branches.append({"branch": name, "gamma": gamma, "scaled": scaled})
    assert len(branches) == len({tuple(b["scaled"][k] for k in keys) for b in branches})
    pairs = [(r["row"], b["branch"]) for r in rows for b in branches]
    rounds = [{"keys": [], "count": len(pairs), "description": "full Cartesian product before readouts"}]
    by_row = {r["row"]: r for r in rows}
    by_branch = {b["branch"]: b for b in branches}
    for k in keys:
        pairs = [(i, name) for i, name in pairs
                 if by_row[i]["normalized"][k] == by_branch[name]["scaled"][k]]
        rounds.append({"keys": keys[:len(rounds)], "count": len(pairs), "pairs": [list(x) for x in pairs]})
        print(q, "through", k, "remaining", len(pairs), flush=True)
    preimages = []
    for i, name in pairs:
        r = by_row[i]
        b = by_branch[name]
        s, h = map(int, name.split(","))
        preimages.append({
            "row": i, "label": r["label"], "kind": r["kind"],
            "bad_branch": [s, h],
            "q_raw": {str(k): r["raw"][k] for k in good["K"]},
            "q_normalized": {str(k): r["normalized"][k] for k in keys},
            "bad_gamma": {str(k): b["gamma"][k] for k in keys},
            "bad_scaled": {str(k): b["scaled"][k] for k in keys},
            "fiber": good["fibers"].get(r["label"]),
        })
    expected = sorted((str(j % q), list(expected_branch(D))) for D, j in CM.items())
    actual = sorted((x["label"], x["bad_branch"]) for x in preimages)
    result = {
        "schema": "serre79-intersections-v1", "complete": True, "q": q,
        "p": p, "keys": keys, "initial_count": len(rows) * len(branches),
        "rounds": rounds, "final_count": len(preimages), "preimages": preimages,
        "expected_cm": {str(D): {"j": j, "q_label": str(j % q), "bad_branch": list(expected_branch(D))}
                        for D, j in sorted(CM.items())},
        "actual_cm_pairs": actual,
        "seven_cm_exactly": actual == expected,
        "scope": "complete local moduli localization; global quadratic-Chabauty closure is separate",
    }
    atomic_json(ROOT / f"q{q}_intersections.json", result)
    print("final", json.dumps(actual), flush=True)
    if actual != expected:
        atomic_json(ROOT / f"failure_q{q}_unexpected_intersection.json", {
            "expected": expected, "actual": actual,
            "meaning": "computed intersection differs from seven CM centers; inspect before any classification claim",
        })
    assert actual == expected, (expected, actual)
    print("SIEVE_OK", q, len(preimages), flush=True)


if __name__ == "__main__":
    try:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 317)
    except BaseException as exc:
        atomic_json(ROOT / "failure_sieve.json", {"error": repr(exc), "traceback": traceback.format_exc(),
                    "meaning": "aborted or unexpected sieve; not a zero intersection"})
        raise
