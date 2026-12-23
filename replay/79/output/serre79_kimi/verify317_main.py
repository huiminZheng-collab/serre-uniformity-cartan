from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("enable assertions")
root = Path(__file__).resolve().parent
bad = json.loads((root / "local79/bad.json").read_text(encoding="utf-8"))
good = json.loads((root / "local79/q317.json").read_text(encoding="utf-8"))
p = 79
assert good["complete"] and bad["parameter_count"] == 395
assert good["counts"]["noncuspidal_moduli_points"] == 352 and good["counts"]["cusps"] == 39
assert good["counts"]["total_rows"] == 391
keys = bad["keys"]
H = {int(k): v for k, v in good["H"].items()}
rho = {int(k): v for k, v in bad["rho"].items()}
rows = []
for row in good["rows"]:
    raw = dict(zip(good["K"], row["raw"], strict=True))
    normalized = tuple(raw[k] * pow(H[k], -1, p) % p for k in keys)
    rows.append((row["label"], normalized))
assert len(rows) == 391 and len({v for label, v in rows}) == 391
branches = []
for name, values in bad["parameters"].items():
    gamma = {int(k): v for k, v in values.items()}
    scaled = tuple(gamma[k] * rho[k] % p for k in keys)
    branches.append((name, scaled))
assert len(branches) == len({v for name, v in branches}) == 395
lookup = {v: name for name, v in branches}
survivors = sorted((label, lookup[v]) for label, v in rows if v in lookup)
cm = {
    -4: (1728, (69, 0)),
    -8: (8000, (21, 22)),
    -11: (-32768, (17, 59)),
    -16: (287496, (15, 5)),
    -19: (-884736, (64, 18)),
    -67: (-147197952000, (64, 28)),
    -163: (-262537412640768000, (17, 78)),
}
expected = sorted((str(j % 317), f"{branch[0]},{branch[1]}") for j, branch in cm.values())
assert survivors == expected, (survivors, expected)
print("RAW INDEPENDENT INTERSECTION PASS", "rows", len(rows), "bad parameters", len(branches),
      "initial pairs", len(rows) * len(branches), "final", len(survivors))
cm_lookup = {(str(value[0] % 317), f"{value[1][0]},{value[1][1]}"): d
             for d, value in cm.items()}
for j, branch in survivors:
    D = cm_lookup[(j, branch)]
    print("CM", D, "j mod 317", j, "bad branch", branch)
print("SCOPE localization only; no global uniqueness claim")
