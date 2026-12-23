"""Complete F_q-points of X_ns^+(79), with atomic resumable j-chunks."""
from collections import Counter
from functools import lru_cache
from math import gcd
from pathlib import Path
from random import Random
import hashlib
import json
import sys
import traceback
from flint import fq_default_ctx
from io79 import ROOT, atomic_json, atomic_text, read_json

if not __debug__:
    raise RuntimeError("Use Python without -O")

p = 79
nu = 3
I = range(1, 40)
M = 3
K = tuple(range(2, (p - 3) // 2, 2))


def phase(x):
    return min(x % p, -x % p)


def mult(m, k):
    return (pow(m, -2 * k, p) - m * m) % p


def check_tate():
    a = [(x * x - nu * y * y,
          M * (M - 1) // 2 * x - p * (M * x // p) * (M * x // p - 1) // 2
          - (M * x // p) * (M * x % p))
         for x in range(p) for y in range(p)]
    good = [k for k in K if sum(w * pow(v, k, p) for v, w in a) % p == 0]
    assert all(k in good and mult(M, k) for k in K)
    return good


@lru_cache(None)
def cartans(t):
    a = []
    for c in I:
        for b in range(p):
            d = (b * b - 4 * nu) * pow(4 * c, -1, p) % p
            for s in (1, -1):
                if ((d - s * c) % p == 0 and (2 * d * t - b - s * b) % p == 0
                        and (c - b * t + d * t * t - s * d) % p == 0):
                    a.append((c, b, d))
    expected = (p + 3) // 2 if not t else int(pow(t * t - 4, 39, p) == 78)
    assert len(a) == expected, (t, len(a), expected)
    return a


@lru_cache(None)
def orbit(t):
    seen = set()
    reps = []
    d = 0
    for i in range(p):
        for j in range(p):
            if not (i or j) or (i, j) in seen:
                continue
            x, y = i, j
            h = 0
            while (x, y) not in seen:
                seen.add((x, y))
                h += 1
                x, y = -y % p, (x + t * y) % p
            if not d:
                d = h
            assert h == d and (x, y) == (i, j)
            reps.append((i, j))
    assert len(seen) == p * p - 1 == d * len(reps)
    assert (not t and d == 4) or (t and 80 % d == 0)
    return d, reps


def points(q, A, B, t, F, z, lg, rng):
    a, b = F(A), F(B)
    d, reps = orbit(t % p)

    def add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        X, Y = Q
        if x == X and y == -Y:
            return None
        m = (3 * x * x + a) / (2 * y) if P == Q else (y - Y) / (x - X)
        xx = m * m - x - X
        return xx, m * (x - xx) - y

    def mul(h, P):
        r = None
        for bit in bin(h)[2:]:
            r = add(r, r)
            if bit == "1":
                r = add(r, P)
        return r

    def miller(P, S):
        D = P
        f = F.one()
        x, y = S
        for bit in bin(p)[3:]:
            f = f * f
            for E in ([D, P] if bit == "1" else [D]):
                R = add(D, E)
                u, v = D
                if R is None:
                    f *= x - u
                else:
                    lam = (3 * u * u + a) / (2 * v) if D == E else (E[1] - v) / (E[0] - u)
                    f *= (y - v - lam * (x - u)) / (x - R[0])
                D = R
        assert D is None and f != 0
        return f

    tr, tr1 = 2, t
    for _ in range(d):
        tr, tr1 = tr1, t * tr1 - q * tr
    co, r = divmod(q**d + 1 - tr, p * p)
    assert r == 0 and co % p, (q, t, d, co % p)
    frob = lambda P: tuple(w.frobenius(1) for w in P)
    for _ in range(300):
        x = F([rng.randrange(q) for _ in range(d)])
        y = (x * x + a) * x + b
        if not y.is_square():
            continue
        P = mul(co, (x, y.sqrt()))
        if P is None:
            continue
        assert mul(p, P) is None
        Q = frob(P)
        assert add(P, frob(Q)) == mul(t % p, Q)
        X = [None]
        for _ in range(1, p):
            X.append(add(X[-1], P))
        if Q not in X:
            break
    else:
        raise RuntimeError("no basis")
    Y = [None] + [frob(U) for U in X[1:]]
    eps = -miller(P, Q) / miller(Q, P)
    e = next(i for i in range(1, p) if F(pow(z, i, q)) == eps)
    values = []
    for i, j in reps:
        x, y = add(X[i], Y[j])
        div = 3 * x**4 + 6 * a * x * x + 12 * b * x - a * a
        assert div == (x - add((x, y), (x, y))[0]) * (2 * y)**2 and div != 0
        values.append((i, j, lg(int(div.norm()))))
    for c, h, k in cartans(t % p):
        work = [0] * 40
        tot = [0] * 40
        for i, j, v in values:
            w = phase(e * (c * i * i + h * i * j + k * j * j))
            work[w] += v
            tot[w] += d
        assert tot == [0] + [2 * (p + 1)] * 39
        yield tuple(sum(work[w] * pow(w, r, p) for w in I) % p for r in K)


def setup(q):
    g = next(j for j in range(2, q) if len({pow(j, i, q) for i in range(q - 1)}) == q - 1)
    z = next(j for j in range(2, q) if pow(j, p, q) == 1)
    logs = {pow(z, i, q): i for i in range(p)}
    assert len(logs) == p
    lg = lambda x: logs[pow(x, (q - 1) // p, q)]
    eta = [0] + [lg((1 - pow(z, i, q)) * (1 - pow(z, -i, q))) for i in I]
    H = {k: sum(eta[i] * pow(i, k, p) for i in I) % p for k in range(2, 2 * p - 1, 2)}
    return g, z, lg, eta, H


def cusp_entries(q, eta, H):
    entries = {}
    for u in I:
        v = tuple(mult(M, k) * pow(-nu * pow(u, -1, p), k, p) * H[2 * k] % p for k in K)
        assert all((sum((eta[phase(M * i)] - M * M * eta[i])
                        * pow(-nu * i * i * pow(u, -1, p), k, p) for i in I) - h) % p == 0
                   for k, h in zip(K, v))
        assert v not in entries
        entries[v] = "c" + str(u)
    return entries


def cartan_type(t):
    r = t % p
    if r == 0:
        return "anticommutative_trace_zero"
    if (r * r - 4) % p == 0:
        return "no_fixed_commutative_ramified"
    if pow(r * r - 4, 39, p) == 1:
        return "no_fixed_commutative_split"
    return "commutative_irreducible"


def tab(q, chunk_size=16):
    assert q in (317, 1423) and q % p == 1
    good = check_tate()
    print("Tate nonvanishing channels", good, flush=True)
    g, z, lg, eta, H = setup(q)
    print("q", q, "primitive root", g, "zeta", z, "H", H, flush=True)
    chunk_dir = ROOT / f"q{q}_chunks"
    chunk_dir.mkdir(exist_ok=True)
    fields = {}
    ch = [0] + [1 if pow(i, (q - 1) // 2, q) == 1 else -1 for i in range(1, q)]
    for start in range(0, q, chunk_size):
        end = min(q, start + chunk_size)
        path = chunk_dir / f"j{start:04d}_{end - 1:04d}.json"
        if path.exists():
            chunk = read_json(path)
            assert chunk["p"] == p and chunk["nu"] == nu and chunk["q"] == q and chunk["K"] == list(K)
            assert chunk["start"] == start and chunk["end"] == end and chunk["complete"]
            print("resume chunk", start, end, len(chunk["entries"]), flush=True)
            continue
        entries = {}
        fibers = {}
        stats = Counter()
        for j in range(start, end):
            if j == 0:
                models = [(0, pow(g, k, q)) for k in range(gcd(6, q - 1))]
            elif j == 1728 % q:
                models = [(pow(g, k, q), 0) for k in range(gcd(4, q - 1))]
            else:
                h = j * pow(1728 - j, -1, q) % q
                models = [(3 * h % q, 2 * h % q)]
            count = 0
            vals = set()
            traces = []
            cartan_counts = []
            torsion_degrees = []
            rng = Random(241215 + q * 1000 + j)
            try:
                for A, B in models:
                    assert (1728 * 4 * A**3 - (4 * A**3 + 27 * B**2) * j) % q == 0
                    t = -sum(ch[(x**3 + A * x + B) % q] for x in range(q))
                    assert t * t <= 4 * q and q + 1 + abs(t) < p * p
                    traces.append(t)
                    n = len(cartans(t % p))
                    cartan_counts.append(n)
                    count += n
                    if not n:
                        torsion_degrees.append(None)
                        continue
                    d, reps = orbit(t % p)
                    torsion_degrees.append(d)
                    if d not in fields:
                        fields[d] = fq_default_ctx(q, d, "z", fq_type="FQ_NMOD")
                    vals.update(points(q, A, B, t, fields[d], z, lg, rng))
                assert len(vals) * len(models) == count, (q, j, len(vals), count, len(models))
                for v in vals:
                    assert v not in entries
                    entries[v] = str(j)
            except BaseException as exc:
                atomic_json(ROOT / f"failure_q{q}_j{j}.json", {
                    "q": q, "j": j, "models": models, "traces": traces,
                    "cartan_counts": cartan_counts, "error": repr(exc),
                    "traceback": traceback.format_exc(),
                    "meaning": "aborted computation; not an empty intersection",
                })
                raise
            fibers[str(j)] = {
                "models": [list(x) for x in models],
                "traces": traces,
                "q_status": ["supersingular" if t == 0 else "ordinary" for t in traces],
                "cartan_types": [cartan_type(t) for t in traces],
                "cartan_counts": cartan_counts,
                "torsion_degrees": torsion_degrees,
                "fixed_count_sum": count,
                "distinct_moduli_points": len(vals),
                "twist_count": len(models),
            }
            stats[len(vals)] += 1
            if j in (0, 1728 % q):
                print("exceptional j", j, "fixed sum", count, "twists", len(models), "distinct", len(vals), flush=True)
            print("j", j, "points", len(vals), "trace", traces, flush=True)
        body = [[label, list(v)] for v, label in sorted(entries.items())]
        chunk = {
            "p": p, "nu": nu, "q": q, "m": M, "K": list(K),
            "start": start, "end": end, "complete": True,
            "entries": body, "fibers": fibers,
            "fiber_size_statistics": {str(k): v for k, v in sorted(stats.items())},
        }
        atomic_json(path, chunk)
        print("saved chunk", start, end, len(body), flush=True)
    entries = {}
    fibers = {}
    stats = Counter()
    for start in range(0, q, chunk_size):
        end = min(q, start + chunk_size)
        chunk = read_json(chunk_dir / f"j{start:04d}_{end - 1:04d}.json")
        for fiber in chunk["fibers"].values():
            fiber["cartan_types"] = [cartan_type(t) for t in fiber["traces"]]
            fiber["cartan_counts"] = [len(cartans(t % p)) for t in fiber["traces"]]
        fibers.update(chunk["fibers"])
        for size, number in chunk["fiber_size_statistics"].items():
            stats[int(size)] += number
        for label, values in chunk["entries"]:
            v = tuple(values)
            assert v not in entries
            entries[v] = label
    cusps = cusp_entries(q, eta, H)
    for v, label in cusps.items():
        assert v not in entries
        entries[v] = label
    ordered = sorted(entries.items())
    lines = [" ".join([label] + list(map(str, v))) for v, label in ordered]
    table_path = ROOT / f"table{q}.txt"
    atomic_text(table_path, "\n".join(lines) + "\n")
    rows = [{"row": i + 1, "label": label, "kind": "cusp" if label.startswith("c") else "point",
             "raw": list(v)} for i, (v, label) in enumerate(ordered)]
    output = {
        "schema": "serre79-good-v1", "complete": True,
        "p": p, "nu": nu, "q": q, "m": M, "K": list(K),
        "primitive_root": g, "zeta": z,
        "H": {str(k): H[k] for k in K},
        "tate_nonvanishing_channels": good,
        "rows": rows, "fibers": fibers,
        "counts": {
            "noncuspidal_moduli_points": len(rows) - len(cusps),
            "cusps": len(cusps),
            "total_rows": len(rows),
            "j_fibers": len(fibers),
            "fiber_size_statistics": {str(k): v for k, v in sorted(stats.items())},
            "ordinary_twists": sum(x == "ordinary" for f in fibers.values() for x in f["q_status"]),
            "supersingular_twists": sum(x == "supersingular" for f in fibers.values() for x in f["q_status"]),
            "anticommutative_markings": sum(n for f in fibers.values() for t, n in zip(f["cartan_types"], f["cartan_counts"]) if t == "anticommutative_trace_zero"),
            "commutative_markings": sum(n for f in fibers.values() for t, n in zip(f["cartan_types"], f["cartan_counts"]) if t == "commutative_irreducible"),
        },
        "table_sha256": hashlib.sha256(table_path.read_bytes()).hexdigest(),
    }
    atomic_json(ROOT / f"q{q}.json", output)
    print("COUNTS", json.dumps(output["counts"], sort_keys=True), flush=True)
    print("END", q, flush=True)


if __name__ == "__main__":
    for arg in sys.argv[1:] or ["317"]:
        tab(int(arg))
