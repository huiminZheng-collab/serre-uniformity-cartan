"""Check the exported interval summaries. Python 3.10+, standard library only."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
# Rational CM j-invariants indexed by the discriminant of the order.
CM = {-3: 0, -4: 1728, -7: -3375, -8: 8000, -11: -32768, -12: 54000,
      -16: 287496, -19: -884736, -27: -12288000, -28: 16581375,
      -43: -884736000, -67: -147197952000, -163: -262537412640768000}
AUX = {
    227: [5449, 5903, 8627, 11351, 12713, 14983, 17707],
    233: [467, 1399, 2797, 6991, 7457, 8389, 9787, 10253, 12583, 13049,
          14447, 22369, 23767, 27961]
}
FILES = ['coverage', 'level227', 'level233', 'comparisons', 'height']


def require(ok, *args):
    if not ok:
        raise ValueError(args)


def unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs), "duplicate JSON key")
    return d


def read(name):
    raw = (HERE / (name + '.json')).read_bytes()
    return json.loads(raw, object_pairs_hook=unique)


def prime(n):
    return type(n) is int and n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def primes(a, b):
    return [n for n in range(a, b) if prime(n)]


def inert(p):
    return {D for D in CM if pow(D, (p-1)//2, p) == p-1}


def ball(s):
    require(s.startswith('[') and s.endswith(']'), "interval format")
    x, r = map(F, s[1:-1].split(' +/- '))
    require(0 <= r < F(1, 100000), "invalid or wide radius", s)
    return x-r, x+r


def overlap(a, b):
    require(max(a[0], b[0]) <= min(a[1], b[1]), "disjoint intervals", a, b)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def compare(lower, upper, margin):
    a, b = lower
    c, d = upper
    require(a > d and margin[0] > 0, "nonpositive separation")
    overlap((a-d, b-c), margin)
    return a-d


def coverage(z):
    require(z['lower'] == 223 and z['upper_exclusive'] == 653, "endpoints")
    stages = [z[k] for k in ('prior', 'stage_67', 'stage_69', 'stage_71')]
    a, b, c, d = stages
    require([len(row) for row in stages] == [63, 67, 69, 71], "stage sizes")
    require(a == primes(263, 653), "prior coverage")
    extra = z['added_239_to_257']
    require(extra == primes(239, 263) and extra + a == b, "stage 67")
    require([223, 229] + b == c and z['omitted_then'] == [227, 233], "stage 69")
    require(sorted(c + z['omitted_then']) == d == primes(223, 653), "stage 71")
    return d


def counts(p, cols):
    qq = [v[0] for v in cols]
    require(qq == sorted(set(qq)), "repeated or unsorted q", p)
    for q, ordinary, marked, cusps in cols:
        require(prime(q) and (q-1) % p == 0, "auxiliary prime", p, q)
        require(cusps == (p-1)//2 and ordinary > 0 and marked > 0, "counts", p, q)
    return sum(sum(row[1:]) for row in cols)


def detailed(p, doc):
    tables = doc['tables']
    require(doc['p'] == p and [v['q'] for v in tables] == AUX[p], "table set", p)
    n = counts(p, [[v[k] for k in ('q', 'ordinary', 'marked', 'cusps')] for v in tables])
    require(n == doc['records'] == {227: 89793, 233: 176050}[p], "record count")
    Ds = inert(p)
    shared = {}
    for t in tables:
        q, c = t['q'], t['channels']
        require(c in ([2, 4, 6], [2, 4, 6, 8]), "channels", q)
        hits = t['hits']
        mult = Counter(h[0] for h in hits)
        require(set(mult) == Ds and dict(mult) == {int(k): v for k, v in t['multiplicity'].items()},
                "CM multiplicities", q)
        signs = {tuple(h[2]) for h in hits}
        require(signs == set(map(tuple, t['signatures'])) and len(signs) == len(t['signatures']) == len(Ds),
                "signature set", q)
        for D, j, signature in hits:
            require(CM[D] % q == j and len(signature) == len(c), "CM hit", q, D)
            for i, r in zip(c, signature):
                require(0 <= r < p and shared.setdefault((D, i), r) == r, "signature mismatch", p, q, D, i)
    rows = {z['D']: z for z in doc['rows']}
    require(set(rows) == Ds and len(rows) == len(doc['rows']), "discriminants", p)
    cap = ball(doc['cap'])
    gaps = {}
    for D, row in rows.items():
        steps = row['steps']
        require([u['q'] for u in steps] == AUX[p], "ledger primes", p, D)
        prev = (F(0), F(0))
        first = None
        for t, step in zip(tables, steps):
            q = step['q']
            channels = t['channels']
            cols = channels if p == 227 else t['columns'][str(D)]
            require(cols == step['columns'] and len(cols) == len(set(cols)) >= 2
                    and set(cols) <= set(channels), "columns", p, q, D)
            # Distinguish the exported signatures on the selected columns.
            projected = {E for E, _, sig in t['hits']
                         if all(sig[channels.index(i)] == shared[D, i] for i in cols)}
            require(projected == {D}, "collision in exported hits", q, D)
            cur = ball(step['cumulative'])
            if p == 227:
                require(step['hit_count'] == t['multiplicity'][str(D)], "multiplicity", q, D)
                overlap(cur, add(prev, ball(step['increment'])))
            require(cur[0] > prev[1], "nonincreasing sum", p, q, D)
            prev = cur
            if first is None:
                if cur[0] > cap[1]:
                    first = q
                    overlap(cur, ball(row['lower']))
                    gaps[D] = compare(cur, cap, ball(row['margin']))
                else:
                    require(cur[1] < cap[0], "unresolved crossing", p, q, D)
        require(first is not None and first == row['first_q'], "first crossing", p, D)
    d = min(gaps, key=gaps.get)
    require(d == {227: -3, 233: -163}[p], "smallest first-crossing gap", p)
    return len(rows)*len(tables), d, gaps[d]


def comparisons(doc):
    require(sorted(map(int, doc)) == [223, 229, 239, 241, 251, 257, 263], "summary levels")
    for key, t in doc.items():
        p = int(key)
        cap = ball(t['cap'])
        if p in (241, 263):
            compare(ball(t['minimum']), cap, ball(t['margin']))
            continue
        if p in (223, 229):
            require(counts(p, t['counts']) == {223: 136871, 229: 187064}[p], "total", p)
        rows = t['rows']
        require(len(rows) == len(inert(p)) and {r[0] for r in rows} == inert(p), "CM set", p)
        for row in rows:
            if p == 229:
                D, base, lower, gap = row
                extra = ball(t['initial']) if D == -163 else (0, 0)
                overlap(add(ball(base), extra), ball(lower))
            else:
                D, lower, gap = row
            compare(ball(lower), cap, ball(gap))


def ln_bounds(n):
    # log(a/b) = 2 atanh((a-b)/(a+b)). Rescale to 1 <= a/b <= 2.
    def series(a, b):
        t = F(a-b, a+b)
        require(0 <= t <= F(1, 3), "log range")
        v = 2*sum(t**k/k for k in range(1, 41, 2))
        return v, v + 2*t**41/(41*(1-t*t))
    k = n.bit_length() - 1
    a, b = series(2, 1)
    c, d = series(n, 1 << k)
    return k*a+c, k*b+d


def height(h):
    require(sorted(map(int, h['fixed'])) == primes(397, 653), "fixed-prime scan")
    for key, t in h['fixed'].items():
        p, q = int(key), t['q_min']
        require(prime(q) and q % p in (1, p-1), "denominator prime", p)
        first = next(u for r in range(p-1, q+1, p) for u in (r, r+2) if prime(u))
        require(q == first, "first denominator prime", p)
        lo, hi = ln_bounds(q)
        floor = ball(t['floor'])
        overlap(floor, (p*lo, p*hi))
        require(ball(t['upper'])[1] < min(p*lo, floor[0]), "denominator bound", p)
        require(len(t['integer_margins']) == 2 and len(t['fractional_margins']) == 3, "branches")
        for x in t['integer_margins'] + t['fractional_margins'] + [t['minimum_fractional_slope'], t['integer_slope']]:
            require(ball(x)[0] > 0, "sign", p)
    require(sorted(map(int, h['diagonal'])) == primes(337, 367), "diagonal levels")
    for margins in h['diagonal'].values():
        require(len(margins) == 3 and all(ball(v)[0] > 0 for v in margins), "diagonal test")


def main():
    doc = {f: read(f) for f in FILES}
    levels = coverage(doc['coverage'])
    print(f"Coverage: {len(levels)} primes in [223, 653), checked as an exact union")
    for p in (227, 233):
        checks, d, gap = detailed(p, doc[f'level{p}'])
        print(f"p={p}: {checks} ledger entries, tightest first crossing at D={d}, gap > {int(gap)}")
    comparisons(doc['comparisons'])
    height(doc['height'])
    remaining = set(levels) - {227, 233} - set(map(int, doc['comparisons']))
    for estimates in doc['height'].values():
        remaining -= set(map(int, estimates))
    print("Coverage only:", *sorted(remaining))
    if sys.argv[1:] == ['--self-test']:
        for label, change, check, key in [
            ('missing prime', lambda x: x['stage_71'].pop(), coverage, 'coverage'),
            ('duplicate prime', lambda x: x['stage_71'].append(223), coverage, 'coverage'),
            ('wrong column', lambda x: x['rows'][0]['steps'][0].update(columns=[2]), lambda x: detailed(233, x), 'level233'),
            ('bad margin', lambda x: x['rows'][0].update(margin='[-1 +/- 0]'), lambda x: detailed(227, x), 'level227'),
        ]:
            item = deepcopy(doc[key])
            change(item)
            try:
                check(item)
            except ValueError:
                continue
            raise ValueError('negative control accepted: ' + label)
        print("Four negative controls rejected")
    print('PASS: exported summaries only. Raw tables and upstream theorems were not replayed.')


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--self-test']):
        raise SystemExit('Usage: python -B interval/verify.py [--self-test]')
    main()
