# Sixty prime levels in the non-split Cartan problem

This extract accompanies the [English working paper](../../papers/sixty-primes.pdf). The claims that use geometry, local height data or a transfer of estimates are conditional. Every script operates on the files in this directory or on explicit constants in the script. It does not contact a server. Run with assertions enabled, from the repository root.

## Core calculations

Use Python 3.10 or later. The following commands need only the standard library.

```sh
python -I -B replay/sixty/check.py
python -I -B replay/sixty/units/unitindex.py
python -I -B replay/sixty/low/check.py
python -I -B replay/sixty/middle/positive.py
python -I -B replay/sixty/middle/compare.py
python -I -B replay/sixty/upper/replay.py
```

| Program | What is recomputed | Data taken as input |
|---|---|---|
| `check.py` | Fourier tests at 60 primes, list of 230 inert centres, 280 oriented minors and the first triple at every parameter at 167, 197, 211 | Small unit certificates and residue arrays |
| `units/unitindex.py` | Search for a split rational prime at each level, direct reductions of circular units, matrix determinants | The finite search range and real unit index formula |
| [Low](low/README.md) | The local equations at all 35 primes from 41 through 211, including the two exceptional vertical tests | Supplied reductions of heights and differentials, constrained combinations |
| `middle/positive.py` | Duality, moments, positivity and exponential envelopes by exact Bernstein subdivision | Rational coefficients and the expected subdivisions |
| `middle/compare.py` | At 14 levels, 100 branch bounds, 56 upper bounds and 42 positive slopes | The branch bounds, enclosures for the kernel constants, and the sextic and high-range estimates |
| [Upper](upper/README.md) | Comparisons at six marked and five unmarked prime levels through 359 | Fixed-level extension hypotheses and local data |

The middle test uses fractions throughout. The files in `middle/` give the per-branch lower endpoints in the order of the archived calculations (`branches.json`), the W20 constants (`weights.json`), the sextic rows before the common 2.4 allowance (`six.json`), high-range constants and reference costs (`comparison.json`) and the published upward roundings in thousandths (`printed.json`). The list of endpoints cannot establish the completeness of a fibre. The example below addresses one specific alternative calculation.

## A marked example

With Python and python-flint installed, run

```sh
python -I -B replay/sixty/example283/example.py
```

The [example at 283](example283/README.md) gives a different calculation of the finite lower bounds. Its marked inputs are listed explicitly. It can replace the 283 lower bound, with no addition of the two alternatives.

## Scope

These files record the last arithmetic steps. Reproducing them does not establish the full coverage of marked reductions, identify the correct vertical corrections, prove rank or height assumptions, or verify the geometric and spectral estimates at every requested level. The implication from Wang's Section 12 for primes at least 367 is explained in the paper and is conditional on that proposition. No part of the package is a formal proof of strong Serre uniformity.

The project was directed by Huimin Zheng. The paper and computations were produced primarily by AI, including OpenAI Codex and subagents, with earlier computational contributions using Gemini, Kimi, DeepSeek and WorkBuddy. See the paper for the disclosure.
