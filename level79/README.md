# Level 79 research data and checks

**Historical snapshot.** For the subsequent seven-disc proof draft, see the [current manuscript](../replay/79/output/serre79_unconditional_review/README.md), [source guide](../replay/79/README.md) and [replay instructions](../REPRODUCING.md#levels-73-and-79). The statement about missing uniqueness below concerns this earlier directory only.

This is a working snapshot of AI-assisted calculations on \(X_{\rm ns}^+(79)\) dated 22 December 2026. Codex produced the two good-prime tables, the relative local test, the small correspondence checks and the outer-packet experiments. Selected inputs and numerical routines come from the project's Kimi workstream. The package contains no human or formal verification of the underlying geometric arguments.

**The finite sieve leaves seven pairs of marked reductions. Uniqueness of a rational point inside each of the seven discs remains unproved in this package.** The calculations do not classify \(X_{\rm ns}^+(79)(\mathbf Q)\) or resolve strong Serre uniformity.

## Quick check

From the repository root, with Python 3.10 or later and assertions enabled, run

~~~sh
python -B level79/check.py
~~~

This read-only check uses the standard library. It checks file hashes, repeats the comparison of both supplied tables and the local label matching, checks primitive norms and fixed-degree arithmetic, verifies the 39 outer labels and their conjugates, and recomputes the saved trace and degree-two transport from the supplied vectors. It does not reconstruct the input tables, calculate the modular-symbol projections, reproduce the high-order jets, or test a complete height argument.

## What the data show

For \(p=79\), use \(\nu=3\) and the roots of unity \(10\bmod317\) and \(8\bmod1423\). Each row in the two psi5 files contains a j-value or cusp identifier followed by 18 entries for the even characters \(2,4,\ldots,36\). The row numbers below start at one. The two tables have 391 and 1085 rows, each including 39 cusps. The comparison of characters 2, 4 and 8 reduces 424235 initial pairs to 5364, then 86, then 7. All 18 characters give the same seven survivors. A second table at 317 uses the third division polynomial, and the scalar change of normalization agrees in all 7038 entries.

|CM discriminant|j at 317|j at 1423|row at 317|row at 1423|label at 79|
|---:|---:|---:|---:|---:|---|
|−4|143|305|202|477|(69,0)|
|−8|75|885|105|690|(21,22)|
|−11|200|1384|216|1068|(17,59)|
|−16|294|50|75|533|(15,5)|
|−19|11|370|46|194|(64,18)|
|−67|84|1193|162|974|(64,28)|
|−163|75|1386|227|428|(17,78)|

The two different rows at \(j=75\bmod317\) illustrate why the full marking matters. For the bad prime, labels79.txt gives \(s,h,G_2,G_4,\ldots,G_{12}\) on 395 model parameters. For \(s\ne69\) use \(j\equiv s+79h\bmod79^2\). For the exceptional invariant use \(j\equiv1728(1+79^2h)\bmod79^3\). The relative calculation uses the second division polynomial and the reference discriminant −67. Matching \(G_4/G_2^2\) and \(G_8/G_2^4\) suffices on the seven rows. Applying this count to arbitrary rational points requires the global modular-unit descent, compatibility of the local character lines with one common scale per point, and the exhaustiveness of the local models, including at 1728.

The common norm test leaves cyclic degrees 12, 14 and 16 in the range 2 through 16. The recorded traces on the projected space are −23, −67 and −60. The fixed-degree totals are 94, 182 and 168. For degree 16 the CM count is 90 and the remaining 78 are assigned to two branches at each cusp. The geometric interpretation and specialization of the branches require a separate argument. The trace calculation relies on the supplied modular-symbol matrices, the choice of projection and the purity bound.

## Optional reconstructions

The following read-only commands use Python 3.12 with python-flint 0.9.0 and NumPy. Run them from the repository root. The last two rebuild the outer packet and require more time and memory.

~~~sh
python -B level79/sieve/alt79.py 317 1423
python -B level79/sieve/relative79.py
python -B level79/sieve/common79.py
python -B level79/inputs/closure79/jmap79.py --check
python -B level79/trials/test_O48.py
python -B level79/trials/replay_O48.py
~~~

The inputs directory contains a selection from the working calculations. Its rank79 subdirectory contains four 527 by 527 modular-symbol matrices and the old-space polynomials. Its closure79 subdirectory supplies the curve basis, modular polynomial, j chart, Hecke data and earlier logarithms. The release adapters read existing data, rebuild short cusp expansions in memory and omit unrelated drivers and caches. Auxiliary files are inputs, not certificates of their own derivation.

## Scope of the experiments

At discriminant −48 the corrected trial varies the Weierstrass coefficients with j, removes the quadratic twist from the differential scale, and pairs each of 39 representatives over \(\mathbf F_{317}[\iota]/(\iota^2-3)\) with its Frobenius conjugate. The 228 trace coordinates are twice the real parts of the sums. A change of torsion basis matches the normalized projective rows, tangent rows and logarithms. Both runs use the same jet and weight routines. The correction is specific to that twist and discriminant.

The transport trial calculates candidate log vectors for \(Y_{-32},Y_{-44},Y_{-64}\) and \(F_{12}\), assuming the proposed inner-marking identities. Only the −23 and −32 reference vectors are retained from the preliminary support file. Old trial vectors for −44 and −64 disagreed with transport and were excluded. The experiment checks the degree convention and the polynomial identities. It leaves the marking identities and the remaining third-kind and local-height calculations to be justified. The packaged outputs are research records and do not establish seven-disc uniqueness.
