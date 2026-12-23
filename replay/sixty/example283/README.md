# A small conditional replay at 283

Run `python -B example.py` in this directory with Python 3.10 or newer and `python-flint` installed. The script reads no data files. It implements the alternative lower bound in the remark at the end of the paper's section on primes from 223 to 283. It also evaluates the four upper bounds using the stated cover inputs. Assertions are required.

## Inputs retained from the marked tables

Take \(J^2=-I\) and coordinates \((\rho_2,\rho_4,\rho_8)\) in \(\mathbf F_{283}\). Assume the following six vectors exhaust the intersection at 1699 and 6793, with cusps included. Assume that at each of 1699, 6793 and 9623 the only preimages of each vector are the indicated marked CM reductions, one per relevant twist class. The Python dictionary `hits` records the first residue and the fibre signatures in this order. Ordinary entries list traces. An entry of the form `A59` identifies an anticommuting axis in a trace-zero table, with a basis-dependent index. A row at generic \(j\) represents both quadratic twists. At \(1728\) the script checks the full quartic twist quotient.

| Vector | \(j\bmod1699\) | Discriminant | Total charge, rounded |
|---|---:|---:|---:|
| (170,79,237) | 29 | −4 | 2707.959930 |
| (43,8,197) | 23 | −7 | 5331.231807 |
| (268,88,7) | 1212 | −11 | 4202.728789 |
| (121,263,50) | 365 | −16 | 3442.397070 |
| (198,99,113) | 834 | −28 | 2541.747640 |
| (271,175,85) | 1250 | −163 | 1641.741776 |

The six rational CM references have inert \(p\), hence carry global markings up to sign. Their distinct first residues identify their vectors. With the assumed fibre uniqueness and compatibility of specialization, each surviving marking therefore carries the corresponding commuting order. For ordinary traces the script checks \(4q-t^2=Dc^2\) with \(p\nmid c\). This numerical equality alone would not certify that the full order acts.

For the last row also assume the following unique marked preimages, recorded in `more`. All three primes have order three modulo 283. At 521 the pair \((\rho_2,\rho_8)=(271,85)\) forces \(j=232\) and supplies \(\rho_{14}=31\). This enables the pair \((\rho_2,\rho_{14})=(271,31)\) at 1087, forcing \(j=7\). At 1459 the original pair forces \(j=365\). The script evaluates the unit exponents over the cubic fields and checks that the eighth denominator vanishes at 1087. It never divides there by the eighth exponent.

## Computation and scope

The script checks class identification, unit denominators, the main cusp exclusions, traces by point counts and the coordinate transfer above. It recomputes W20 and its dual, the reserve over primes from 5 to 282, the scalar sums, both real errors and the four costs with 220-bit ball arithmetic. The three spectral \((u,C,f)\) inputs in `cap` are assumed intervals. Each sextic intercept receives an additional 2.4. The three ranges for \(d\) meet at 10 and 14. The largest cost is below 1583.596873 and each slope is positive.

For each place count \(y>0,\ u\equiv Dy\bmod 2\), with \(2\le n=(u^2+Dy^2)/4\le2048\) and \((n,283q)=1\). Equal norms retain multiplicity. The contribution is \(24\log(q)\sum G(n)/e\). At 1728 use \(e=2\) and deduct \(7G_0\log(q)/5\), counting the twist alternatives only once. Everywhere else here \(e=1\). Every prime used exceeds 283, so the reserve is disjoint. The −163 row has 459, 461, 461, 461, 461 and 459 sign classes in the order 1699, 6793, 9623, 521, 1087, 1459. Its sum exceeds the upper bound by more than 58.1449.

The replay assumes the global unit coordinates and descent, the marked fibre data including exhaustiveness and the new coordinate at 521, the geometric local charge rule, and the diagonal and spectral inequalities in the paper. It does not generate the omitted marked tables, verify their torsion evaluations, or prove the upstream estimates. A successful run certifies the numerical comparison under these assumptions.
