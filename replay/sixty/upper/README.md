# Conditional comparisons at 293 through 359

Run `python -I -B replay.py` from this directory with Python 3.10 or newer. No packages, network connections or local research files are needed. A failed comparison reports an exception and exits with nonzero status.

The script recomputes the two numerical tables in the section on the diagonal argument. It takes the pole coefficients, the choices of marked reductions and the mathematical transfer hypotheses as inputs. It does not determine the local markings, prove the spectral or intersection estimates, or address primes from 367 onward.

For 293 through 331 the script sums finite norm boxes with multiplicity, debits special centres, and checks the indicated lower and upper bounds separately. The bound on the norm is 1987 (exclusive) at 331. The 307 and 317 boxes have no extra norm cutoff. The other three levels use norms below the square of the level. At 331 the rounded coefficient and loss are 23.17 and 0.51. For 337 through 359 the two widths are used separately for integral and nonintegral invariants. At 337 only, the test at 2 and 3 omits the alternative ruled out by inertia.

Endpoints are integers in units of 10^-80. Products and quotients round outward. The script uses integer square roots, the alternating Machin series for pi and correctly rounded standard-library Decimal logarithms and exponentials widened by one decimal step. Printed intervals round outward again. The checks use the full internal intervals.
