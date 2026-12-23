# Residue-disc arithmetic

Run `python check.py` with Python 3.10 or later and the standard library. Expected output ends with `PASS 35 levels, 230 centres including the vertical tests at 41 and 61`.

In `discs.json` each level gives the integration prime `q` and rows indexed by positive `D` for discriminant −D. Columns give third-kind values `nu`, linear heights `H` and quadratic heights `Q`. The script applies rows `A` subject to constraints `B`, forms `L = nu - H` and tests every parameter modulo q. It prints a nonzero linear value when Q vanishes or the determinant of the first two equations. The exceptional corrections at 41 and 61 are tested separately.

* At 41–71 and 149 the two equations are already combined. At 89, 97, 101, 109 and 113 only `nu` is already combined.
* `n` and `r` label Hecke indices and angles. At 107 the four columns for U29, U51, 2U2 and 3U3 include the fixed terms and are divided by `scales` to equalise traces.
* At 173 and 179 the extra conditions hold modulo q, with a unit minor for lifting. At 173 both omitted directions are imposed. At 193 the second constraint cancels the common truncation ambiguity.

This checks the final arithmetic conditional on the supplied values, the geometric and height hypotheses, and the complete list of possible corrections. It does not reconstruct the localisation or height data.
