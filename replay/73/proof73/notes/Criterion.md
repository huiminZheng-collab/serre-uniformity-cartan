# What is used from the level-71 criterion

This is a verification of the logical reductions in papers/tex/71/criterion.tex. The 73 proof uses the row convention of that file. In this note the characteristic of integration is q, the level prime is p and t is a row of **integer** traces. No statement about the rational points at 71 is a premise.

## Hypotheses

| Item | What has to be proved for 73 | Where it enters |
|---|---|---|
| (i) | Centres exist, every rational point has one complete reduction at 293 on the list, the same geometric component at 73, and an integral parameter. | Localization, Parameters, CM. Neither the invariant alone nor injectivity on a few bad parameters suffices. |
| (ii) | Rank at most 193, two determinant tests, integral self-adjoint splitting and divisibility for missing discs, normalized logarithms spanning, integral divided mixed heights in the same coordinates. | RANK, PHI, local293, HEIGHT and the actual marked-point checks of Correspondences §1. The adjointness acts on the full lattice. It is used before reducing heights. |
| (iii) | Symmetric effective kernel correspondences, integral finite flat specialization at 293, no self-loops there, actual degree and residues of the fixed cycles, cancellation of the other local symbols for the difference. | PHI §2, Correspondences §§2–3, ThirdKind. This is verified for \(2,5,13,20\). |

The dimension of the lattice is the genus. Independently the geometric index in the projective modular group is \(73\cdot72/2=2628\). The subgroup modulo 73 in \(\mathrm{PSL}_2\) is dihedral of order 74, with 37 involutions and no elements of order three. The centralizer of an involution in \(\mathrm{PSL}_2(\mathbf F_{73})\) has size 72, since the two eigenspaces are split and can be exchanged up to sign. All involutions are conjugate. Thus the number of fixed cosets is \(37\cdot72/74=36\), and with 36 cusps the genus is
\(1+2628/12-36/4-36/2=193\).
Using any number of test primes for localization is compatible with the criterion. The zero determinant of \(T_{439}\) at 439 would violate the ordinary test there. Only 293 is used for integration.

## Lattice and mixed matrices

A full-rank reduced logarithm gives surjectivity onto the free dual lattice by Nakayama once its integrality is proved. The rank bound then gives an isomorphism because the formal group has no rational q-primary torsion and the reduction order is prime to q. Thus before any reduction there is a rational q-adic form \(\beta\) on that lattice. For arbitrary lists of g classes define matrices \(V_i\) of normalized logarithms and \(M_{ij}\) of heights divided by q. They satisfy \(M_{ij}=V_i\beta V_j^t\) over \(\mathbf Q_q\). If \(M_{21}\) is invertible then each square factor is invertible, so
\[
 M_{01}M_{21}^{-1}M_{20}=V_0\beta V_0^t .
\]
When \(M_{21},V_0\) are integral with unit determinants and \(M_{01},M_{20}\) integral, this proves integrality and determines the reduction. No inference from a congruence of nonintegral matrices is involved. At 73 all three \(V_i\) already have unit determinant. The stronger spanning proof in HEIGHT §7 yields integrality directly, and each pair suffices.

## Linear algebra after the height identity

Each \(F_i-2C_i(y)\) has degree \(-2t_i\). Only an exact trace-zero combination gives a degree-zero divisor in characteristic zero. On such a combination \(D\), \(\bar\kappa[B_qD]=\bar\kappa[D](I-T_q)\), so dividing the individually computed B-rows by \(I-T_q\) extends the desired functional to all rows. The balanced cusp construction extends the local residue functional as well. Changing either extension by a functional vanishing on the integer kernel does not change the system.

If \(t\ne0\), let \(t^*=t/\gcd(t_i)\). Bézout gives an integral vector pairing to one with \(t^*\), splitting the integral trace-kernel sequence. Hence reduction of the kernel is exactly \((\bar t^*)^\perp\), including when all traces are divisible by q. When \(t=0\) the kernel is everything and we set \(t^*=0\). It follows that the necessary system for a fixed displacement residue u is equivalent to
\[
 L+uQ\in\langle\bar t^*\rangle .
\]
There is some u exactly when \(L\in\langle\bar t^*,Q\rangle\). This is consistency of first-order equations only. A consistent system need not lift to any second point. If it is inconsistent, either one equation is a nonzero constant or two nonconstant equations have distinct roots. In particular no assumption of independence of the trace and quadratic rows is needed for the general criterion. For the chosen triples at 73 their gcd is one and the displayed three-row determinants are units. The integer equations found independently in scripts/finish.py already have zero slope and nonzero constant.

The analytic justification of the scalar equation, especially division before reduction at arbitrary depth, is in Proof73 §4. For example even when \(\tau(z)=q^{100}w\) with w a unit, the linear integral term after division still contributes its constant coefficient, whereas the quadratic height contributes zero modulo q. Testing just nonzero displacement residues would have left that case unanswered.
