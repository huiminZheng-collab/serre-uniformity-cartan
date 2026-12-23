# Level 73 · Proof and supporting calculations

The theorem and its proof come first. Parts 2–11 supply the lemmas and computations. Part 12 is independent of the theorem. Part 13 gives the evidence index and dependencies. Relative file links assume the saved directory layout.

1. [Rational points of the nonsplit Cartan normalizer curve of level 73](#part-1)
2. [What is used from the level-71 criterion](#part-2)
3. [Complete localization at level 73](#part-3)
4. [A check of the component parameter by lifting unramified points](#part-4)
5. [Rank and Hecke algebra at level 73](#part-5)
6. [Exact CM and unmarked isogeny checks at 293](#part-6)
7. [A certificate for the modular polynomial, CM supports and logarithm weights](#part-7)
8. [Markings, cyclic correspondences, residues and bad-place cancellation](#part-8)
9. [The geometry behind the 293-adic logarithm rows at level 73](#part-9)
10. [Mixed cyclotomic heights at level 73](#part-10)
11. [Third-kind normalization and a finite certificate at 293](#part-11)
12. [What transfers to level 79](#part-12)
13. [Evidence and replay guide](#part-13)

---

<a id="part-1"></a>

# Rational points of the nonsplit Cartan normalizer curve of level 73

*A computer-assisted proof note and audit of revision e713c3ff48163c4f59357b260868720b4204297b*

## Result and scope

**Theorem.** On \(X=X_{\rm ns}^{+}(73)\) the set \(X(\mathbf Q)\) consists of the five internal CM points of discriminants \(-7,-11,-28,-43,-163\). In particular the mod-73 image of a non-CM elliptic curve over \(\mathbf Q\) is not contained in a conjugate of the nonsplit Cartan normalizer.

This note gives an argument using the literature results specified below and finite arithmetic certificates. It is a research proof relying in particular on results in two preprints, with no claim of formal verification or external peer review. The supporting notes linked in the proof are part of the argument. Their dependencies on one another are made explicit here. The numerical conclusions from the supplied research notes are not premises of the theorem. The archived data include *witnesses* for equations and comparison values. The checks below identify the geometric objects, test the equations against independent constructions, and justify why the solutions suffice. The [evidence index](#part-13) distinguishes witnesses from the external theorems. There is no use of Wang, a uniform upper bound for the exceptional primes, or a general BSD conjecture.

Let \(p=73\) be the level, \(q=293\) the integration prime, \(J=\operatorname{Jac} X\) and \(g=193\). For a negative discriminant D, \(Y_D\) denotes the sum of the inner markings of all ideal classes whenever the level is inert. For a rational centre \(y_D\) there is one such class. The five centres have the following invariants and simultaneous local labels. The two good columns are complete point indices in the newly constructed tables, one-based. In the last column \(s=j\bmod73\) is represented between 0 and 72 and \(h=(j-s)/73\bmod73\).

|D| \(j(y_D)\) |293|439| \((s,h)\) |
|---|---:|---:|---:|---:|
|−7|−3375|193|190|(56,26)|
|−11|−32768|243|500|(9,62)|
|−28|16581375|125|38|(9,39)|
|−43|−884736000|195|180|(56,7)|
|−163|−262537412640768000|91|767|(9,46)|

## 1. Rational centres and localization

The class polynomials in [CM.md](#part-6) prove the asserted invariants and class counts. The action of the CM order on 73-torsion gives a nonsplit quadratic field stable under Galois, so the five points exist. The [localization proof](#part-3) shows every rational point has one of the five simultaneous labels. We recall the necessary chain.

* The cusps form one orbit of length 36. In the regular normal crossings model at 73 an unramified section must meet one of the six multiplicity-one components. The two fixed by Frobenius lie over \(9,56\). The function \((j-s)/73\) is a parameter on their smooth opens. In particular \(j=0,1728\) are excluded over \(\mathbf Q\).
* A marking is a sign class of trace-zero endomorphisms squaring to 5. In a basis of pairing \(\zeta^e\) the intrinsic sign label of v is \([e\det(v,J_0v)]\) with \(J_0\) the marking. Weighted products of third division polynomial values with zero-sum exponent lifts of the k-th powers of these labels, \(k=2,4,\ldots,34\), define Kummer classes of character \(\omega^{-k}\). They are represented by units in \(\mathbf Q(\zeta_{73})^+\). This uses the Tate leading term at poles of j, the sum of the exponents to handle coordinate changes and vertical factors, and Miller's real class-number theorem. The nontrivial character spaces of units modulo 73rd powers are one-dimensional.
* The independent tables have 472 and 784 distinct coarse points. This includes cusps and the twist-orbit calculation at the elliptic invariants. The cyclotomic unit readings at 293 are all nonzero. At 439 only the reading at 14 vanishes. Cross multiplication forces the corresponding raw symbol at 439 to vanish. The pair counts after \(14,2,4\) are 6136, 86, 5. The five centres occupy the five pairs.
* At 73 the leading formal torsion coordinates force the same multiplication Cartan. A logarithmic derivative in \(\mathbf F_{73^2}[w]/w^{5328}\) compares each global character with the reference point of discriminant −43. One common norm scaling applies to all k. The two independent good-to-bad tests leave the five labels in the table. The supplied unscaled coefficient claim is false at the reference point. Its exact repair, a factor \(B(s)^k\) absorbed by the norm scaling, is given in the localization proof. The unscaled test by itself proves the conclusion.

Together the complete good reduction and the bad component establish hypothesis (i) of the proposed level-71 criterion. We check the criterion directly below. At q the five invariants \(141,48,212,61,88\) avoid 0 and 1728. Away from 0 and 1728, adding the prime-to-q level on the open modular curve is étale, with scalar automorphisms acting trivially. Thus \(\tau=j-j(y)\) is an integral parameter on the entire residue disc of y.

The [component parameter supplement](#part-4) also derives the inverse-coordinate assertion by unramified lifting. It separates a multiplicity issue in HLLMP v2 for elliptic j, which arises in the [level-79 test](#part-12) and cannot occur on a supersingular arm at 73.

## 2. The arithmetic lattice and the height

Write \(L=H^0(\mathcal X,\Omega^1)\) at q and use rows in \(L^\vee\), with right action of Hecke operators. Set
\[
 B_q=q+1-T_q,\qquad \kappa=q^{-1}\log_J,\qquad
 v(A)=\overline{\kappa[B_q A]} .
\]
The last expression applies to rational divisors of any degree since \(B_q\) has degree zero as an operator on degrees.

The [rank proof](#part-5) gives a Hecke-equivariant rational isogeny argument from the permutation characters of \(\mathrm{GL}_2(\mathbf F_{73})\), recovering the positive new part of level \(73^2\). Thus no assumption about the degree of an isogeny being prime to q enters. Independent relative modular symbols, followed by the Fricke and new projections, give dimension 193. The normalized weight-two forms are Fricke positive. For each of 193 real embeddings a directed integer interval calculation gives \(L'(f,1)>0.32657383268775714643\) after subtraction of the tail. Dogra–Le Fourn, Appendix Proposition 7.1, applies at this odd level to every normalized new eigenform in the plus part, giving rank 193.

The characteristic polynomial of \(T=T_5\) is squarefree modulo q. Hence \(\mathcal A=\mathbf Z_q[T]\) is finite étale and each factor of the regular lattice has rank one over the corresponding unramified ring. Its dual has the same property. The integral centralizer equals \(\mathcal A\). Hecke endomorphisms defined over \(\mathbf Q\) act faithfully on the rational tangent space in characteristic zero, and that injection remains injective after extending from \(\mathbf Q\) to \(\mathbf Q_q\). The integral Hecke algebra away from 73 is therefore \(\mathcal A\). The determinants of \(T_q,1-T_q\) reduce to 71 and 195 respectively. By Eichler–Shimura,
\[
 \#J(\mathbf F_q)=\det(B_q\mid L),
\]
so the order is a unit at q. The geometric Hecke matrices are identified independently in [local293.md](#part-9), including a direct Tate-coefficient test of every one of the 211 required mixed-height operators. The Cartier action of \(T_q\) is also verified in 217 rows of cusp coefficients in [ThirdKind.md](#part-11).

These are the hypotheses (M) and (B) used in Jaswal §2. For completeness, the quotient of integral de Rham cohomology by L is the dual lattice, free of rank one over the algebra. Lift a generator and split the sequence Hecke-linearly. Each Hecke generator is self-adjoint for the cup product, so the complement generated by w is isotropic by \(\langle w,tw\rangle=-\langle w,tw\rangle\). Use the resulting Coleman–Gross height h with \(\log_q(q)=0\). Jaswal Lemmas 2.1–2.2 give Hecke compatibility and self-adjointness. We use Proposition 2.6 and Lemma 2.8, including their divisor versions, without requiring a global integrality conclusion from Proposition 2.9 or the special unsaturated block of Theorem 1.2.

The logarithm takes values in \(qL^\vee\) on \(J(\mathbf Q_q)\) by multiplying by the prime-to-q reduction order and using the formal group. There is no rational q-primary torsion since the formal group has none over \(\mathbf Z_q\) for odd q. For \(a=43,31,83\) let \(G_a=[B_qY_{-a}]\). The determinants of the reduced rows of \(T^iG_a,\ 0\le i<193\), are respectively 64, 6 and 180. Thus the rank bound and Nakayama give an isomorphism
\[
 J(\mathbf Q)\otimes\mathbf Z_q\xrightarrow{\ \kappa\ }L^\vee .
\]
Each of the three lists is an integral basis. In particular there is a bilinear form \(\beta\) over \(\mathbf Q_q\) with \(h(P,R)=q\beta(\kappa P,\kappa R)\).

Here are the two independent inputs needed for this assertion and for the integral reduction of the height form.

1. **The log rows.** [Correspondences.md §1](#part-8) verifies the full markings on which the logarithms are evaluated. For the nonordinary packets the endomorphism is recognized by its degree and tangent scalar, or the centre is matched by Kummer readings. [The modular polynomial certificate](#part-7) verifies \(\Phi_{293}\bmod293^2\) by 86,167 Laurent coefficients and symmetry. [The jet computation](#part-9) proves membership of the points by quadratic equations, constructs a fresh j-chart and lifts the points through degree 294. Reindexing by Frobenius on the complete orbit, every quotient of the conjugate source returns to the target disc. In \(\Phi_q(\sigma u,u+X)=X^{294}+\sum b_m X^{294-m}\) one has \(q\mid b_m\). The coefficients of \(\log(1+\sum b_m Z^m)\) are the negative power sums divided by their indices. Terms of logarithmic degree at least two vanish modulo \(q^2\), even at indices divisible by q. The required row is the trace of \(\sum(b_m/q)[X^{m-1}](\omega/dX)\bmod q\). This includes \(m=294\) and counts both members of a quadratic orbit even for rational j. The calculation gives the three unit determinants above and all fixed and centre rows used below.
2. **The mixed heights.** [HEIGHT.md](#part-10) computes \(h(G_a,T_mG_b)/q\) for distinct a,b and 211 nonsquares m. The reductions at q of the two supports are disjoint because of the distinct ordinary CM fields, and both divisors have degree zero on each geometric disc, so the local symbol is in \(q^2\mathbf Z_q\). At other good primes use Jaswal Theorem 1.3(a), with coprime negative fundamental discriminants and inert level prime. At 73 use the unmarked counts and lengths in Lemmas 12.2 and 12.4. The coordinate \((j-\tilde s)/73\) reduces each common unmarked length by one. The independent vertical correction comes from \(M(2D_i+E_i+F_i)=2A-72F_i\) on the full intersection graph. It contributes \(+(138/72)d_a^tS_m d_b=124d_a^tS_m d_b\bmod293\) in geometric coordinates. The calculation recovers the required Brandt action from CM counts. It verifies 1,899 horizontal values and 633 mixed values. Jaswal Theorem 1.3(b) for level prime \(3\bmod4\) is inapplicable.

All these mixed heights divided by q are integral before reduction. The power coordinates of 193 of the 211 operators have determinant 48 modulo q. They span \(\mathcal A\) integrally, so all powers \(T^{i+j}\) are integral combinations of them. Self-adjointness gives integral divided heights on every pair of vectors from two different bases, hence \(\beta\) is integral. The independent reconstruction from each pair gives the same symmetric matrix, determinant 263 modulo q. This proves all of input (ii) without assuming that rank alone implies logarithmic saturation.

## 3. Correspondences and normalized differentials

Use cyclic correspondences \(C_n,\ n=2,5,13,20\). Their degrees are \(3,6,14,36\), their integral traces on L are \(-16,-33,-27,-46\), and the fixed divisors have degrees \(38,78,82,164\). In particular \(C_{20}=T_{20}-T_5=(T_2^2-3I)T_5\) as cycles. [Correspondences.md §§2–3](#part-8) proves finite flat specialization at q, symmetry and the exact labelled fixed divisors, including
\[
 F_{20}=T_2F_5-Y_{-20}-O_{-20}+2Y_{-31}.
\]
In each row below the three chosen correspondences miss the reduced pair \((\bar y,\bar y)\), already after forgetting the marking. At every \(v\ne q\) a symmetric horizontal Cartier closure on the product of smooth opens proves
\[
 i_v(z-y,F_n-C_n(y)-C_n(z))=0
\]
in the degree-zero combinations. The proof cancels vertical coefficients separately on the three restrictions, so it handles the cyclic 20 case and primes dividing the correspondence degree. This is the needed replacement for a squarefree-only argument. It proves input (iii), using the same bad component from §1.

Write \(\nu_n\) for the value divided by \(dj\) of the Cartier-fixed differential with residues \(F_n-2C_n(y)\) balanced by \(2t_n C/36\) at the cusps. In [ThirdKind.md](#part-11) we verify the residue forms by a common-zero calculation and Wronskians, determine their unique regular corrections, and prove the clearing identities for both the images and the full differences. This works even though \(420-36<2g\). For trace-zero combinations it gives the reduction of the normalized third-kind differential on the entire centre disc.

## 4. A scalar contradiction at every depth

Choose an integral row a of trace zero, \(Z=\sum a_n C_n\), \(D_Z=\sum a_n(F_n-2C_n(y))\). The degree is exactly zero. By commutation with \(T_q\) and the unit determinant of \(1-T_q\), the row
\[
 d_Z=\Big(\sum a_n v(F_n)-2v(y)Z\Big)(I-T_q)^{-1}
\]
is \(\overline{\kappa[D_Z]}\). For e the value of the regular basis divided by \(dj\) at \(\bar y\) set
\[
 \nu_Z=\sum a_n\nu_n,\qquad H_Z=e\bar\beta d_Z^t,\qquad
 Q_Z=e\bar\beta(eZ)^t,\qquad L_Z=\nu_Z-H_Z .
\]

Suppose a second rational point z is associated to y. Its parameter satisfies \(\tau(z)=qu\ne0\), since the parameter identifies the disc with \(q\mathbf Z_q\). Put \(P=[z-y]\). The four generic pairs avoid the supports by the nonloop check. With the signs of Jaswal §2 and equation (3.2), additivity of the normalized residue differential and the non-q cancellations give
\[
 \int_y^z\omega_{D_Z}-\int_y^z\omega_{Z(z-y)}
   = h(P,[D_Z])-h(P,ZP).
\]
Indeed the second divisor in the height is \(D_Z-Z(z-y)\). The first differential is integral throughout this disc by Lemma 2.8. The second lies in \(q\mathbf Z_q[[\tau]]\,d\tau\) by Proposition 2.6(a), since the specialization of each image divisor is the same for y and z in every geometric disc and avoids the centre disc. The statement uses degrees per disc with multiplicity.

For a series \(\rho=\sum r_m\tau^m d\tau\) with integral coefficients, the quotient of its primitive from y to z by \(\tau(z)\) reduces to \(r_0\). Indeed \(m v_q(\tau(z))-v_q(m+1)\ge1\) for every \(m\ge1\). In particular \(\kappa P=u(e+qE)\) for an integral row E and any integral lift of e. Divide the identity **in \(\mathbf Q_q\) by \(\tau(z)\) first**, then reduce. Bilinearity and the established integrality of \(\beta\) give the necessary equation
\[
                    L_Z+\bar u Q_Z=0 .
\]
This still applies if \(u\) is divisible by any power of q. There is no division by \(\bar u\).

The independent solve in [finish.py](scripts/finish.py) computes all entries from the traced jets, recovered heights and normalized values. It tests \(t\wedge(\nu-H+\bar u Q)=0\) for every \(\bar u\) before reading the original five-row answer. The integer trace kernel reduces onto the orthogonal hyperplane because the trace rows here have gcd one. In general one divides the trace row by its gcd before reduction, or uses the entire space for a zero trace row. In this instance a single exact integral trace-zero vector per disc suffices.

|D|indices|a| \(\nu_Z\) | \(H_Z\) | \(Q_Z\) | \(L_Z\) | \(\det(t,Q,\nu-H)\) |
|---|---|---|---:|---:|---:|---:|---:|
|−7|5,13,20|17,−77,33|24|265|0|52|236|
|−11|2,13,20|25,38,−31|103|22|0|81|90|
|−28|2,5,20|53,44,−50|122|173|0|242|49|
|−43|2,5,20|8,70,−53|221|210|0|11|275|
|−163|2,5,20|76,90,−91|47|260|0|80|230|

Every equation is a nonzero constant in \(\mathbf F_{293}\). The five known centres therefore exhaust the rational points. If an elliptic curve over \(\mathbf Q\) has mod-73 image in a conjugate of the normalizer, the corresponding Cartan marking is Galois stable and defines a rational point on X. Its invariant must be one of the five CM invariants. Over \(\overline{\mathbf Q}\) the invariant determines the isomorphism class, hence the curve has CM. This proves the theorem.

## Literature status

The primary sources inspected for the nonstandard inputs are Miller [Theorem 1.1](https://arxiv.org/pdf/1407.2373), Edixhoven–Parent [Theorem 3.4 and Figure 6](https://ems.press/content/serial-article-files/48622), Hashimoto et al. [Propositions 5.2.1 and 5.2.9, Corollary 5.2.10](https://arxiv.org/pdf/2608.10919v2), Dogra–Le Fourn [Proposition 7.1](https://arxiv.org/pdf/1906.08751v3), and Jaswal [§§2–3, §5, Theorem 1.3(a), Lemmas 12.2–12.5](https://arxiv.org/pdf/2611.25183v1). The height supplement also checks the underlying statements in Howard–Yang [§2](https://arxiv.org/pdf/1202.6410). These results are cited under their stated hypotheses. We did not reprove the literature theorems. Chen's original paper was unavailable via the attempted DOI. The equivariant isogeny argument here is independent of that citation. Standard background results are named in the supporting notes. No claim of having consulted every historical source is intended.

---

<a id="part-2"></a>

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

---

<a id="part-3"></a>

# Complete localization at level 73

This part is independent of the rank, height and logarithm computations. It proves that every rational point has exactly one of the five triples of complete reductions below. Row numbers are one-based, ordered by the 17 raw symbols in increasing lexicographic order, separately at the two good primes. The comparison files are the two tables of wave 1 at the commit in logs/revision.txt. The computation starts without them.

|CM discriminant| \(j\) |293 row, invariant|439 row, invariant| \(s,h\) at 73|
|---|---:|---:|---:|---:|
|−7|−3375|193, 141|190, 137|56, 26|
|−11|−32768|243, 48|500, 157|9, 62|
|−28|16581375|125, 212|38, 345|9, 39|
|−43|−884736000|195, 61|180, 16|56, 7|
|−163|−262537412640768000|91, 88|767, 9|9, 46|

Here and below \(p=73,\ \nu=5,\ I=\{1,\ldots,36\},\ [a]=\min(a\bmod p,-a\bmod p)\) for \(a\ne0\), and \(k=2,4,\ldots,34\). The five integers are certified by the class polynomial calculation in height/CM.md. In each case 73 is inert, prime to the conductor. The CM action on \(E[p]\) is the quadratic field action, since \(E[p]\) is a rank-one module for the order modulo p. Its normalizer is stable under Galois by functoriality of endomorphisms, so it gives a rational point. Their distinct invariants give five distinct points. We do not need to assume an exhaustive class-number-one list.

## A. The moduli and bad reduction

A geometric point away from the cusps is a curve and a nonsplit Cartan modulo isomorphisms. A Cartan is equivalently a sign pair of trace zero matrices \(J\) with \(J^2=5I_2\). Its algebra is \(\mathbf F_{p^2}\), with two choices of the indicated square root. The normalizer consists of field multiplications and their composites with conjugation. In the model \(x+y\sqrt5\) the norm is \(x^2-5y^2\). In any basis, the form \(\det(v,Jv)\) has discriminant 20 and is this norm after basis adjustment up to scaling and sign. Every form of discriminant 20 occurs since the map from trace zero matrices to quadratic forms is linear bijective and discriminant is minus four times determinant. For ordered torsion basis \(P,Q\) with \(e_p(P,Q)=\zeta^e\), the shell label in fixed pairing \(\zeta\) is
\[
 [e\,\det(v,Jv)].
\]
Indeed the determinant pairing in a frame of pairing \(\zeta\) evaluates to this exponent. The determinant of multiplication by \(a\) is \(N(a)\), and conjugation has determinant −1. Thus the label does not depend on any residual choice. A change of Weil-pairing convention to its inverse has no effect.

Cusps in a fixed symplectic component are nonzero vectors up to sign modulo the determinant-one normalizer. The unipotent upper translations are precisely the ambiguity of the partner vector on a Tate curve. The norm-one multiplications are transitive on each nonzero norm fibre, and the determinant-one outer coset exchanges opposite norms. Thus there are 36 cusps, of width 73 because the normalizer contains no element of order p. Equivalently one can use the class of the value of the labelled form on the root-of-unity generator of the Tate curve. Galois of cyclotomic exponent \(d\) permutes these classes by a power \(d^{\pm1}\) (acting on the transported marking and evaluating at a fixed root gives \(d^{-1}\)). This follows by transporting the pairing, then replacing \(\zeta^d\) by \(\zeta\) on the Tate line, giving factors \(d,d^{-2}\). The action is transitive. There is no rational cusp, and all cusps are rational at \(r\equiv1\bmod73\).

We use Edixhoven–Parent, *Regular models of modular curves in prime level over* \(\mathbf Z_p^{\rm ur}\), Doc. Math. 29 (2024), Theorem 3.4 and Figure 6, and Hashimoto–Lido–Lombardo–Mascot–Parent (HLLMP), arXiv:2608.10919v2, Proposition 5.2.1, Proposition 5.2.9 and Corollary 5.2.10. Statements checked in the texts under height/. For \(p=73\equiv1\bmod12\), the central multiplicity is 36 and the extra ordinary arm has multiplicities 24 and 12. Each nonexceptional supersingular arm has multiplicities 74, 37 and 1. The Hasse invariant test for \(y^2=x^3+ax+b\) is the coefficient of \(x^{72}\) in the 36th power of the cubic, by applying Cartier to \(dx/y\). At 0 and 1728 this is nonzero. Substituting \(a=3j/(1728-j), b=2j/(1728-j)\), the coefficient times \((1728-j)^{18}/j^{12}\) equals
\[
 (j-9)(j+17)(j^2-16j+8)(j^2-5j+9).
\]
Indeed a term with \(x^3\) chosen \(r\) times has \(18\le r\le24\), so this is of degree at most six. The computation verifies it on more than six inputs. Only 9 and 56 are rational roots.

Over the strict unramified base a section meets the total fibre once and therefore meets a smooth point of a unique multiplicity-one component \(F_s\). In this argument one must know what the function j does there. By Proposition 5.2.9 its cuspidal poles meet the central component, and \(j-\tilde s\) has vertical order one on \(F_s\) for any unramified lift of s. Dividing by 73 is regular on the smooth open there, by normality. The corollary identifies the restriction with a degree-one parameter. Hence the only possibilities for a rational section are \(s=9,56\), with \(h=(j-s)/73\bmod73\). This excludes \(j=0,1728\) globally, ordinary reduction and nonintegral j at 73. For all rational points we may thus use the ordinary short equation above in characteristic zero. The geometric automorphisms are scalars, so rationality of the coarse point means the Cartan itself is stable. Quadratic twists act projectively in the same way.

## B. Global descent and specialization

In \(F=\mathbf Q(\zeta_{73})^+\) put
\[
 W_k=\prod_{v\ne0}\psi_3(P_v)^{e_{[N(v)]}},\qquad
 U_k=\prod_{i\in I}((1-\zeta^i)(1-\zeta^{-i}))^{e_i}
\]
in an adapted frame of fixed pairing. The integers \(e_i\equiv i^k\bmod p\) can be chosen of sum zero by the finite-field power sum. Each sign shell has \(2(p+1)=148\) elements. A coordinate change scales the third division polynomial by a common factor of weight eight, which cancels exactly. This follows also from its divisor \([3]^*(O)-9(O)\) and leading Laurent coefficient. None of its factors vanishes on the indicated torsion. The products are invariant under isomorphisms of marked curves.

There is a small descent issue when passing from relabelled exponents to Kummer classes. Write \(S_i\) for the shell products on a fixed rational model. They are in F because the Galois action of determinant \(\pm1\) preserves each sign shell. A Galois element of cyclotomic exponent \(d\) sends \(S_i\) to \(S_{[di]}\). Hence the exponents of \(\sigma W_k/W_k^{d^{-k}}\), using an integer representative for the power, are individually divisible by 73. The root obtained from the \(S_i\) is in F. The same proof works with the cyclotomic factors. Changes of zero-sum lifts have the same property. This proves the character \(\omega^{-k}\) over F itself.

All valuations of \(W_k\) are divisible by p.

* At a potentially good prime away from p, extend to good reduction. The ramification needed is prime to p. For example inertia is finite and acts faithfully through the automorphisms of the special elliptic curve after good reduction, of order at most 24, by the good-reduction criterion on an auxiliary Tate module. Adding the prime-to-residue-characteristic p-level is unramified there. In a generalized Weierstrass model the horizontal divisor of \(\psi_3\) misses the nonzero p-torsion sections on reduction since multiplication by three permutes them. A possible common vertical divisor cancels. This reasoning works also in characteristics two and three. The ramification index permits descent of the divisibility.
* At a pole of j away from p use the Tate curve, up to scalar quadratic twist. Its parameter \(Q\) lies in the base field by the inverse j-series. The mod p inertia on the untwisted curve is unipotent, and lies in the normalizer of order \(2(p^2-1)\), so is trivial. Thus \(p\mid v(Q)\). At a testing prime \(r\equiv1\bmod p\) the entire local untwisted action is unipotent and trivial. In particular \(Q^{1/p}\) lies in the local base field. This stronger conclusion is needed for leading units.

  For \(u=Q^{x/p}\zeta^y,\ 0\le x<p\), take \(\Theta(u)=(1-u)\prod_{n>0}(1-Q^nu)(1-Q^n/u)\). Up to a factor independent of u,
  \[
       \psi_3(u)=u^3\Theta(u^3)/\Theta(u)^9 .
  \]
  Indeed \(\Theta(Qu)=-u^{-1}\Theta(u)\) gives periodicity and the divisor is the required one. Write \(3x=ph+w\), \(0\le w<p\). The order in \(Q^{1/p}\) is \(3x-ph(h-1)/2-hw\). For any cusp the norm in Tate coordinates is an anisotropic quadratic form \(Q_0(x,y)\). Both sums over y of \(Q_0^k\) and \(yQ_0^k\) vanish in \(\mathbf F_p\) since \(2k+1<72\). Omitting the origin does not change them. This kills the total order modulo p, the possible unit of \(Q^{1/p}\) in the leading product, and the root-of-unity powers linear in y. Signs are pth powers. For \(x=0\), the remaining factors are \((1-\zeta^{3y})/(1-\zeta^y)^9\), units away from p. Thus for \(Q_0(0,1)=\pm(-5)/d\) the raw reading is \((3^{-2k}-9)(-5/d)^k H_r(2k)\). Here \(d\in I\) is just a bijective cusp label. In particular a nonintegral j at a testing place remains in the sieve.
* The unique valuation over p is Galois invariant and the character is nontrivial, so this valuation is zero modulo p.

By Miller, arXiv:1407.2373v1, Theorem 1.1, checked in evidence/Miller.pdf, the real field has class number one unconditionally for prime conductor at most 151. Its use here lets us remove a principal pth power from the fractional ideal and obtain a unit representative. Dirichlet's logarithmic embedding identifies the rational unit representation after extension to the reals with the regular representation minus the trivial representation. The characters split over \(\mathbf Z_{73}\) and their idempotents are integral since \(73\nmid36\), so reduction of each nontrivial character lattice is one-dimensional. The torsion \(\{\pm1\}\) makes no contribution. The \(\eta_i=(1-\zeta^i)(1-\zeta^{-i})\) have identical ideal, hence \(U_k\) is a unit.

For \(r=293,439\) use \(z=16,2\), respectively, of order 73. Define \(\lambda\) by \(z^{\lambda(v)}=(v r^{-v_r(v)}\bmod r)^{(r-1)/73}\). Let \(H_r(k)=\lambda(U_k)\), \(R_r(k)=\lambda(W_k)\). For potential good reduction at r the reduction of the weight-zero product is computed on the geometric good curve with the transported marking. The factors are units on that model, the common coordinate scaling cancels, and any two identifications differ by an isomorphism of the marked object. A fixed coarse orbit thus has a well-defined value even if the chosen model is twisted or the reduced invariant is elliptic. Together with the cusp calculation this proves that the local maps used below take values on complete coarse reductions.

## C. Independent exhaustive good tables

For determinant-one Frobenius \(F_r\), the scalar cases would give full rational 73-torsion on a quadratic twist, contradicting \(r+1+2\sqrt r<73^2\). Nontrivial Jordan blocks cannot lie in the normalizer. A nonzero trace forces membership in the Cartan itself, which is unique for an irreducible characteristic polynomial and impossible for a split nonscalar element. At trace zero the eigenvalues are distinct and split since \(-1\) is a square. In an eigenbasis anticommutation gives off-diagonal matrices with entries \(b,5/b\). There are 36 sign classes. This differs from level 71.

At an elliptic invariant let \(A=\mathrm{Aut}(E_{\bar r})\), cyclic of order 4 or 6. On the set of markings the number of Frobenius-stable A-orbits is \(\sum_{a\in A}\#\mathrm{Fix}(aF_r)/|A|\), since within a stable orbit every marking contributes its stabilizer size. Twisted conjugacy classes are cosets of \((r-1)A\) in additive notation, of equal size. The short twists obtained by running over the cyclic quotient of field units by fourth or sixth powers realize these classes. Thus the average over the model list is exact. Every stable orbit occurs, and the computed distinct tuples attain that average, proving injectivity there as well as surjectivity.

The program scripts/tables.cpp counts traces by summing quadratic characters, then solves \(F_rJ=\pm JF_r\) in a basis \(P,F_rP\). For nonzero contributing trace an optional quadratic twist makes the order of Frobenius 37. The irreducible roots are in the norm-one subgroup of order 74, and twisting negates them. For trace zero use degree 4. The field polynomials \(X^n-cX-b\) have triples \((n,c,b)=(37,2,45),(4,1,4)\) at 293 and \((37,1,187),(4,1,1)\) at 439. The program tests \(X^{r^n}=X\) in the quotient and excludes every smaller possible orbit (in degree 4 also all base roots). This certifies irreducibility. A seeded search supplies points, and nonzero p-torsion, independence and the pairing are checked. The pairing uses the functions of divisor \(73(P)-73(O)\), by multiplying the chord divided by the vertical line on a chain ending in \(72+1\). The quotient with P and Q exchanged acquires the usual sign \((-1)^{73}\) from Weil reciprocity, equivalently the sign that makes it a 73rd root of unity. Leading scalar factors agree on the two chains.

The program groups by actual Frobenius orbits of size 37 or 4, pairing opposite orbits only in degree 37. It takes norms of division polynomial values and checks each shell has size 148. It uses \(\psi_3=(x-x(2P))\psi_2^2\), and independently compares the corresponding \(\psi_7\) readings. In general the identity
\[
 \psi_3([m]P)\psi_m(P)^9=\psi_m([3]P)\psi_3(P)^{m^2}
\]
follows from the divisor and Laurent coefficient for \(\psi_{3m}\). Relabelling by scalar m yields \(c_m R^{(3)}=c_3 R^{(m)}\), \(c_m=m^{-2k}-m^2\). Neither 3, 5 nor 7 has a vanishing multiplier in the range. For 2 it vanishes at 8 and 26. Those two columns cannot be recovered by dividing by \(c_2\).

|r|numbers of fibres of sizes 0, 1, 36|stable counts at 0 and 1728|cusps|total|
|---|---|---|---:|---:|
|293|172, 112, 9|36, 0|36|472|
|439|216, 208, 15|0, 36|36|784|

The files evidence/tables.txt and logs/locate.log certify every row, including uniqueness across fibres. All \(H_{293}(k)\) are nonzero, so all \(U_k\) generate the unit lines. The same global exponent must apply at both places. Cross multiply \(R_{293}H_{439}=R_{439}H_{293}\). The sole vanishing \(H_{439}\) is at 14 where \(H_{293}=11\). This forces the 439 reading to vanish and leaves 13 rows. Keeping all multiplicities the pair counts at 14, then 2, then 4 are 6136, 86, 5. Every other column is consistent. The five known rational centres distinguish the five surviving pairs already by their invariants, hence occupy all of them. A rational point has a unique such pair. This says nothing yet about its component at 73.

## D. Bad label without absolute Weil-pairing calibration

Use \(N=p^2-1=5328,\ \pi^N=p\) over the unramified quadratic field. Let \(T=x^{-1/2}\sim-x/y\) at infinity. The odd logarithm L has \(L'=(1+aT^4+bT^6)^{-1/2}\). The rational supersingular reduction has trace zero, so its Frobenius squared is \([-p]\), giving \([p](T)\equiv-T^{p^2}\bmod p\). For \(n<p^2\) the coefficients of L are integral. Indeed in \(L([p]T)=pL(T)\) isolate \(L_n\) with factor \(p-p^n\), for \(2\le n<p^2\). The terms involving already known \(L_i,\ 2\le i<n\), have valuation at least two, and the coefficient of \([p]\) is divisible by p. This also proves \([p](T)/p\equiv L(T)\) in those degrees modulo p.

The series \([p](\pi X)/(p\pi)\) reduces to \(X-X^{p^2}\). Hensel gives all p-torsion, indexed by \(\alpha\in\mathbf F_{p^2}\) with \(T_\alpha/\pi\equiv\alpha\). The leading coordinates are additive. Inertia acts by the full multiplicative group since all Nth roots of unity lie in the unramified quadratic field. A generator has projective order 74, whereas outside the Cartan every normalizer element has projective order two. Hence the attached Cartan equals the multiplication Cartan by the centralizer of this generator. A norm in these coordinates is \(d\alpha^{p+1}\) with the **same** nonzero d for all k.

With \(L_0=L\bmod T^{p^2}\) we have
\[
 L_0(T_\alpha)\equiv T_\alpha^{p^2}/p\equiv[\alpha]\pi\pmod{\pi^{N+1}}
\]
where brackets now denote Teichmüller lift. For the first congruence use the coefficient congruence through degree \(N\), and the fact that all higher coefficients of \([p]\) except the one at \(p^2\) vanish modulo p. For the second, \((1+O(\pi))^{p^2}=1+O(\pi^N)\) by binomial expansion. In \(\mathbf F_{p^2}[w]/w^N\), \(w=\pi\bmod p\), the unit \(T_\alpha/\pi\) is therefore represented by \(G(\alpha w)/w\), G the inverse series of \(L_0\).

Put \(\Psi=3T^{-8}+6aT^{-4}+12bT^{-2}-a^2\) and \(V(w)=w^8\Psi(G(w))/3\). The total valuation cancels by the zero-sum lifts. Up to constants, the reduction of the product is the product of \(V(\alpha w)\) to the indicated shell powers. The ambient field contains the cyclotomic field locally by the Weil pairing. The logarithmic derivative \(w\,d\log/dw\) of units is defined on the quotient since \(w\,d/dw\) preserves the ideal, and kills pth powers. At degree \(m=(p+1)(p-1-k)\), summation gives
\[
 -d^k G_k(s,h),\qquad
 G_k=[T^m]\frac{T\Psi'}{\Psi}(L_0/T)^{-m}.
\]
Indeed the exponent of \(\alpha\) is \(m+(p+1)k=N\), so the sum is \(N=-1\bmod p\). The coefficient identity is the residue change \(w=L_0(T)\) in \(w^{-m}d\log\Psi(G(w))\), first with integral lifts in characteristic zero. The factor \(w^8\) contributes nothing in positive degree. This argument compares actual units. If their quotient is a pth power, its root has valuation zero as well.

For the coefficient computation scripts/locate.py uses \(X=T^2\). It verifies \(H^2(1+aX^2+bX^3)=1\) with \(H(0)=1\bmod p^2\) through degree 2590, then divides \(H_i\) by \(2i+1\), losing at most one factor of p. This explains dependence only on \(j\bmod p^2\). For \(A=L_0/T\) it uses \(-m=1+(p+1)k-p^2\), so below \(X^{p^2}\) the required factor is \(A(X)^{1+k}A(X^p)^k\) in characteristic p. All integer convolution digits have ample space by an explicit bound.

**Correction of a numerical statement.** The wave 1 README attributes \(52,35,36,32\) at \((56,7)\) to the displayed unscaled coefficient for \(k=2,4,6,10\). Direct extraction gives **53,19,35,25**. The archived function actually multiplies by
\[
 B(s)^k,\quad B=[x^{71}](x^3+ax+b)^{36},\qquad B(9)=71,\quad B(56)=42 .
\]
The equality with this scaling is checked at all 146 inputs for six k. The first entry alone gives a counterexample to the literal coefficient claim. The error is harmless after changing the common norm scalar by this nonzero factor.

Take the centre of discriminant −43 as reference 0. For each \(k=2,4,6,10\), both local reference readings and the corresponding four raw coefficients are nonzero. The known reference generates each global unit line by its reading. Comparing the logarithmic derivatives of the quotient by its appropriate power yields
\[
 R_r(k)G_k(56,7)=R_{r,0}(k)c^kG_k(s,h)
\]
with one \(c\in I\) for all k. On the 146 parameters and 36 scales the counts with all good rows at each successive k are \(34084,630,14,5\) and \(56496,832,15,5\). The surviving triples give exactly the table at the start. With unscaled coefficients \(c=7\) at 9 and \(c=1\) at 56. Since \(71/42\equiv-7\bmod73\), both become 1 modulo sign for the scaled table. Each individual good prime with this bad calculation already suffices. This proves input (i), including the component identification needed for cancellation.

---

<a id="part-4"></a>

# A check of the component parameter by lifting unramified points

This supplement gives a second argument for the local coordinate required in the height computation. It also isolates a qualification at 79. The cited model inputs are Edixhoven–Parent, Theorem 3.4 and Figure 6, and HLLMP (arXiv:2608.10919v2), §5.1 and Propositions 5.2.1, 5.2.9. In particular the horizontal cusps meet the centre of the graph, and on the multiplicity-one arm above a nonexceptional supersingular s the reduction of j is s. We use these facts about the model. The following argument does not need the detailed distribution of the ramified CM orbits on a nonexceptional arm or the parameter conclusion of Corollary 5.2.10.

## Unramified sections and a local inverse at 73

Put \(W=W(\overline{\mathbf F}_{73})\), \(K=W[1/73]\). Let s be any of the six supersingular invariants, including a quadratic one. Each \(j_0\in W\) above s admits exactly one K-rational marking. Indeed the short equation has good supersingular reduction, and in a formal parameter T the reduction of \([73](T)\) has initial term \(\gamma T^{73^2}\), \(\gamma\ne0\), by height two. With \(\pi^{5328}=73\), the rescaled series \([73](\pi X)/(73\pi)\) has reduction \(X+\gamma X^{73^2}\) and converges on the closed unit ball. All its roots lift by Hensel. Their reductions form a scalar multiple of \(\mathbf F_{73^2}\), additively by the group law. Since K contains all 5328th roots of unity, the extension has cyclic group of that order acting by full multiplication on the labels of the torsion. These \(73^2\) points exhaust the 73-torsion. The associated multiplication Cartan is stable. A generator has projective order 74 and hence must belong to any Cartan it normalizes. Its centralizer forces uniqueness. This proves the assertion without a trace-zero hypothesis over \(\mathbf F_{73}\) for a quadratic s.

Fix a lift \(\tilde s\). The function \(u=(j-\tilde s)/73\) is regular on the smooth open of the arm. Indeed the vertical order of its numerator is at least one, the fibre multiplicity is one, no other component meets this open and the horizontal poles are elsewhere. Normality suffices. By properness every K-point just constructed extends to a section, meeting the one multiplicity-one component above s. Thus u maps the W-sections through this open bijectively to W. Every point of the open on the special fibre lifts by smoothness.

Here is why that bijection gives an integral parameter, even in characteristic 73. The reduction of u is surjective on the algebraically closed residue field k, hence nonconstant. Its fibre above any \(h\in k\) is finite. At each point of that fibre choose a smooth formal parameter t. If the reduced derivative vanished there, then for \(t\in73W\) the values of u would occupy just one class modulo \(73^2\). If the derivative vanished at every point over h, only finitely many such classes would occur. Surjectivity provides one for each second digit in the infinite field k, a contradiction. Thus at least one point has unit derivative. Hensel lifting there already covers **every** unramified lift of h. Any other point would lift to a second preimage of some such value. There is therefore exactly one point and the derivative is a unit at it. This proves that \(u-\tilde h\) is a parameter throughout the smooth open. In particular the horizontal lengths there are exactly
\[
 \max(0,v_{73}(j_1-j_2)-1).
\]
Only this local assertion and the distinct components are used in the argument. Counting the arms alone would not justify it.

## Which exceptional specialization is needed at 79

HLLMP §5.1 retains \(G_0\) of multiplicity 40 in the chain over 1728 before the contraction in Edixhoven–Parent. The adjacent component \(H_0\) has multiplicity one. The contraction changes the node and leaves its smooth open away from the node unchanged. Use the **exact** invariant 1728. A good lift is \(y^2=x^3-3x\). For this invariant Proposition 5.2.1 has 39 orbits of length 40 meeting \(G_0\) and one fixed point meeting \(H_0\). In the j-fibre the latter has multiplicity one since the order-four automorphisms preserve the inner Cartan, and a further marking fixed by those automorphisms has multiplicity one as well. All other markings have multiplicity two. On the geometric fibre the number of Cartans fixed by multiplication by i is \(1+(79+1)/2=41\) by the commuting and anticommuting count. Thus there are 40 further fixed markings before quotient by automorphisms.

**A multiplicity correction.** The printed formula \(m_C=\#\operatorname{Aut}(E,C)/2\) in HLLMP v2, p. 37, Proposition 5.2.9, would give 2 for the inner marking at \(j=1728\). In fact the generic-fibre ramification index is
\[
 m_C=\#\operatorname{Aut}(E)/\#\operatorname{Aut}(E,C).
\]
Indeed one takes the same one-dimensional deformation parameter upstairs, modulo the stabilizer of the marking on the source and modulo all automorphisms on the target. The scalar signs act trivially on both and the remaining actions are faithful. At 1728 this can also be seen on \(y^2=x^3-3x+b\), with \(b\mapsto-b\) and \(j=1728/(1-b^2/4)\). In the inner case both coarse parameters are \(b^2\). The printed multiplicities at this invariant sum to \(2\cdot41+1520=1602\), whereas the actual degree is \(41+2\cdot1520=3081\). For nonelliptic j, in particular all the lifts used at 73, both prescriptions give 1.

Thus the fixed point has ramification index one under j, and for the remaining orbits the sum of the indices over one representative per orbit is
\((79\cdot78/2-1)/40=77\).
This degree count suffices without assuming that all the large orbits have the same ramification. The horizontal j-fibre meets \(G_0,H_0\) with intersection numbers 77 and 1 respectively, since each orbit has length equal to the multiplicity of its component and therefore specializes transversely away from nodes. The horizontal poles are on A. With \(G_0^2=-1,H_0^2=-40\) the vertical orders \(g,h\) of \(j-1728\) solve
\[
 -g+h+77=0,\qquad g-40h+1=0 .
\]
Thus \(g=79,h=2\). Dividing by \(79^2\) leaves order zero on \(H_0\) and a simple pole along \(G_0\). There are no horizontal zeros or poles at the node. The reduction on \(H_0\) has degree one, proving precisely the parameter used for the transfer.

One must restrict the exceptional vertical formula to the appropriate lift. If the exceptional bullet of HLLMP Proposition 5.2.9 is read as asserting order two on \(H_0\) for \(j-j_0\) for every unramified \(j_0\equiv1728\bmod79\), take \(j_0=1728+79\). The two terms in \((j-1728)-79\) have orders 2 and 1 there, giving **order 1**. This qualification does not affect the formula for \(j-1728\), the corollary used in the transfer, or any of the six nonexceptional arms at 73.

---

<a id="part-5"></a>

# Rank and Hecke algebra at level 73

## Scope and evidence

The numerical rank and Hecke inputs to the criterion are proved below by an independent calculation. The original PARI arrays are unnecessary. The new calculation builds modular symbols from integer relations and checks the proposed eigenvalue polynomials by exact identities on a cyclic vector. It also proves the required derivative bounds with integers. See PHI.md for the modular polynomial, CM lifts, weights and exclusion of loops. This note does not infer any logarithm determinant or height from a Mordell–Weil rank.

Run **bash replay.sh** in this directory. It verifies the source commit
e713c3ff48163c4f59357b260868720b4204297b and uses Python 3 with NumPy and SymPy, a C++17 compiler, GMP and its C++ bindings. Assertions must be enabled. No network is needed with the source checkout and saved citation in place. The integral inputs P, B and the proposed reduced Hecke rows are read from level73/serre73_wave1/rank. Logs include their SHA256 digests, exact dyadic endpoints and signs, and the independent matrices as little-endian 16-bit signed columns.

**Sources checked.** I inspected N. Dogra and S. Le Fourn, *Quadratic Chabauty for modular curves and modular forms of rank one*, [arXiv:1906.08751v3](https://arxiv.org/pdf/1906.08751v3), §4.1, (21), and the assumptions and statement of Appendix Proposition 7.1, pp. 37–38. The saved text and PDF in sources/ have that version. The proposition says that for odd level M and a normalized weight-two trivial-character new eigenform in the Fricke positive subspace, \(L'(f,1)\ne0\) implies \(\mathrm{rank}\,A_f(\mathbf Q)=\dim A_f\). I use it as a theorem. Their (21) attributes the isogeny to I. Chen, *On relations between Jacobians of certain modular curves*, J. Algebra 231 (2000), Theorem 1. I did not check Chen directly. The DOI of the different Chen paper in the project's level 71 bibliography returned HTTP 403. To remove any ambiguity about Hecke compatibility, I give a direct argument below.

**Standard foundations used.** These are the modular interpretation and complex uniformization of congruence curves, relative homology, the Hodge decomposition of a compact complex curve, weight-two newform theory and the modular abelian variety decomposition (also stated just before (21) in Dogra–Le Fourn), the normalized Hecke recursions and the Ramanujan–Petersson bound \(|a_n|\le d(n)\sqrt n\) for holomorphic weight-two normalized newforms. They are invoked as standard results, not claimed to have been re-proved or checked in original editions. No general BSD assumption is used.

## 1. Identifying the Hecke module

Write \(p=73,\ G=\mathrm{GL}_2(\mathbf F_p)\). Let \(B,N_s,N_{ns}\) be the stabilizers of one rational line, an unordered pair of distinct rational lines, and an unordered pair of conjugate non-rational lines defined over \(\mathbf F_{p^2}\). These are the Borel and the two Cartan normalizers. The following isomorphism is over the rationals.
\[
 \mathbf Q[G/N_{ns}]\oplus\mathbf Q[G/B]
 \simeq \mathbf Q[G/N_s]\oplus\mathbf Q .
\]
Indeed, for a projective non-involution other than the identity, fixed pairs consist of eigenlines, since a swapped pair would consist of eigenlines of the square, the same as those of the original element. For unipotent, split semisimple and non-split semisimple elements respectively, the triples of counts for \(N_{ns},B,N_s\) are \((0,1,0),(0,2,1),(1,0,0)\). For a projective involution with \(f\) fixed rational lines (\(f=0\) or 2), the split count is \(\binom f2+(p+1-f)/2=(p+1)/2\). The non-split count is \(1-f/2+(p+1-f)/2\). In the latter count the first term counts pairs of individually fixed lines. Swapped conjugate pairs come from \(\mathrm{Frob}(x)=g(x)\), which has \(p+1\) distinct geometric solutions by the degree and transverse intersection of Frobenius with an automorphism. They are fixed by Frobenius squared and exactly \(f\) are rational. The identity count follows by dimension. Characters determine the representations over \(\mathbf Q\), for instance by semisimplicity and scalar extension.

Apply this to the Picard variety of the full-level curve, taking all components over \(\mathbf Q\). The rational averaging projector for a subgroup identifies its invariant summand with the quotient Jacobian up to isogeny by pullback and norm. Equivalently one applies \(\mathrm{Hom}_G(-,V)\) to the permutation isomorphism for \(V=\mathrm{Hom}^0(A,\mathrm{Pic}^0 X(p))\), naturally in every abelian variety A. The resulting isogeny commutes with all Hecke operators of index prime to \(p\), since subgroup quotient and transport of the level structure commute with basis change. The trivial summand contributes \(J(1)=0\). The Borel quotient is \(X_0(p)\). A cyclic \(p^2\)-isogeny determines on its intermediate curve an ordered pair of distinct lines, the kernels towards the source and the target. Conversely the two distinct lines give a non-backtracking two-step isogeny and hence cyclic kernel. Exchanging them is Fricke. This identifies the split quotient with \(X_0(p^2)^+\) over \(\mathbf Q\), compatibly with all away-from-\(p\) Hecke operators.

The level \(p\) old subspace occurs twice at \(p^2\) and Fricke exchanges the two copies, since on the two degeneracy maps it interchanges source and target up to the level \(p\) Fricke involution. Its positive part contributes exactly one \(J_0(p)\) up to isogeny, with the same Hecke actions. Level one has no cusp forms. Cancellation in the rational isogeny category, or cancellation on semisimple away-from-\(p\) Hecke modules for the spectra, identifies our Jacobian up to isogeny with the positive new quotient and identifies the differential spectra. No degree of an isogeny has to be invertible modulo 293.

## 2. Rebuilding the exact modular symbols

The oriented Farey edge of \(\begin{pmatrix}a&b\\c&d\end{pmatrix}\in\mathrm{SL}_2(\mathbf Z)\) runs from \(b/d\) to \(a/c\). Its coset for \(\Gamma_0(M)\) is determined by \((c:d)\) modulo M. For \(M=73,5329\) the representatives are \((1,i)\) with \(0\le i<M\), and \((73i,1)\) with \(0\le i<M/73\). In the plus quotient of relative homology the relations are
\[
 [c,d]=[-c,d],\qquad [c,d]+[d,-c]=0,\qquad
 [c,d]+[d,-c-d]+[-c-d,c]=0 .
\]
These are complex conjugation \(z\mapsto-\bar z\), edge reversal, and oriented triangle boundaries. They suffice by the Farey tessellation relative to its vertices. One may first pass to a torsion-free normal finite cover inside the group, take the relative cellular complex there and descend by rational coinvariants. Barycentric subdivision makes stabilizers act without inversions and taking coinvariants is exact, so the same presentation remains valid with elliptic points. The script manin.py reduces these relations, dividing out common factors over \(\mathbf Q\) and solving only at unit pivots. It checks every relation against the reduced basis. The dimensions are 6 and 450.

The program operators.cpp sums the Fricke path map \(z\mapsto-1/(Mz)\) or the Hecke maps
\[
 z\mapsto \ell z,\qquad z\mapsto(z+r)/\ell,\quad 0\le r<\ell .
\]
For prime \(\ell\nmid M\) these are the \(\ell+1\) upper triangular representatives for lattices of index \(\ell\), accounting once for each cyclic subgroup. The transported level subgroup is unchanged in this description because the triangular basis change preserves the standard level line and has invertible diagonal entries modulo M. The sum on paths is pullback along the forgetful map and pushforward along the quotient map on homology. Continued fractions split a path from infinity into consecutive unimodular edges, and subtracting two such paths gives the desired image. The code adjusts a column sign when the determinant is negative. For these inputs the signed integer arithmetic has ample room. Initial numerator and denominator have absolute value below \(3\cdot10^7\). After the first Euclidean division the convergent denominators are nonnegative and at most the original denominator. Only products of two such integers or smaller terms are needed. There are fewer than 100 divisions per endpoint. For the accumulated vectors even \(2(440)(100)(2)\) is within signed 32 bits, using the checked maximum relation coefficient 2. Every matrix entry is checked to fit its 16-bit output.

The relative boundary is the reduced permutation module on cusps. At \(M=p^2\) the cusps consist of \(0,\infty\) and the \(p-1\) middle cusps \(a/p\). For a reduced numerator and denominator \(u/(pv)\) with \(p\nmid v\), the middle label is \(uv\bmod p\), by reducing an \(\mathrm{SL}_2\)-completion modulo \(p^2\) up to the upper triangular group and right translations. Indeed left multiplication by \(\Gamma_0(p^2)\) preserves this product, and two completions with the same product can be matched by a right translation since the required lower-left entry is then zero modulo \(p^2\). Conjugation sends \(a\) to \(-a\), and Fricke does the same while swapping the extremes. Thus the doubly positive boundary dimension is \(36+1-1=36\). The Fricke matrix on the 450-dimensional space squares to the identity and has trace 18 by exact computation. Its positive cuspidal dimension is \(234-36=198\). At \(p\) the boundary contributes one and the cusp dimension is 5. Complex conjugation sign plus on absolute homology realizes one copy of every holomorphic differential Hecke spectrum by Hodge decomposition, also after the Fricke projection. We obtain \(198-5=193\) for the new positive dimension.

Put \(A=T_5\). On middle cusps its action is \(5\sigma+\sigma^{-1}\), with \(\sigma(a)=5a\). Exactly one of the five numerators \(a+rp\) cancels the factor 5 of the denominator, while \(5z\) supplies another forward multiple. The extremes have eigenvalue 6. Thus \(D_{72}(X)-1-5^{72}\) annihilates the boundary, where \(D_0=2,D_1=X,D_i=XD_{i-1}-5D_{i-2}\). The characteristic polynomial at level 73 from the smaller calculation is
\[
 O=X^6-4X^5-19X^4+32X^3+73X^2-72X-36 .
\]
Consequently \(R=O(D_{72}-1-5^{72})\), here a product of polynomials, kills the old and boundary contributions, even in an extension of the latter by cuspidal homology.

## 3. Certificates for the spectra and span

The script check.py takes \(v=R(A)(1+W_{5329})(i^2+1)_{0\le i<450}\). The columns \(v,Av,\ldots,A^{192}v\) have rank 193 modulo 293. The rational rank is therefore 193, and by the preceding dimension count they span the positive new part. For the proposed monic polynomial \(P\) of degree 193, the following identities are checked in all 450 coordinates with unbounded integers.
\[
 P(A)v=0,\qquad T_\ell P'(A)v=B_\ell(A)v .
\]
The second identity covers every prime through 71 and also 293 and 439. Cyclicity identifies \(P\) with the characteristic polynomial. Since the Hecke maps commute, the second identity holds on the full new positive part. The proposed numerators have degree below 193. The tests show that \(P\) is squarefree modulo 293 and 439 by invertibility of multiplication by \(P'\) in the corresponding quotient rings. Thus at any root \(x\), the eigenvalue of \(T_\ell\) is \(B_\ell(x)/P'(x)\). The coefficient of degree 192 of \(B_\ell\) equals its trace by Lagrange interpolation.

The reduction of the independent cyclic matrix modulo 293 allows checking proposed Hecke coordinates \(W_\ell\) by the congruence \(T_\ell v=W_\ell(A)v\). Integrality here also follows from the full rank minor, which gives an integral left inverse over \(\mathbf Z_{293}\). All primes through 229 other than 73 and the prime 293 are checked in this way. Composite indices use the all-subgroup recursion \(T_{\ell m}=T_\ell T_m-\ell T_{m/\ell}\), with a zero term for \(\ell\nmid m\). This verifies every row in span73.json. The 211 non-square indices of interest have ranks 192, 192, 193 through 208, 222, 223. The selected 193 rows have determinant 48 modulo 293. The independently built matrices and the archived PARI matrices give the same conclusions in check.py and archived.py. This agreement on the relevant Hecke block does not assert that the ambient bases are identical.

| auxiliary prime \(s\) | trace \(T_s\) | \(\det T_s\bmod s\) | \(\det(1-T_s)\bmod s\) | nullity of \(T_s\bmod s\) | \(1+s-\mathrm{tr}\,T_s\) |
|---|---|---|---|---|---|
| 293 | −178 | 71 | 195 | 0 | 472 |
| 439 | −344 | 0 | 1 | 1 | 784 |

The determinants are computed by multiplication matrices in \(\mathbf F_s[X]/P\). The final column gives the point counts by Eichler–Shimura and the trace formula. The reduction group order of J at 293 is a unit there by the same relation.

In particular \(A\) on the regular differential lattice at 293 generates a finite étale algebra \(\mathcal A=\mathbf Z_{293}[X]/P\). Each factor is an unramified DVR and its lattice summand is torsion-free of rank one, since each eigenvalue occurs once. Thus the lattice is free of rank one over \(\mathcal A\), the integral centralizer is exactly \(\mathcal A\), and the 193 chosen Hecke maps span it integrally by the determinant test. This establishes the algebraic hypotheses for Hecke-based arguments. Existence and local properties of a normalized height pairing require their own justification.

## 4. Direct derivative bounds

For a Fricke-positive form \(f\) of weight two and conductor \(p^2\), the completed function has sign minus. Splitting the Mellin integral at \(1/p\), differentiating at 1 and integrating \(\exp(-2\pi ny)\log(py)\) by parts gives
\[
 L'(f,1)=2\sum_{n\ge1}a_n\Gamma(0,cn)/n,\qquad c=2\pi/p .
\]
The term involving the derivative of the completing factor vanishes since \(L(f,1)=0\). From \(|a_n|\le 2n\) and \(\Gamma(0,x)\le e^{-x}/x\), an upper bound for the absolute tail starting at 73 is
\[
 B=\frac{4e^{-73c}}{73c(1-e^{-c})}<0.014415391647631151797834 .
\]

The independent derivative.py uses common denominator \(2^{1280}\) with directed integer division. Grid search and Newton steps are only proposals. The final check certifies 193 disjoint real brackets of radius \(2^{-704}\) with opposite endpoint signs, exhausting the degree. On \([-5,5]\), the scaled rounding error of a Horner evaluation of degree at most 193 is bounded by \(5^{193}\) since each multiplication costs less than one scaled unit. Ambiguous signs use exact homogenization. A derivative bound \(\sum i|b_i|5^{i-1}\) extends each midpoint value to its entire bracket. All divisions have denominator intervals disjoint from zero.

Machin's identity and alternating arctangent series enclose \(\pi\). For the logarithm the algorithm extracts powers of 2 and uses \(2\operatorname{atanh}((y-1)/(y+1))\) on \([1,2]\), with a geometric tail. It computes \(\Gamma(0,x)\) by integrating the Taylor polynomial of \(e^{-t}\) through degree 384 divided by t from \(x\) to 80. The truncation error is at most \(80^{385}/(385\cdot385!)\), by Taylor's theorem on the positive axis. The omitted integral beyond 80 lies in \([0,2^{-80}/80]\). The ordinary exponential in B uses the same Taylor inequality with argument below 7.

The minimum of the 193 lower bounds after subtracting B is greater than **0.32657383268775714643**. The script also encloses the sums of eigenvalues for \(T_2,T_5,T_{13},T_{20}-T_5\), with only one possible integer apiece, giving **−16, −33, −27, −46**. These traces are integral from the integral homology action. The full numerical proof record is logs/derivative-bounds.json, with numerators at the indicated denominator.

Each normalized eigenform satisfies the odd-level, Fricke-positive, weight-two, new, nonvanishing-derivative hypotheses of Dogra–Le Fourn Proposition 7.1. Applying it once per Galois orbit and using the isogeny in §1 proves
\[
 \operatorname{rank}J_{\rm ns}^+(73)(\mathbf Q)=193 .
\]

---

<a id="part-6"></a>

# Exact CM and unmarked isogeny checks at 293

All numbers below were derived here. The only use of packets.json was a comparison at the end of cm.py. The two scripts use different descriptions of modular functions. The argument uses the classical complex uniformization of elliptic curves, the fundamental domain of the modular group and the standard Fourier expansions of the normalized Eisenstein series of weights 4 and 6. These background facts are used as standard results. No claim is made to have checked their original historical sources.

## Why the approximations determine exact integers

Write \(D=-d\), \(\epsilon=D\bmod 2\) in \(\{0,1\}\), and \(\omega=(\epsilon+\sqrt D)/2\). A lattice with multiplier order of discriminant \(D\) has exactly one representative
\(\mathbf Z+\mathbf Z\tau\), \(\tau=(-b+i\sqrt d)/(2a)\), for each primitive reduced form \([a,b,c]\) of discriminant \(D\). Indeed, in the standard fundamental domain, a primitive integral quadratic relation \(a\tau^2+b\tau+c=0\) with \(a>0\) has \(|b|\le a\le c\), taking \(b\ge0\) on paired boundaries. Its multiplier ring is \(\mathbf Z+\mathbf Z a\tau\), since a multiplier \(m+n\tau\) must satisfy \(a\mid nb,nc\), or equivalently \(a\mid n\). This gives the discriminant and the converse. In particular \(3a^2\le d\).

Here \(d=7,8,11,20,28,31,43,44,51,52,80,83,163\). In all cases the norm \(n=(d+\epsilon^2)/4\) of \(\omega\) is nonsquare. Multiplication by \(\omega\) has cyclic kernel. Otherwise the kernel would contain \(E[\ell]\) for some prime \(\ell\), forcing divisibility by \(\ell\) in the multiplier ring, impossible by the coefficient of \(\omega\). Thus \(j(\tau)\) is a root of \(\Phi_n(X,X)\) for the cyclic modular polynomial.

For completeness, the product giving \(\Phi_n(j(\tau),Y)\) is
\[
 \prod_{ae=n}\prod_{\substack{0\le b<e\\(a,b,e)=1}}
       \bigl(Y-j((a\tau+b)/e)\bigr).
\]
These are precisely the cyclic sublattices up to the indicated bases, by triangular reduction of a two by two integer matrix of determinant \(n\) and its first Smith divisor. Duality identifies the corresponding set of quotient targets. The coefficients are invariant modular functions regular off infinity, hence polynomials in \(j\) by the description of \(X(1)\). In \(u=\exp(2\pi i\tau)\), the coefficients have integral Laurent expansions. The individual series use roots of unity and fractional exponents, translation removes the fractional terms and cyclotomic conjugation permutes each set of indices \(b\). The integrality of \(j\) follows already from \(j=1728E_4^3/(E_4^3-E_6^2)\). In fact \((E_4^3-E_6^2)/1728=u+\cdots\) has integral coefficients by expanding the two powers and using \(12\mid 5m^3+7m^5\). Triangular subtraction using \(j=u^{-1}+O(1)\) gives polynomial coefficients in \(\mathbf Z\). When \(n\) is nonsquare, \(a/e\ne1\) in every factor. Substituting \(Y=j(\tau)\), every factor has a leading coefficient which is a root of unity up to sign. The diagonal polynomial therefore has leading coefficient \(\pm1\). Each CM value is an algebraic integer. Conjugation of the algebraic maps on a complex elliptic curve preserves its endomorphism ring, so the set of all these \(j\)'s for given \(D\) is invariant under every automorphism of \(\mathbf C\) over \(\mathbf Q\). Thus
\[
 H_D(X)=\prod_{[a,b,c]}(X-j(\tau))
\]
has integer coefficients. This needs no assertion about transitivity of the class group on the special fibre.

## Integer interval certificate

The program cm.py works with triples \((a,b,r)\) in which the centre is \((a+ib)/S\) and the distance bound in the complex one-norm is \(r/S\), \(S=10^{120}\). This norm is submultiplicative. For multiplication one bounds the two linear error terms and their product and adds two units of the last place for the floor operations. For reciprocation take any trial complex rational \(w\) and rigorously bound \(\|1-wz\|_1\le \rho<1\). Then \(\|z^{-1}-w\|_1\le\|w\|_1\rho/(1-\rho)\). The implementation uses only integers and rational fractions.

* Machin's identity and the first 160 terms of each alternating arctangent series bound \(\pi\), with the next term bounding each error. Integer square root gives \(\sqrt d\) to within \(1/S\).
* To compute \(u=\exp(-\pi(\sqrt d+ib)/a)\), the input norm is checked to be at most 48. After degree 380 the tail is at most \(2\cdot48^{381}/381!<1/S\).
* The norm of \(u\) is checked to be below \(1/200\). The tails of both Eisenstein series after degree 80 are at most \(1008\cdot81^6/200^{81}<1/S\), since \(\sigma_5(k)\le k^6\) and the upper bounds decrease by more than a factor of two.
* After multiplying the factors for \(H_D\), every coefficient ball contains an integer and has diameter less than 1. The centres and radii, reduced forms and recovered coefficients in ascending order are in class.json. The preceding integrality argument certifies the rounding.
* A pair \((a,b)\) denotes \(a+b\sqrt t\), where \(t=5\) at 73 and \(t=2\) at 293. Each identified root is divided out over the base field using its linear or quadratic factor until the remaining factor is 1. All roots at 293 are simple. One Newton correction lifted each root modulo \(293^2\), and substitution checked it. The reductions of \(H_{-80}\) at 73 do include a double 9. That discriminant is absent from the mixed heights.
* For \(k=j/(j-1728)\) point counting on \(y^2=x^3-3kx-2k\) uses the quadratic character of the norm for a quadratic field, and ordinary base field counts followed by the formula \(t_2=t_1^2-2q\) for rational \(j\). The two quadratic \(j\)'s with the same first coordinate 229 across \(-44,-80\) have \(t_2=+586\), whereas the roots for \(-20,-52\) have \(t_2=-586\). This distinction matters for linear actions even though both Frobenius endomorphisms are scalar over the quadratic field.

| \(D\) | roots at 293 with \(\iota^2=2\) |
|---:|---|
| −7 | 141 |
| −8 | 89 |
| −11 | 48 |
| −20 | \(292\pm\iota\) |
| −28 | 212 |
| −31 | 224, 225, 249 |
| −43 | 61 |
| −44 | \(127,\ 229\pm47\iota\) |
| −51 | 212, 243 |
| −52 | \(233\pm34\iota\) |
| −80 | \(62\pm23\iota,\ 229\pm47\iota\) |
| −83 | 103, 122, 182 |
| −163 | 88 |

The five rational centre values in the order \(-7,-11,-28,-43,-163\) are
\(-3375,-32768,16581375,-884736000,-262537412640768000\).
A repeated \(j\) across discriminants does not identify the complete marked points. These calculations certify the unmarked underlying curves only.

## Direct evaluation of the cyclic polynomial of degree 36

The calculation in modular.py derives \(\Phi_n(j,Y)\) directly, including \(\Phi_{20}\), without using the proposed row coefficients or any tabulated modular polynomial. For \(r\ge1\) let \(P_r\) be the power sum of the roots in the product above. It is a polynomial in \(j\) of degree at most \(nr\). Write \(A_{r,k}=[u^{-k}]j(u)^r\). For each \(ae=n\) and \(0\le k\le r\), the contribution to the nonpositive powers of \(P_r\) is
\[
 A_{r,k}\,u^{-ak/e}
 \sum_{\substack{c\mid(a,e)\\ e/c\mid k}}\mu(c)e/c.
\]
This follows from inclusion-exclusion on \(b\) and a geometric series over the roots of unity. A nonzero sum forces \(e\mid ak\). Subtracting \(j^h\) from the most negative exponent down through the constant term recovers every coefficient of \(P_r\). If \(d_n\) is the degree in \(Y\), then \(1\le r\le d_n\) suffices by Newton's identities, invertible here since \(d_n\le36<293\). Only the series \(u j\) through degree \(\max_n n d_n=720\) is required, obtained from the Eisenstein series through degree 721. All array calculations use integer convolution modulo 293, reducing between operations. Each convolution or dot product has at most 722 terms of size at most \(292^2\) after reduction, well inside signed 64-bit arithmetic. The unreduced cube and symbolic divisor sums are also within this range or use Python integers.

| \(D\) | \(\Phi_2\) | \(\Phi_4\) | \(\Phi_5\) | \(\Phi_{13}\) | \(\Phi_{20}\) | \(\operatorname{Res}(\Phi_4,\Phi_5)\) |
|---:|---:|---:|---:|---:|---:|---:|
| −7 | 0 | 0 | 6 | 9 | 23 | 23 |
| −11 | 9 | 50 | 0 | 61 | 227 | 227 |
| −28 | 168 | 187 | 34 | 0 | 111 | 111 |
| −43 | 285 | 152 | 26 | 0 | 268 | 268 |
| −163 | 79 | 0 | 18 | 0 | 60 | 60 |

The polynomial columns are evaluated on the diagonal. The last column was computed independently of the diagonal evaluation, from the common-root test in \(Y\). The complete specializations are stored in modular.json in descending powers of \(Y\). Any cyclic isogeny of these degrees in characteristic 293 lifts along a good lift of the source by finite étaleness of its torsion. Thus a loop, even after forgetting the marking, would force a zero of the corresponding polynomial. The selected three columns at every centre are nonzero. A zero in an unused column does not by itself give a marked loop.

Run python3 -B cm.py and python3 -B modular.py from this directory. The latter uses NumPy. Logs are cm.log and modular.log.

---

<a id="part-7"></a>

# A certificate for the modular polynomial, CM supports and logarithm weights

Throughout, \(q=293\), \(p=73\). The scripts cm.py, laurent.cpp and phi.py are run by replay.sh, described in RANK.md. They use no modular polynomial or CM library. Exact output is in logs/classes.json, logs/weights.json, logs/classes.out, logs/laurent.out and logs/phi.out. The files of the project supply proposed coefficients, Hensel lifts and weights, all subjected to identities and uniqueness tests here. This section proves the scalar weighting of the logarithm. It does not prove that any particular supplied series is a given regular differential evaluated on a specified Cartan branch.

The background facts invoked are the usual complex multiplication theorem for the integral ring class polynomial of an imaginary quadratic order, the reduced positive definite binary form parametrization of its ideal classes, the identity \(j=1728E_4^3/(E_4^3-E_6^2)\), and the classical modular polynomial characterization. These are standard inputs, with no claim of original-source inspection. For the polynomial characterization the needed facts also follow by taking the product over \(j(qz),j((z+r)/q)\) for \(0\le r<q\) as roots. The coefficients are modular functions regular off the cusp, integral by root-of-unity invariance and the integral Laurent expansion, hence polynomials in j with integer coefficients by subtracting highest powers. Equivalently, the irreducible plane image of the connected curve \(X_0(q)\) has this equation, since at a generic source the isogeny targets are distinct. Duality makes it symmetric and its degrees are \(q+1\) in each variable. The normalization is monic in both variables from the product, whose constant term starts at \(t^{-(q+1)}\) with coefficient \(+1\) for odd q.

## 1. A short verification of the long Laurent certificate

Let \(A(X,Y)\) have entries in phi.json in ascending powers, modulo \(q^2\). The first checks are symmetry, monicity and
\[
 A(X,Y)=(X^q-Y)(X-Y^q)+qR(X,Y),\qquad \deg_X R,\deg_Y R\le q .
\]
For the two polynomials supplied in phi_rat.json, \(G,S\) of degrees 316 and 24 with S monic, the integer coefficient check in phi.py proves
\[
 R(X,X^q) S(X)=(X^{q^2}-X)G(X) \quad \text{over }\mathbf F_q .
\]
There is no requirement that such a rational approximation must exist a priori.

Put \(x=j(t), y=j(t^q), J=tx\), and \(C=(J^q-J(t^q))/q\bmod q\). Using \(y\equiv x^q\bmod q\), the needed vanishing is
\[
 \frac{A(x,y)}q\equiv (x-x^{q^2})\,t^{-q}C+R(x,x^q)\pmod q .
\]
The computation verifies
\[
 t^{q+24}G(x)=\big(t^{24} S(x)\big) C \pmod{(q,t^{86167})},\qquad
 86167=q^2+q+24+1 .
\]
Since \(t^{24} S(x)\) is a unit, this gives \(G(x)/S(x)-t^{-q}C=O(t^{86167-q})\) in characteristic q. Multiplying by \(x^{q^2}-x\) leaves only strictly positive powers. Thus all coefficients of \(A(x,y)\) through the constant term vanish modulo \(q^2\).

**Why this proves the entire table.** Subtract the true \(\Phi_q\) modulo \(q^2\). The difference U is symmetric of bidegrees at most \((q,q)\) and \(U(x,y)\) has no nonpositive terms. If U is nonzero choose a nonzero monomial with maximal \(i+qj\). Necessarily \(i\le j\), since otherwise transposition would increase this number. The only possible tie in the square of indices is \((0,j)\) against \((q,j-1)\), and the latter violates the necessary inequality. So there is one unique maximal monomial. Its nonzero coefficient multiplies a leading Laurent coefficient of 1, a contradiction even over this non-field. No Sturm bound or rational-function denominator estimate is needed.

**Arithmetic detail.** The program laurent.cpp builds \(E_4,E_6\) by integer divisor sums through exponent 86167. It divides \(1728 E_4^3\) by \((E_4^3-E_6^2)/t\) modulo \(q^2\) and verifies the product back. It forms the actual Frobenius difference before dividing by q. Products are exact GMP integer products of polynomials packed in radix \(2^{64}\). Coefficients are first reduced to nonnegative residues. Any product coefficient is bounded by \(86168(q^2-1)^2<2^{52}\), excluding carries. To evaluate \(t^d f(j)\), an inner block uses the monomials \(f_{18b+h}t^{d-18b-h}J^h\), and Horner steps multiply by \(J^{18}\). The two degrees used for d are 317 and 24. All intermediate shifts are nonnegative and truncation is safe.

## 2. CM supports and absence of loops

For every discriminant required below and the mixed-height packets, cm.py computes the ring class polynomial in ascending coefficient order. It enumerates primitive reduced forms \([a,b,c]\) with \(-a<b\le a\le c\), excluding \(a=c,b<0\), and \(a\le\sqrt{|D|/3}\). The complex argument is \((-b+i\sqrt{|D|})/(2a)\). The exponential of \(2\pi i\) times this argument is obtained by dividing the exponent by 128, taking a Taylor polynomial of degree 104 with error \(3/105!\) for absolute argument below 1, then squaring seven times. Both the small-argument bound and the resulting modulus bound \(<1/128\) are checked using sums of component bounds. Through term 72, \(E_4,E_6\) are summed directly. Each omitted tail has modulus at most
\[
 1008\cdot73^6/128^{73},
\]
since \(\sigma_5(n)\le n^6\) and the successive majorant ratio is below \(1/2\). All operations use the directed dyadic intervals of derivative.py. Each coefficient of the product of linear factors has imaginary enclosure containing zero and real enclosure containing a unique integer. The CM integrality theorem identifies those integers exactly. The 26 outputs and all reduced forms are in logs/classes.out.

For a non-square degree n, any cyclic self-isogeny in characteristic zero comes from an imaginary quadratic order. Up to sign its trace is \(0\le t<2\sqrt n\). In the order with discriminant D write the element as
\[
 \alpha=a+b\,\frac{(D\bmod2)+\sqrt D}{2},\quad b>0,
 \quad D b^2=t^2-4n,\quad 2a=t-b(D\bmod2)
\]
after possible conjugation. Cyclicity is equivalent to \(\gcd(a,b)=1\). A noncyclic kernel contains the entire \(\ell\)-torsion for some prime \(\ell\), which makes the endomorphism divisible by \(\ell\) through factorization by multiplication. Conversely such divisibility precludes cyclicity. This test matters for 20, where, for example, the trace-zero element in the maximal order of discriminant \(-20\) is divisible by 2. The list of primitive possibilities for 20 is
\[
 (t,D)=(0,-80),(1,-79),(2,-76),(3,-71),(4,-64),
 (5,-55),(6,-44),(7,-31),(8,-16).
\]

A cyclic self-isogeny on the geometric special fibre at 293 forces the underlying invariant to reduce from one of these CM loci. Indeed \(293\nmid n\) for the four n here. On the smooth modular curve \(X_0(n)\) over \(\mathbf Z_{293}\), away from cusps the equality of the two j-maps is one Cartier equation. It does not vanish on an entire special fibre component. The special fibre is geometrically connected and smooth by good reduction for these prime-to-293 levels, and the Tate cusp of the isogeny by \(\mu_n\) has pole orders 1 and n. Thus the equality divisor through any finite point has a horizontal branch, giving the required characteristic-zero specialization over a finite extension. All the particular j-values tested here avoid the elliptic invariants. The argument uses the usual smooth modular models away from level, including the compactification at Tate cusps.

| centre | \(j\bmod293\) | remaining possible unmarked loop among \(2,5,13,20\) | CM discriminant causing it |
|---|---|---|---|
| −7 | 141 | 2 | −7 |
| −11 | 48 | 5 | −11 |
| −28 | 212 | 13 | −51 |
| −43 | 61 | 13 | −43 |
| −163 | 88 | 13 | −12 |

For every other entry the class-polynomial evaluations are nonzero, which excludes even an unmarked loop. This proves all fifteen required exclusions.

For clarity, the same enumeration gives the marked fixed divisors. On \(E[p]\), each surviving endomorphism matrix is non-scalar with distinct eigenvalues, since \(0<4n-t^2\le80\) and none of the enumerated differences is divisible by 73. For nonzero trace it must lie in the Cartan since elements of its other normalizer coset have trace zero. There is exactly one such structure, the eigenline pair, when the discriminant is non-square, and none for the split case. A trace-zero matrix can also interchange the two lines. For a split trace-zero matrix in an eigenbasis the anti-commuting axes have matrices \(\left(\begin{smallmatrix}0&a\\b&0\end{smallmatrix}\right)\) up to scalars with \(ab\) nonsquare, hence 36 choices. For a non-split trace-zero matrix acting by multiplication on \(\mathbf F_{p^2}\), the anti-commuting axes are \(z\mapsto\beta z^p\) up to scalars with \(N\beta\) nonsquare, hence 37 choices. In both descriptions an axis is the line of trace-zero generators of a non-split field, so the axes correspond bijectively to Cartan structures.

Every contributing order has units \(\{\pm1\}\). Trace zero gives one kernel up to sign, and positive trace gives two conjugate kernels since an equal kernel would identify the maps by an automorphism. Thus writing Y for the sum of internal markings and O for the sum of the anti-commuting markings, each over all ideal classes, gives lower bounds as effective divisors
\[
\begin{aligned}
F_2&\ge 2Y_{-7}+O_{-8},\\
F_5&\ge Y_{-20}+O_{-20}+2Y_{-11},\\
F_{13}&\ge Y_{-52}+O_{-52}+2Y_{-51}+2Y_{-43},\\
F_{20}&\ge Y_{-80}+O_{-80}+2Y_{-44}+2Y_{-31}.
\end{aligned}
\]
Every branch meeting the diagonal contributes at least one, with distinct kernels retained even if their targets coincide. The degrees on the right are \(38,78,82,164\), respectively. The diagonal class formula for a symmetric correspondence gives \(2(d-\mathrm{tr})\), with \(d=3,6,14,36\) and traces from the independent calculation in RANK.md. Equality of the degrees proves equality of the divisors, including the absence of further diagonal contributions.

## 3. Translation and logarithm weights

For each supplied lift \(u\) in \((\mathbf Z/q^2)[\sqrt2]\), the script checks its class polynomial, the nonzero derivative modulo q and the complete root count with conjugates. Here 2 is a nonsquare. The lift is forced by Hensel's lemma, up to the displayed choice of conjugate. All 20 listed orbits of underlying invariants, including collisions between different discriminants, pass. For the seven ordinary points the script also counts the short-curve traces by the quadratic character and checks that their Frobenius characteristic polynomials on 73-torsion are irreducible.

Here is the reason for the direction of translation. Write \(x\) for a lift with the desired full marking and target invariant u, and \(\sigma\) for unramified Frobenius. For an orbit of degree at most two in the marked divisor, take source \(\sigma x\) and target centre x. For good reduction the q-isogenies reduce to Frobenius or its dual, with marking transported, so every target reduces to \(\bar x\) in the marked curve. Indeed in the ordinary case the two order-q subgroup schemes are the connected and étale ones, giving Frobenius and the dual of Frobenius from the inverse twist. In the supersingular case the unique subgroup is the kernel of Frobenius. Prime-to-q torsion specializes compatibly and the dual composite is scalar. This reasoning requires that the **marked** point has residue degree dividing two. It is not enough to inspect j alone. One must first check that the full orbit has been used. For the seven ordinary points, the unique Frobenius-stable non-split Cartan is the internal marking. For the other CM packets used here, the special curves are supersingular over \(\mathbf F_{q^2}\) with non-elliptic invariant. Their \(q^2\)-Frobenius is scalar up to isomorphism. To see this, the two successive Frobenius maps and multiplication by q are purely inseparable maps of degree \(q^2\), so each factors through relative \(q^2\)-Frobenius with the last map an isomorphism. With an \(\mathbf F_{q^2}\)-model, the isomorphism is \(\pm1\). Thus every marking is defined over that residue field, even when its field is larger than the field of j. All CM sections here lift unramified because the j-map is étale at these invariants and the full marking is prime-to-q. The reductions are ordinary or supersingular by the usual CM splitting criterion, which applies since q is prime to the orders' discriminants.

With parameter \(T=j-u\), write the integral differential \(\omega=\sum_{r\ge0}c_rT^r\,dT\) on the target disc. Let \(\lambda_i\) be the parameter values of the \(q+1\) quotient targets, including multiplicities. Then
\[
 \Phi_q(\sigma u,u+T)=\prod_i(T-\lambda_i)
   =T^{q+1}+\sum_{i=1}^{q+1} b_i T^{q+1-i},\qquad b_i\in q\mathcal O .
\]
For an orbit sum of centres the divisor \(B_q\) can be grouped by subtracting these targets from \((q+1)x\) for each x, since the sources are just permuted. Pairing its logarithm with \(\omega\) therefore contributes
\[
 -\sum_{r\ge1}c_{r-1}\sum_i\lambda_i^r/r .
\]
This equality follows from the formal primitive on the disc and converges for all the possibly ramified targets. The coefficient of \(Z^r\) in \(\log(1+\sum b_i Z^i)\) is exactly \(-\sum_i\lambda_i^r/r\). Every term of logarithmic degree \(k\ge2\) has valuation at least \(k-v_q(k)\ge2\), including \(q\mid k\). The valuations tend to infinity even as the index r increases, because the degree k must be at least \(r/(q+1)\). Consequently after division by q and reduction the weight of \(c_{i-1}\) is \(b_i/q\bmod q\), and all \(i>q+1\) disappear. This establishes both sign and truncation without a denominator exception.

The script recomputes \(\Phi_q(\sigma u,u+T)\) by repeated synthetic division, comparing every supplied weight. For \(D=-43,-31,-83\) all seven last **two** coefficients vanish modulo \(q^2\). The archived 293-term convention is therefore sufficient. For the four supersingular centres of discriminants \(-7,-11,-28,-163\), the weight at \(i=294\) is respectively \(228,170,272,104\). Dropping it is unjustified. Every one of the nine remaining fixed-packet orbits also requires the last term. The logs list the comparisons and record all 294 entries per orbit, with both coordinates in the quadratic case. For instance the lifts for \(-28\) and \(-51\) over 212 are 12518 and 44162 modulo \(q^2\) respectively.

**Boundary of this verification.** A weight check alone does not identify a chosen internal or external axis among many supersingular markings, nor show that the vector of \(c_r\)'s supplied by an Eisenstein calculation represents the required integral regular differential. Those identifications and the pairing matrix remain separate from this certificate.

---

<a id="part-8"></a>

# Markings, cyclic correspondences, residues and bad-place cancellation

We prove the geometric identifications used by the local logarithm and differential calculations. Set \(p=73,\ q=293\). We use the smooth modular model at q. Its level group contains the scalars, has full determinant, and its order divides \(2(p^2-1)\), prime to q. Good reduction away from the level is also the hypothesis verified for these curves in the proof of Jaswal, Theorem 1.3(a). At primes 2 and 3 descent of invariant differentials by naive averaging is not required.

## 1. From a complete torsion label to a point in the chosen embedding

The cusp and geometric descriptions have to use the same basis. In [the jet note](#part-9) the basis is given by Eisenstein products \(F_{b,k}\) divided by a common scalar in the cusp frame. In an arbitrary ordered basis \(P,Q\) of 73-torsion with pairing \(16^e\) write \(A(v)=iP+jQ\) for \(v=(i,j)^t\) and \(J^2=5I\). At a short Weierstrass model the projective coordinates are
\[
 \sum_{v\ne0}\big(16^{ke\det(v,Jv)}+16^{-ke\det(v,Jv)}\big)
 E(A(v))\big(E(A(bv+Jv))+E(A(bv-Jv))\big).
 \tag{1}
\]
The plus and minus terms and the symmetric root-of-unity character remove the two sign conventions. In the basis \((c,d)\) for \(d+c\sqrt5\) the determinant is \(-N\). Transport through a basis change multiplies the determinant by exactly the factor absorbed in e. This proves agreement of the labels in the descent and (1).

Here is an intrinsic way to compute E. Use the odd function on nonzero torsion satisfying
\[
 E(U+V)-E(U)-E(V)=m(U,V)
\]
with m the secant or tangent slope for the displayed Weierstrass model, when the sum is nonzero. The function exists by the Weierstrass zeta addition formula over \(\mathbf C\) after subtracting the additive quasiperiod correction as in Jaswal §5. In the parametrization by \((\wp,\wp'/2)\) the difference is \((\wp'(u)-\wp'(v))/(2(\wp(u)-\wp(v)))\). Scaling the model scales all slopes by one common factor. On a line write \(S_i\) for the sum of slopes in the additions from U to \(iU\). Then
\[
 E(U)=-(S_{36}+S_{37})/73
\]
by oddness, and this determines E on the line and hence everywhere. This rational identity specializes at q. Indeed lift the good curve with full prime-to-q level to characteristic zero. All slope denominators used are units, since the given additions never involve a point and its negative and all used points have order 73. Thus (1) computes the projective embedding on the special fibre. Equivalently the equality with the analytic Eisenstein products is an algebraic identity after clearing denominators, and the calculated first coordinate is nonzero. Projective scaling cancels. The absolute differential scale is fixed separately by the Wronskian calculation, so no assertion about an absolute transcendental period is used here.

The seven ordinary marked points for \(-43,-31,-83\) are certified by the full quadratic equations, the degree-seven j-chart, rationality and the uniqueness of the Frobenius-stable Cartan in each fibre. The proof in jets/local293.md §§2–3 shows why the quadratic membership test is sufficient. It also proves these marked points are the CM reductions. The geometric endomorphism ring of an ordinary elliptic curve is an order in a quadratic field, so Frobenius commutes with the reduced CM action. The nonsplit algebra at 73 is preserved under specialization of prime-to-q torsion.

For the other marked points the new check scripts/marks.py uses the quadratic field with \(\iota^2=2\), \(k=j/(j-1728)\) and
\[
 y^2=x^3-3k\iota^2x-2k\iota^3 .
\]
It finds two independent rational points of order 73 by direct addition, verifies 5328 distinct nonzero labels and evaluates the pairing by the line-function chain. The search is finite in the certificate sense that witnesses are tested and the deterministic run terminates. For the four supersingular centres it conjugates Frobenius through the twist by dividing the q-powers of the coordinates by \((\iota^{146})^2,(\iota^{146})^3\), respectively. The Frobenius squares to \(-I\). The 36 anticommuting structures are all tested. Before comparing to the good table one takes the norm of each third division polynomial value and divides the norm reading by 2, since a whole shell product over the base field is squared by this norm. More precisely the coordinate scaling of the twist cancels in the zero-sum weighted product. One may use exponents modulo 73 for this calculation. Exactly one sign class gives the selected tuple, and its 228 coordinates agree projectively.

|D|row|pairing exponent|matrix J in the newly found basis, row order|
|---|---:|---:|---|
|−7|193|66|26, 7, 71, 47|
|−11|243|33|8, 4, 40, 65|
|−28|125|61|18, 28, 59, 55|
|−163|91|30|59, 5, 64, 14|

For the five other supersingular fibres we can avoid relying on any classification of the original kernel search. For an order of discriminant D put \(t=D\bmod 2,\ n=(t^2-D)/4\). On the indicated special curve over \(j\) take \(\mu\) a root of \(U^2-tU+n\) in \(\mathbf F_{q^2}\). The reductions of the two conjugate endomorphisms have the two distinct tangent scalars, by the relation and the sum t. The Padé search and the directly checked rational functions are described in jets/local293.md §4 and jets/maps.json. For clarity the certificate for \(r=f/g\) of degree n is
\[
 (x^3+ax+b)(f'g-fg')^2=\mu^2 g(f^3+afg^2+bg^3),\quad
 (f,g)=1,\quad \deg f=n,\quad\deg g=n-1 .
\]
It gives the endomorphism \((r,yr'/\mu)\) as a rational map, extending over the smooth complete curve and fixing the origin. Pulling back \(dx/(2y)\) gives scalar \(\mu\). Any different endomorphism of degree n with this scalar would differ by a nonzero inseparable endomorphism of degree at least 293. The quadratic degree law bounds that degree by \(4n\le52\). Thus this is exactly the reduced CM action of one of the two generators. This uniqueness by tangent scalar is important at \(j=212\).

The script checks the identities again, applies these maps to the torsion basis and enumerates all 2628 matrices modulo sign. Use commuting matrices for inner markings Y and anticommuting ones for outer markings O. In the indicated bases the computed axes \(2M-tI\), where M acts by the generator, are as follows.

|D|invariant|axis in row order|labels used|
|---|---|---|---|
|−8|89|14,14,48,59|36 O|
|−20|\(292+\iota\)|50,62,30,23|1 Y and 37 O|
|−51|212|15,55,64,58|1 Y|
|−51|243|17,18,46,56|1 Y|
|−52|\(233+34\iota\)|59,35,68,14|1 Y and 37 O|

Formula (1) recovers the complete sets in the coordinate files. The other roots for −20 and −52 are obtained by conjugation. The Y labels over −51 are rational as checked on the full coordinates. The O labels over 89 occur in 18 conjugate pairs, checked on the same coordinates. This explains why a trace taken only by the degree of the invariant would be wrong. For −8 and −20 the script finish.py also checks equality of the input point sets for the residue and logarithm calculations. The −51 and −52 jet inputs already use the same coordinate file. A fresh computation of all jets at these points is described in jets/local293.md §6.

## 2. Four effective correspondences

Use \(C_n\) for the sum indexed by cyclic kernels, \(T_n\) for all kernels. Every kernel is counted with multiplicity even when several targets coincide. The dual isogeny gives symmetry because composition is scalar on 73-torsion. Commutativity with \(T_q\) follows by interchanging coprime kernels. For 20, the noncyclic order-20 subgroups are exactly the ones containing \(E[2]\), followed by a subgroup of order 5 on the quotient. There are six such. Thus as actual correspondences, also on residues,
\[
 C_{20}=T_{20}-T_5=(T_2^2-3I)T_5.
\]
Indeed the three returning paths in \(T_2^2\) all quotient by \(E[2]\), whereas \(T_4\) contains that kernel once. This removes all three in the cyclic operator. Its degree is \(6\cdot6=36\).

For the extension at 293, use the subgroup moduli at the noncuspidal locus. Adding a cyclic n-kernel there is finite étale on the stack since \(293\nmid73n\). The sources of interest have automorphism group consisting of scalars, acting trivially on kernels. Globally the compactified curve with kernel is a tame quotient of smooth full level at 293 (the prime divisors of the relevant change-of-level groups exclude 293). The quotient curve is smooth, also at cusps by the Tate parameter description. The two projections are finite by properness and finite fibres, and flat by the finite Cohen–Macaulay criterion over a regular base of the same dimension. Equivalently, the cycle pushed to the smooth product is Cartier, with finite projections by the two monic modular equations and finiteness of j. It has the correct multiplicities by pushforward of the kernel curve. In particular over the five residue discs all kernels specialize individually, with the same multiplicity of targets in each geometric disc. The diagonal is not a component in either fibre. In the special fibre this follows already by finding one point with no unmarked loop for each n. Thus the diagonal restriction has no vertical component there, and the horizontal fixed divisor specializes with multiplicities. In talking about integral correspondences here we require integer coefficients and integral models. If irreducibility is required too, the cyclic kernel curve is connected geometrically by the transitive action of \(\mathrm{SL}_2(\mathbf Z/n)\) on cyclic kernels, obtained by Chinese remaindering with level 73. The map to the product is generically one-to-one since a generic elliptic curve has endomorphism ring \(\mathbf Z\).

Write \(F_n=\Delta^*C_n\). The proof and the exact class counts are in [rank/PHI.md §2](#part-7). In particular the primitive order calculation uses \(\gcd(a,b)=1\) in the integral order basis, excluding a divisible generator in an overorder. The following lower bounds from exhibiting kernels are equalities because their degrees exhaust \(2(d_n-t_n)\) by the Lefschetz formula. Here \(t_n\) is the trace on regular differentials and symmetry doubles this trace on first cohomology.

|n| \(d_n\) | \(t_n\) | \(F_n\) |degree|
|---|---:|---:|---|---:|
|2|3|−16|\(2Y_{-7}+O_{-8}\)|38|
|5|6|−33|\(Y_{-20}+O_{-20}+2Y_{-11}\)|78|
|13|14|−27|\(Y_{-52}+O_{-52}+2Y_{-51}+2Y_{-43}\)|82|
|20|36|−46|\(Y_{-80}+O_{-80}+2Y_{-44}+2Y_{-31}\)|164|

At \(-20\) the prime 2 ramifies. The sole horizontal kernel permutes the two ideal classes. The other two kernels descend, and each target of conductor doubled has a unique ascending kernel. This follows also from the index-two overlattices of a proper invertible ideal. Locally the original order at 2 is maximal. An index-two overlattice stable under the maximal order is the inverse prime ideal in the ramified case, absent in the inert case. Otherwise its multiplier ring is the index-two order, since it contains twice the maximal order and the integers. Conversely adjoining the maximal order to a proper invertible ideal of that smaller order gives an index-two overlattice, uniquely, and this recovers the ascending map. At \(-11\) the prime 2 is inert and all three kernels descend. Transport preserves the pure imaginary axis up to a 73-unit and hence both kinds of markings. This proves the divisor identity
\[
 F_{20}=T_2F_5-(Y_{-20}+O_{-20})+2Y_{-31}.
 \tag{2}
\]
We use this at the level of actual cycles. Thus no choice of a marking at the collision between −44 and −80 enters the proof. Those archived jet sums are redundant comparisons. Independent unmarked modular polynomials in height/modular.log give the following diagonal values modulo 293.

|D|2|5|13|cyclic 20|
|---|---:|---:|---:|---:|
|−7|0|6|9|23|
|−11|9|0|61|227|
|−28|168|34|0|111|
|−43|285|26|0|268|
|−163|79|18|0|60|

Use the three nonzero entries in each row.

## 3. A cancellation lemma including the primes 2, 5, 13 and 73

Let a symmetric generic correspondence C have no diagonal component. Let rational sections y,z specialize to the same geometric component of the smooth open U of a proper regular model over a local DVR. Assume the four generic pairs involving y,z avoid C. After strict unramified base change the product \(U\times U\) over the DVR is regular. The horizontal closure with multiplicities is a symmetric Cartier divisor. Let \(m(a,b)\) be the order of its pullback by the pair of sections. Symmetry gives \(m(a,b)=m(b,a)\). The diagonal restriction and the restrictions to \(a\times U\) are Cartier since they are proper on the generic fibre. Their horizontal parts are exactly the closures of \(F,C(a)\). Each restriction can have its own vertical divisor. On U every vertical order evaluated along a section depends only on the component through that section. Therefore for each restriction separately those vertical terms vanish on taking the difference \(z-y\). The horizontal symbol is
\[
 i_v^{\rm hor}(z-y,F-C(y)-C(z))
 =m(z,z)-m(y,y)-m(y,z)+m(y,y)-m(z,z)+m(z,y)=0 .
\]
The degree-zero divisor \(z-y\) has zero degree on every geometric component, so the Néron vertical correction pairs to zero too. This last step is used for the degree-zero linear combination. There is no need for an equality of the two individual diagonal intersection lengths for a single section.

At the good places away from 293 the component condition holds automatically. At 73 it follows from [Localization](#part-3). The four generic support exclusions follow from the selected nonloops at 293 and specialization of pairs. The argument applies verbatim to the positive cyclic correspondence at 20, even at 2 and 5. The older squarefree argument for \(2,3,6,10\) does not imply this assertion. In particular the deduction here is independent of whether a degeneration has a vertical diagonal. The lemma says nothing about mixed heights between different packets, which do require the separate vertical calculation in [HEIGHT.md](#part-10).

---

<a id="part-9"></a>

# The geometry behind the 293-adic logarithm rows at level 73

## Scope and dependencies

This note concerns the good model of the nonsplit normalizer quotient at
\(q=293\), of level \(p=73\), genus \(193\), with its 36 cusps \(C\).
We take this modular interpretation and the usual smooth model at a
prime outside the level as basic inputs. Write \(M=K_X+C\), of degree 420.
All calculations below concern its special fibre unless specified otherwise.

The actual inputs for the high jets are Tate products, projective points,
the lifted CM invariants and a candidate classical modular polynomial.
In particular no high torsion jets are used. We check the polynomial,
the point equations, the finite field of each point and the complete
ordinary labels. Supersingular label identification uses the maps below
together with the separate torsion-coordinate calculation in
[marks.log](logs/marks.log). The CM class polynomial inputs and lifts
are in [class.json](height/class.json) and [cm.log](height/cm.log).
The direct \(-44,-80\) labels serve as extra checks. Their log sums can
be obtained without any label input at those two discriminants.

I inspected [Jaswal, arXiv:2611.25183v1](https://arxiv.org/pdf/2611.25183v1),
pp. 3, 6–10 and 13–17, including the conditions on the integral splitting,
the power sum argument and the construction of the Eisenstein products.
Its Proposition 5.1 concerns level 121. The following gives the changes
needed here. I use the standard theorems of Riemann–Roch, Serre duality,
Clifford, and the q-expansion principle, with no claim of consulting
original editions of those general theorems.

## 1. Geometric basis and Hecke conventions

Write \(v=(c,d)\) for \(d+c\sqrt5\) over \(\mathbf F_{73}\) and
\(N(v)=d^2-5c^2\). Use the weight-one Eisenstein series \(e_v\) of
Jaswal §5, with denominator 73. Put \(z=Q^{1/73}\) for the Tate
parameter \(Q\). For a primitive 73rd root \(\zeta\), the constant term
is \(c/73-1/2\) when \(0<c<73\), and
\((\zeta^d+1)/(2(\zeta^d-1))\) for \(c=0\).
The remaining terms are
\[
 -\sum_{s=\pm1}s\sum_{m,r\ge1,\ m\equiv sc\bmod 73}\zeta^{srd} z^{mr}.
\]
The products in use are
\[
 F_{b,k}=\sum_{v\ne0}(\zeta^{kN(v)}+\zeta^{-kN(v)})
 e_v(e_{(b+\sqrt5)v}+e_{(b-\sqrt5)v}).
\]
The analytic formula via the Weierstrass zeta function is unchanged
under replacement of 121 by 73. Subtracting the quasiperiods gives the
weight-one transformation law on indices. The determinant action on
the coefficient field sends \(\zeta\) to its determinant power.
Multiplication by a nonzero field element has determinant its norm, so
the summation is invariant by reindexing. Conjugation exchanges the
two factors inside parentheses and changes the sign in the character,
also leaving the sum unchanged. These are thus weight-two forms on the
quotient. At noncuspidal ramification, invariant regular differentials
descend since the quotient is tame at 293. At each cusp the full-level
parameter remains a parameter since there are no nontrivial unipotents
in the normalizer. The coefficients are 293-integral. The good fibre
is geometrically integral, so an integral expansion at a cusp excludes
a vertical pole.

For clarity use \(f_i=F_i\,dz/z\) at the cusp as the projective basis.
The actual weight-two differentials \(F_i\,dQ/Q\) are \(73 f_i\).
The index pairs come from wave 2 curve/chosen.json.
At the 36 cusps substitute \(\zeta=16^a\) for \(1\le a\le36\).
The operators on the coefficients have the rule
\[
 (T_\ell f)_{a,k}=f_{a/\ell,\ell k}
       +\ell\,\mathbf 1_{\ell\mid k} f_{a\ell,k/\ell}
\]
for primes outside the level. Indeed the index-\(\ell\) overlattices
of the lattice at \(\tau\) give \((\tau+b)/\ell\), with \(b\equiv0\)
modulo 73 representing the residues modulo \(\ell\), and \(\ell\tau\).
Summing the former picks out multiples of \(\ell\). The transported
bases give the two determinant actions as in Proposition 5.1(d),
since the scalar \(\ell I\) belongs to the normalizer.

[check_basis.py](jets/check_basis.py) obtains rank 228 from the first 421
coefficients at one cusp. This is \(h^0(M)\). The residue matrix has
rank 35. The supplied kernel matrix \(B\) yields regular forms
\(\omega=73 f B\), with the first 193 positive coefficients of
\(fB\) having determinant 92. The reduced regular space lifts by smooth
proper base change. The same script independently checks \(T_2,T_3,T_5\).
[bridge.py](jets/bridge.py) computes these and \(T_{13}\) from the shorter
expansions at all cusps. On regular forms \(T_q\) is Cartier because
\(q\equiv1\pmod{73}\) and the second term vanishes modulo \(q\).
The resulting equality of expansions identifies the operators by injectivity.
The match to the supplied matrix for \(T_q\) is checked below.

## 2. An elementary point certificate

[quadrics.py](jets/quadrics.py) checks all 26,106 products on 203 supplied
representatives, including the 18 redundant conjugates from \(-8\).
Jets through degree 23 at 36 cusps suffice since \(36\cdot24>840\).
The 648 chosen independent products form a basis by Riemann–Roch.
For each row \(l\) on \(V=H^0(M)\), the evaluation of every product
agrees with one linear functional \(\lambda\) on \(H^0(2M)\)
defined by these 648 values.

Here is a proof that this test suffices, even without using a theorem on
generators of the ideal. Work over the algebraic closure. By duality,
\(\lambda\) defines
\[
 0\to K_X-M\to E\to M\to0.
\]
The connecting map \(V\to V^*\) is cup product by the extension class.
Its pairing on \(V\times V\) is \(\lambda(st)=l(s)l(t)\).
Thus \(h^0(E)=227\), since \(\deg(K_X-M)<0\). Saturate the line spanned
by a nonzero section to a line subbundle \(A\subset E\). Wedge with
that section maps into \(H^0(K_X)\), giving \(h^0(A)\ge34\). If
\(h^1(A)>0\), Clifford and duality would give
\(227\le h^0(A)+h^0(K_X-A)\le194\). Hence \(A\) is nonspecial and
\(h^0(A)=227\) because \(E/A=K_X-A\) has no sections. It follows
that \(\deg A=419\). Its map to \(M\) is nonzero since the kernel
has negative degree. Consequently \(A=M(-P)\) for a point \(P\), and
\(\ker l=H^0(M(-P))\). This proves membership. The complete linear
series is an embedding by the degree bound, so the point is unique.

## 3. Independent coordinates, jets and differential scale

[chart.py](jets/chart.py) constructs a new set of equations from
\(f_b f_i\) for \(0\le b<4,\ 0\le i<228\). There are 264 linear
relations among these 912 ordered products, including the commutativity
relations. In the affine chart \(f_0\ne0\), write \(r_i=f_i/f_0\).
At each tested point the Jacobian of the relations together with
\(r_0=1,\ r_1=r_1(P)+t\) has full column rank, verified by elimination
over \(\mathbf F_{293}\) on real and imaginary components with
\(\iota^2=2\). Since the point is on a smooth embedded curve, this
implies \(t\) is a parameter. The actual curve expansions therefore
exist. Full column rank makes each next coefficient unique. If
\(\sum R_{bi} r_b r_i=0\), then in degree \(m\ge2\) the known part
is \(\sum R_{bi}\sum_{0<k<m} r_{b,k}r_{i,m-k}\).
[matrix.cpp](jets/matrix.cpp) applies a left inverse to those sums up through
degree **294**.

In the cusp frame with \(\theta=z\,d/dz\) interpolate
\(W=f_0\theta f_1-f_1\theta f_0\in H^0(3M)\), equivalently
\(f_0^2 d(f_1/f_0)\). The 1,296 jet rows exceed degree 1,260 and have
rank 1,068. Thus \(W(r)=dt/f_0\) and
\(\omega/dt=73 r B/W(r)\) exactly. This fixes both sign and factor.
For \(7M\) multiply the 648 product basis by
\(f_0^{5-k}f_1^k\) for \(0\le k\le5\). Impose the first 73
coefficients zero at all cusps on a denominator \(D\), rank 2,628,
and interpolate \(N=jD\) using 82 terms at each cusp, rank 2,748.
The identity follows since \(36\cdot82>2940\), using
\(j=z^{-73}+744+O(z^{73})\) and the imposed vanishing. It needs
155 coefficients of each input. Five candidate denominators suffice
for the entire set. Inverting one unit denominator at each point
gives the desired \(j\), with nonzero linear term. The points avoid
the cusps since every denominator vanishes there. The reconstructed
invariants also avoid \(0,1728\).

For the ordinary rows from \(-43,-31,-83\), the rational invariants
and Frobenius traces on the standard short models are respectively
\((61,-22)\), \((224,-26),(225,-26),(249,-26)\), and
\((103,-33),(122,33),(182,33)\). Direct point counts in
[jets.py](jets/jets.py) check this. The characteristic polynomial on
73-torsion is irreducible in each case and the trace is nonzero
modulo 73. A stable nonsplit Cartan must therefore be the centralizer
of Frobenius, which contains the reduced CM order. Since the supplied
points are rational in this fibre, they have exactly that label.

## 4. Small supersingular endomorphisms without choosing kernels

[maps.py](jets/maps.py) constructs [five maps](jets/maps.json) for \(-8,-20,-51,
-51,-52\) on the models with coefficients
\(a=-3k\iota^2,b=-2k\iota^3, k=j/(j-1728)\).
For \(t=D\bmod2\) and \(n=(t^2-D)/4\), a CM endomorphism
and its conjugate have tangent scalars the two roots of
\(U^2-tU+n\) after reduction. They are distinct. Choose one \(\mu\).
With \(F=x^3+ax+b\) we construct a reduced fraction \(r=f/g\)
of degree \(n\) with leading behaviour \(x/\mu^2\) satisfying
\[
 F(x)r'(x)^2=\mu^2 F(r(x)).
\]
Set \(z=1/x\), \(R=zr\). The equation becomes
\((1+az^2+bz^3)(R-zR')^2=\mu^2(R^3+az^2R+bz^3)\).
The multiplier of \(R_l\) in the difference is
\(-(2l+1)/\mu^2\) for \(l>0\), a unit in the required range
\(l<2n\). Padé interpolation in bidegree \((n,n-1)\) produces the
candidate. The polynomial identity, gcd and degrees are checked.

The induced morphism \((x,y)\mapsto(r,yr'/\mu)\) fixes infinity,
has degree \(n\) by the two degree-two maps to the line and has
differential scalar \(\mu\). It equals the corresponding reduced
CM endomorphism. Indeed their difference has zero differential and
degree at most \(4n\) by the quadratic degree law. Here
\(4n\le52<293\), so a nonzero inseparable difference is impossible.
Thus the action on the 73-torsion identifies the correct CM axis
even at \(j=212\), where the two orders \(-28,-51\) collide.

## 5. An exact certificate for the modular polynomial

[check_phi.py](jets/check_phi.py) verifies wave 2 logs/phi.json modulo
\(q^2\). By the classical Kronecker congruence,
symmetry and monicity, write
\[
 \Phi_q(X,Y)=(X^q-Y)(X-Y^q)+qR(X,Y)\pmod {q^2}
\]
with symmetric \(R\) of bidegree at most \((q,q)\).
One can also get the congruence by reducing the Tate branch
\((j(Q),j(Q^q))\), giving divisibility modulo \(q\) by \(Y-X^q\),
and using symmetry and monicity. In characteristic zero put
\(x=j(Q),y=j(Q^q)\) and \(\delta=(x^q-y)/q\bmod q\).
Substitution gives
\(R(x,x^q)=(x^{q^2}-x)\delta\).

From the supplied polynomial subtract the displayed leading part
and divide by \(q\) to get \(R_0\). Verify the symmetry, bounds and
\[
 S(X) R_0(X,X^q)=(X^{q^2}-X)G(X)
\]
exactly using the candidate \(G,S\) of degrees 316, 24.
Independently calculate \(Qx\) modulo \(q^2\) from
\(1728 E_4^3/(E_4^3-E_6^2)\), using integer divisor sums.
The equality
\[
 (Q^{24}S(x))(Q^q\delta)=Q^{24+q}G(x)\pmod {Q^{86167}}
\]
is checked over the residue field. The truncation exponent is
\(q^2+q+24+1\), so multiplying \(S(x)\delta-G(x)\) by
\(x^{q^2}-x\) yields a series of strictly positive order. This
is also a polynomial in \(x\), hence zero. Thus \(R-R_0\) vanishes
at \((X,X^q)\) and \((Y^q,Y)\), forcing divisibility by two relatively
prime factors with product of bidegree \((q+1,q+1)\), and equality.
This certificate uses the rational reconstruction idea of the
repository's 71 appendix, with independent exact arithmetic.

## 6. Why all 294 coefficients and the full residue fields occur

Let \(A\) be any of the Galois-stable CM divisors used here, and
\(B_q=q+1-T_q\). Work with each geometric target \(P\) of \(A\),
counting its multiplicity, and let \(u=j(P)\) in the unramified
lift. In this argument \(P\) denotes the CM section and its reduction
when indicating the target residue disc. Every point has degree
one or two on the special fibre. The lifts have the same Frobenius
orbits, since the class roots are simple, \(j\) is étale here,
and the prime-to-293 level lifts uniquely up to the scalar
automorphisms. The CM divisors in question, including the outer sums,
are stable as whole sets. Thus \(\sigma P\) is a section of the
divisor, for arithmetic Frobenius \(\sigma\).

The Eichler–Shimura specialization on divisors is the sum of the
Frobenius graph and its transpose. This is the formulation following
Lemma 2.8 of Jaswal for modular curves with scalars in the level
group and full determinant, with \(q\) outside the level. Equivalently
for these points, on an ordinary curve the two possible special
kernels correspond to Frobenius and its dual, and on a supersingular
curve there is just the Frobenius kernel. Level transport by the dual
inverts the transport up to a scalar. Hence *all* \(q+1\) images
of \(\sigma P\) specialize to \(P\), since \(\sigma^2P=P\) at the
level of the complete point. No other source orbit is needed. This is
why the same displacement calculation suffices in the ordinary and
supersingular packets here. The assertion would require modification
for a point of higher orbit length.

Set \(X=j-u\), an integral parameter. The \(q+1\) displacements
\(s_i\) of the quotients, counted with multiplicity, have polynomial
\[
 \Phi_q(\sigma u,u+X)=X^{294}+\sum_{m=1}^{294}b_m X^{294-m}.
\]
The nonleading coefficients lie in \(q\mathcal O\) for unramified
\(\mathcal O\). In the formal logarithm of
\(\prod_i(1-s_i Z)=1+\sum b_m Z^m\), powers of order \(a\ge2\)
contribute zero modulo \(q^2\), as \(a-v_q(a)\ge2\). It follows
that \(-\sum_i s_i^m/m\equiv b_m\pmod{q^2}\) for every \(m>0\)
where \(b_m=0\) beyond 294. The series obtained by evaluating
primitives converges since each displacement has positive valuation.
This sign comes from the minus sign in \(B_q\). Dividing the integral
by \(q\), the per-target row is
\[
 \sum_{m=1}^{294}\bar b'_m[X^{m-1}](\omega/dX),
 \qquad \bar b'_m=(b_m/q)\bmod q .
\]
Thus lifts modulo \(q^2\) suffice. The weights at index 294 for
the five centres in order are \(228,170,272,0,104\). On \(-8\)
they are 239. Its 36 labels at rational \(j=89\) are 18 conjugate
pairs. A representative of each pair contributes twice its real
part in the sum. Rational labels contribute once.

Here is our independent calculation of the displayed functional.
Substitute \(X=X(t)\) from §3, \(U=X/t\) and
\(V(X)=\sum\bar b'_m X^{294-m}\). By invariance of differential
residues the answer is
\[
 [t^{293}]\frac{73\,r(t)B\,V(X(t))}{W(r(t))\,U(t)^{294}}.
\]
In particular the excess order in the coordinate is essential:
\(U\bmod t^{294}\) requires \(X\bmod t^{295}\). In the code the
293rd power of \(U\) uses just the constant and the linear
coefficient with Frobenius applied. The tangent is
\(73r(0)B/(W(r(0))U(0))\). This calculation never differentiates
a 293rd power to try to recover the missing coefficient.

The [second jet run](jets/jets2.log) checks all 185 closed points,
356 geometric points, giving 68,708 entries for each of logarithms
and tangents after conjugation. It also checks
\[
 [t^{292}](\omega/dt)
    = \big((\omega/dt)(0) T_q\big)^q
\]
for every representative in this new parameter. This equation is
the local Cartier rule. Each of the seven ordinary tangent rows
is cyclic under \(T_5\) by direct determinant tests. As Cartier
commutes with \(T_5\), these identities already determine \(T_q\).
The supplied \(T_q\) commutes with \(T_5\) and passes the tests.
The [matrix bridge](jets/bridge.log) verifies the power coordinates
\(T_2,T_3,T_5,T_{13},T_{293}\) against the supplied modular-symbol
polynomial expressions via a cyclic row of determinant 272.
Checking a polynomial identity on this row suffices for any operator
commuting with \(T_5\). The characteristic polynomial is the monic
degree-193 polynomial verified on that row.

## 7. Height interpolation and precise conditional status

For a rational CM divisor \(A\), its complete trace gives
\(v(A)=q^{-1}\log_J[B_q A]\bmod q\) by §6.
For \(A=Y_D\), \(D=-43,-31,-83\), the Krylov matrices with rows
\(v(A)T_5^i\), \(0\le i<193\), have determinants \(64,6,180\).
The bridge verifies the agreement of the independently traced sums
with wave 2. It also checks the index-two transport identities for
\(-28,-44,-80\). The latter two sums may be replaced by
\(v(Y_{-11})T_2\) and \(v(Y_{-20}+O_{-20})(T_2-I)\) respectively.
Indeed at \(-11\) the prime 2 is inert, at \(-20\) ramified.
The sole horizontal kernel in the latter case permutes ideal classes.
Every descending target has its unique ascending kernel, and transport
is invertible on 73-torsion and preserves the pure CM line. This
explains why labels at \(-44,-80\) are redundant here.

The following conclusions require the arithmetic rank upper bound
193 and the independent geometric calculation of the mixed heights.
The supplied Hecke polynomial for \(T_5\) has squarefree reduction
as checked in the rank calculation. Then \(\mathbf Z_q[T_5]\) is
a product of unramified integer rings and the regular lattice and its
dual are free of rank one over it, factor by factor by the simple
spectrum. The commuting integral endomorphisms are this ring.
Hecke endomorphisms over \(\mathbf Q\) act faithfully on the
rational tangent space in characteristic zero and retain this
faithfulness by tensoring. Thus assumption (M) of Jaswal holds.
The determinant of \(1-T_q\) modulo \(q\) is 195, so (B) holds
by Eichler–Shimura. The determinant of \(T_q\) is 71.
Lemmas 2.1 and 2.2 supply an isotropic Hecke-stable integral
complement and self-adjointness. Proposition 2.6 applies to divisors
of degree zero on each geometric residue disc, including ramified
points. For mixed heights the two special supports are disjoint since
the ordinary reductions have distinct geometric endomorphism fields
and cannot be isogenous. Their local term at 293 vanishes modulo
\(293^2\). For general degree-zero divisors the missing-disc
integrality is precisely Lemma 2.8 under (B).

The Mordell–Weil lattice has integral normalized logarithm by (B).
The unit determinants and rank bound give three integral bases and
the isomorphism onto the full dual lattice. For an ordered pair
of these bases, each mixed height divided by \(q\) is assumed
integral for the 211 supplied indices. Their operator-coordinate
matrix has an invertible 193-row submatrix, determinant 48.
Nakayama therefore gives generation over \(\mathbf Z_q\) before
reduction. Self-adjointness gives all mixed values on the two bases
by interpolation in \(T_5\), proving integrality of \(\beta\).
This reasoning avoids invoking Jaswal's Proposition 2.9 or its
component-group hypothesis.

[basis.log](jets/basis.log) checks every one of the 633 mixed equations
against the supplied horizontal sums and Brandt inputs, reconstructing
the vertical correction for the given intersection matrix. The
checks evaluate \(v(Y_a)\beta(v(Y_b)T_m)^t\) directly, with no
saved moments. Since the bases are invertible, a passing matrix
is unique. The supplied symmetric matrix has determinant 263.
[bridge.log](jets/bridge.log) re-evaluates all fifteen \(H,Q\) entries
from the independent logarithms, recomputed Hecke actions and
this matrix. All agree. These checks test linear algebra and the
logarithm scale. The intersection formulas, identification of
Brandt coordinates, modular-symbol rank computation and separate
third-kind construction are external to this note.

## Reproduction and bounds

Run **bash rerun.sh** from this directory, with Python 3, NumPy,
a C++ compiler and GMP headers. The script assumes the verified
repository at ../evidence/source and ../height/class.json. The
comparison to the other cusp calculation is optional when those
files are absent. [compare.log](jets/compare.log) checks 1,272,240 input
coefficients across the 36 cusps with that computation.

The arithmetic in [check_basis.py](jets/check_basis.py) uses exact
Kronecker substitution with 64-bit lanes, bounded by
\(148N\cdot292^2\) per shell. [poly.cpp](jets/poly.cpp) similarly
uses lanes bounded by \(86168(293^2-1)^2<2^{63}\).
The quadratic verification uses binary64 for sums of nonnegative
integer products bounded by \(648\cdot292^2<2^{53}\). The 32-bit
jet recurrence in [matrix.cpp](jets/matrix.cpp) has accumulators bounded
by \(\max(3\cdot293,1368)292^2<2^{31}\). Remainders in the
linear solver use nonnegative inputs. Operations in the quadratic
field in maps.py use ordered pairs of small exactly represented
integers in the two slots of Python complex, with multiplication
explicitly implemented for \(\iota^2=2\). All external files
are read as data.

### Direct check of the 211 mixed-height operators

[all_hecke.py](jets/all_hecke.py) uses the other Tate calculation in
../logs/cusp*.bin, allowing enough terms to check every mixed index
geometrically. For \(m\) prime to the level and \(q\), summing all
subgroups of order \(m\) gives
\[
 (T_m f)_{a,k}=\sum_{bc=m,\ b\mid k}
 b f_{[ab/c],kc/b}.
\]
This follows by multiplying the prime formula in §1 and using
\(T_{\ell^{h+1}}=T_\ell T_{\ell^h}-\ell T_{\ell^{h-1}}\).
Indeed the first prime summand gives the terms with the old divisor
\(b\) dividing \(k\ell\). The second gives the ones with new
divisor \(\ell b\) dividing \(k\), and the subtraction removes the
excess terms as follows. For \(b=\ell^j\) in the first summand,
\(1\le j\le h\), the condition is
\(\ell^{j-1}\mid k\), the coefficient is \(\ell^j\), the cusp
multiplier is \(\ell^{2j-h-1}\), and the index is
\(k\ell^{h+1-2j}\). These are precisely the terms of
\(\ell T_{\ell^{h-1}}\) at divisor \(\ell^{j-1}\). Hence just
the first summand at \(j=0\) and the second summand remain.
The coprime formula follows by independent divisors.

Using \(1\le k\le7\) at 36 cusps needs at most \(7\cdot229\)
terms after the constant term. The resulting 252-row evaluation map
has rank 193. Compare its image under the displayed rule with the
given polynomial in the geometric \(T_5\), evaluated in a cyclic
basis. The [comparison](jets/all_hecke.log) checks 10,262,196 entries
by integer-valued matrix products of length at most 228 with entries
initially below 293. This also checks the link between the coordinate
inputs for \(-8,-20\) used in the torsion identifier and in the
logarithm calculation. All comparisons passed. The optional step of
rerun.sh uses these extra cusp files if present.

---

<a id="part-10"></a>

# Mixed cyclotomic heights at level 73

## Scope and references

Let \(p=73,\ q=293,\ X=X_{\rm ns}^{+}(p)\). The operator \(T_n\) in this note sums **all** order \(n\) subgroups, including noncyclic subgroups. Write \(Y_a\) here for the rational divisor of all CM classes of discriminant \(-a\) with the Cartan subgroup supplied by the CM ring. Put \(B=(q+1)-T_q,\ G_a=BY_a\) and \(a,b\) distinct in \(\{43,31,83\}\). I derive the formula for \(q^{-1}h(G_a,T_mG_b)\bmod q\), independently recompute all 633 values, and recover the proposed matrix subject to the Hecke and logarithm inputs stated in the final section. No external theorem identifying the rational points at level 73 is used.

Sections and statements checked against the original texts, with local copies and digests in this directory, are as follows.

* [J] Manvir Jaswal, [The rational points of the non-split Cartan modular curve of level 121](https://arxiv.org/pdf/2611.25183v1). Section 2 pp. 6–9, Theorem 1.3 pp. 4–5, Remark 8.2, Lemmas 12.2–12.5 and proof of Theorem 1.3(a) pp. 32–35, and Proposition 12.7 p. 37. Lemmas 2.1–2.2 use Hecke stability and multiplicity one on the differential lattice. Proposition 2.6 and Corollary 2.7 apply to divisors of degree zero on each geometric disc, including ramified supports, with disjoint reduction supports in the pairing. Theorem 1.3(a) covers every finite prime away from the level, including primes dividing the index or discriminants. Part (b) requires level prime \(3\bmod4\). Proposition 12.7 is stated for level 121. I use neither of the latter two results as a level-73 statement.
* [HY] B. Howard and T. Yang, [Singular moduli refined](https://arxiv.org/pdf/1202.6410), Remark 2.15, Lemma 2.16, Proposition 2.18, Theorem 2.21 and Lemmas 2.23–2.24. These are the input counts and lifting lengths cited by [J] for coprime fundamental discriminants. In particular the count per orbit of oriented CM pairs has factor \(w_1w_2/2\) in Proposition 2.18. The deformation length at an inert-in-both prime is \((\operatorname{ord}_{\mathfrak p}\deg_{\rm CM}+1)/2\). At a prime ramified in one field the different enters as in Lemma 2.24. I invoke [J]'s translation to \(x\), including its normalization by the ramification index. I checked the hypotheses and factors and rely on the theorems of [HY].
* [EP] B. Edixhoven and P. Parent, [Regular models of modular curves in prime level over \(\mathbf Z_p^{\rm ur}\)](https://ems.press/content/serial-article-files/48622), Doc. Math. 29 (2024), Theorem 3.4 and Figure 6, pp. 1038–1039. The branch \(p=12k+1\) with \(p\ge13\) applies.
* [H] S. Hashimoto, G. M. Lido, D. Lombardo, N. Mascot and P. Parent, [Equationless quadratic Chabauty for non-split Cartan modular curves](https://arxiv.org/pdf/2608.10919v2), Propositions 5.2.1, 5.2.9, Corollary 5.2.10 and §5.4 Table 1. The nonexceptional supersingular case applies to all six invariants. The proof below computes the needed inverse of the component pairing directly on the graph in [EP].

The mathematical inputs include standard good reduction and complex uniformization facts for elliptic curves and classical CM specialization, as in [J, §12] and [H, §5.2]. Individual upstream citations of these works are not all reaudited.

## 1. Reduction and the local height sign

All three negative discriminants are odd, prime, fundamental and pairwise coprime. Their unit groups have order 2. For each pair, 73 is inert in both fields and 293 splits in both. These Legendre conditions were evaluated in vertical.py. The exact class polynomials, all simple roots over \(\mathbf F_{293}\), and the reductions at 73 are derived separately in [CM.md](#part-6). The reductions at \(q\) are ordinary, also certified by the nonzero traces there.

The \(q\)-adic local term is zero modulo \(q^2\). Here is the disc check needed before applying [J, Prop. 2.6(b)]. At an ordinary good lift exactly one order \(q\) subgroup is the kernel of reduction on \(q\)-torsion. Indeed the formal group has height one and there are \(q\) distinct geometric torsion points in that kernel counting zero. Its finite flat closure is connected in the special fibre, and the other \(q\) subgroups have étale reductions. Their targets in the special fibre are respectively Frobenius and the inverse Frobenius twist. This applies to the transported level structure too, since the dual composition is a scalar on the prime-to-\(q\) torsion. Thus the cycle of reductions of \(T_qY_a\) is \(({\rm Fr}+q{\rm Fr}^{-1})\overline Y_a=(q+1)\overline Y_a\). The reductions are counted with all kernel multiplicities. Consequently \(G_a\) has degree zero on each geometric disc, and so does \(T_mG_b\) by the same argument applied to \(T_mY_b\), as \(q\nmid m\). The ordinary endomorphism algebras contain and therefore equal the two different CM fields. Isogenous ordinary curves have the same endomorphism algebra. The two supports thus have disjoint reductions. This argument does not assume that ramified points of \(T_qY_a\) are sections over unramified rings.

For an integral isotropic splitting use the signs of [J, §2], with \(\log_q q=0\). At \(v\ne q\) the contribution is \(-i_v\log_q v\), where \(i_v\) includes the vertical correction of the Néron pairing on divisors of degree zero. The identity
\[
 -\log_q(v)/q\equiv f_q(v):=(v^{q-1}-1)/q\pmod q
\]
follows by taking the logarithm of \(v^{q-1}\). The denominators below are units at \(q\). In particular the sign multiplying \(f_q\) is positive.

## 2. Horizontal intersection away from 73

For a given \(n\ge1\), \(73\nmid n\), write \(D=ab,\ F=\mathbf Q(\sqrt D),\ L=\mathbf Q(\sqrt{-a},\sqrt{-b})\). For
\[
 0<x<n\sqrt D,\quad x\equiv n\bmod2,\quad
 \nu_x=(x+n\sqrt D)/2,\qquad M_x=(Dn^2-x^2)/4,
\]
write \(e_{\mathfrak r}=\operatorname{ord}_{\mathfrak r}\nu_x\). Call a prime of \(F\) obstructing when it is inert in \(L/F\) and \(e_{\mathfrak r}\) is odd. The extension is unramified at finite primes since the two discriminants are coprime. Retain precisely the \(x\) having one obstructing prime. Write \(v(x)\) for its residue characteristic, \(b_x\) for its exponent and \(R_x\) for the product of \(e_{\mathfrak r}+1\) over primes splitting in \(L/F\). The other inert primes contribute 1. Let \(H_v(n)\) denote the horizontal intersection of \(Y_a\) and \(T_nY_b\) on the indicated regular model.

For \(v\ne73\), [J, Thm. 1.3(a)] with \(\ell=73,e=1\) gives
\[
 H_v(n)=\sum_{\substack{x\ {\rm retained}\\v(x)=v,\ 73^2\mid M_x}}R_x(b_x+1)/2 .
 \tag{1}
\]
The \(w_1w_2/8=1/2\) factor in the original formula is removed by combining \(x,-x\), since \((\nu_{-x})\) is the conjugate ideal, and \(x=0\) cannot satisfy the level condition. In the proof of (1) the factor 2 at a prime ramifying in \(F\) in [J, Lem. 12.2] cancels the denominator 2 in the normalized length in [J, Lem. 12.4]. The Cartan condition is \(73^2\mid M_x\) by [J, Lem. 12.5]. In particular every \(v\mid n\) remains eligible. The prime \(q\) splits in both CM fields and cannot obstruct.

## 3. Horizontal intersection at 73

Work over a complete strict unramified ring \(W\). The supersingular \(j\)'s are nonexceptional, as 73 is \(1\bmod12\). There are six. For instance for \(k=j/(j-1728)\) the coefficient of \(x^{72}\) in \((x^3-3kx-2k)^{36}\) is \(k^{12}\) times a polynomial of degree six, using 18 through 24 cubic terms. The six distinct supersingular reductions from the inert discriminants of CM.md already give six roots. In the [EP] model the arm above \(s\) has a single multiplicity-one component \(F_s\). Every unramified section must pass through the smooth part of some \(F_s\), by intersecting with the total fibre. The components \(F_s\) map to the corresponding \(s\), and a cusp specializes on the central component.

For an unramified lift \(\tilde s\) the coordinate \(u_s=(j-\tilde s)/73\) is regular on the smooth open of \(F_s\) by [H, Prop. 5.2.9]. Indeed its divisor there has no poles, the horizontal poles being cusps, and the vertical order on \(F_s\) is zero. Its restriction is a coordinate on that component by [H, Cor. 5.2.10]. Thus at a smooth point with coordinate \(\bar u\), \(u_s-\tilde u\) is a formal parameter over \(W\). For two distinct unramified sections with different underlying \(j\)'s and supersingular reduction the horizontal length is exactly
\[
 \max\{0,\operatorname{ord}_{73}(j_1-j_2)-1\}.
 \tag{2}
\]
Distinct components give zero. On one component the parameter separates different residues, and the length for equal residues is the valuation of the parameter difference. This also proves uniqueness of an unramified Cartan lift of a fixed nonexceptional \(j\) whenever it exists.

For the discriminants used in the heights, the underlying \(j\)'s lift over \(W\) by the simple roots found in CM.md. The short model is good. The CM action over the unramified quadratic field at 73 is defined over \(\operatorname{Frac} W\) since its action on the tangent space in characteristic zero is faithful. Hence the inner Cartan marking is defined there. Every kernel of order \(n\) prime to 73 lifts uniquely by finite étaleness, and its quotient has good supersingular reduction, with transported marking. The two fields of complex multiplication are different, so the two \(j\)'s cannot be equal in characteristic zero. Thus (2) applies also to all the Hecke translates.

The no-level count follows from [J, Lem. 12.2] at \(v=73\). Here \(73\) splits in \(F\), so \(\kappa_v=1\), both branches are inert in \(L/F\), and at most one divides \(\nu_x\), since \(73\nmid nD\). Hence for a retained \(x\) obstructed above 73, \(b_x=v_{73}(M_x)\) is positive odd. Each kernel giving a common \(j\) in reduction yields exactly two isomorphisms to the chosen target, related by sign. There are no extra automorphisms. Conversely every reduced degree-\(n\) map gives such a kernel and isomorphism. At the unmarked level, lifting this map to \(W/73^r\) is equivalent to equality of the two \(j\)'s there. Indeed the kernel lifts uniquely, and the local moduli coordinate is \(j\) with only the two signs acting trivially. Thus [J, Lem. 12.4] gives unmarked length \((b_x+1)/2\). Dividing the count by two for signs and combining \(x,-x\) removes the factor two, since [J, Lem. 12.2] has coefficient \(w_1w_2\kappa_v/4=1\) here. Formula (2) now gives
\[
 H_{73}(n)=\sum_{\substack{x\ {\rm retained}\\v(x)=73}}R_x(b_x-1)/2,\qquad
 c_a^{\,t}S_n c_b=\sum_{\substack{x\ {\rm retained}\\v(x)=73}}R_x .
 \tag{3}
\]
Here \(c_a\) counts geometric specializations on the six \(F_s\), and \(S_n\) maps each supersingular invariant to the sum of the quotient invariants, counting all kernels. The right-hand equality is the same reduced count before assigning any length. In applying (3) the no-level count does not include [J, Lem. 12.5]'s extra condition. Positive horizontal length already implies \(73^3\mid M_x\). The second equality crucially includes \(b_x=1\).

## 4. Moving the Hecke operators and adding the vertical term

At good \(v\ne q\), the projection formula for the horizontal pairing with \(T_q\) works in arbitrary degree. To spell out the geometric point, take the horizontal closure of the symmetric correspondence in the product of the smooth models. It is Cartier and finite over each factor. Indeed the coarse \(j\)-map is finite on the usual good model, and over a fixed finite \(j\) the other \(j\) satisfies a monic modular equation. At a cusp only cusps can occur, by symmetry and monicity. Properness then gives finiteness. The closure is Cohen–Macaulay as a hypersurface in a regular scheme, hence flat over the regular base curve of the same total dimension. Pullback to a section consequently has no vertical component. Evaluating the symmetric Cartier equation on two sections, allowing base extension with normalized valuations, gives the required equality for \(T_q\). This includes \(v=2,3\), with the good model as in the proof of [J, Thm. 1.3(a)].

At 73 the corresponding equality for the horizontal pairing follows directly from (2). For any \(r\ge1\), the number of \(q\)-kernels for which the two unmarked \(j\)'s agree modulo \(73^r\) is half the number of isogenies over \(W/73^r\) between the fixed good models of that degree. The factor two again counts the signs and the kernels lift uniquely. Duality interchanges the two sides. Summing over \(r\ge2\) proves the equality of horizontal lengths even on this nonsmooth model. Thus the horizontal contribution of \(B\) on both sides uses \(B^2 T_m\). Since \(T_q^2=T_{q^2}+qI\) for all-subgroup operators, its reduction is \(T_m-2T_{mq}+T_{mq^2}\) when \(q\nmid m\).

To compute the vertical term let \(M\) be the full geometric intersection matrix. Write \(A\) for the central component of multiplicity 36, with the extra chain of multiplicities 24 and 12 over 0, and \(D_i,E_i,F_i\) for the three components of the \(i\)-th arm with multiplicities \(74,37,1\). The edges are \(A-D_i,D_i-E_i,D_i-F_i\) in addition to the chain. Since the full fibre is principal, the diagonal entries are \(-13,-2,-2\) for the centre and chain and \(-1,-2,-74\) in each arm. Direct multiplication, identifying a component and its unit column, gives
\[
 M(2D_i+E_i+F_i)=2A-72F_i.
\]
For any degree-zero specialization \(d\) supported on the \(F_i\), the vertical divisor \(\sum_i d_i(2D_i+E_i+F_i)/72\) therefore cancels the intersection with every component. Its pairing with another degree-zero horizontal divisor of the same type with column \(d'\) is **positive** \(d^td'/72\). This is also the generic \(F_i\) entry of [H, Table 1] after removing the common reference component. Each geometric member of a conjugate pair is counted once.

Put
\[
 A(n)=\sum_{v\ne q} f_q(v)H_v(n),\qquad
 d_a=((q+1)I-S_q)c_a .
\]
The sum here is over rational finite primes and uses horizontal lengths only. The degree-zero restriction is imposed on the vertical calculation. The result is
\[
 \boxed{\ q^{-1}h(G_a,T_mG_b)\equiv
 A(m)-2A(mq)+A(mq^2)+124\,d_a^{\,t}S_m d_b\pmod{293}\ } .
 \tag{4}
\]
Indeed \(f_q(73)=138\) and \(138/72=124\bmod293\). Formula (3) subtracts the first layer of each unmarked intersection. This subtraction and the vertical correction in (4) are separate. The factor \(1/72\) is a consequence of the actual model at 73. The tree hypothesis of [J, Thm. 1.3(b)] is absent throughout.

## 5. A reconstruction of the required Brandt action directly from CM intersections

Here is a way to evaluate the vertical part without the stored Brandt matrices, an identification by Jacquet–Langlands, or even naming the supersingular quadratic roots. All supersingular invariants lie in \(\mathbf F_{73^2}\). Two are rational, as verified by direct point counts in vertical.py. For two different \(a,b\) in
\(\{11,43,31,163,7,83\}\) the same hypotheses at 73 apply and (3) recovers \(c_a^tS_n c_b\) with norms of small size for \(n\le293\). At \(n=1\) this is just a Gram entry. The classes of size one give two distinct unit vectors \(e_1=c_{11}=c_{163}, e_2=c_{43}=c_7\). The computed products for \(c_{31}\) against \(e_1,e_2\) are \(1,0\), and for \(c_{83}\) they are \(0,1\). Since both have degree 3, Frobenius invariance forces the remainder in each to be a conjugate pair. Their mutual product 2 forces the same pair \(u\). Put \(v=\mathbf 1-e_1-e_2-u\). These four vectors have Gram matrix
\(G=\operatorname{diag}(1,1,2,2)\) and form an integral basis for the invariant lattice. This also follows independently from the roots of the class polynomials.

For each needed \(n\) use the two bases
\((c_{11},c_{43},c_{31},\mathbf1)\) and \((c_{163},c_7,c_{83},\mathbf1)\).
Their first three labels on opposite sides are always distinct. Nine applications of (3) give the top left block of pairings. The last row and column follow from the degree \(\sigma_1(n)\) and self-adjointness of \(S_n\) by kernel duality. Changing bases gives \(G S_n\) in the invariant basis. Dividing the rows by the diagonal entries of \(G\) recovers the operator. Each division was exact, with nonnegative entries and row sums \(\sigma_1(n)\). The computed result includes
\[
 S_q=
 \begin{pmatrix}42&56&92&104\\56&50&104&84\\46&52&88&108\\52&42&108&92\end{pmatrix},
\quad
 \begin{array}{c|rrrr}
 a &\multicolumn{4}{c}{d_a^t}\\\hline
 43&-56&244&-52&-42\\
 31&160&-160&160&-160\\
 83&-148&140&154&-150
 \end{array}
\]
in invariant coordinates. In these coordinates \(d_a^tS_m d_b\) from (4) is evaluated as \(d_a^tG S_m d_b\). Omitting \(G\) loses the two geometric contributions.

## 6. Arithmetic certificates

The index list consists of the 211 nonsquares \(2\le m\le229\) prime to 73. No source tables enter horizontal.cpp. It enumerates one signed representative for each \(x,-x\) satisfying \(73^2\mid M_x\), which suffices for both (1) and the positive part of (3). For \(K=73^2\) take \(R\) odd with \(R^2\equiv D\bmod 4K\). There are exactly two roots modulo \(K\), differing by sign. Since \(73\nmid nD\), the signed \(x\) with \(x\equiv Rn\bmod 2K\) select exactly one of the two signs. The exact interval and integer polynomial are
\[
 x=Rn+2Ki,\quad |x|<n\sqrt D,\qquad
 y=M_x/K=\frac{D-R^2}{4K}n^2-Rni-Ki^2 .
\]
Every integer in this interval is checked against the original norm and both endpoints are checked. After extracting 2 and 73 the sieve covers every prime \(l\) up to the square root of the maximum residual. For \(l\nmid2K\) the divisibility condition is \((Rn+2Ki)^2\equiv Dn^2\bmod l\). The two progressions are merged when identical. If \(D\) is a nonsquare mod \(l\), only \(l\mid n\) can occur, requiring \(l\le293\). Hence any final cofactor greater than 1 is prime. The code restores the removed exponent 2 at 73 before applying (3). The implementation compiles with signed overflow traps and enabled assertions. In particular \(Dn^2<1.4\cdot10^{18}\) for these inputs.

The negative prime discriminants \(-a,-b\) give characters \((l/a),(l/b)\) by reciprocity, including \(l=2\). If their product is \(-1\), \(l\) is inert in \(F\), its exponent is half the rational norm valuation and it splits in \(L/F\). If one vanishes there is a single ramified branch in \(F\) with the entire exponent and the other character determines relative splitting. Otherwise when the product is \(+1\), the two exponents are \(u,e-u\) where \(e=v_l(M_x)\) and \(u=v_l(\gcd(n,(x-n)/2))\), using the integral basis \(1,(1+\sqrt D)/2\). For \(l\ne73\) this is \(v_l(\gcd(n,i))\), while at 73 it is zero. The code treats two odd inert exponents above the same rational prime as two separate obstructions. Calculations for the vertical count use trial division on the unreduced \(M_x\), positive \(x\) and the weaker congruence \(73\mid M_x\). This recovers the zero-length first layer needed there.

The run covered 58,581,600 signed representatives, of which 38,379,386 had a unique obstruction. All 1,899 horizontal residues and all 633 mixed heights matched the submitted tables, which were opened only at the final comparison of vertical.py. Of the latter, 516 had nonzero vertical correction modulo 293. The horizontal and vertical reconstructions both depend on the CM counting theorem.

## 7. Passage from heights to the matrix

The remaining input here is that the Hecke operators and the reduced logarithms in the indicated coordinates really describe the Jacobian. The files used by beta.py are the power coordinates in serre73_wave1/rank/span73.json, the matrix of \(T=T_5\) and check matrices in serre73_wave2/curve, and the rows \(v_a=\bar\kappa G_a\) in serre73_wave2/logs/sums.json. This section also requires the rank bound, \(q\nmid\#J(\mathbf F_q)\), and integral Hecke stability. It does not by itself certify these inputs.

The determinants of \(V_a=(v_aT^i)_{0\le i<193}\) are \(64,6,180\) in order \(43,31,83\). With the rank bound and integral logarithm this gives three bases over \(\mathbf Z_q\) by Nakayama's lemma. The unit determinant of a cyclic basis also shows that the integral centralizer of \(T\) is \(\mathbf Z_q[T]\), by applying a commuting operator to the first row. Thus the selected 193 operators with power coordinate matrix of determinant 48 modulo 293 span the integral algebra. Formula (4) proves integrality of mixed heights divided by \(q\) on this spanning list. Self-adjointness from [J, Lem. 2.2] moves powers of \(T\) from one class to the other. Therefore the whole mixed matrix is integral before reduction, and so is its bilinear form \(\beta\) in normalized logarithm coordinates.

For each pair let \(f_m=q^{-1}h(G_a,T_m G_b)\bmod q\) and let \(A_m\) be the power coordinate row of \(T_m\). Solve
\[
 f_m=A_m V_a w,\qquad w=\bar\beta v_b^t.
\]
On the selected rows this is a square invertible system. With \(T\bar\beta=\bar\beta T^t\), the columns \(T^iw\) are \(\bar\beta V_b^t\). This recovers \(\bar\beta\) from each pair separately and checks every mixed height, including the 18 unused indices of each pair. The three symmetric matrices coincide, have determinant 263 and first six entries \(180,171,214,2,86,118\) in row one. All 37,249 entries then agree with the submitted beta.json. The test additionally verifies the action of \(T_2,T_3,T_5,T_{293}\) against the power coordinates on the three cyclic vectors and verifies commutation with \(T_5\). This last calculation depends on the recorded operator and logarithm inputs. A different unproved identification of those coordinates cannot be validated by the matrix match alone.

---

<a id="part-11"></a>

# Third-kind normalization and a finite certificate at 293

We work at \(q=293\), always using \(dz/z\) as the *cusp* frame for \(M=K_X+C\) with \(C\) the reduced sum of the 36 cusps. Write \(f\) for the row of 228 sections with coefficients described in [jets/local293.md](#part-9), and B for the \(228\times193\) kernel matrix for the cuspidal residues. The logarithm basis is \(73 fB\), because \(Q_{\rm Tate}=z^{73}\). In particular a coordinate row y and the tangent row e in parameter \(j-j(y)\) determine the conversion scalar \(\rho\) by
\[
 e=73\rho\, yB .
\]
It is essential to include 73 when obtaining this scalar and to multiply an evaluated M-section in that frame by \(\rho\) only. The independently calculated tangent in the jet note fixes the scale.

## 1. Justification of the special-fibre calculation

Use an integral isotropic Hecke-stable splitting as in the main note. For an integral degree-zero rational divisor D away from the centre disc let \(N_0=\#J(\mathbf F_q)\), prime to q. There is a rational function \(\bar f\) on the reduced curve with divisor \(N_0\bar D\), because the multiple is trivial in the degree-zero Picard group. Lift the poles with sufficiently large multiplicity to a horizontal effective divisor A in the same discs so \(H^1(\mathcal O(\bar A))=0\). A lift of \(\bar f\) as a section of \(\mathcal O(A)\) gives a rational function f that is a unit at the centre and whose divisor has the indicated degree on each disc. For a constant choose \(f=1\). Now \(N_0D-\mathrm{div}(f)\) has degree zero on every geometric residue disc and misses the centre disc. Jaswal, arXiv:2611.25183v1, Proposition 2.6(a) and the proof of Lemma 2.8, imply on that disc
\[
 \bar\omega_D=N_0^{-1}d\log\bar f.
\]
This uses \(\Psi(df/f)=0\) in the normalization of the third kind. It works for ramified supports as well. In particular the right side is Cartier fixed. The normalizing condition is **not** a choice of an arbitrary differential with the right residues.

For any simple-pole differential defined over \(\mathbf F_q\) whose geometric residues lie in \(\mathbf F_q\), \(\mathcal C\eta-\eta\) is regular by the local Laurent formula for Cartier. On regular forms over the ground field \(\mathcal C=T_q\), since \(q\equiv1\bmod73\) in the Hecke expansion. It follows from \(\det(1-T_q)=195\) modulo q that there is a unique ground-field correction by a regular form making \(\eta\) Cartier fixed. This proves uniqueness of a normalized simple-pole form with prescribed residues. For intermediate nonzero-degree divisors A we balance their residues by \(-(\deg A)C/36\), and write \(\eta_A\) for that Cartier-fixed form. Existence for the particular A follows by the computations below. These maps are linear over the ground field. On the selected prime-to-q correspondences pullback and separable trace preserve simple poles and commute with Cartier. One can see the latter from the residue characterization
\(\mathrm{res}(g\mathcal C\eta)^q=\mathrm{res}(g^q\eta)\)
and trace compatibility of residues, and for pullback from the local formula on exact forms and logarithmic generators. Ramification indices here are tame. At a cusp the Hecke constant-term formula multiplies a common constant by the degree. Hence these operations preserve the balancing rule. The residues transported at noncusps are precisely the pullback followed by pushforward of the residue cycle, using the symmetric correspondence.

For a combination \(Z=\sum a_n C_n\) of exact trace zero, \(D_Z=\sum a_n(F_n-2C_n(y))\) has degree zero in characteristic zero. The balance of the individual differences is \(2t_n C/36\). In the combination it disappears. The computed sum of \(\eta_{F_n}-2C_n\eta_{[y]}\) therefore agrees on the centre disc with the required reduction of \(\omega_{D_Z}\). In particular the 15 separate entries are an extension of the linear functional on the trace kernel.

## 2. Verification of the raw residue forms

The verifier scripts/differentials.py takes proposed sections and identities from the wave 3 files, then tests them using freshly computed cusp products. It reads no published \(\nu\) to choose a correction. Here are the exact tests.

1. In \(H^0(M),H^0(2M),H^0(3M)\) the 228, 648, 1068 proposed products are linearly independent by 421, 841, 1261 coefficients at the first cusp. The dimensions equal the Riemann–Roch values since \(\deg M=420>2g-2\).
2. For two nonzero sections \(s,t\) in M the solutions \(U,V\in H^0(2M)\) to \(tU=sV\) identify by \(U/s=V/t\) with \(H^0(M+B_0)\), where \(B_0\) is the minimum of their zero divisors. This follows at each point by taking orders. The dimension is \(228+\deg B_0\). Testing the identity through 1261 coefficients is sufficient by the degree of \(3M\). For each of five single-centre forms the common zeros include the given point and the dimension is 229. For the shared pair the dimension is 424, and both vanish on exactly the exhibited 196 distinct geometric points counted once. No further common zeros or multiplicities are possible. In all cases s is nonzero at each cusp. The check includes solvability for V for each proposed U.
3. The five single forms have constant \(-1/36\) at every cusp. With only one other possible simple pole the residue theorem forces residue 1 there. For the four shared forms one needs more information. Normalize all 196 rows so \(f_0(P)=1\) in their chosen frames. Interpolate \(W=f_0\,\theta s-s\,\theta f_0\) at one cusp, \(\theta=z\,d/dz\). This denotes \(f_0^2d(s/f_0)\), a section of \(3M\). Its value is nonzero at each of the 196 points. Since s vanishes simply there, the residue of \(U/s\) is \(U(P)/W(P)\) in these frames. The script verifies equality without division in both components over \(\mathbf F_q[\iota]\), \(\iota^2=2\).
4. The four residue packets are \(F_2,F_5,F_{13}\) and
\(R=-(Y_{-20}+O_{-20})+2Y_{-31}\). Their degrees are 38, 78, 82, −70. The entire support is the union described in [Correspondences.md](#part-8), including the three inner points of discriminant −31. All other residues there must vanish. The constant at every cusp is checked to be minus degree divided by 36. The identity \(F_{20}=T_2F_5+R\) is used before taking the reduced pole bound. These steps verify the raw forms even though the saved fixed-packet file only records one numerator for each form.

## 3. Cartier equations and point evaluation

Let a raw form have coefficients \(u_{b,j}\) at cusp b. For \(i=1,\ldots,6\) at each cusp and also \(i=7\) at cusp 11 let X and Y have the coefficient rows of \(fB\) in degrees i and \(qi\), respectively. We verify
\(Y=XT_q\) in 217 rows. Solve
\[
 (X-Y)c=(u_{b,qi}-u_{b,i})_{b,i}
\]
for all nine forms. Rank is 193 and all rows are checked. This suffices since the Cartier defect is regular, X is injective, and \(I-T_q\) is invertible. The corrected series are those of \(\eta+fBc\). Only \(1759\) terms are needed at 35 cusps and \(2052\) at cusp 11.

For \(\ell=2,5,13\) a prime step is
\[
 (T_\ell u)_{b,i}=u_{[b/\ell],\ell i}
     +\ell\,{\bf1}_{\ell\mid i} u_{[b\ell],i/\ell}.
\]
This follows by summing the \(\ell\) branches of the lattice with parameter \((\tau+r)/\ell\), taking r divisible by 73 to run through the classes modulo \(\ell\), and the remaining branch \(\ell\tau\). The differentials contribute factors \(1/\ell,\ell\), respectively. The first family transports the basis by \(\operatorname{diag}(\ell,1)\), acting on coefficients through \(1/\ell\) modulo 73 since scalar matrices belong to the level group. The other acts by \(\ell\). This argument uses only the Laurent expansion near the cusps and works also for these meromorphic forms. For 20 the program composes the prime steps as \(T_2^2T_5-3T_5\). It checks the constant terms and two separate pole-clearing certificates on all 36 cusps.

* For the pure images \(C_n\eta_{[y]}\) verify \(\lambda C_n\eta_{[y]}=U\) with \(\lambda(y)=1\), using the last coordinates indicated by distributed_cert.json. The difference is a section of \(2M+C_n(y)\), of degree at most 876. We check \(36\cdot25=900\) coefficients.
* For the full difference \(\eta_{F_n}-2C_n\eta_{[y]}\) the same test uses joined_cert.json with \(36\cdot34=1224\) coefficients. This exceeds \(840+164+36\), and even \(840+3\cdot78+76+6+36\) before the fixed-part cancellation.

In each case the section is zero by its number of zeros. Existence of the required denominator follows from its explicit certificate, even for the cyclic 20 operator, where \(\deg M-36=384<2g=386\) and the degree-only sufficient test fails. The evaluated value is \(\rho U(y)\) since \(\lambda(y)=1\). The scalar \(\rho\) is checked on all 193 coordinates. The results in logs/differentials.log are as follows.

|D|order|images divided by \(dj\)|full normalized values divided by \(dj\)|
|---|---|---|---|
|−7|5,13,20|229,59,244|57,272,242|
|−11|2,13,20|281,262,173|224,218,161|
|−28|2,5,20|173,162,123|201,63,143|
|−43|2,5,20|199,116,104|256,59,35|
|−163|2,5,20|240,107,265|54,106,114|

## 4. Arithmetic implementation

The C++ program scripts/tate.cpp implements the explicit weight-one formula of jets/local293.md §1 by exact convolution. It uses two auxiliary primes 998244353 and 1004535809, with powers of 3 of the checked orders, for cyclic transforms of lengths 4096 and 8192. Zero padding prevents wraparound. Only one representative of \(\pm v\) is summed before doubling, using the oddness of each weight-one form. A shell sum in each coefficient before restoration is bounded by \(148N\cdot292^2\) for N input terms, below the product of the auxiliary primes. Each recovered integer is checked against this bound and reduced modulo 293. Substituting \(v\mapsto av\) on the second label in the weight-one expansion at cusp a reuses the same transforms. The first 155 terms in all 228 coordinates at all 36 cusps agree with the independent packed-integer calculation. In the Python verifier, products are packed with 32-bit digits, with \(2052\cdot292^2<2^{32}\) for reduced inputs. Matrix elimination uses residues modulo 293 and exact integer row operations. The only data used for the final solve from this stage are the newly obtained values in evidence/nu.json.

---

<a id="part-12"></a>

# What transfers to level 79

This supplement proves a localization statement only. It uses the public repository at the same revision for comparison. Its calculations are independent of the level-73 conclusion.

**First failed substitution.** Leaving \(\nu=5\) gives \(20^2=5\bmod79\). The proposed norm has a nonzero zero at \((20,1)\). In particular the sign-shell product is not even defined on that vector. Use \(\nu=3\), a nonsquare. A further failure occurs already in the bad model, before heights. Here \(79=7\bmod12\), so 1728 is supersingular. The coordinate \((j-1728)/79\) reduces to zero on its multiplicity-one component. It cannot detect that component's affine parameter. In the trace-zero good fibres there is a commuting structure as well as the anticommuting ones. Simply replacing 73 by 79 would miss it.

**Claim.** Every rational point on \(X_{\rm ns}^+(79)\) agrees with one row of the table below at the two good primes and in the indicated bad parameter. This does not establish uniqueness within a disc.

|D| \(j\bmod317,1423\) |new \(\psi_3\) row numbers|archive \(\psi_5\) row numbers|bad label \((s,h)\) |relative scale|
|---|---|---|---|---|---:|
|−4|143,305|103,266|202,477|(69,0)|13|
|−8|75,885|323,403|105,690|(21,22)|9|
|−11|200,1384|364,945|216,1068|(17,59)|18|
|−16|294,50|176,92|75,533|(15,5)|19|
|−19|11,370|185,314|46,194|(64,18)|1|
|−67|84,1193|261,963|162,974|(64,28)|1|
|−163|75,1386|44,1040|227,428|(17,78)|18|

## Good primes

The seven rational CM values were checked by the same integer enclosures as in height/CM.md, in scripts/cm79.py. For the orders \(-4,-16\) one may use primitive elements \(1+i,1+2i\) of nonsquare norms 2 and 5 for the integrality argument there. The prime 79 is inert in all seven orders. For the global descent use [Localization.md](#part-3) with \(p=79\), the 39 sign classes, \(2\le k\le36\) even, and \(z=10,8\) at 317 and 1423 respectively. We still have \(2k+1<78\), and Miller Theorem 1.1 applies. The only global elliptic invariant needing consideration is \(1728\), dealt with below.

For trace zero, \(-1\) is nonsquare. Frobenius acts by a square root of −1 in the quadratic field, so it centralizes exactly one nonsplit Cartan. Anticommuting \(J\)'s act as \(z\mapsto a\bar z\), \(N(a)=3\), giving \(80/2=40\) more sign classes. For other traces the previous proof applies. At 317 the two special fibres have 41 and 1 fixed orbits. At 1423 they have 0 and 41. These are the twist averages and distinct tuple counts. At 317 the fibre-size histogram for \(0,1,41\) is \((165,147,5)\), at 1423 it is \((737,677,9)\). There are also 39 cusps at each prime.

The new C++ computation uses the actual Frobenius order in \(\{4,5,8,10,16,20,40,80\}\). It tests trinomials by \(x^{r^n}=x\) in the quotient and coprimality with \(X^{r^{n/l}}-X\) for primes l dividing n. This proves irreducibility since all degrees divide n and no proper divisor remains. For odd order 5 it doubles the contribution from one of two opposite orbits. At every even order the half power acts as minus one. It checks 160 points per sign shell, Weil pairing of a full basis, and the \(\psi_7\) identity. The integer products in a degree-80 convolution are bounded by \(82\cdot1422^2<2^{31}\), including reductions by the two lower terms. The tables have 391 and 1085 rows. After the independently computed readings were obtained, all 26,568 entries matched the archive's \(\psi_5\) readings via \(c_5R^{(3)}=c_3R^{(5)}\), after relabelling rows. Neither multiplier vanishes in this range. Both lists of cyclotomic-unit readings are nonzero. The pair counts after 2,4,8 were 5364,86,7 with all remaining columns consistent. The seven CM pairs of invariants are distinct and so occupy all seven slots. In particular the two marked points at 75 modulo 317 are different.

## The exceptional bad parameter

By Edixhoven–Parent Theorem 3.4 and HLLMP §5.1, rational sections can only meet multiplicity-one supersingular branches. [Parameters.md](#part-4) checks the parameter in Corollary 5.2.10 directly on the exceptional arm using Proposition 5.2.1 and the corrected ramification indices in the j-fibre. In particular we do not assume the printed exceptional horizontal multiplicities of Proposition 5.2.9. The trace test on all invariants gives \(15,17,21,64,69\), the last being \(1728\bmod79\). Take \(h=(j-s)/79\bmod79\) on the first four and \(h=(j-1728)/(1728\cdot79^2)\bmod79\) on the last. The extra factor 1728 is a unit.

Here are details that allow the relative logarithmic derivative test even on the exceptional branch. Set \(p=79, N=p^2-1,\ \pi^N=p\) and \(K=\mathbf Q_{p^2}(\pi)\) with unramified quadratic coefficient field. Use the family \(a=-3,\ b=2pH\), for which
\[
 j=1728/(1-p^2H^2),\qquad H^2=h'/(1+p^2h'),\qquad h'=(j-1728)/(1728p^2).
\]
The root H lies in K even for a ramified square root. The good special equation over \(\mathbf F_p\) has trace zero. Over \(\mathcal O_K\langle H\rangle\) the formal series \([p](\pi X)/(p\pi)\) has integral coefficients tending to zero in X, reducing modulo \(\pi\) to \(X-X^{p^2}\), since the family is constant modulo p. Hensel produces all torsion sections, additively labelled by their leading coordinates. Their pairings are constant, since their pth powers are one in the domain of restricted series and all roots occur at \(H=0\). On a fixed fibre the subgroup of inertia fixing the chosen H contains the squares of tame inertia, acting through all squares of \(\mathbf F_{p^2}^\times\) on these labels. Its projective image has order 40. For a nonelliptic invariant a change from a rational model can introduce only scalar signs. At \(j=1728\) take the rational model with \(H=0\). An invariant geometric automorphism orbit of markings has size at most two. The squares of inertia thus fix each member. In either case every such member must be the multiplication Cartan by the large projective order. In particular at 1728 there is only the inner marking, stable under the full Galois group. This justifies the use of the global descent there.

The shell norm on leading labels has the form \(d\alpha^{p+1}\), with a common fixed d up to sign across the family, by the constant pairing. The units \(\pi^8\psi_3(P_\alpha)\) for \(\alpha\ne0\) are invertible restricted series by their constant nonzero reductions. The product with zero-sum exponents is a unit. The isomorphism \((x,y)\mapsto(-x,\sqrt{-1}\,y)\) carries H to −H and acts on labels by a square root of −1, of norm 1 in the residue field. It preserves each shell and the product. Therefore the product is an even series and its reduction modulo p depends only on \(H^2\bmod p\). This step avoids reducing a ramified H as though it were unramified.

For the calculation choose \(u=1\) when h is a square or zero, \(u=3\) otherwise, and \(v^2=uh\bmod p\). Taking \(H_0=v/\sqrt u\) realizes the same \(H^2\bmod p\). Scaling by a fourth root of u gives the rational equation \(a=-3u,\ b=2puv\). The fourth root exists in the unramified quadratic field since \(4\mid p+1\). Under the scaling, labels change by multiplication by a unit and the norm scalar changes by a common factor for all k. Hence the relative test applies to this model as well. Nonexceptional branches use the usual short model and need no square-root step.

The script scripts/locate79.py computes the raw \(\psi_3\) coefficients on all \(5\cdot79\) models by the Frobenius identity of Localization.md, with \(m=80(78-k)\). At discriminant −67 the known good readings and local coefficients are nonzero for the five indices tested. The reference pair was already identified by the two-good-prime argument. Trying the 39 possible common norm scales at \(k=2,4,6,8,10\) gives the following counts, in order.

|r|2|through 4|through 6|through 8|through 10|
|---|---:|---:|---:|---:|---:|
|317|75249|900|18|7|7|
|1423|211573|2572|40|9|7|

The final lists give the asserted labels and scales. The relevant files are logs/cm79.log, logs/good79.log, logs/locate79.log, evidence/good79.txt and evidence/gamma79.json.

## Limit of the transfer

The same-component cancellation lemma is available after this localization for any selected symmetric correspondences satisfying the support exclusions. A uniform length subtraction by one over every supersingular invariant is false here. At 1728 the component parameter divides by \(79^2\), and the underlying curve has extra automorphisms. For example the two formal sections of the exceptional component with unit parameter difference have unmarked j-difference of valuation 2 and horizontal length 0. Existence follows by lifting two distinct smooth finite parameter values over the complete strict unramified base. Thus the formula \(\max(0,v(j_1-j_2)-1)\) would give 1. The mixed-height kernel counts and vertical graph require new arguments. The level-79 rank, height interpolation, correspondence support and first-order nonmembership have not been established in this supplement.

---

<a id="part-13"></a>

# Evidence and replay guide

Read [Proof73.md](#part-1) for the argument, [Proof73-complete.md](#part-1) for the combined text, and [Conclusion-zh.md](Conclusion-zh.md) for the Chinese report. Every path below is relative to the proof73 directory. The proof is computer-assisted. Its mathematical trust boundary is the cited literature, the standard foundations identified in the notes, and the correctness of the arithmetic verifiers and their ordinary software stack. The work has no independent peer review or proof-assistant certification.

## Provenance and replay

The repository [huiminZheng-collab/serre-uniformity-cartan](https://github.com/huiminZheng-collab/serre-uniformity-cartan/tree/e713c3ff48163c4f59357b260868720b4204297b) was consulted read-only. The requested commit is e713c3ff48163c4f59357b260868720b4204297b. Its root tree is 80c572967f6f61893266aa5a4cdba9d90d5b9b4c. See logs/revision.txt. The selective checkout under evidence/source includes level73, papers/tex/61, papers/tex/71 and the specific comparison files at 79. An unmaterialized path in the partial clone is irrelevant to the verifier. Source scripts are treated as research material. The offline driver checks HEAD and diffs of the relevant paths and runs the new verifiers outside the source tree.

Use a 64-bit little-endian Linux environment. The saved run used Python 3.12.14 with NumPy 2.3.5 and SymPy 1.14.0, g++ 14.2.0 with C++17 and GMP including its C++ bindings, Bash, Git and GNU coreutils. Python and C++ assertions are essential. Neither GP nor Sage is needed. The full driver rebuilds compiled products in this directory. Run in a writable copy of this directory if retaining the delivery snapshot. These are the commands from its root.

~~~sh
sha256sum -c checksums.sha256
sha256sum -c logs/source.sha256
(cd rank && sha256sum -c logs/manifest.sha256)
(cd height && sha256sum -c evidence.sha256)
(cd jets && sha256sum -c evidence.sha256)
bash replay.sh 73
bash replay.sh 79
~~~

The 73 run finishes with **PASS complete 73 replay**. The 79 run is separate and checks localization only. The three partial modes **local**, **residues** and **final** in replay.sh allow selective repetition. The latter two use dependencies already built by the full run. Mathematical checks use exact identities, finite field arithmetic or rigorously directed enclosures. In a few large array operations binary64 carries integers exactly within the bounds in the respective notes. The independent finite field searches are seeded or verify the resulting witnesses directly. No probability estimate certifies a result. The digests describe the saved snapshot. Elapsed times in log files, compressed archives and build products can change on rerun. Digest agreement is an integrity check only.

For a fast independent arithmetic check run **python3 -B scripts/short_check.py**. Only the standard library is needed. It verifies primality by trial division, recomputes the counterexample at k=2 by ordinary power-series inversion and direct negative powering, enumerates the 79 elliptic fibre, and tests all 17 pairing conditions and five affine systems from evidence/tables.txt and evidence/reconstructed.json. See [short_check.log](logs/short_check.log). The last two steps use saved summaries. The full verifier reconstructs those inputs. To rebuild the collected English note run **python3 -B scripts/bundle.py**.

## Dependency map

**Derived** means the argument is given here and the finite computation has been run. A **witness** is an input selected by the original investigators whose defining identities, rank, or uniqueness are checked. A **comparison** is an agreement test against their answer. A computation can have both witnesses and comparisons. A **citation** is a mathematical input, subject to the conditions listed below. The **open** items concern transfer or external validation.

| Question | Derivation and computational entry points | Decisive output and status |
|---|---|---|
| Real units and full coarse reductions | [Localization](#part-3) A–C, scripts/tables.cpp, scripts/locate.py | Derived from torsion and cusp calculations in evidence/tables.txt, logs/tables.log, logs/locate.log. The two wave 1 tables are comparisons. The 21,352 symbols agree. |
| Bad component and normalization | [Localization](#part-3) D, [Parameters](#part-4), scripts/locate.py | Derived for all 146 parameters and six exponents in evidence/raw_gamma.json. Comparison to wave 1 bad73.json after correcting its scale. No absolute local pairing assumption. |
| CM centres, lifts, loops and fixed cycles | [CM](#part-6), [PHI](#part-7) §2, [Correspondences](#part-8) §2 | height/cm.py and height/modular.py give class.json, modular.json and modular.log. Second enclosures in rank/logs/classes.json. The 13 essential discriminants and 26-discriminant enlarged test overlap. The marked fixed cycles use the independent Hecke traces. |
| Rational module and rank | [RANK](#part-5), rank/manin.py, operators.cpp, check.py, derivative.py | Derived symbols and operators, rank/logs/manin.out, check.out, derivative.out and derivative-bounds.json. Polynomial coefficients from wave 1 rank are witnesses for exact equations on the entire cyclic block. rank/archived.py checks the original ambient matrices separately. |
| Classical polynomial and power sums | [PHI](#part-7) §§1,3, rank/laurent.cpp, rank/phi.py, jets/check_phi.py | The wave 2 logs/phi.json and phi_rat.json are polynomial witnesses. Exact Laurent and symmetry checks in rank/logs/laurent.out, weights.json, phi.out and jets/phi.log. The lifts and translated coefficients are verified independently. |
| Identification of the projective points | [Correspondences](#part-8) §1, [jets](#part-9) §§1–4, scripts/marks.py | Given packet rows and basis choices are witnesses. Verified embedding, degree-seven chart, rational maps on the torsion basis and new comparisons against full symbols in jets/quadrics.log, chart.log, maps.json and logs/marks.log. For −44 and −80 the proof uses the labelled 2-isogeny identity, independent of their direct labels. |
| Geometric Hecke rows and logarithms | jets/rerun.sh, scripts/tate.cpp, [jets](#part-9) §§5–7 and appendix | Two cusp calculations, jets/compare.log. All 211 operators checked in jets/all_hecke.log. Actual degree-294 expansions rebuilt in jets/jets.py, with results in jets/jets2.log, traced.npz, verified_logs.json and bridge.log. These checks discharge the Hecke and logarithm assumptions of height/HEIGHT.md §7. |
| Intersections and height matrix | [HEIGHT](#part-10), [table formats](height/README.md), height/run.sh | Independent CM counts in height/horizontal.tsv, invariant.json, mixed.tsv and vertical.log. Operator and log witnesses verified in the preceding rows. Three solutions in beta.log, output beta-recovered.json. Original h*.out, moments.json and beta.json are comparisons. These calculations discharge the mixed-height assumptions in jets/local293.md §7. |
| Residues, Cartier, images | [ThirdKind](#part-11), scripts/tate.cpp, scripts/differentials.py | Wave 2 and 3 basis lists, raw sections and clearing equations including distributed_cert.json and joined_cert.json are witnesses. Fresh 36-cusp expansions, ranks, residues, corrections and values in logs/cusp*.bin, logs/tate.log, logs/differentials.log and evidence/nu.json. |
| Height identity and every depth | [Correspondences](#part-8) §3 and [Proof73](#part-1) §§3–4, scripts/finish.py | Derived from traced.npz, beta-recovered.json, the checked operators and nu.json. evidence/reconstructed.json and logs/finish.log. The original five.json is compared in this solver only after solving all systems. The independently found vectors have opposite signs to the displayed ones, with equal norms. |
| Transfer to 79 | [Transfer79](#part-12), scripts/build79.py, cm79.py and locate79.py | Derived tables and localization in evidence/good79.txt, gamma79.json, logs/cm79.log, good79.log and locate79.log. The comparison data at 79 are inputs/local79/table317.txt and sieve/psi5_{317,1423}.txt. No 79 uniqueness assertion. |

For the consolidated execution see logs/full73.log, logs/progress-*.log and the stage-specific logs above. The empty jets progress file is expected because jets/rerun.sh redirects individual checks. The first development build for 79 had a wrong exponent in modular inversion and immediately failed its nonzero-shell assertion. Its obsolete executable, error log and empty table are isolated in logs/early79. The actual generator uses inversion exponent 77 at 79. The corrected output filenames begin with good79.

## Original texts and scope of reliance

The listed statements and relevant context were inspected in copies of the original texts. Standard general facts of modular curves, complex multiplication, homology, elliptic formal groups, Picard varieties, the theory of newforms and intersection theory are named where used. There is no claim to have inspected all their historical sources or proved results cited by the following works.

| Saved source | Input and conditions |
|---|---|
| [J. C. Miller, 1407.2373v1](evidence/Miller.pdf) | Theorem 1.1. Both 73 and 79 are prime conductors in the unconditional range. No GRH step. |
| [B. Edixhoven and P. Parent, Doc. Math. 29 (2024)](height/EP.pdf) | Theorem 3.4, Figure 6, prime at least 13. Use the branch 1 modulo 12 at 73 and 7 modulo 12 at 79. The journal numbering differs from some earlier citations. |
| [S. Hashimoto, G. M. Lido, D. Lombardo, N. Mascot and P. Parent, 2608.10919v2](height/HLLMP.pdf) | §5.1, Propositions 5.2.1 and 5.2.9, Corollary 5.2.10, §5.4 Table 1. All six arms at 73 are nonexceptional. See [Parameters](#part-4) for a second parameter argument and the correction to the printed elliptic ramification multiplicity needed at 79. |
| [N. Dogra and S. Le Fourn, 1906.08751v3](rank/sources/Dogra.pdf) | §4.1 (21) for background and Appendix Proposition 7.1 for each normalized new weight-two eigenform of trivial character and Fricke sign plus at odd level \(73^2\) with nonzero central derivative. The equivariant isogeny is proved here. Chen was not independently read. |
| [M. Jaswal, 2611.25183v1](height/Jaswal.pdf) | §§2–3, Lemmas 2.1–2.2, Proposition 2.6, Lemma 2.8 and equation (3.2). Integral isotropic splitting, conditions (M),(B), discwise degree and support checked as required. §5 supplies the weight-one construction, adapted and checked here at 73. Theorem 1.3(a) for \(v\ne73\) with prime-to-73 index, pairwise coprime fundamental negative discriminants and inert level. Lemmas 12.2, 12.4 for unmarked counts at 73. No use of Theorem 1.3(b) at 73 or transfer of the level-121 numerical results. |
| [B. Howard and T. Yang, 1202.6410](height/HY.pdf) | §2, especially Proposition 2.18, Theorem 2.21, Lemmas 2.23–2.24, underlying oriented counts and deformation lengths for coprime fundamental discriminants. The conversion to the x-sum uses Jaswal. |

**Open scope.** No further numerical or geometric lemma specific to 73 is left as a conjectural premise of this argument. The conclusion depends on the stated mathematical inputs, in particular the cited preprint results, and the correctness of the verifiers. External review of those dependencies and of this proof remains appropriate. At 79 only the complete localization and transferable cancellation have been obtained here. The 73 length formula fails on the exceptional component. No uniformity statement over other levels follows.
