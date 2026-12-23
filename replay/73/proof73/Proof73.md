# Rational points of the nonsplit Cartan normalizer curve of level 73

*A computer-assisted proof note and audit of revision e713c3ff48163c4f59357b260868720b4204297b*

## Result and scope

**Theorem.** On \(X=X_{\rm ns}^{+}(73)\) the set \(X(\mathbf Q)\) consists of the five internal CM points of discriminants \(-7,-11,-28,-43,-163\). In particular the mod-73 image of a non-CM elliptic curve over \(\mathbf Q\) is not contained in a conjugate of the nonsplit Cartan normalizer.

This note gives an argument using the literature results specified below and finite arithmetic certificates. It is a research proof relying in particular on results in two preprints, with no claim of formal verification or external peer review. The supporting notes linked in the proof are part of the argument. Their dependencies on one another are made explicit here. The numerical conclusions from the supplied research notes are not premises of the theorem. The archived data include *witnesses* for equations and comparison values. The checks below identify the geometric objects, test the equations against independent constructions, and justify why the solutions suffice. The [evidence index](Evidence.md) distinguishes witnesses from the external theorems. There is no use of Wang, a uniform upper bound for the exceptional primes, or a general BSD conjecture.

Let \(p=73\) be the level, \(q=293\) the integration prime, \(J=\operatorname{Jac} X\) and \(g=193\). For a negative discriminant D, \(Y_D\) denotes the sum of the inner markings of all ideal classes whenever the level is inert. For a rational centre \(y_D\) there is one such class. The five centres have the following invariants and simultaneous local labels. The two good columns are complete point indices in the newly constructed tables, one-based. In the last column \(s=j\bmod73\) is represented between 0 and 72 and \(h=(j-s)/73\bmod73\).

|D| \(j(y_D)\) |293|439| \((s,h)\) |
|---|---:|---:|---:|---:|
|−7|−3375|193|190|(56,26)|
|−11|−32768|243|500|(9,62)|
|−28|16581375|125|38|(9,39)|
|−43|−884736000|195|180|(56,7)|
|−163|−262537412640768000|91|767|(9,46)|

## 1. Rational centres and localization

The class polynomials in [CM.md](height/CM.md) prove the asserted invariants and class counts. The action of the CM order on 73-torsion gives a nonsplit quadratic field stable under Galois, so the five points exist. The [localization proof](notes/Localization.md) shows every rational point has one of the five simultaneous labels. We recall the necessary chain.

* The cusps form one orbit of length 36. In the regular normal crossings model at 73 an unramified section must meet one of the six multiplicity-one components. The two fixed by Frobenius lie over \(9,56\). The function \((j-s)/73\) is a parameter on their smooth opens. In particular \(j=0,1728\) are excluded over \(\mathbf Q\).
* A marking is a sign class of trace-zero endomorphisms squaring to 5. In a basis of pairing \(\zeta^e\) the intrinsic sign label of v is \([e\det(v,J_0v)]\) with \(J_0\) the marking. Weighted products of third division polynomial values with zero-sum exponent lifts of the k-th powers of these labels, \(k=2,4,\ldots,34\), define Kummer classes of character \(\omega^{-k}\). They are represented by units in \(\mathbf Q(\zeta_{73})^+\). This uses the Tate leading term at poles of j, the sum of the exponents to handle coordinate changes and vertical factors, and Miller's real class-number theorem. The nontrivial character spaces of units modulo 73rd powers are one-dimensional.
* The independent tables have 472 and 784 distinct coarse points. This includes cusps and the twist-orbit calculation at the elliptic invariants. The cyclotomic unit readings at 293 are all nonzero. At 439 only the reading at 14 vanishes. Cross multiplication forces the corresponding raw symbol at 439 to vanish. The pair counts after \(14,2,4\) are 6136, 86, 5. The five centres occupy the five pairs.
* At 73 the leading formal torsion coordinates force the same multiplication Cartan. A logarithmic derivative in \(\mathbf F_{73^2}[w]/w^{5328}\) compares each global character with the reference point of discriminant −43. One common norm scaling applies to all k. The two independent good-to-bad tests leave the five labels in the table. The supplied unscaled coefficient claim is false at the reference point. Its exact repair, a factor \(B(s)^k\) absorbed by the norm scaling, is given in the localization proof. The unscaled test by itself proves the conclusion.

Together the complete good reduction and the bad component establish hypothesis (i) of the proposed level-71 criterion. We check the criterion directly below. At q the five invariants \(141,48,212,61,88\) avoid 0 and 1728. Away from 0 and 1728, adding the prime-to-q level on the open modular curve is étale, with scalar automorphisms acting trivially. Thus \(\tau=j-j(y)\) is an integral parameter on the entire residue disc of y.

The [component parameter supplement](notes/Parameters.md) also derives the inverse-coordinate assertion by unramified lifting. It separates a multiplicity issue in HLLMP v2 for elliptic j, which arises in the [level-79 test](notes/Transfer79.md) and cannot occur on a supersingular arm at 73.

## 2. The arithmetic lattice and the height

Write \(L=H^0(\mathcal X,\Omega^1)\) at q and use rows in \(L^\vee\), with right action of Hecke operators. Set
\[
 B_q=q+1-T_q,\qquad \kappa=q^{-1}\log_J,\qquad
 v(A)=\overline{\kappa[B_q A]} .
\]
The last expression applies to rational divisors of any degree since \(B_q\) has degree zero as an operator on degrees.

The [rank proof](rank/RANK.md) gives a Hecke-equivariant rational isogeny argument from the permutation characters of \(\mathrm{GL}_2(\mathbf F_{73})\), recovering the positive new part of level \(73^2\). Thus no assumption about the degree of an isogeny being prime to q enters. Independent relative modular symbols, followed by the Fricke and new projections, give dimension 193. The normalized weight-two forms are Fricke positive. For each of 193 real embeddings a directed integer interval calculation gives \(L'(f,1)>0.32657383268775714643\) after subtraction of the tail. Dogra–Le Fourn, Appendix Proposition 7.1, applies at this odd level to every normalized new eigenform in the plus part, giving rank 193.

The characteristic polynomial of \(T=T_5\) is squarefree modulo q. Hence \(\mathcal A=\mathbf Z_q[T]\) is finite étale and each factor of the regular lattice has rank one over the corresponding unramified ring. Its dual has the same property. The integral centralizer equals \(\mathcal A\). Hecke endomorphisms defined over \(\mathbf Q\) act faithfully on the rational tangent space in characteristic zero, and that injection remains injective after extending from \(\mathbf Q\) to \(\mathbf Q_q\). The integral Hecke algebra away from 73 is therefore \(\mathcal A\). The determinants of \(T_q,1-T_q\) reduce to 71 and 195 respectively. By Eichler–Shimura,
\[
 \#J(\mathbf F_q)=\det(B_q\mid L),
\]
so the order is a unit at q. The geometric Hecke matrices are identified independently in [local293.md](jets/local293.md), including a direct Tate-coefficient test of every one of the 211 required mixed-height operators. The Cartier action of \(T_q\) is also verified in 217 rows of cusp coefficients in [ThirdKind.md](notes/ThirdKind.md).

These are the hypotheses (M) and (B) used in Jaswal §2. For completeness, the quotient of integral de Rham cohomology by L is the dual lattice, free of rank one over the algebra. Lift a generator and split the sequence Hecke-linearly. Each Hecke generator is self-adjoint for the cup product, so the complement generated by w is isotropic by \(\langle w,tw\rangle=-\langle w,tw\rangle\). Use the resulting Coleman–Gross height h with \(\log_q(q)=0\). Jaswal Lemmas 2.1–2.2 give Hecke compatibility and self-adjointness. We use Proposition 2.6 and Lemma 2.8, including their divisor versions, without requiring a global integrality conclusion from Proposition 2.9 or the special unsaturated block of Theorem 1.2.

The logarithm takes values in \(qL^\vee\) on \(J(\mathbf Q_q)\) by multiplying by the prime-to-q reduction order and using the formal group. There is no rational q-primary torsion since the formal group has none over \(\mathbf Z_q\) for odd q. For \(a=43,31,83\) let \(G_a=[B_qY_{-a}]\). The determinants of the reduced rows of \(T^iG_a,\ 0\le i<193\), are respectively 64, 6 and 180. Thus the rank bound and Nakayama give an isomorphism
\[
 J(\mathbf Q)\otimes\mathbf Z_q\xrightarrow{\ \kappa\ }L^\vee .
\]
Each of the three lists is an integral basis. In particular there is a bilinear form \(\beta\) over \(\mathbf Q_q\) with \(h(P,R)=q\beta(\kappa P,\kappa R)\).

Here are the two independent inputs needed for this assertion and for the integral reduction of the height form.

1. **The log rows.** [Correspondences.md §1](notes/Correspondences.md) verifies the full markings on which the logarithms are evaluated. For the nonordinary packets the endomorphism is recognized by its degree and tangent scalar, or the centre is matched by Kummer readings. [The modular polynomial certificate](rank/PHI.md) verifies \(\Phi_{293}\bmod293^2\) by 86,167 Laurent coefficients and symmetry. [The jet computation](jets/local293.md) proves membership of the points by quadratic equations, constructs a fresh j-chart and lifts the points through degree 294. Reindexing by Frobenius on the complete orbit, every quotient of the conjugate source returns to the target disc. In \(\Phi_q(\sigma u,u+X)=X^{294}+\sum b_m X^{294-m}\) one has \(q\mid b_m\). The coefficients of \(\log(1+\sum b_m Z^m)\) are the negative power sums divided by their indices. Terms of logarithmic degree at least two vanish modulo \(q^2\), even at indices divisible by q. The required row is the trace of \(\sum(b_m/q)[X^{m-1}](\omega/dX)\bmod q\). This includes \(m=294\) and counts both members of a quadratic orbit even for rational j. The calculation gives the three unit determinants above and all fixed and centre rows used below.
2. **The mixed heights.** [HEIGHT.md](height/HEIGHT.md) computes \(h(G_a,T_mG_b)/q\) for distinct a,b and 211 nonsquares m. The reductions at q of the two supports are disjoint because of the distinct ordinary CM fields, and both divisors have degree zero on each geometric disc, so the local symbol is in \(q^2\mathbf Z_q\). At other good primes use Jaswal Theorem 1.3(a), with coprime negative fundamental discriminants and inert level prime. At 73 use the unmarked counts and lengths in Lemmas 12.2 and 12.4. The coordinate \((j-\tilde s)/73\) reduces each common unmarked length by one. The independent vertical correction comes from \(M(2D_i+E_i+F_i)=2A-72F_i\) on the full intersection graph. It contributes \(+(138/72)d_a^tS_m d_b=124d_a^tS_m d_b\bmod293\) in geometric coordinates. The calculation recovers the required Brandt action from CM counts. It verifies 1,899 horizontal values and 633 mixed values. Jaswal Theorem 1.3(b) for level prime \(3\bmod4\) is inapplicable.

All these mixed heights divided by q are integral before reduction. The power coordinates of 193 of the 211 operators have determinant 48 modulo q. They span \(\mathcal A\) integrally, so all powers \(T^{i+j}\) are integral combinations of them. Self-adjointness gives integral divided heights on every pair of vectors from two different bases, hence \(\beta\) is integral. The independent reconstruction from each pair gives the same symmetric matrix, determinant 263 modulo q. This proves all of input (ii) without assuming that rank alone implies logarithmic saturation.

## 3. Correspondences and normalized differentials

Use cyclic correspondences \(C_n,\ n=2,5,13,20\). Their degrees are \(3,6,14,36\), their integral traces on L are \(-16,-33,-27,-46\), and the fixed divisors have degrees \(38,78,82,164\). In particular \(C_{20}=T_{20}-T_5=(T_2^2-3I)T_5\) as cycles. [Correspondences.md §§2–3](notes/Correspondences.md) proves finite flat specialization at q, symmetry and the exact labelled fixed divisors, including
\[
 F_{20}=T_2F_5-Y_{-20}-O_{-20}+2Y_{-31}.
\]
In each row below the three chosen correspondences miss the reduced pair \((\bar y,\bar y)\), already after forgetting the marking. At every \(v\ne q\) a symmetric horizontal Cartier closure on the product of smooth opens proves
\[
 i_v(z-y,F_n-C_n(y)-C_n(z))=0
\]
in the degree-zero combinations. The proof cancels vertical coefficients separately on the three restrictions, so it handles the cyclic 20 case and primes dividing the correspondence degree. This is the needed replacement for a squarefree-only argument. It proves input (iii), using the same bad component from §1.

Write \(\nu_n\) for the value divided by \(dj\) of the Cartier-fixed differential with residues \(F_n-2C_n(y)\) balanced by \(2t_n C/36\) at the cusps. In [ThirdKind.md](notes/ThirdKind.md) we verify the residue forms by a common-zero calculation and Wronskians, determine their unique regular corrections, and prove the clearing identities for both the images and the full differences. This works even though \(420-36<2g\). For trace-zero combinations it gives the reduction of the normalized third-kind differential on the entire centre disc.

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

