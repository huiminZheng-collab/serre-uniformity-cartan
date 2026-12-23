# Markings, cyclic correspondences, residues and bad-place cancellation

We prove the geometric identifications used by the local logarithm and differential calculations. Set \(p=73,\ q=293\). We use the smooth modular model at q. Its level group contains the scalars, has full determinant, and its order divides \(2(p^2-1)\), prime to q. Good reduction away from the level is also the hypothesis verified for these curves in the proof of Jaswal, Theorem 1.3(a). At primes 2 and 3 descent of invariant differentials by naive averaging is not required.

## 1. From a complete torsion label to a point in the chosen embedding

The cusp and geometric descriptions have to use the same basis. In [the jet note](../jets/local293.md) the basis is given by Eisenstein products \(F_{b,k}\) divided by a common scalar in the cusp frame. In an arbitrary ordered basis \(P,Q\) of 73-torsion with pairing \(16^e\) write \(A(v)=iP+jQ\) for \(v=(i,j)^t\) and \(J^2=5I\). At a short Weierstrass model the projective coordinates are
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

Write \(F_n=\Delta^*C_n\). The proof and the exact class counts are in [rank/PHI.md §2](../rank/PHI.md). In particular the primitive order calculation uses \(\gcd(a,b)=1\) in the integral order basis, excluding a divisible generator in an overorder. The following lower bounds from exhibiting kernels are equalities because their degrees exhaust \(2(d_n-t_n)\) by the Lefschetz formula. Here \(t_n\) is the trace on regular differentials and symmetry doubles this trace on first cohomology.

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

At the good places away from 293 the component condition holds automatically. At 73 it follows from [Localization](Localization.md). The four generic support exclusions follow from the selected nonloops at 293 and specialization of pairs. The argument applies verbatim to the positive cyclic correspondence at 20, even at 2 and 5. The older squarefree argument for \(2,3,6,10\) does not imply this assertion. In particular the deduction here is independent of whether a degeneration has a vertical diagonal. The lemma says nothing about mixed heights between different packets, which do require the separate vertical calculation in [HEIGHT.md](../height/HEIGHT.md).

