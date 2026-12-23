# Independent computation and certificates

Read this with GEOMETRY.md and the separate proofs in localize, mixed and disc. All tests are executable with Python assertions enabled. We use NumPy, GMP and C++17. Source arrays function as proposed witnesses that may be rejected. The code never runs a script downloaded from the repository. Table comparisons come after the relevant mathematical tests, or as exact tests of proposed identities. All paths are relative to height73.

## A. Level-one traces as independent checks on the bad reduction

Write \(z=\exp(2\pi i\tau)\) in this section, \(J=zj(z)\). Define \(P_k(X)\) for \(k\ge1\) by
\[
 -z\frac d{dz}\log(J-zX)=\sum_{k\ge1}P_k(X)z^k.
\]
These are the integral monic Faber polynomials, satisfying \(P_k(j(w))=w^{-k}+O(w)\). Indeed \(z(j(z)-j(w))\) is \((1-z/w)\) times a series in \(1+zw\mathbf Z[[z,w]]\). Use \(z^i-w^i=(z-w)\sum z^{i-1-h}w^h\) for the positive coefficients of \(j\). The assertion follows by logarithmic differentiation. For all index-\(m\) overlattices, including noncyclic quotients, we have
\[
 \sum_{C,\ |C|=m}P_k(j(E/C))
    =\sum_{d\mid(m,k)}d P_{mk/d^2}(j(E)).
\]
Indeed for \(ae=m\) the translated expansions have parameter \(\zeta_e^b z^{a/e}\) for \(0\le b<e\). Their polar terms sum to zero unless \(e\mid k\). The two sides have the same principal part and zero constant term, so their difference is zero on the compact level-one curve. These are integral polynomial identities. At good reduction prime to \(m\) all subgroups specialize with their full multiplicities. The identities continue to hold there.

**Brandt computation.** bad/graph.py uses the constant function and \(P_1,\ldots,P_5\) at the six Hasse roots. These functions span all functions on these six geometric points over the quadratic field by the Vandermonde determinant. Splitting into two base-field coordinates, the program finds six independent rows (0,1,2,3,4,7 numbered from 0), solves and verifies every row of the trace identity modulo 73. For a column whose least residues already sum to \(\sigma_1(m)\), nonnegativity forces the integral lift. This certifies every required prime, including 293. In particular
\[
 S_{293}=\begin{pmatrix}
42&56&46&52&52&46\\56&50&52&42&42&52\\
46&52&32&48&60&56\\52&42&48&40&52&60\\
52&42&60&52&40&48\\46&52&56&60&48&32
\end{pmatrix}.
\]
The first failure of this lifting test in the 211 indices is 156. Its third diagonal entry reduces to zero but is 73. In all 19 cases with wraparound the program uses
\(S_l S_k=S_{lk}+\mathbf1_{l\mid k}lS_{k/l}\)
for prime \(l\), by counting factorizations of the kernel, and verifies the residues again. It then compares 213 matrices (identity, the 211, and \(S_q\)) with the supplied data. bad/check.py compares each of the 1899 integer coincidence counts from mixed with the matrix products, independently of localization, the height scalar or the length formula.

**All 633 unmarked base intersections.** bad/norm.cpp computes directly at the unramified CM lifts modulo \(73^{130}\), in the ring with \(\sqrt5\) adjoined. The class polynomials are independently computed in disc/cm.py. The expansions start from \(J=E_4^3/\prod(1-z^i)^{24}\) by the Jacobi triple product. At source root \(x\), the series with constant 1 for the Faber values is \((J-zJ')/(J-zx)\). For \(x=u+v\sqrt5\) rationalize the denominator. For \(r=\sigma_1(m)\le600\), one needs terms through \(mr\le129600\). All products are integer convolutions via GMP. A slot has at least \(2\lceil\log_2(73^{130})\rceil+19\) bits, more than the bound for a sum of 129601 products of reduced coefficients. Exact inversion uses \(B\gets B(2-AB)\).

For \(k\le r\), expand \(Y^k\) in the Faber basis and constant 1 using the coefficients \([z^{k-i}]J^k\) for index \(i=0,\ldots,k\). Apply the trace identity, including the constant term multiplied by \(r\). This yields the power sums \(s_k\) of the neighbours. Recover their monic polynomial by \(a_0=1,\ k a_k=-\sum_{i=1}^k s_i a_{k-i}\). The precision after this step is at least \(130-\lfloor k/73\rfloor\) by induction, since \(k<73^2\). Both coordinates are checked divisible before dividing by 73. At target \(y\) the evaluation has exact valuation below this bound in every case. It is the sum of the valuations of all differences from \(y\). Every term of bad/norm.tsv gives \(a,b,m,i,j\), valuation and the two residual unit coordinates. At the quadratic source it suffices to take one conjugate and double the sum over all target roots. bad/unlevelled.tsv lists the 633 values of \(J_p,K,J_p-K\). None of the isogeny lengths in this computation is inferred from an obstruction or the HLLMP coordinate.

The only positive differences in this range are as follows.

| \((a,b)\) | \(m\) and \(J_p-K\) |
|---|---|
| 43,31 | \(61:39-38,\ 122:102-100,\ 206:154-153\) |
| 43,83 | \(86:60-59,\ 176:187-185,\ 217:127-126\) |
| 31,83 | \(67:108-106,\ 134:314-310,\ 201:412-408\) |

Here \(217\) is outside the old 193 pivot set. mixed/resultant217.py checks it again with a split resultant. For \(mq,mq^2\) only the ideal calculation and the **coincidence** check via Brandt multiplication have been performed. No direct modular-polynomial computation of these large-index unmarked lengths is claimed.

**No loops.** The same trace computation in \(\mathbf F_{293}\), subtracting the \(T_5\) power sums before Newton for cyclic 20, gives actual diagonal values of the monic cyclic polynomial. In the order \(2,5,13,20\) these are
\[
 (0,6,9,23),\ (9,0,61,227),\ (168,34,0,111),\
 (285,26,0,268),\ (79,18,0,60).
\]
No Newton index exceeds 36 here. Dropping just the column with zero in each row suffices. In particular the loop test comes before interpolation on the modular curve.

## B. Independent rational rank bound

**Background and external input.** We use the usual weight-two modular-symbol and newform descriptions, the standard functional equation for normalized newforms, and the curve point-count bound on Hecke eigenvalues. Dogra–Le Fourn [1906.08751v3](https://arxiv.org/abs/1906.08751v3), §4.1 (21), gives the \(\mathbf Q\)-isogeny
\(J_{\rm ns}^+(73)\sim J_0^+(73^2)^{\rm new}\)
at prime level, citing Chen Thm. 1. Equation (21) and the hypotheses and conclusion of their Prop. 7.1, pp. 37–38, were checked in that text. The latter applies to a normalized Fricke-positive newform at odd level \(M\) with nonzero central derivative and gives arithmetic rank equal to the dimension of its associated modular abelian variety. We use \(M=5329\). Chen's separate publication is not claimed as independently checked.

**Dimension.** In \(\mathrm{PSL}_2(\mathbf F_{73})\) the normalizer cut out by determinant one modulo sign is dihedral of order 74. The index is 2628. All cusp widths are 73 (the unipotent has order 73), so there are 36 cusps. There are no order-three elements in this dihedral group and its 37 involutions are split, forming part of the unique class with centralizer order 72. The number of elliptic points of order two is \(37\cdot72/74=36\). Riemann–Hurwitz gives \(1+2628/12-36/2-36/4=193\). By (21) the Fricke-positive new space therefore has dimension 193.

**A sparse Manin verification.** bad/manin.py reads only the proposed \(P,B_l\) in integral73.json. It does not use any of the 450-row matrices. For \(N=73,5329\) respectively use bottom rows \((c,d)\in\mathbf P^1(\mathbf Z/N)\), with representatives \((i,1),(1,73j)\). The generator for a determinant-one matrix \(g\) with this row is \(\{g0,g\infty\}\). Modulo the relations for
\[
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 R=\begin{pmatrix}0&-1\\1&-1\end{pmatrix}
\]
we have \([g]+[gS]=[g]+[gR]+[gR^2]=0\). These give relative homology over \(\mathbf Q\) since the Farey edges generate by continued fractions, reversal changes sign, and boundaries of Farey triangles give the three-term relations. Equivalently take the quotient tessellation with rational stabilizer weights, subdividing inverted edges and rotated triangles before passing to the quotient. Averaging over each finite stabilizer identifies the rational chains with coinvariants, killing a reversed edge and dividing repeated triangle relations by their multiplicity. The code eliminates these relations with exact unit pivots, leaving dimensions 11 and 899.

For a prime \(l\nmid N\), the correspondences on symbols are represented on the left by \(H=\operatorname{diag}(l,1)\) and \(\left(\begin{smallmatrix}1&a\\0&l\end{smallmatrix}\right)\), \(0\le a<l\). In \(Hg=g'H'\) with \(g'\) unimodular, \(H'\) runs over the same Hermite representatives. Modulo \(N\) the bottom row of \(g'\) is proportional to \((c,d)\operatorname{adj}(H')\) since \(H\) is upper triangular with both diagonal entries invertible modulo \(N\). Apply this row to each oriented Farey edge of \(H'\{0,\infty\}\), reversing the edge if needed. This gives exactly reps and apply. The separate diagonal case uses \(\operatorname{diag}(1,l)\) for the adjugate.

The initial symbol is a sum of closed paths \(\{\infty,r/N\}\) with \(2\le r\le19\) weighted by \(r^2\), plus their complex conjugates and the Fricke images of both. The endpoints are equivalent since \((r,N)=1\). Fricke takes this path to \(\{0,-1/r\}\). Apply the auxiliary polynomial with ascending coefficients \((-36,-72,73,32,-19,-4,1)\) in \(A=T_5\) to select \(v\). No property of this polynomial is assumed. The code checks that \(v\) pushes to zero under the first degeneracy map, by reducing rows modulo 73. The other degeneracy map is the first conjugated by the two Frickes, so its pushforward vanishes as well. Thus \(v\) lies in compact, complex-conjugation positive, Fricke-positive new homology. Here the plus eigenspace for real conjugation has dimension one per complex eigenform by the weight-two Eichler–Shimura decomposition. The Hecke operators away from 73 commute with these symmetries.

The 193 columns \(A^i v\), \(0\le i<193\), have rank 193 modulo 293 in the integral representatives of the rational quotient, hence over the rationals. They exhaust the required space. The following are exact identities on the quotient, checked without modular reduction:
\[
 P(A)v=0,\qquad T_lP'(A)v=B_l(A)v\quad (l<73\ \text{prime}).
\]
They extend to the entire space by commutation and cyclicity. Hence for a root \(x\) of \(P\), \(a_l=B_l(x)/P'(x)\). Simplicity is also certified below.

**Interval proof.** bad/analytic.py gives all 193 disjoint real roots as sign brackets of width at most \(2^{-560}\) (integer roots can be exact). Horner sign tests at scale \(2^{1680}\) accumulate error below \(5^{193}\) scale units for \(|x|\le5\), by summing the geometric series of the rounding errors. When inconclusive the code requires an exact integer root. The degree and the number of disjoint sign changes or exact roots imply simplicity and completeness. The initial grid step is \(1/4096\). The remaining interval arithmetic uses integer endpoints with scale \(2^{560}\) rounded outwards.

The sign in the weight-two functional equation is minus the Fricke eigenvalue, hence minus one. Split the Mellin integral at \(1/73\). For \(c=2\pi/73\), differentiation gives
\[
 L'(f,1)=2\sum_{n\ge1}(a_n/n) E_1(cn),\qquad
 E_1(x)=\int_x^\infty e^{-t}dt/t .
\]
Indeed after rescaling the split integral to \([1,\infty)\) the derivative introduces \(2\log t\), and integration by parts gives \(E_1(cn)/(cn)\). With \(|a_n|\le\sqrt n\,d(n)\le2n\) and \(E_1(x)\le e^{-x}/x\), the discarded absolute tail starting at 73 is at most \(4e^{-73c}/(73c(1-e^{-c}))<0.016\). This follows already from \(c>0.086,\ 2\pi>6.28,\ e^{6.28}>530\). Only \(a_n\) with \(n<73\) need evaluation, using the standard prime-power recursion.

For each retained term use \(E_1(x)=-\gamma-\log x-\sum_{j\ge1}(-x)^j/(j\,j!)\). Bound the tail by the absolute value of \(x^{89}/89!\) for \(0<x<2\pi\). The harmonic estimate \(H_K-\log K-1/K<\gamma<H_K-\log K\) for \(K=10^6\) follows by integral comparison. Logarithms reduce by scaling by powers of 2 to the atanh series with \(|z|\le1/2\), whose tail after 100 terms is bounded by \(4|z|^{201}\). Machin's formula uses the alternating bound. All bounds in bad/intervals.log are positive after tail subtraction. The smallest certified lower bound is **0.324972250**, with a deliberately coarser tail than in the source. By Prop. 7.1 the rank is 193. No general BSD assumption enters.

## C. From Tate series to normalized differentials

The coefficient conventions are the ones in the proof of J §5, Prop. 5.1, adapted to 73. Write the torsion label as \((u,v)\) representing \(v+u\sqrt5\), and take \(\zeta=16\in\mathbf F_{293}\), of order 73. With \(z^{73}=q_{\rm Tate}\), the normalized weight-one function has constant \(u/73-1/2\) for \(0<u<73\) and \((\zeta^v+1)/(2(\zeta^v-1))\) for \(u=0\). At index \(n>0\) add \(-\zeta^{dv}\) over \(dh=n,h\equiv u\) and \(+\zeta^{-dv}\) over \(dh=n,h\equiv-u\bmod73\). This is the logarithmic derivative of the Tate theta product with the quasi-period correction, or follows by expanding each geometric series in the weight-one formula of J p. 14. Its oddness and transformation law also follow from the Weierstrass zeta expression there by replacing the denominator 121 by 73. Multiply \(e_x(e_{(b+\sqrt5)x}+e_{(b-\sqrt5)x})\) by \(\zeta^{kN(x)}+\zeta^{-kN(x)}\) and sum over \(x\ne0\). Conjugation exchanges the two factors in parentheses up to reindexing. Field multiplication reindexes the norm by precisely the determinant acting on the Weil pairing. Thus the products descend to \(X\). The pole at a cusp of the differential associated to a product \(f\) is at most simple since its expression is \(73 f\,dz/z\). Use the trivialization \(f\,dz/z\) for the coordinates of \(M=K+C_{\rm cusp}\) and multiply regular products by 73 for the regular differential basis. The Fourier matrix \(C\) below denotes the basis change, not the cusp divisor.

At the 36 cusps replace \(\zeta\) by \(\zeta^a,\ 1\le a\le36\). bad/cusps.cpp regenerates all 36 expansions through 2051 from the 228 proposed products. Opposite torsion labels give equal products, hence the factor two. In each signed norm shell there are 74 representatives. Five-byte slots with offset \(2^{39}\) encode signed convolutions, since \(148\cdot2052\cdot292^2<2^{39}\). Taking the low slots of the integer product is exact. The 228-dimensional rank in 421 coefficients proves a basis by Riemann–Roch, as \(\deg M=420\). The 36 constant rows have rank 35 and the proposed 193 independent regular columns lie in their kernel. On the smooth proper curve the regular lattice reduces onto all these forms.

### Hecke and Cartier certification

For the expansion of a differential in \(dz/z\), the all-subgroup rule at cusp \(b\), index \(k\), is
\[
 (T_m f)_{b,k}=\sum_{\substack{ae=m\\a\mid k}}a\, f_{[ba/e],ek/a}.
\]
Here the bracket takes the representative up to sign modulo 73. For prime index the Tate overlattices give the two substitutions \(z\mapsto z^{1/l}\) with translations and \(z\mapsto z^l\). Trace of the first cancels the denominator in \(d\log\), while the second contributes \(l\). Their labels are \(b/l,bl\) since scalars do not alter the level and the determinant acts on the pairing, as in J Prop. 5.1(d). This derivation uses only local expansions at cusps, also for meromorphic forms when \(l\ne293\). Composite indices follow by the Hecke recursion, or summing all triangular representatives. For \(l=293\) on regular forms reduce the characteristic-zero identity. Since \(293\equiv1\bmod73\) it reduces to Cartier on the rational forms.

bad/forms.py takes seven positive coefficients at all cusps and recovers the matrices on regular forms. The first six at each cusp have rank 192. The 252-row test has rank 193. For all 211 indices the proposed polynomial in \(T_5\) agrees with the action computed by the cusp formula against one cyclic row, which suffices because it commutes with \(T_5\). The script computes the row by expressing it in independent rows of the cusp matrix. disc/tate.py verifies separately the cyclic relation and separability of the \(T_5\) polynomial modulo 293. No comparison between chosen modular-symbol and differential bases is necessary.

### Checking global sections, including the case of degree 36

Let \(s,t\in H^0(M)\) with common divisor \(B_0\). Pairs \(U,V\in H^0(2M)\) satisfying \(tU=sV\) correspond exactly to \(H^0(M+B_0)\) by \(U/s=V/t\), by the valuation test at every point. Their dimension is \(228+\deg B_0\). Products giving the proposed \(2M,3M\) bases have ranks 648,1068 in 841 and 1261 coefficients at a single cusp. This attains Riemann–Roch in both degrees. All products and identities are thus tested over the curve, using that a nonzero section has at most its degree of zeros. The 228-coordinate points for the supports are independently recovered in disc/M.json and matched as sets per discriminant in disc/coordinates.py. This includes the two different marked points at \(j=212\).

For each of five single-pole forms, dimension 229 and vanishing of \(s,t\) at the desired point identify the whole common divisor. The numerator witness satisfies the pair identity. Cuspidal residues \(-1/36\) imply the missing residue 1 by the residue theorem. For the four other forms the common kernel dimension is 424. All 196 distinct geometric points are common zeros and exhaust the degree. Their residues are checked as follows. With \(\theta=z\,d/dz\) and a coordinate \(f_0\) nonvanishing at each point, \(W=f_0\theta s-s\theta f_0\) is a section of \(3M\), since it represents \(f_0^2 d(s/f_0)\). In coordinates with \(f_0=1\) the residue of \(U/s\) is \(U/W\). The program solves for \(W\) globally by 1261 coefficients, checks that it is nonzero on these points, and tests each residue, including zeros, in \(\mathbf F_{293}[\sqrt2]\). The non-cusp residue lists tested are \(F_2,F_5,F_{13},-Y_{-20}-O_{-20}+2Y_{-31}\). The residue at each cusp is checked directly in every expansion. These checks certify the proposed sections without trusting an interpolation search.

For all nine raw forms the difference \(\mathcal C\eta-\eta\) is regular by the rational residues. If \(X\) collects the 252 regular rows and \(Z\) their rows at indices multiplied by 293, solve \((X-Z)v=(\mathcal C\eta-\eta)_{\rm rows}\). This is rank 193 and all 252 rows are enforced. The correction gives the unique Cartier-fixed form over the base field, as proved in disc/DISC.md using J Prop. 2.6 and Lem. 2.8. On \(F_{20}\) first transport the \(F_5\) form by \(T_2\), then add the fourth form. The divisor identity in GEOMETRY.md and residue trace give the required residues. The action on a uniformly balanced cusp list multiplies it by the degree. The residual cusp value on \(F_n-2C_n(y)\) is \(2t_n/36\), killed by the integral trace condition.

Finally the 15 witnesses from third_audit/joined_cert.json are tested directly on these newly normalized forms. Each denominator has value 1 in the chosen point coordinates. The cleared identity uses 34 coefficients starting at zero at each of 36 distinct cusps. Even before cancellation in the transport, the pole bound for the worst difference is \(840+3\cdot78+76+6+36=1192<1224\). Including the support of \(2C_n(y)\) costs only degree \(d_n\) for its possible simple poles. Thus this proof bypasses the invalid sufficient inequality \(420-36\ge386\). The normalization factor \(\rho\) is found from \(e=73\rho\,rC\) and all 193 coordinates are tested. The centre value is \(\rho\,U(r)/\lambda(r)\). See bad/forms.log. The arithmetic uses int64 reductions, with direct binary64 convolutions of at most 2052 terms of magnitude at most \(292^2\) per term. These sums are exact.

## D. Joining the computations

bad/end.py takes normalized centre values from bad/nu.json, logarithms from disc/V.json and the height from mixed/rebuilt_beta.log. It verifies that the three input vectors to the height reconstruction are precisely the independently certified ordinary logarithms, that each tangent is the one from the corresponding verified jet and that all the fixed-divisor and Hecke identities agree. It solves \((I-T_q)b=(e\bar\beta)^t\) for each centre and evaluates the height terms by dot products. The five proposed integer vectors from the question are used only as witnesses. The script verifies integral trace zero, checks the quadratic coefficient and the obstruction, also excludes all 293 affine parameters by minors and compares the final JSON with the deposited file last. See bad/end.log and bad/final.json.

