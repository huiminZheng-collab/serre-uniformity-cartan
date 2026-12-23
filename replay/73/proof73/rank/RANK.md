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
