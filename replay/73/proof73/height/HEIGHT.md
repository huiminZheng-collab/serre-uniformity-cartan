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

All three negative discriminants are odd, prime, fundamental and pairwise coprime. Their unit groups have order 2. For each pair, 73 is inert in both fields and 293 splits in both. These Legendre conditions were evaluated in vertical.py. The exact class polynomials, all simple roots over \(\mathbf F_{293}\), and the reductions at 73 are derived separately in [CM.md](CM.md). The reductions at \(q\) are ordinary, also certified by the nonzero traces there.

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
