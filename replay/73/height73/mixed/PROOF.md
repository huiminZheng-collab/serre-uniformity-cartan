# A direct count for the entire bad-prime contribution at level 73

## Scope and provenance

Work on \(X=X_{\rm ns}^+(p)\), \(p=73\), at height prime \(q=293\). In this note \(T_n\) includes **all** order-\(n\) subgroups. Write \(Y_a\) for the inner CM divisor of discriminant \(-a\), using each complex ideal class once. Take ordered pairs \((a,b)=(43,31),(43,83),(31,83)\), and \(p\nmid n\). Let \(V_p\) mean normalized additive valuation, \(V_p(p)=1\).

* **Original texts checked.** Howard and Yang (HY), [*Singular moduli refined*](https://arxiv.org/pdf/1202.6410v1), §§2.1–2.6, especially (2.1), Prop. 2.2, Def. 2.8, Rem. 2.9 and 2.15, Lem. 2.16, Prop. 2.18, Thm. 2.21 and Lem. 2.23–24. The source TeX of (2.1) confirms the bar on the source action, lost in extracted text. Jaswal (J), [*The rational points of the non-split Cartan modular curve of level 121*](https://arxiv.org/pdf/2611.25183v1), pp. 4–8, Rem. 8.2, §12. Hashimoto, Lido, Lombardo, Mascot and Parent (H), [*Equationless quadratic Chabauty for non-split Cartan modular curves*](https://arxiv.org/pdf/2608.10919), Fig. 2, Rem. 5.1.2, Prop. 5.2.1, Prop. 5.2.9 and Cor. 5.2.10, Table 1 and Ex. 5.4.1. These results are invoked as mathematical inputs, without any claim of formal verification of their proofs or of the sources they cite.
* **Proved below from these inputs.** A formula for the mixed bad term involving only ideal factorizations, the geometric reason for its constants, and its use with J Thm. 1.3(a). Neither J Thm. 1.3(b) nor J Prop. 12.7 applies at level 73. In particular, we make no choice of a unique root above the Gauss point. For \(p\) itself the count and deformation length are derived directly from HY.
* **Computed from scratch.** All \(3\cdot211\cdot3=1899\) raw horizontal sums and all 1899 raw counts of matching kernels, including exponent one. No CM reduction labels, Brandt operators, previous horizontal sums or final linear relations enter these computations.
* **Received arrays.** For the matrix step only, use the repository's \(T_5\) matrix, coordinates of the \(T_m\) in the power basis and three reduced logarithm rows. Their identification and the rational rank bound remain hypotheses here. The resulting three reconstructions of the height matrix agree. The point classification requires separate localization and differential arguments.

## 1. A count with one CM type

Set \(D=ab\), \(L=\mathbf Q(\sqrt{-a},\sqrt{-b})\), \(F=\mathbf Q(s)\), \(s^2=D\), and use the positive square root for the bound on \(x\). For \(0<x<n\sqrt D\) with \(x\equiv n\bmod 2\), set
\[
 \nu_x=(x+ns)/2,\qquad M_x=-N_{F/\mathbf Q}\nu_x=(Dn^2-x^2)/4.
\]
A prime of \(F\) is an obstruction if inert in \(L\) and its exponent in \((\nu_x)\) is odd. Retain only the case of exactly one obstruction \(\mathfrak v(x)\). Put \(b_x=\operatorname{ord}_{\mathfrak v(x)}\nu_x\) and let \(R_x\) be the product of \(e+1\) over split primes of exponent \(e\). The two discriminants are distinct coprime odd fundamental discriminants, hence \(O_L=O_{-a}\otimes O_{-b}\), \(\mathfrak d_F=(s)\), \(L/F\) unramified at finite places. Both unit counts equal two. The prime \(p\) is inert in both imaginary fields, so splits in \(F\) with each prime inert in \(L\).

**Lemma 1.** The number \(K(n)\) of triples \((A_1,A_2,C)\) with \(A_i\) running through these CM classes and \(C\subset A_2\) of order \(n\), such that \(j(A_1)\equiv j(A_2/C)\bmod p\), equals
\[
       K(n)=\sum_{\mathfrak v(x)\mid p} R_x .
\]
The sum uses positive \(x\) only. The unmarked total \(j\)-line length is the same sum with factor \((b_x+1)/2\).

**Proof.** Fix a place above \(p\) and an action of each order of a fixed complex Lie type. The reduced CM pairs form exactly one class-group orbit. Indeed the complex pairs of this type are one orbit by HY Rem. 2.15. Reduction commutes with the class action, choosing ideals prime to \(p\), and the action on CM pairs stays free by HY Lem. 2.16. The Lie actions after reduction agree for every pair, hence the reflex prime is fixed. We do not sum over all CM types. Supersingularity follows from inertness. In characteristic 73 neither 0 nor 1728 is supersingular. All automorphism groups of underlying reductions therefore have size two.

Use HY with source \(\bar A_2\) and target \(\bar A_1\). A degree-\(n\) homomorphism \(\phi\) has \(\alpha=\deg_{\rm CM}\phi\in F\) with trace \(n\) by HY Prop. 2.2. It is totally positive, since \(\operatorname{Tr}(\lambda^2\alpha)>0\) for every nonzero \(\lambda\in F\), whose image is dense in both real factors jointly. Choose generators \(\delta_1,\delta_2\) of squares \(-a,-b\) with product \(s\). Define \(x=\operatorname{Tr}_{F/\mathbf Q}(s\alpha)\), so \(s\alpha=(x+ns)/2\). HY (2.1) uses the conjugate on the source, yielding
\[
 2x=-\operatorname{Trd}(\delta_1\phi\delta_2\widehat\phi).
\]
The reduced trace of \(\tfrac{-a+\delta_1}{2}\phi\tfrac{-b+\delta_2}{2}\widehat\phi\) is \((nD-x)/2\), an integer. Thus \(x\) is integral of the stated parity, and positivity gives \(|x|<n\sqrt D\). Reversing the sign convention only exchanges \(x\) and \(-x\).

For fixed signed \(x\), HY Prop. 2.18 and Thm. 2.21 give the number of homomorphisms over this orbit as
\[
   \tfrac{2\cdot2}{2}\,\rho((\nu_x)\mathfrak p_0^{-1}),
\]
where \(\mathfrak p_0\) is the reflex prime from HY Def. 2.8 and \(\rho\) counts integral ideals of \(L\) of the specified relative norm. This norm count is \(R_x\) exactly when the unique obstruction is \(\mathfrak p_0\), and zero otherwise. Since \(p\nmid nD\), at most one prime over \(p\) divides \(\nu_x\), and \(x=0\) cannot occur. The ideals for \(x,-x\) are conjugate. Exactly one of the signs with an obstruction over \(p\) selects \(\mathfrak p_0\). Each reduced kernel lifts uniquely to the unramified CM source by prime-to-\(p\) étaleness. Each compatible reduced quotient has exactly two isomorphisms to the reduced target. Division by two cancels the displayed factor of two. This proves the unweighted formula.

By the CM deformation ring in HY §2.6 before Prop. 2.22, the two CM lifts are fixed over \(W=W(\overline{\mathbf F}_p)\). HY Lem. 2.23 gives lifting length \((\operatorname{ord}_{\mathfrak p_0}\alpha+1)/2=(b_x+1)/2\). A lift of \(\phi\) modulo \(p^k\) factors through the unique lifted kernel and an isomorphism of the quotient with the target. Conversely equality of the two \(j\)'s modulo \(p^k\) gives such an isomorphism because \(j\) and \(j-1728\) are units and \(W/p^k\) is strictly henselian. One can use the short Weierstrass models and solve for the unit scaling by Hensel lifting. Both signs lift together. Distinct fields guarantee distinct \(j\)'s in characteristic zero. Hence the length equals the ordinary \(j\)-difference valuation. \(\square\)

## 2. Geometry and a formula independent of the Brandt labels

The six geometric supersingular labels are used over \(W\). H Prop. 5.2.1, 5.2.9 and Cor. 5.2.10 give one multiplicity-one component \(F_i\) per label \(i\) and the coordinate \((j-\widetilde i)/p\) on \(F_i\) off the node. In this application CM lifts are unramified because the local CM fields are unramified, and ideal classes are lifted in the unramified CM deformation ring above. The inner Cartan marking is defined there since the CM action is defined there. All kernels under consideration at 73 have order prime to 73. Their quotients have good supersingular reduction, are unramified and carry the transported marking. By properness a section meets the smooth locus of a multiplicity-one component, since its intersection with the full fibre is one. At a common specialization the coordinate minus a lift of its residual value is a relative formal parameter. Away from the node regularity follows from H Prop. 5.2.9 by comparing divisors with that of \(p\). On the section one loses one power of \(p\) for a common \(j\)-reduction. For distinct residual coordinates the length is already zero. Thus
\[
   H_p(n)=\sum_{\mathfrak v(x)\mid p} R_x\,\frac{b_x-1}2,
   \qquad H_p(n)+K(n)=J_p(n),
\]
where \(J_p\) is the unmarked length in Lemma 1. In particular the \(b_x=1\) terms survive only in \(K\).

Here is a direct calculation of the vertical part on the uncontracted regular model. Write \(d_i\) for the geometric component degrees of a degree-zero horizontal divisor supported on these sections. On each arm the central component meets \(D_i\), and \(D_i\) meets \(E_i,F_i\) separately. H Fig. 2, Rem. 5.1.2 and Ex. 5.4.1 give self-intersections \(-1,-2,-74\) of \(D_i,E_i,F_i\). Set coefficients on the centre and ordinary arms to zero. The correction
\[
   \Phi(d)=\sum_i d_i(2D_i+E_i+F_i)/72
\]
has pairings \(0,0,-d_i\) with the three arm components, and \(2\sum_i d_i/72=0\) with the centre. Thus the corrected divisor has zero multidegree. For two such divisors the cross-term is \(+d^te/72\), since multiplying both corrected divisors adds two identical one-sided terms and the mutual vertical pairing subtracts one. This argument holds arm by arm over the algebraic closure. Two conjugate closed-point members both occur once. There is no additional multiplier from descent.

Let \(S_n\) act by the counts of all kernels on the six underlying reductions, with columns indexed by source. Then \(K(n)=c_a^t S_n c_b\), where \(c_i\) denotes the vector of CM reduction counts. The matrix is symmetric by duality because isomorphism counts are two at all endpoints. The local formula can avoid computing **any** \(S_n,c_i\). Put \(B=(q+1)-T_q\), \(q\nmid m\). Two successive \(q\)-steps count each cyclic \(q^2\)-kernel once and the full \(q\)-torsion \(q+1\) times. Hence \(S_q^2=S_{q^2}+qI\), with the same identity on generic divisors. The numerator of the vertical term for \(BY_a,T_mBY_b\) is exactly
\[
  U(m)=((q+1)^2+q)K(m)-2(q+1)K(mq)+K(mq^2).
\]
Moving \(T_q\) in the horizontal pairing at 73 is justified independently. Counts of matching kernels modulo \(73^k\), for each \(k\), are symmetric by taking the dual isogeny of every lifted isogeny, with the same two choices of sign. Summing for \(k\ge2\) gives the horizontal length. The prime-to-73 kernel and its dual on either side lift uniquely at each \(k\). This proves the required adjointness even for divisors of nonzero degree.

**Reusable statement.** The same proof works for prime level \(p\equiv1\bmod12\), \(p\ge13\), wherever H's displayed model and specialization results hold, with distinct coprime odd negative fundamental discriminants of unit group size two, inert at \(p\), and \(p\nmid nq\). Replace 72 by \(p-1\), \(-74\) by \(-(p+1)\). For a prime with a supersingular elliptic label, this argument needs revision on that arm. For example \(79\equiv3\bmod4\) has supersingular \(1728\), with \((j-1728)/79^2\) on the exceptional multiplicity-one component by H Cor. 5.2.10. At that reduction neither the two-isomorphism count nor a universal subtraction of one is justified. For nonelliptic labels the same coordinate proof still applies to sections confined to those labels.


**Explicit negative control at level 79.** Use H's uncontracted model retaining \(G_0,H_0\). On \(H_0\), the unique node lies over infinity for \(t=(j-1728)/79^2\). Indeed H Prop. 5.2.9 gives coefficient 79 along \(G_0\) in \(\operatorname{div}(j-1728)\), while twice the multiplicity of \(G_0\) is 80, hence a simple pole there, and there is no horizontal cusp through the arm. H Cor. 5.2.10 gives the degree-one parameter. At the residue point \(t=1\) the completed ring is \(W[[t-1]]\). Choose sections with \(t=1,1+79\), for example by the formal lifting property of this parameter and properness. Their actual intersection length is 1 and the valuation of the \(j\)-difference is 3. The naive universal length \(3-1=2\) therefore fails on this arm. This exhibits local sections, without a claim that they are CM or globally rational.
