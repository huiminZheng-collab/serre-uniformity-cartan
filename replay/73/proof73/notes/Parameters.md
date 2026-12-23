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

