# A local proof for the non-split normalizer at 73

Write \(p=73,\ q=293,\ X=X_{\rm ns}^+(p)\). All multiplicities below are geometric. “Horizontal” always means the closure with the generic multiplicities. We distinguish intersection length, the vertical correction to a degree-zero pairing, and the coefficient in the cyclotomic height. The convention is Jaswal §2, \(h_v=-i_v\log_q v\) off \(q\), with the local integral at \(q\) having positive sign. The arguments below are proofs subject to the explicitly identified external theorems and elementary background in [README](README.md).

## 1. The affine coordinate without a Berkovich root

**External input checked.** Edixhoven–Parent (EP), *Regular models of modular curves in prime level over* \(\mathbf Z_p^{ur}\), Doc. Math. 29 (2024), [DOI 10.4171/DM/974](https://doi.org/10.4171/DM/974), Thm. 3.4, Fig. 6, pp. 1038–42, supplies the normal crossings model for primes at least 13. EP Cor. 3.2 is about the subsequent minimal regular model. Use the first one. Hashimoto–Lido–Lombardo–Mascot–Parent (H), [2608.10919v2](https://arxiv.org/abs/2608.10919v2), §5.1, Fig. 2, Prop. 5.2.1 and the non-elliptic part of Prop. 5.2.9, supplies the distribution of the horizontal fibres and cusps. H numbers an earlier EP theorem differently. Jaswal (J), [2611.25183v1](https://arxiv.org/abs/2611.25183v1), Lem. 8.1, Rem. 8.2 and Thm. 1.3(b) require the other mod-four case for the tree argument. At 73 there are two points over the Gauss point. A tree-shaped incidence diagram on this non-reduced model does not prove geometric contractibility.

**Lemma 1 (intersection at a non-elliptic arm).** Over \(W=W(\overline{\mathbf F}_p)\), suppose a regular normal crossings model has the EP ordinary central component \(A\) and an arm \(D_s\) of multiplicity \(p+1\), with leaves \(E_s,F_s\) of multiplicities \((p+1)/2,1\). Suppose the cusps specialize to \(A\), \(j\) is nonconstant there, the arm lies over \(s\), and the horizontal fibre over a lift \(u\) of \(s\) meets \(D_s,E_s,F_s\) with degrees \((p-3)/2,1,1\) and no other component. Then
\[
 t=(j-u)/p:F_s\longrightarrow\mathbf P^1
\]
on reduction is an isomorphism, with pole at the node. Two distinct unramified sections in this arm with unequal \(j\) have horizontal length \(v_p(j_1-j_2)-1\). For different arms the length is zero.

*Proof.* For the non-elliptic arm at 73, H Prop. 5.2.1 gives 35 orbits of degree 74, one of degree 37 and one of degree one. Each orbit closure has intersection one with its indicated component, since its total intersection with the fibre equals that component's multiplicity. No intersection with a second component is possible. This works over every geometric \(s\), by choosing a lift over a finite unramified extension and then completing. A lift can be realized by a good short model since \(u(u-1728)\) is a unit. The cuspidal pole divisor has degree \(p(p-1)/2\), hence intersection \(p\) with \(A\). The self-intersections on the arm follow from intersecting the full fibre and are \(-1,-2,-(p+1)\). The coefficient on \(A\) of \({\rm div}(j-u)\) is zero. Testing the principal divisor against \(A,D_s,E_s,F_s\) gives, for its vertical coefficients \(x,y,z\),
\[
 x=p,\quad (p-3)/2-x+y+z=0,\quad 1+x-2y=0,\quad 1+x-(p+1)z=0.
\]
Other arms have coefficient zero by negative definiteness with \(A\) grounded (or solve their homogeneous equations). Thus \(x,y,z=p,(p+1)/2,1\). This derivation uses no asserted coefficient for a bad-prime Néron symbol. For \(t\), the residual order on the adjacent component is \(p-(p+1)=-1\). At the node the two-component local equation therefore gives a simple pole on \(F_s\), since no horizontal zero or pole meets the node. Elsewhere on \(F_s\) the function is regular by normality. This proves the coordinate assertion of H Cor. 5.2.10 by a pole computation.

Properness gives sections and total intersection one forces smooth multiplicity-one specialization. At a common residual point with lifted coordinate \(a\), \(p,t-a\) form a regular system of parameters and the completed ring is \(W[[t-a]]\). Intersection of the two graphs is the valuation of \(t_1-t_2\). Different residual \(t\)'s give zero, agreeing with the same expression. Equal \(j\) within these sections forces equality. This proves the lemma. In particular the general formula is \(\max(0,v_p(j_1-j_2)-1)\) here, including distinct reductions. It is not asserted for arbitrary ramified sections. □

For 73 a [second proof](bad/shortproof.md) dispenses with the individual orbit assignments and the principal coefficients of H.

**Application.** The Hasse coefficient computation in bad/graph.py evaluates \([X^{72}](X^3-3kX-2k)^{36}\), \(k=j/(j-1728)\), removes \(k^{12}\) and clears the remaining denominator. Up to a scalar the polynomial is
\[
 (j-9)(j-56)(j^2-16j+8)(j^2-5j+9).
\]
The ordinary status of 0 and 1728 also follows by the elementary Hasse test. Put \(r^2=5\). Use the order
\[
 9,\ 56,\ 39+5r,\ 8+36r,\ 8-36r,\ 39-5r .
\]
Both quadratic pairs are included even if an initial CM divisor misses one. The three class polynomials in disc/cm.log have simple roots over the unramified ring at 73 by bad/graph.py. The corresponding CM actions are defined over the unramified field since the inert quadratic completions are contained there, and the derivative on endomorphisms in characteristic zero is faithful. Hence the inner markings are defined there. Kernels of order prime to 73 lift uniquely, since the torsion is finite étale over the strictly henselian base. The quotients have good supersingular reduction and the markings transport. The two CM fields in each comparison are different, so the two generic \(j\)'s cannot coincide. No cyclic restriction is imposed on these mixed terms.

For the ideal count and lifting length see [mixed/PROOF.md](mixed/PROOF.md), Lemma 1, from Howard–Yang, independently of J Thm. 1.3(b). In particular one must distinguish a signed count at the reflex prime from a sum of both signs with a halved prefactor. A single kernel has two isomorphisms, whereas only one of \(x,-x\) realizes that reflex prime. These are separate operations. With positive \(x\) only, the number of coincident kernels is \(K=\sum R_x\), the unmarked intersection is \(J_p=\sum R_x(b_x+1)/2\), and the marked horizontal intersection is \(J_p-K\). Only the unique obstruction above \(p\) is used. A first sharp example is \(D_1=-43,D_2=-31,n=2,x=52\), \(M=657=9\cdot73\), where \(J_p=K=1\) and the horizontal contribution is zero. At \(n=61,x=1845\), \(M=73^3\) gives positive length one. The direct computation of these lengths uses a different method in [COMPUTATION.md](COMPUTATION.md).

## 2. The vertical inverse and the limits of a scalar check

**Lemma 2 (weighted arms).** On the H Fig. 2 model write \(w_i=|\operatorname{Aut}(\bar E_i)|/2\). For non-elliptic supersingular labels \(w=1\), at 1728 it is 2 and at 0 it is 3 when supersingular. In the second case retain the intermediate component \(G\) of multiplicity \((p+1)/2\) as H does. Let \(d_i\) be the intersections of a degree-zero horizontal divisor with the end components of multiplicity one and suppose all its intersections are there. Its vertical correction can be taken as
\[
 \Phi(d)=\frac1{p-1}
 \left(\sum_{w_i=1,3}d_i(2D_i+E_i+w_iF_i)
       +\sum_{w_i=2}d_i(2G_i+2H_i)\right).
\]
For another such divisor with intersections \(e\), its contribution to the Néron symbol is \(+\sum w_i d_i e_i/(p-1)\).

*Proof.* On a three-vertex arm the multiplicities are \((p+1)/w,(p+1)/(2w),1\) and the first component meets \(A\) and both leaves. Self-intersections are \(-(w+1)/2,-2,-(p+1)/w\), from the full fibre. Direct multiplication on that arm gives \(0,0,-d_i\). On \(G,H\) the self-intersections are \(-1,-(p+1)/2\), giving \(0,-d_i\). The central equation is \(2\sum d_i/(p-1)=0\). The ordinary extra chain at 0, when present, has both coefficients zero. The correction is unique up to the fibre, which pairs to zero with any degree-zero horizontal divisor. Expanding two corrected divisors adds two cross terms and their vertical–vertical term subtracts one, since a corrected divisor is orthogonal to every vertical. This gives the positive sign exactly once. □

For comparison, the Schur complement after eliminating all but the multiplicity-one ends is
\[
 12\,uu^t-(p-1)\operatorname{diag}(u),\qquad u_i=1/w_i.
\]
Indeed on vectors \(v\) with \(u^tv=0\) the arm calculation gives the second term, and the kernel is spanned by the vector of ones. Here \(\sum u_i=(p-1)/12\) by the four panels. At 73 the 21 vertices include the central multiplicity 36, the ordinary chain \(24,12\) and six arms \(74,37,1\). The central self-intersection is \(-13\). The reduced operator is \(12\mathbf1\mathbf1^t-72I\). At 79 and 83 the weighted expressions are checked over the rationals in bad/graph.log. At 79, the vector \(e_{1728}-e_s\) contributes \(3/78\) against itself, whereas ignoring the weight gives \(2/78\).

For \(q=293\), \(-\log_q(73)/q\equiv(73^{292}-1)/293=138\bmod q\) by the logarithm of the principal unit \(73^{292}\). Therefore the vertical scalar is **\(+138/72=124\bmod293\)**. Write \(S_n\) with columns indexed by sources, and \(d_a=(294I-S_q)c_a\) for CM reduction columns. We obtain
\[
\begin{array}{c|rrrrrr}
 a&1&2&3&4&5&6\\\hline
43&-56&244&-52&-42&-42&-52\\
31&160&-160&160&-160&-160&160\\
83&-148&140&154&-150&-150&154
\end{array}
\]
Each conjugate pair contributes twice by having two entries. A basis indexed by closed points instead would require the residue degrees in the pairing. The vertical term is \(124\,d_a^tS_md_b\) modulo \(q\). Off-diagonal counts are symmetric by duality here. Moving \(T_q\) in the horizontal part by counting isomorphisms modulo every \(73^k\) for \(k\ge2\) also works for positive divisors. For other \(v\ne q,p\) the two projections for \(T_q\) are finite flat on the smooth good models by the same argument as §4 with prime-to-\(v\) level. When the order of the quotient group is divisible by the residue characteristic use the norm parameter in §3 for both compactified modular curves at this place. Both forgetful projections are finite by the finite prime-to-characteristic level and the cusp description. Thus the ordinary intersection projection formula moves this operator even for nonzero degrees. This last argument moves **only** \(T_q\), even when \(v\mid m\). The identity \(T_q^2=T_{q^2}+q\) gives the three raw levels.

There is a genuine non-identifiability in the 54 redundant linear equations. Replacing \(H_p\) by \(H_p+\lambda K\) and \(124\) by \(124-138\lambda\) leaves every full height unchanged modulo 293, since the second difference of \(K\) equals the vertical numerator modulo 293. With \(\lambda=1\) this gives coefficient 279. The equations can find the scalar only after the horizontal convention has been fixed. This explains why the independent geometric proof of both pieces is essential.

### A warning about the elliptic panels

On the generic coarse curve the ramification over an elliptic value is \(|\mathrm{Aut}(E)|/|\mathrm{Aut}(E,C)|\), by taking the quotient of the local deformation disc first by the stabilizer and then by the full group. H Prop. 5.2.9 prints \(|\mathrm{Aut}(E,C)|/2\) for the horizontal coefficient. These two are interchanged in general. At level 17 over 0 there is one fixed marking and 45 orbits of length three. The correct degree is 136, the printed rule gives 48. At 79 over 1728 the degrees are 3081 and 1602. See localize/elliptic.log. This does not affect §1. At 79 the unramified inner marking over 1728 has weight one **in the horizontal fibre**. The order-four automorphism belongs to inertia's Cartan on the level, so the other 40 fixed markings under that automorphism form a single orbit of size 40 under projective inertia. The 1520 two-element orbits of markings form 38 further orbits of size 40. With H's specialization to \(G,H\), the horizontal intersection on \(G\) is \(1+38\cdot2=77\), on \(H\) it is one, and \(40\cdot77+1=3081\). Testing the principal divisor gives \(v_G(j-1728)=79,\ v_H(j-1728)=2\), since \(77-79+2=0,\ 1+79-40\cdot2=0\). Hence on this arm the coordinate is \((j-1728)/79^2\), with a simple pole at the node. The two sections with coordinates 1 and \(1+79\) exist by formal smoothness and properness. Their \(j\)-difference has valuation three and their horizontal length is one. This is a counterexample to unconditional subtraction of one across levels.

## 3. A cancellation lemma with no flatness assumption at the tested place

**Lemma 3.** Let \(R\) be a DVR, \(U\) the smooth locus of a regular proper model of a smooth geometrically connected curve. Work after strict unramified base change. Suppose sections \(y,z\) reduce to the same geometric component of \(U_k\). Let \(C\) be a symmetric divisor correspondence on the generic fibre with finite projections and no diagonal component. Assume all four pairs of the two sections are off its generic support. Put \(F=\Delta^*C\) on the generic curve. Then
\[
  (\overline{z-y}\ .\ \overline{F-C(y)-C(z)})=0
\]
on the regular model. The same holds with any vertical correction on the second side.

*Proof.* By additivity take effective symmetric \(C\). The horizontal closure \(\mathcal C\) on \(U\times_R U\) is Cartier because this product is regular. Taking closure respects transposition, including cycle multiplicity. Write \(m(a,b)=\operatorname{ord}_R(a,b)^*\mathcal C=m(b,a)\), a finite integer. Restrict \(\mathcal C\) along the diagonal and each \(x\mapsto(a,x)\). The generic restrictions are defined and their horizontal parts are precisely the closures of \(F,C(a)\) on \(U\), by restriction to the generic fibre and uniqueness of the horizontal part. Their differences from the actual restrictions are three possibly unrelated vertical divisors. At a section through a smooth special-fibre point the local equation of each such divisor is a unit times a power of the uniformizer, with exponent constant on that component. For each restriction separately the two section evaluations subtract to remove that exponent. All intersections with the sections are in \(U\). The remaining value is
\[
 [m(z,z)-m(y,y)]-[m(y,z)-m(y,y)]-[m(z,z)-m(z,y)]=0 .
\]
The multidegree of \(z-y\) vanishes, so any Néron correction also pairs to zero. This last cancellation and the earlier three are distinct. □

The lemma permits nonflat projections, special diagonal components and coincident reductions of \(z,y\). For a local illustration the symmetric equation \((X-Y)^2+\pi=0\) has diagonal pullback exactly \((\pi)\) although its generic diagonal is empty. Deleting the vertical divisor before comparing an individual pullback with a horizontal intersection loses one. A counterexample to dropping the component hypothesis for the horizontal assertion is the blow-up of \(\mathbf P^1_R\) at \(x=0\bmod5\), \(R=\mathbf Z_5\). Take \(y=0\) and \(C\) the graph of \(x\mapsto1-x\) with \(z=1+5\). Then \(C(z)=-5\) and the fixed points \(1/2,\infty\) miss the centre. On the blown-up model \(z\) meets \(C(y)=1\) once while \(y\) no longer meets \(C(z)\). The horizontal expression is \(-1\). This example concerns horizontal intersections only.

For \(v\ne73,293\) good reduction gives a single geometric component. To see why wild stabilizers at 2 and 3 cause no extra flatness hypothesis on \(X\), use the smooth full prime-to-\(v\) level model and its finite quotient over a strict base as in J §12, proof of Thm. 1.3(a). Locally for an effective stabilizer \(G\) on \(R[[t]]\), \(s=\prod_{g\in G}g(t)\) has residual order \(|G|\). Weierstrass division makes \(R[[t]]\) free of this rank over \(R[[s]]\). Field degrees and integral closedness identify the invariant subring with \(R[[s]]\). At 73 the required same-component premise is proved in localize/localization.md. At 2, 5, 13 and 73 apply Lemma 3 directly to the generic cycles \(C_2,C_5,C_{13},C_{20}\). No claim that order 20 kernels form an étale family at 2 or 5 is needed.

## 4. Cyclic kernels, fixed cycles and good specialization

An order 20 subgroup has primary parts of orders 4 and 5. The noncyclic possibilities contain the whole 2-torsion, and quotienting by it is scalar on the level. They give one copy of \(T_5\). Among double 2-steps three return. Hence \(C_{20}=T_{20}-T_5=(T_2^2-3)T_5\) **as cycles**, checked over the generic point and then by finiteness. All four correspondences are symmetric by duality, because the composite with the dual acts by a scalar. They commute with \(T_q\) by coprime composition.

Over \(\mathbf Z_{293}\) after unramified extension the full levels \(73n\) used here are prime to the characteristic, and all the finite groups in their level quotients have order prime to 293 (prime factors come from \(l,l-1,l+1\) for \(l=2,5,13,73\)). The compactified full level curve is smooth. The intermediate smooth quotient parametrizing an additional cyclic kernel maps properly with finite fibres by forgetting it, on the interior by finite torsion and at the cusps by the Tate description. The second projection is the first followed on the source by duality. A finite map between these smooth relative curves is flat by regularity of the target and Cohen–Macaulayness of the source of the same dimension. The degrees are \(3,6,14,36\), by counting primitive vectors modulo generators. This proof allows ramification. Pushforward of this curve to the regular product gives the horizontal Cartier cycle. Restriction to a source fibre agrees with the flat fibre pushed forward, by the Cartier intersection projection formula (equivalently successively cut by the uniformizer and a parameter). On the special fibre it contains no entire projection fibre. Thus the Cartier cycle itself has finite projections and is flat over each factor by the same dimension argument.

In particular on a henselian disc above a source point, the finite algebra splits according to its geometric special points. The rank of each factor is constant and equals its special length. Target reductions of all its generic points agree. This proves equality of degrees in **each geometric disc** for \(C(z)\) and \(C(y)\), even with multiple kernels or ramification. For the diagonal restriction it is enough to find one non-loop anywhere on the special curve, since it is irreducible. The computed nonzero entries of bad/check.log do exactly this for each \(C\), even forgetting the marking. Thus the special diagonal contributes no vertical divisor at 293. The special fixed divisor is the specialization of its generic horizontal closure, with colliding points added. The same non-loop checks exclude all four generic pairs needed by Lemma 3 on each selected disc. The cusp and elliptic cases at other primes need no non-loop checks on the special fibres.

### Fixed point enumeration over characteristic zero

A cyclic non-scalar endomorphism up to sign has \(0\le t<2\sqrt n\), \(t^2-4n=D f^2\), where \(D\) is the actual order discriminant. The coordinates in the integral basis are \(((t-f(D\bmod 2))/2,f)\), up to conjugation. Primitivity of these two integers is equivalent to cyclicity since a noncyclic kernel contains some full \(E[l]\). A nonscalar element of the Cartan is irreducible, and the outside coset has trace zero. Here \(73\nmid Df\) in every candidate (checked by the discriminants or the size bound and congruence), and nonzero traces are smaller than 73. Thus for \(t>0\) only inert orders survive, giving the internal label and two conjugate kernels. At zero trace there is one internal label in the inert case, and \((73-\chi_{73}(D))/2\) external labels. In the split eigenbasis an anticommuting trace-zero axis squaring to 5 has off-diagonal product 5. In the inert model it is \(x\mapsto c\bar x\) with norm 5. Divide by sign. These arguments also exclude exceptional orders from the surviving list. At the surviving points units are just \(\pm1\). Distinct endomorphisms modulo sign have distinct kernels there. Each branch meets the diagonal simply since the complex linear fractional transformation fixing the point has derivative the ratio of the distinct conjugate eigenvalues. Cusps give no extra intersections. Indeed the two cusp labels for an index \(n\) lattice with diagonal factors \(a,e\) differ by \(a/e\) up to sign (the Tate formula in COMPUTATION.md), and for every \(ae=n\) here \(a\ne\pm e\bmod73\). Alternatively the counts equal \(2d-2\operatorname{Tr}C\) from the trace on differentials. The output is
\[
\begin{aligned}
 F_2&=2Y_{-7}+O_{-8},\\
 F_5&=Y_{-20}+O_{-20}+2Y_{-11},\\
 F_{13}&=Y_{-52}+O_{-52}+2Y_{-51}+2Y_{-43},\\
 F_{20}&=Y_{-80}+O_{-80}+2Y_{-44}+2Y_{-31}.
\end{aligned}
\]
Here \(Y,O\) denote all internal and external marks in the given order. Degrees are \(38,78,82,164\) with traces \(-16,-33,-27,-46\). Passing from \(-80,-44\) to their maximal orders would make the endomorphism divisible by 2. For the transport identity, at maximal order \(-20\), 2 is ramified and gives one horizontal neighbour permuting the ideal classes. The two other lines are non-stable, giving conductor 2. At \(-11\), 2 is inert and all three lines give conductor 2. Locally these claims follow by placing an index-two lattice between \(2O\) and \(O\). The stable lines are the ideals mod 2, every other line contains a unit and is a unit multiple of \(\mathbf Z_2+2O\) in the completed quadratic algebra. Its unique upward lattice is its \(O\)-span. This accounts for every class by the reverse construction. Transport on 73-torsion bijects the marks since the axis scales by a 73-unit. Consequently
\[
 F_{20}=T_2 F_5-(Y_{-20}+O_{-20})+2Y_{-31}
\]
as divisors. The identity holds after specialization and governs the residues, independently of any identity in the Jacobian.

