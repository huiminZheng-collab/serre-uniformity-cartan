# Five rational points on the non-split Cartan quotient of level 73

This is a computer-assisted proof for review. It invokes the results listed in README.md and the standard background indicated there. Its computational hypotheses are discharged in the accompanying certificates. It does not rely on a uniform large-prime theorem, a general BSD assertion or the deposited level-71 criterion as a black box.

**Theorem.** There are exactly five points of \(X_{\rm ns}^+(73)(\mathbf Q)\). They are the internal CM markings of discriminants \(-7,-11,-28,-43,-163\). Consequently the mod-73 image of a non-CM elliptic curve over \(\mathbf Q\) is not contained in a conjugate of a non-split Cartan normalizer.

## 1. Localization and rank

Use the notation \(X,J,p=73,q=293\) from GEOMETRY.md. The proof in [localize/localization.md](localize/localization.md) shows that every rational point has the same marked reduction and the same geometric bad component as one of the following points. The good row is counted from 1 in localize/good.log. Put \(h_s=(j-s)/73\bmod73\).

| \(D\) | \(j\) | \(j\bmod q\) | good row | \((s,h_s)\) |
|---|---:|---:|---:|---|
|−7|−3375|141|193|(56,26)|
|−11|−32768|48|243|(9,62)|
|−28|16581375|212|125|(9,39)|
|−43|−884736000|61|195|(56,7)|
|−163|−262537412640768000|88|91|(9,46)|

In brief, the 73-adic sections must belong to one of two rational arms. On a fixed nontrivial character of the real cyclotomic Galois group the division-function product is in a one-dimensional unit space modulo 73rd powers. The two functionals used are reduction at 293 and a coefficient of a logarithmic derivative at 73. Comparing with the rational point of discriminant −43 produces the four equations
\[
 R_k\Gamma_k(56,7)=R_{0,k}c^k\Gamma_k(s,h_s),\quad k=2,4,6,10
\]
with one common unknown \(c\) modulo sign. Enumerating all the good markings, the Tate alternatives and every \(s,h_s,c\) leaves just the five rows. This argument requires no prior assignment of one of the 36 markings by \(j\) alone. Each displayed CM invariant has a single ideal class and the order acts through a field on 73-torsion. Its algebra is Galois stable, giving a rational marked point. These five points occupy the five surviving rows since their good \(j\)'s are distinct. The bare \(\Gamma_k\) used here has different normalization on the two arms from the saved first-wave table. The comparison absorbs that difference. The proof does not need 439.

By [COMPUTATION.md](COMPUTATION.md) §B the genus and rational rank are 193. In particular there is a rank **upper** bound. That proof tests the deposited polynomials on a new rational Manin-symbol computation and uses independent integer enclosures for the derivatives.

## 2. Logarithms, splitting and the integral height matrix

Use row coordinates on the dual of the integral regular differential lattice and let correspondences act on rows on the right. The full choices of products and the basis change are checked in COMPUTATION.md §C and [disc/DISC.md](disc/DISC.md) §4. Write \(B_q=294-T_q\). For a rational divisor E of arbitrary degree put \(v(E)=\bar\kappa[B_q E]\), where \(\kappa=q^{-1}\log_J\). Eichler–Shimura gives \(\#J(\mathbf F_q)=\det(B_q)\), a unit since \(\det(I-T_q)\equiv195\). Also \(\det T_q\equiv71\). The formal logarithm takes the kernel of reduction into \(qL^\vee\). Multiplying a rational local class by the reduction group order thus proves \(\kappa\) is integral on every such class. In particular the rational Mordell–Weil group has no q-primary torsion, since the formal logarithm on the first kernel is injective for this unramified odd prime.

The separable characteristic polynomial of \(T=T_5\) modulo q and a cyclic basis imply that \(\mathbf Z_q[T]\) is finite étale and its centralizer on the regular lattice is itself. Hecke acts faithfully on characteristic-zero differentials since an abelian variety endomorphism with zero differential in characteristic zero vanishes. The dual is also free of rank one over this algebra by the perfect trace pairing. This checks J Lemmas 2.1–2.2 with the normalizer containing the scalars and surjecting by determinant. Take the resulting integral isotropic Hecke-stable splitting. Let \(h\) be the cyclotomic Coleman–Gross height with \(\log_q q=0\).

Write \(G_a=[B_qY_{-a}]\) for \(a=43,31,83\). The \(193\) rows \(\kappa(T^iG_a)\), \(0\le i\le192\), have determinants \(64,6,180\) modulo \(q\), respectively. The computation in disc uses the marked geometric displacement polynomials and conjugate sums. Thus the three lists are each bases of \(J(\mathbf Q)\otimes\mathbf Z_q\), and \(\kappa\) identifies this module with \(L^\vee\). Indeed the rank bound and unit determinant imply this by Nakayama. Write
\[
 h(P,R)=q\,\kappa(P)\beta\kappa(R)^t .
\]
At this stage \(\beta\) is a rational q-adic matrix.

**Integrality before reduction.** Take any one of the ordered pairs \((43,31),(43,83),(31,83)\). For the 211 nonsquares \(m\in[2,229]\) prime to 73, [mixed/PROOF.md](mixed/PROOF.md), [mixed/AUDIT.md](mixed/AUDIT.md) and GEOMETRY.md prove that
\[
 h(G_a,T_mG_b)/q\in\mathbf Z_q,\qquad
 h(G_a,T_mG_b)/q\equiv H(m)-2H(mq)+H(mq^2)+124\,d_a^tS_m d_b .
\]
In this formula \(H\) includes the Fermat-weighted horizontal contributions only. At \(q\) each side has degree zero in each geometric disc, and the two supports are in disjoint ordinary isogeny classes. J Prop. 2.6(b) gives a multiple of \(q^2\) before division. At 73 the sole denominator 72 is a q-unit. At every other finite place the intersection is integral. Thus the displayed integrality follows without assuming that of \(\beta\).

In mixed/verify.py the rows of \(\bar\kappa(T_mG_a)\) have rank 193 (the chosen minors have determinants \(196,196,55\)). Self-adjointness therefore determines an **integral** column \(\beta\kappa(G_b)^t\) by solving the corresponding square system over \(\mathbf Z_q\), since the actual determinant is a unit. Commuting \(T\beta=\beta T^t\) then gives all 193 columns \(\beta\kappa(T^iG_b)^t\) integrally. The basis on the right is invertible over \(\mathbf Z_q\), proving integrality of \(\beta\). Reduction of this argument is precisely the matrix computation. All three reconstructions have determinant 263 and coincide entrywise. No invertibility of a mixed height matrix is needed in the proof. Independent cusp computations check all 211 actions, and bad/end.py matches the reconstructed ordinary logarithm inputs.

## 3. A disc argument which includes arbitrarily deep points

Take one of the five centres \(y\). Its invariant is different modulo 293 from 0 and 1728. The prime-to-characteristic level is étale there modulo scalars, so \(\tau=j-j(y)\) is an integral parameter on the marked disc. Suppose a distinct rational point \(z\) reduces to this marked point. By the table it is on the same bad component as \(y\). Set \(P=[z-y]\) and write \(\tau(z)=qu\ne0\), \(u\in\mathbf Z_q\).

Use the following three correspondences in the stated order at each centre. All are **cyclic**. In the full order \(2,5,13,20\), the bidegrees are \(3,6,14,36\) and the traces are \(t=(-16,-33,-27,-46)\). For the listed integer triple \(a\) define \(Z=\sum a_i C_i,\ F_Z=\sum a_i\Delta^*C_i,\ D_Z=F_Z-2Z(y)\). The degree of \(F_i\) is \(2(d_i-t_i)\). Each triple satisfies \(a\cdot t=0\) exactly, so \(D_Z\) has degree zero. Put
\[
 e=(\omega_j/d\tau)(\bar y),\qquad
 d_Z=(v(F_Z)-2v(y)Z)(I-T_q)^{-1}=\bar\kappa[D_Z].
\]
The last equality follows by functoriality and coprime composition. All inverse matrices here are taken only after the unit tests.
Define
\[
 \nu_Z=(\bar\omega_{D_Z}/d\tau)(\bar y),\quad
 H_Z=e\bar\beta d_Z^t,\quad Q_Z=e\bar\beta(eZ)^t.
\]
Here \(\omega_{D_Z}\) is the normalized differential of the third kind. It is recovered on the disc by Cartier-fixed residues, as shown in disc/DISC.md §1 and COMPUTATION.md §C.

| \(D\) | indices | \(a\) | \(\nu_Z\) | \(H_Z\) | \(Q_Z\) | \(L_Z=\nu_Z-H_Z\) |
|---|---|---|---:|---:|---:|---:|
|−7|5,13,20|17,−77,33|24|265|0|52|
|−11|2,13,20|25,38,−31|103|22|0|81|
|−28|2,5,20|53,44,−50|122|173|0|242|
|−43|2,5,20|8,70,−53|221|210|0|11|
|−163|2,5,20|76,90,−91|47|260|0|80|

By the non-loop checks all four generic pairs avoid the support. GEOMETRY.md Lemma 3 gives zero at every \(v\ne q\) for the pairing of \(z-y\) with \(D_Z-Z(z-y)=F_Z-Z(y)-Z(z)\). At \(q\), GEOMETRY.md §4 shows that this moving part \(Z(z-y)\) has degree zero on every geometric disc, and both differentials miss the centre disc in their polar supports. By J Prop. 2.6(a) and Lemma 2.8 the fixed differential is integral there and the moving differential is in \(q\mathbf Z_q[[\tau]]d\tau\), even allowing ramified support elsewhere. The global identity is consequently
\[
 \int_y^z\omega_{D_Z}-\int_y^z\omega_{Z(z-y)}
       =h(P,[D_Z])-h(P,ZP).
\]
Every nonconstant term of a regular integral series after integrating and dividing by \(\tau(z)\) is in \(q\mathbf Z_q\) since \(m-v_q(m+1)\ge1\) for \(m\ge1\). Thus \(\kappa P=u\,e'\) for an integral row \(e'\equiv e\). Divide the identity in \(\mathbf Q_q\) by \(\tau(z)\) **before** reducing. The first height gives \(H_Z\) and the second gives \(\bar u Q_Z\), with its minus sign on the right. Therefore
\[
                       L_Z+\bar u Q_Z=0 .
\]
This covers \(u\equiv0\), regardless of valuation. Each row contradicts this condition. The independent determinants of the uncombined three-row tests are \(236,90,49,275,230\) respectively (bad/end.log). This proves uniqueness in every allowed disc and hence the asserted list.

Finally for a non-CM \(E/\mathbf Q\), a containment in such a normalizer gives a Galois-stable non-split Cartan on \(E[73]\), hence a rational point of the coarse quotient. Its \(j\) would be one of the five values in §1. Every curve with any of those invariants has CM over \(\overline{\mathbf Q}\). This is a contradiction. □
