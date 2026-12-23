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

