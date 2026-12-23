# A one-good-prime proof of the localization input at level 73

## Result, scope and provenance

**Claim proved below using the indicated background and reproducible computations.** Let \(p=73,\ q=293\), and \(X=X_{\rm ns}^+(p)\). Every rational point of \(X\) has the same **marked** reduction at \(q\) and the same geometric multiplicity-one component at \(p\) as exactly one of the five CM points below. In fact \(h=(j-s)/p\bmod p\) also agrees, where \(s\) is the least nonnegative residue of \(j\). The row numbering starts at 1 in good.log.

| CM order | \(j\) | \(j\bmod q\) | row | \(s\) | \(h\) | relative scalar up to sign |
|---|---:|---:|---:|---:|---:|---:|
| -7 | -3375 | 141 | 193 | 56 | 26 | 1 |
| -11 | -32768 | 48 | 243 | 9 | 62 | 7 |
| -28 | 16581375 | 212 | 125 | 9 | 39 | 7 |
| -43 | -884736000 | 61 | 195 | 56 | 7 | 1 |
| -163 | -262537412640768000 | 88 | 91 | 9 | 46 | 7 |

This proves the localization input only. Uniqueness in each disc requires the height argument. The calculation uses one good prime, a reference CM point, and one unknown scalar per comparison. It needs neither a calculation at 439 nor an absolute value for the leading term of the local Weil pairing. The test even tolerates a change of norm scale for each finite-field row.

**Checked external statements.** Miller, [Real cyclotomic fields of prime conductor and their class numbers](https://arxiv.org/pdf/1407.2373), v1, Theorem 1.1, gives class number one unconditionally for prime \(p\le151\). Hashimoto, Lido, Lombardo, Mascot and Parent, [Equationless quadratic Chabauty for non-split Cartan modular curves](https://arxiv.org/pdf/2608.10919v2), §5.1, Figure 2 and Propositions 5.2.1 and 5.2.9, describe the regular model over the maximal unramified base, specializations, and divisors above non-elliptic supersingular invariants. We only use their non-elliptic case and the panel for \(p\equiv1\bmod12\). Corollary 5.2.10 supplies the coordinate if needed. Texts were checked in ../source. As a warning for extensions to other primes, in Proposition 5.2.9 the displayed generic multiplicity at an elliptic invariant needs separate attention. On coarse curves the inertia index is \(\#\operatorname{Aut}(E)/\#\operatorname{Aut}(E,C)\), by taking invariants on the two discs, whereas the proposition prints \(\#\operatorname{Aut}(E,C)/2\). For instance for \(p=79\), \(j=1728\), the inner non-split Cartan is preserved by all four automorphisms. The index is 1 where the printed expression gives 2. This issue is absent for all six supersingular invariants at 73.

**Background used without separate original-source review.** This proof uses the usual moduli description of prime-to-characteristic structures, good reduction for the prime-to-level modular curve, the potential good reduction criterion, Tate uniformization, Dirichlet's unit theorem, elementary elliptic-curve and formal-group theory, and the standard analytic \(j\)-function and its integral expansion. The section on CM below includes an elementary justification of the required class-one values. The pinned repository's localize.tex for level 71 and the level 73 first-wave files motivated the comparison. They are reviewed arguments or comparison targets. No precomputed numeric row is needed to execute the proof.

## 1. Two preliminary facts

On a regular proper model a section meets the special fibre with total intersection one. In the normal crossings diagram only smooth points of multiplicity-one components can occur. At 73 these components are precisely the \(F_s\) over the supersingular invariants. The divisor in Proposition 5.2.9 has vertical coefficient 1 on \(F_s\) for \(j-\widetilde s\), and its horizontal poles specialize on the central component. Hence \(j\) is integral there and reduces to \(s\). For \(j=0,1728\) and all other invariants over \(\mathbf F_{73}\), local.py counts the quadratic characters of \(x^3+ax+b\). The trace vanishes exactly at 9 and 56. This tests supersingularity by the Hasse bound and the characteristic-\(p\) trace criterion. In particular the four geometric components over nonrational invariants cannot meet a rational section. There is no rational cusp, and the generic elliptic invariants are excluded. Thus a rational point supplies a rational elliptic model and a Galois-stable Cartan, since the remaining scalar automorphisms act trivially on structures.

For the five negative discriminants in the table, cm.py enumerates the primitive reduced positive forms \((a,b,c)\) using \(3a^2\le |D|\), \(|b|\le a\le c\), and the nonnegative boundary convention. Each list is a singleton with \(a=1\). Indeed a lattice in the fundamental domain with quadratic parameter satisfying the primitive relation \(a\tau^2+b\tau+c=0\) has multiplier ring \(\mathbf Z+a\tau\mathbf Z\), of discriminant \(D\). This follows by testing multiplication on \(1,\tau\) and using primitivity. Conversely a nontrivial multiplier yields such a quadratic relation. For each representative the norm \(c\) of \(\tau\) is prime, hence a cyclic endomorphism degree. Thus \(j(\tau)\) is an algebraic integer. To recall why, the product with factors \(j(z)-j(cz)\) and \(j(z)-j((z+r)/c)\) for \(0\le r<c\) is invariant under the modular group by permutation of index-\(c\) sublattices. It is holomorphic away from the cusp. In the Fourier expansion the fractional powers cancel by translation, the cyclotomic coefficients are Galois invariant, and the leading term is \(-q_{\rm an}^{-2c}\). Subtraction of integral powers of \(j\) and compactness give a polynomial in \(j\) with integer coefficients and leading coefficient \(-1\). Its value vanishes at \(j(\tau)\) by the cyclic endomorphism. For an algebraic elliptic model all complex endomorphisms are defined over the algebraic closure, by factoring through the finite kernel and an isomorphism. Consequently conjugates have the same multiplier discriminant. The singleton computation gives a rational integer.

The script encloses it by fixed-point interval arithmetic at scale \(10^{90}\). Machin's arctangent identity and the alternating remainder bound give \(\pi\), integer square root bounds give \(\sqrt{|D|}\), and the positive exponential series through degree 300 at \(x<41\) has a remaining tail below twice term 300. Write \(t=\pm\exp(-\pi\sqrt{|D|})\) with the minus sign for odd \(D\). For \(r=10^{-3}>|t|\), the tail of \(E_4\) from index 25 has absolute value at most \(480\cdot25^4r^{25}\) by the geometric ratio bound and \(\sigma_3(n)\le n^4\). For the tail product of \((1-t^i)^{24}\), its logarithm is bounded by \(24r^{25}/(1-r)^2\), so its distance from 1 is at most \(96r^{25}\). The intervals for \(t^{-1}E_4^3/\prod(1-t^i)^{24}\) contain the unique integers in cm.log. Each \(D\) is a nonsquare modulo 73, so the order acts via the field with \(p^2\) elements on \(E[p]\). The image is Galois stable as an algebra and yields the required rational inner marking.

## 2. A unit comparison with no cyclotomic generator computation

Put \(F=\mathbf Q(\zeta_p)^+\), choose \(I=\{1,\ldots,36\}\) modulo sign, fix an adapted basis with Weil pairing \(\zeta_p\), and take \(N(x,y)=x^2-5y^2\). The pairing can be prescribed because the norm is surjective. For each even \(2\le k\le34\), pick integer lifts \(e_i\equiv i^k\bmod p\) of sum zero. This is possible by summing powers in \(\mathbf F_p^\times\). Define
\[
 W_k=\prod_{v\ne0}\psi_3(P_v)^{e_{[N(v)]}},\qquad
 \psi_3=3x^4+6ax^2+12bx-a^2.
\]
Each shell has \(2(p+1)\) elements, so common factors cancel exactly. This includes factors incurred by changing elliptic models, since the division functions have the same divisor \([3]^*(O)-9(O)\). A normalizer matrix carries \(N\) to its determinant times \(N\) up to sign, by the field multiplication and conjugation description. The determinant is the cyclotomic character \(\chi\). Thus \(W_k\in F^\times\) and the class of \(W_k\) modulo \(p\)-th powers has character \(\chi^{-k}\). Explicitly, reindex by the Galois matrix, subtract the corresponding integral multiple of the old exponent vector, then divide the difference by \(p\). The resulting exponents are still constant on signed shells, so the extracted root belongs to \(F\).

At a prime away from \(p\) of potentially good reduction, pass to good reduction with full torsion. The horizontal parts \([3]^*(O)\) and \(9(O)\) miss every nonzero \(p\)-torsion section, including in characteristics 2 and 3. Any vertical coefficient is common on the smooth elliptic model and cancels. Thus the valuation is zero already before extension.

In potentially multiplicative reduction one may replace the curve by its split Tate twist since the twist is scalar on \(E[p]\). Write its parameter as \(u^p\). Inertia acts unipotently on this torsion, and the normalizer has order \(2(p^2-1)\), so inertia acts trivially and \(u\) is unramified. For the point \(v=u^x\zeta_p^y\) with \(0\le x<p\), use
\[
 \theta(v)=(1-v)\prod_{j\ge1}(1-u^{pj}v)(1-u^{pj}/v),\quad
 \psi_3(v)\ \sim\ v^3\theta(v^3)/\theta(v)^9 .
\]
The second expression is periodic by \(\theta(u^pv)=-v^{-1}\theta(v)\) and has the required divisor, proving proportionality. If \(3x=ph+r\), \(0\le r<p\), its order in \(u\) is \(3x-ph(h-1)/2-hr\). For each \(x\) the sum over \(y\) of the shell weights vanishes modulo \(p\) because the transported norm to power \(k\) has degree at most \(2k<p-1\) in \(y\). At \(x=0\) the omitted origin contributes zero modulo \(p\). This proves divisibility of the valuation by \(p\). At \(p\) itself, the unique valuation on \(F\) is invariant and therefore zero modulo \(p\) on a nontrivial character.

By Miller's theorem the ideal after dividing the valuation vector by \(p\) is principal. Therefore these classes come from units. The real logarithmic embedding in Dirichlet's theorem gives the regular representation minus its trivial constituent. Since \(p\nmid36\) and all 36th roots of unity lie in \(\mathbf Z_p\), character idempotents are integral, and reduction gives dimension one at each nontrivial character. In particular any two linear functionals on the classes of a fixed \(k\) have vanishing cross determinant on two rational points. We apply this to a residue functional and a logarithmic derivative. No division by a potentially vanishing cyclotomic-unit value occurs.

## 3. The good functional and completeness

Use the place \(\zeta_p\mapsto16\) at 293. For a nonzero value first remove its uniformizer power and take the unique \(R\in\mathbf F_p\) with \(16^R=\bar u^4\) for the resulting unit. This defines a homomorphism killing \(p\)-th powers. For potentially good reduction one can evaluate the shell product directly after good reduction since the common normalization cancels. Any Frobenius-stable automorphism orbit of markings has a representative fixed by the Frobenius of a twist. Indeed stability gives an automorphism composing with Frobenius to fix a representative, and over a finite field this descent datum is a twist. At every non-elliptic invariant only scalar automorphisms occur, so this simply means a stable marking, even for supersingular reduction.

For a Tate reduction at 293 the entire local unipotent action is trivial since \(\mu_p\subset\mathbf Q_{293}\). Thus \(u\in\mathbf Q_{293}\), its total power vanishes in the functional, and the root-of-unity terms linear in \(y\) vanish by \(2k+1<p-1\). Signs are killed too. The remaining factors are exactly
\((1-\zeta_p^{3y})/(1-\zeta_p^y)^9\) for \(x=0,\ y\ne0\), with weight \((b y^2)^k\) for some \(b\in\mathbf F_p^\times\). The 36 values \(b=-5/i\) modulo sign suffice. These rows all fail the final test, so their interpretation need only cover every possible cusp reading.

For \(j\in\mathbf F_q\), good.cpp computes the trace \(t\) by a character sum. Scalar Frobenius is impossible since a curve or its quadratic twist would then have \(p^2\) rational torsion points, contrary to Hasse. A nontrivial Jordan block is impossible in the normalizer. For nonzero trace an admissible Frobenius must be in the Cartan and have irreducible characteristic polynomial. Its centralizer determines the unique marking. For zero trace, \(-1\) is a square modulo 73, so only the other coset is possible. In coordinates \(P,\operatorname{Fr}P\) a trace-zero matrix \(J\) with \(J^2=5I\), modulo sign, corresponds bijectively to the form \(Q(v)=\det(v,Jv)\) of discriminant 20 modulo sign. This follows by writing the matrix entries. Its centralizer is the Cartan. The normalizer condition is
\[
 Q(-y,x+ty)=\pm Q(x,y)
\]
because Frobenius has determinant one. The plus sign is forced for nonzero trace, the minus sign for zero trace. Enumerating the first coefficient up to sign, the middle coefficient freely, and solving for the last gives exactly 1 or 36 markings in these cases.

The implementation chooses a twist of order-37 Frobenius in the irreducible case, since the possible orders are 37 and 74. It constructs fields by \(T^4=2\) and \(T^{37}=2T+6\), testing \(T^{q^d}=T\) and invertibility of \(T^{q^{d/r}}-T\) for the prime divisor \(r\) of \(d\). It verifies \(P\) has order \(p\), independence of its Frobenius image and the recurrence for Frobenius. The search seed has no bearing on validity. Division functions are multiplied over entire Frobenius orbits by the determinant of field multiplication. Their weights are constant on these orbits. Each signed shell count is verified. The program uses the usual line-function pairing quotient to rescale \(Q\) by the exponent of the Weil pairing in the chosen basis. For localization it suffices that this is some nonzero scalar common to all \(k\) for that row, which is directly checked. Indeed any two norm forms for the same Cartan differ by a scalar, and the resulting good reading changes by its \(k\)-th power. We permit that ambiguity in the test below.

At \(0,1728\) all twists are run. Counting fixed orbits amounts to averaging fixed-mark counts over automorphisms, since each stable orbit contributes the order of the automorphism group to the sum. Cyclic groups of orders 6 and 4 give equally sized twisted conjugacy classes, so the twist averages suffice. The sums are 72 over two twists and 0 over four twists. There are 172 empty fibres, 112 singletons and 9 fibres of size 36, plus the 36 Tate rows. A second check in local.py verifies that for fixed \(j\) the four readings up to simultaneous rescaling already distinguish all non-cuspidal rows. Even if an exceptional orbit were listed with multiple scales, every exceptional row fails the necessary test.

## 4. The bad functional, derived on the formal group

For \(s=9,56\) write \(j=s+ph\) over \(\mathbf Z_p\), and put
\[
 a=-3j/(j-1728),\qquad b=-2j/(j-1728),\qquad
 T=x^{-1/2}\sim -x/y .
\]
The displayed curve \(y^2=x^3+ax+b\) has good supersingular reduction. Its formal logarithm \(L\) has derivative \((1+aT^4+bT^6)^{-1/2}\). Set \(N=p^2-1\), \(\pi^N=p\), \(K=\mathbf Q_{p^2}(\pi)\) with unramified quadratic constants. In the reduction \([p](T)=-T^{p^2}\) exactly, since the trace is zero and \(T\) is odd. Thus \([p](\pi X)/(p\pi)\) is restricted integral with reduction \(X-X^{p^2}\) modulo \(\pi\). Hensel gives all \(p\)-torsion sections \(P_\alpha\) with leading coefficients \(\alpha\in\mathbf F_{p^2}\). Their addition is additive on these labels. Inertia acts by all field multiplications through its action on \(\pi\). The projective generator has order 74, and the outside coset of a non-split Cartan normalizer has projective order two. Consequently the marking must be the multiplication Cartan, by taking the generator's centralizer. In these labels the norm used in \(W_k\) is \(d\alpha^{p+1}\) up to sign for a single \(d\in\mathbf F_p^\times\). Indeed an intertwiner of multiplication algebras is a field automorphism followed by multiplication by the image of 1. A quadratic twist of the model has no effect on the projective action.

Let \(L_0\) be the truncation of \(L\) below degree \(p^2\). It is integral and agrees with \([p](T)/p\) modulo \(p\) through those degrees. To see this, write \(pL(T)=L([p](T))\). At degrees below \(p^2\), the contribution of the term of index \(i\ge2\) on the right is divisible by \(p^{i-v_p(i)}\), hence by \(p^2\), using the integral derivative and \([p]\equiv0\) in those degrees. The coefficient of \(T^{p^2}\) in \([p](T)\) is \(-1\bmod p\), and higher coefficients all vanish modulo \(p\). Substituting \(T=\pi A=T(P_\alpha)\) therefore gives
\[
 \frac{L_0(\pi A)}{\pi}\equiv A^{p^2}\equiv \alpha
 \quad\hbox{in }\mathcal O_K/p=\mathbf F_{p^2}[w]/w^N,\qquad w=\pi\bmod p.
\]
The last equality uses \(p^2>N\). In this ring \(A\) is represented by \(G(\alpha w)/w\), where \(G\) is the inverse under composition of the reduced \(L_0\). This follows by composing the series after dividing by the formal variable, which keeps the final coefficient.

Set
\[
 \Psi(T)=3T^{-8}+6aT^{-4}+12bT^{-2}-a^2,\quad
 m_k=(p+1)(p-1-k),\quad
 \Gamma_k(s,h)=[T^{m_k}]\frac{T\Psi'}{\Psi}
                       \left(\frac{L_0}{T}\right)^{-m_k}\bmod p .
\]
For the normalized series \(U(w)=w^8\Psi(G(w))/3\), substitution \(w=L_0(T)\) in the coefficient residue gives
\([w^{m_k}]wU'/U=\Gamma_k\). One may do this in characteristic zero before reduction. The term \(8d\log L_0\) contributes zero residue after multiplication by \(L_0^{-m_k}\), since \(m_k>0\). Multiplying \(\Psi(T(P_\alpha))\) by \(\pi^8\) produces a unit, and the total exponent is zero. Thus \(W_k\) is itself a unit here, with reduction a product of \(U(\alpha w)\) to the shell exponents times a constant. The derivation \(w\,d/dw\) preserves \((w^N)\), so extraction of the \(m_k\)-th coefficient of the logarithmic derivative is well defined and kills \(p\)-th powers of units. We obtain
\[
 [w^{m_k}]\frac{w\overline W_k'}{\overline W_k}
   =d^k\Gamma_k(s,h)
     \sum_{\alpha\in\mathbf F_{p^2}^\times}\alpha^{m_k+(p+1)k}
   =-d^k\Gamma_k(s,h).
\]
There is no ambiguity about extracting a power in \(K\). The pairing of a basis of the Hensel sections embeds \(\mu_p\) in \(K\), so all values from \(F\) embed there. A \(p\)-th root of a quotient of units has valuation zero.

For reproducibility local.py works in \(X=T^2\). Newton iteration computes the inverse square root modulo \(p^2\) through \(X^{2590}\) and verifies its square identity. Dividing coefficients by \(2i+1\) costs at most one power of \(p\). Since \(a,b\) vary affinely modulo \(p^2\) in \(ph\), the inverse square root does as well, by the unique unit-constant square-root recurrence. Thus \(A=L_0/T\bmod p\) is affine in \(h\bmod p\), and its varying part starts at degree at least 36 in \(X\). In particular \(A(X^p)\) is independent of \(h\) through degree 2590. The truncated identity
\[
 A^{-m_k}=A^{1+k} A(X^p)^k
\]
follows from \(-m_k=1+k+pk-p^2\). This evaluates all 146 parameter values. The interpolation coefficients in check.log are additional witnesses and allow direct polynomial evaluation. Every integer convolution before reduction is bounded by \(2591(5329-1)^2<2^{37}\) in signed 64-bit storage. In good.cpp products of two field elements before modular reduction are bounded coefficientwise by \(9\cdot37\cdot293^2\), shell arguments by \(72\cdot180\cdot72^2\), both below \(2^{31}\). Larger exponents and group orders use GMP.

## 5. Comparison, correction and negative controls

Fix the reference \(-43\) with \(b_0=(56,7)\), a singleton good fibre. Denote the computed good readings by \(R_k\), with reference \(R_{0,k}\). The unit-line determinant and the preceding calculation imply
\[
 R_k\Gamma_k(b_0)=R_{0,k}\,c^k\Gamma_k(s,h),
 \qquad k=2,4,6,10,
\]
for the **same** \(c\in\mathbf F_p^\times/\{\pm1\}\). If actual good readings are \(a^kR_k\) and \(a_0^kR_{0,k}\), the scalar is \(a_0d/(ad_0)\). This includes normalization choices at both places. At the reference the two tuples are \((29,49,26,29)\) and \((53,19,35,25)\). Starting with all good rows and all branches and relative scales, successive tests leave \(34084,630,14,5\) triples. The five CM points exist and have distinct good \(j\), so they exhaust the surviving triples. No other marking within one of those fibres survives. In particular this proves the same-component hypothesis independently of any combination of good primes.

**Correction to the pinned wave-one README.** Its displayed \(G_k\) is the bare coefficient \(\Gamma_k\). Its quoted values \((52,35,36,32)\) and the universal \(c=1\) come from another normalization. The code direct73.py and bad73.json actually use \(B_s^k\Gamma_k\), where \(B_s=[x^{71}](x^3+ax+b)^{36}\). The two coefficients are \(B_9=71\), \(B_{56}=42\), with \(B_9/B_{56}=-7\). The bare values disagree in 864 of 876 stored entries. Multiplying by \(B_s^k\) gives equality in all 876 entries. For example the bare \(k=2\) value at \((9,0)\) is 30, while the stored value is 47. This scale is absorbed by the single variable \(c\), so the localization itself survives. Imposing \(c=1\) on the bare data would wrongly discard three known points.

With only \(2,4,6\) there are nine additional triples. The first in row order is row 25 with \(j=127,(s,h,c)=(56,33,10)\). Allowing a separate \(c\) for each of the four indices leaves **689** row-branch pairs after all four tests. For comparison, the unrelaxed enumeration gives five triples and five pairs. Requiring the same scalar has genuine mathematical content.

## Replay

Run the following from this directory, with C++17, GMP C++ headers, Python 3 and NumPy.

    python3 -B run.py

The script uses a temporary subdirectory here for compilation, enables signed integer overflow trapping and writes field.log, good.log, cm.log and check.log. All branch polynomials in the last file are listed constant first. The implementation reads the pinned table and bad data only after the independent test has passed and only if the files are present. The 472 row labels and 8,024 good entries agree with the source at e713c3ff48163c4f59357b260868720b4204297b. The original 439 rows, absolute pairing constants, rank, heights and higher differential evaluations are outside this localization calculation.

## 6. Counterexample to a printed multiplicity at other levels

The following test interprets \(\operatorname{Aut}(E,C)\) in Proposition 5.2.9 in its usual sense of the stabilizer of the marked object. Consider the characteristic-zero fibre over an elliptic invariant whose reduction at the level prime is supersingular. Put \(d=\#\operatorname{Aut}(E)/2\), equal to 3 at zero and 2 at 1728. The local coarse \(j\)-parameter is a unit times \(T^d\) on a rigidified deformation disc, as one sees directly by varying \(a\) at \(b=1\) or \(b\) at \(a=1\) in the short equation. A marking has orbit of size \(e\) under the effective cyclic group. The stabilizer has order \(d/e\) and its local invariant parameter is a unit times \(T^{d/e}\). Hence the pullback multiplicity on the coarse curve equals \(e\). The printed expression gives \(d/e\).

In the range \(N\ge13\) the earliest supersingular elliptic example is \(N=17,\ j=0\), since both invariants are ordinary at 13. There are 136 markings, one fixed and 45 orbits of size three. The degree is \(1+45\cdot3=136\), while the displayed multiplicities would give \(3+45=48\). At 79 above 1728 the corresponding degrees are \(41+1520\cdot2=3081\) and \(2\cdot41+1520=1602\). The companion script elliptic.py verifies these counts and the level 83 analogues by listing all signed quadratic forms of discriminant \(4\nu\) for a nonsquare \(\nu\) and acting by \((x,y)\mapsto(-y,x+ty)\) with \(t=-1,0\) respectively. These matrices represent the elliptic automorphisms by their separable irreducible characteristic polynomials at the indicated inert primes. Supersingularity is checked independently by the character sum. See elliptic.log. This correction concerns the horizontal multiplicities and does not by itself decide any claimed vertical formula at an elliptic branch.
