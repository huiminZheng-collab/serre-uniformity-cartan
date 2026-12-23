# What transfers to level 79

This supplement proves a localization statement only. It uses the public repository at the same revision for comparison. Its calculations are independent of the level-73 conclusion.

**First failed substitution.** Leaving \(\nu=5\) gives \(20^2=5\bmod79\). The proposed norm has a nonzero zero at \((20,1)\). In particular the sign-shell product is not even defined on that vector. Use \(\nu=3\), a nonsquare. A further failure occurs already in the bad model, before heights. Here \(79=7\bmod12\), so 1728 is supersingular. The coordinate \((j-1728)/79\) reduces to zero on its multiplicity-one component. It cannot detect that component's affine parameter. In the trace-zero good fibres there is a commuting structure as well as the anticommuting ones. Simply replacing 73 by 79 would miss it.

**Claim.** Every rational point on \(X_{\rm ns}^+(79)\) agrees with one row of the table below at the two good primes and in the indicated bad parameter. This does not establish uniqueness within a disc.

|D| \(j\bmod317,1423\) |new \(\psi_3\) row numbers|archive \(\psi_5\) row numbers|bad label \((s,h)\) |relative scale|
|---|---|---|---|---|---:|
|−4|143,305|103,266|202,477|(69,0)|13|
|−8|75,885|323,403|105,690|(21,22)|9|
|−11|200,1384|364,945|216,1068|(17,59)|18|
|−16|294,50|176,92|75,533|(15,5)|19|
|−19|11,370|185,314|46,194|(64,18)|1|
|−67|84,1193|261,963|162,974|(64,28)|1|
|−163|75,1386|44,1040|227,428|(17,78)|18|

## Good primes

The seven rational CM values were checked by the same integer enclosures as in height/CM.md, in scripts/cm79.py. For the orders \(-4,-16\) one may use primitive elements \(1+i,1+2i\) of nonsquare norms 2 and 5 for the integrality argument there. The prime 79 is inert in all seven orders. For the global descent use [Localization.md](Localization.md) with \(p=79\), the 39 sign classes, \(2\le k\le36\) even, and \(z=10,8\) at 317 and 1423 respectively. We still have \(2k+1<78\), and Miller Theorem 1.1 applies. The only global elliptic invariant needing consideration is \(1728\), dealt with below.

For trace zero, \(-1\) is nonsquare. Frobenius acts by a square root of −1 in the quadratic field, so it centralizes exactly one nonsplit Cartan. Anticommuting \(J\)'s act as \(z\mapsto a\bar z\), \(N(a)=3\), giving \(80/2=40\) more sign classes. For other traces the previous proof applies. At 317 the two special fibres have 41 and 1 fixed orbits. At 1423 they have 0 and 41. These are the twist averages and distinct tuple counts. At 317 the fibre-size histogram for \(0,1,41\) is \((165,147,5)\), at 1423 it is \((737,677,9)\). There are also 39 cusps at each prime.

The new C++ computation uses the actual Frobenius order in \(\{4,5,8,10,16,20,40,80\}\). It tests trinomials by \(x^{r^n}=x\) in the quotient and coprimality with \(X^{r^{n/l}}-X\) for primes l dividing n. This proves irreducibility since all degrees divide n and no proper divisor remains. For odd order 5 it doubles the contribution from one of two opposite orbits. At every even order the half power acts as minus one. It checks 160 points per sign shell, Weil pairing of a full basis, and the \(\psi_7\) identity. The integer products in a degree-80 convolution are bounded by \(82\cdot1422^2<2^{31}\), including reductions by the two lower terms. The tables have 391 and 1085 rows. After the independently computed readings were obtained, all 26,568 entries matched the archive's \(\psi_5\) readings via \(c_5R^{(3)}=c_3R^{(5)}\), after relabelling rows. Neither multiplier vanishes in this range. Both lists of cyclotomic-unit readings are nonzero. The pair counts after 2,4,8 were 5364,86,7 with all remaining columns consistent. The seven CM pairs of invariants are distinct and so occupy all seven slots. In particular the two marked points at 75 modulo 317 are different.

## The exceptional bad parameter

By Edixhoven–Parent Theorem 3.4 and HLLMP §5.1, rational sections can only meet multiplicity-one supersingular branches. [Parameters.md](Parameters.md) checks the parameter in Corollary 5.2.10 directly on the exceptional arm using Proposition 5.2.1 and the corrected ramification indices in the j-fibre. In particular we do not assume the printed exceptional horizontal multiplicities of Proposition 5.2.9. The trace test on all invariants gives \(15,17,21,64,69\), the last being \(1728\bmod79\). Take \(h=(j-s)/79\bmod79\) on the first four and \(h=(j-1728)/(1728\cdot79^2)\bmod79\) on the last. The extra factor 1728 is a unit.

Here are details that allow the relative logarithmic derivative test even on the exceptional branch. Set \(p=79, N=p^2-1,\ \pi^N=p\) and \(K=\mathbf Q_{p^2}(\pi)\) with unramified quadratic coefficient field. Use the family \(a=-3,\ b=2pH\), for which
\[
 j=1728/(1-p^2H^2),\qquad H^2=h'/(1+p^2h'),\qquad h'=(j-1728)/(1728p^2).
\]
The root H lies in K even for a ramified square root. The good special equation over \(\mathbf F_p\) has trace zero. Over \(\mathcal O_K\langle H\rangle\) the formal series \([p](\pi X)/(p\pi)\) has integral coefficients tending to zero in X, reducing modulo \(\pi\) to \(X-X^{p^2}\), since the family is constant modulo p. Hensel produces all torsion sections, additively labelled by their leading coordinates. Their pairings are constant, since their pth powers are one in the domain of restricted series and all roots occur at \(H=0\). On a fixed fibre the subgroup of inertia fixing the chosen H contains the squares of tame inertia, acting through all squares of \(\mathbf F_{p^2}^\times\) on these labels. Its projective image has order 40. For a nonelliptic invariant a change from a rational model can introduce only scalar signs. At \(j=1728\) take the rational model with \(H=0\). An invariant geometric automorphism orbit of markings has size at most two. The squares of inertia thus fix each member. In either case every such member must be the multiplication Cartan by the large projective order. In particular at 1728 there is only the inner marking, stable under the full Galois group. This justifies the use of the global descent there.

The shell norm on leading labels has the form \(d\alpha^{p+1}\), with a common fixed d up to sign across the family, by the constant pairing. The units \(\pi^8\psi_3(P_\alpha)\) for \(\alpha\ne0\) are invertible restricted series by their constant nonzero reductions. The product with zero-sum exponents is a unit. The isomorphism \((x,y)\mapsto(-x,\sqrt{-1}\,y)\) carries H to −H and acts on labels by a square root of −1, of norm 1 in the residue field. It preserves each shell and the product. Therefore the product is an even series and its reduction modulo p depends only on \(H^2\bmod p\). This step avoids reducing a ramified H as though it were unramified.

For the calculation choose \(u=1\) when h is a square or zero, \(u=3\) otherwise, and \(v^2=uh\bmod p\). Taking \(H_0=v/\sqrt u\) realizes the same \(H^2\bmod p\). Scaling by a fourth root of u gives the rational equation \(a=-3u,\ b=2puv\). The fourth root exists in the unramified quadratic field since \(4\mid p+1\). Under the scaling, labels change by multiplication by a unit and the norm scalar changes by a common factor for all k. Hence the relative test applies to this model as well. Nonexceptional branches use the usual short model and need no square-root step.

The script scripts/locate79.py computes the raw \(\psi_3\) coefficients on all \(5\cdot79\) models by the Frobenius identity of Localization.md, with \(m=80(78-k)\). At discriminant −67 the known good readings and local coefficients are nonzero for the five indices tested. The reference pair was already identified by the two-good-prime argument. Trying the 39 possible common norm scales at \(k=2,4,6,8,10\) gives the following counts, in order.

|r|2|through 4|through 6|through 8|through 10|
|---|---:|---:|---:|---:|---:|
|317|75249|900|18|7|7|
|1423|211573|2572|40|9|7|

The final lists give the asserted labels and scales. The relevant files are logs/cm79.log, logs/good79.log, logs/locate79.log, evidence/good79.txt and evidence/gamma79.json.

## Limit of the transfer

The same-component cancellation lemma is available after this localization for any selected symmetric correspondences satisfying the support exclusions. A uniform length subtraction by one over every supersingular invariant is false here. At 1728 the component parameter divides by \(79^2\), and the underlying curve has extra automorphisms. For example the two formal sections of the exceptional component with unit parameter difference have unmarked j-difference of valuation 2 and horizontal length 0. Existence follows by lifting two distinct smooth finite parameter values over the complete strict unramified base. Thus the formula \(\max(0,v(j_1-j_2)-1)\) would give 1. The mixed-height kernel counts and vertical graph require new arguments. The level-79 rank, height interpolation, correspondence support and first-order nonmembership have not been established in this supplement.

