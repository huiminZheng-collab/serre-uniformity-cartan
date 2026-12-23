# A certificate for the modular polynomial, CM supports and logarithm weights

Throughout, \(q=293\), \(p=73\). The scripts cm.py, laurent.cpp and phi.py are run by replay.sh, described in RANK.md. They use no modular polynomial or CM library. Exact output is in logs/classes.json, logs/weights.json, logs/classes.out, logs/laurent.out and logs/phi.out. The files of the project supply proposed coefficients, Hensel lifts and weights, all subjected to identities and uniqueness tests here. This section proves the scalar weighting of the logarithm. It does not prove that any particular supplied series is a given regular differential evaluated on a specified Cartan branch.

The background facts invoked are the usual complex multiplication theorem for the integral ring class polynomial of an imaginary quadratic order, the reduced positive definite binary form parametrization of its ideal classes, the identity \(j=1728E_4^3/(E_4^3-E_6^2)\), and the classical modular polynomial characterization. These are standard inputs, with no claim of original-source inspection. For the polynomial characterization the needed facts also follow by taking the product over \(j(qz),j((z+r)/q)\) for \(0\le r<q\) as roots. The coefficients are modular functions regular off the cusp, integral by root-of-unity invariance and the integral Laurent expansion, hence polynomials in j with integer coefficients by subtracting highest powers. Equivalently, the irreducible plane image of the connected curve \(X_0(q)\) has this equation, since at a generic source the isogeny targets are distinct. Duality makes it symmetric and its degrees are \(q+1\) in each variable. The normalization is monic in both variables from the product, whose constant term starts at \(t^{-(q+1)}\) with coefficient \(+1\) for odd q.

## 1. A short verification of the long Laurent certificate

Let \(A(X,Y)\) have entries in phi.json in ascending powers, modulo \(q^2\). The first checks are symmetry, monicity and
\[
 A(X,Y)=(X^q-Y)(X-Y^q)+qR(X,Y),\qquad \deg_X R,\deg_Y R\le q .
\]
For the two polynomials supplied in phi_rat.json, \(G,S\) of degrees 316 and 24 with S monic, the integer coefficient check in phi.py proves
\[
 R(X,X^q) S(X)=(X^{q^2}-X)G(X) \quad \text{over }\mathbf F_q .
\]
There is no requirement that such a rational approximation must exist a priori.

Put \(x=j(t), y=j(t^q), J=tx\), and \(C=(J^q-J(t^q))/q\bmod q\). Using \(y\equiv x^q\bmod q\), the needed vanishing is
\[
 \frac{A(x,y)}q\equiv (x-x^{q^2})\,t^{-q}C+R(x,x^q)\pmod q .
\]
The computation verifies
\[
 t^{q+24}G(x)=\big(t^{24} S(x)\big) C \pmod{(q,t^{86167})},\qquad
 86167=q^2+q+24+1 .
\]
Since \(t^{24} S(x)\) is a unit, this gives \(G(x)/S(x)-t^{-q}C=O(t^{86167-q})\) in characteristic q. Multiplying by \(x^{q^2}-x\) leaves only strictly positive powers. Thus all coefficients of \(A(x,y)\) through the constant term vanish modulo \(q^2\).

**Why this proves the entire table.** Subtract the true \(\Phi_q\) modulo \(q^2\). The difference U is symmetric of bidegrees at most \((q,q)\) and \(U(x,y)\) has no nonpositive terms. If U is nonzero choose a nonzero monomial with maximal \(i+qj\). Necessarily \(i\le j\), since otherwise transposition would increase this number. The only possible tie in the square of indices is \((0,j)\) against \((q,j-1)\), and the latter violates the necessary inequality. So there is one unique maximal monomial. Its nonzero coefficient multiplies a leading Laurent coefficient of 1, a contradiction even over this non-field. No Sturm bound or rational-function denominator estimate is needed.

**Arithmetic detail.** The program laurent.cpp builds \(E_4,E_6\) by integer divisor sums through exponent 86167. It divides \(1728 E_4^3\) by \((E_4^3-E_6^2)/t\) modulo \(q^2\) and verifies the product back. It forms the actual Frobenius difference before dividing by q. Products are exact GMP integer products of polynomials packed in radix \(2^{64}\). Coefficients are first reduced to nonnegative residues. Any product coefficient is bounded by \(86168(q^2-1)^2<2^{52}\), excluding carries. To evaluate \(t^d f(j)\), an inner block uses the monomials \(f_{18b+h}t^{d-18b-h}J^h\), and Horner steps multiply by \(J^{18}\). The two degrees used for d are 317 and 24. All intermediate shifts are nonnegative and truncation is safe.

## 2. CM supports and absence of loops

For every discriminant required below and the mixed-height packets, cm.py computes the ring class polynomial in ascending coefficient order. It enumerates primitive reduced forms \([a,b,c]\) with \(-a<b\le a\le c\), excluding \(a=c,b<0\), and \(a\le\sqrt{|D|/3}\). The complex argument is \((-b+i\sqrt{|D|})/(2a)\). The exponential of \(2\pi i\) times this argument is obtained by dividing the exponent by 128, taking a Taylor polynomial of degree 104 with error \(3/105!\) for absolute argument below 1, then squaring seven times. Both the small-argument bound and the resulting modulus bound \(<1/128\) are checked using sums of component bounds. Through term 72, \(E_4,E_6\) are summed directly. Each omitted tail has modulus at most
\[
 1008\cdot73^6/128^{73},
\]
since \(\sigma_5(n)\le n^6\) and the successive majorant ratio is below \(1/2\). All operations use the directed dyadic intervals of derivative.py. Each coefficient of the product of linear factors has imaginary enclosure containing zero and real enclosure containing a unique integer. The CM integrality theorem identifies those integers exactly. The 26 outputs and all reduced forms are in logs/classes.out.

For a non-square degree n, any cyclic self-isogeny in characteristic zero comes from an imaginary quadratic order. Up to sign its trace is \(0\le t<2\sqrt n\). In the order with discriminant D write the element as
\[
 \alpha=a+b\,\frac{(D\bmod2)+\sqrt D}{2},\quad b>0,
 \quad D b^2=t^2-4n,\quad 2a=t-b(D\bmod2)
\]
after possible conjugation. Cyclicity is equivalent to \(\gcd(a,b)=1\). A noncyclic kernel contains the entire \(\ell\)-torsion for some prime \(\ell\), which makes the endomorphism divisible by \(\ell\) through factorization by multiplication. Conversely such divisibility precludes cyclicity. This test matters for 20, where, for example, the trace-zero element in the maximal order of discriminant \(-20\) is divisible by 2. The list of primitive possibilities for 20 is
\[
 (t,D)=(0,-80),(1,-79),(2,-76),(3,-71),(4,-64),
 (5,-55),(6,-44),(7,-31),(8,-16).
\]

A cyclic self-isogeny on the geometric special fibre at 293 forces the underlying invariant to reduce from one of these CM loci. Indeed \(293\nmid n\) for the four n here. On the smooth modular curve \(X_0(n)\) over \(\mathbf Z_{293}\), away from cusps the equality of the two j-maps is one Cartier equation. It does not vanish on an entire special fibre component. The special fibre is geometrically connected and smooth by good reduction for these prime-to-293 levels, and the Tate cusp of the isogeny by \(\mu_n\) has pole orders 1 and n. Thus the equality divisor through any finite point has a horizontal branch, giving the required characteristic-zero specialization over a finite extension. All the particular j-values tested here avoid the elliptic invariants. The argument uses the usual smooth modular models away from level, including the compactification at Tate cusps.

| centre | \(j\bmod293\) | remaining possible unmarked loop among \(2,5,13,20\) | CM discriminant causing it |
|---|---|---|---|
| −7 | 141 | 2 | −7 |
| −11 | 48 | 5 | −11 |
| −28 | 212 | 13 | −51 |
| −43 | 61 | 13 | −43 |
| −163 | 88 | 13 | −12 |

For every other entry the class-polynomial evaluations are nonzero, which excludes even an unmarked loop. This proves all fifteen required exclusions.

For clarity, the same enumeration gives the marked fixed divisors. On \(E[p]\), each surviving endomorphism matrix is non-scalar with distinct eigenvalues, since \(0<4n-t^2\le80\) and none of the enumerated differences is divisible by 73. For nonzero trace it must lie in the Cartan since elements of its other normalizer coset have trace zero. There is exactly one such structure, the eigenline pair, when the discriminant is non-square, and none for the split case. A trace-zero matrix can also interchange the two lines. For a split trace-zero matrix in an eigenbasis the anti-commuting axes have matrices \(\left(\begin{smallmatrix}0&a\\b&0\end{smallmatrix}\right)\) up to scalars with \(ab\) nonsquare, hence 36 choices. For a non-split trace-zero matrix acting by multiplication on \(\mathbf F_{p^2}\), the anti-commuting axes are \(z\mapsto\beta z^p\) up to scalars with \(N\beta\) nonsquare, hence 37 choices. In both descriptions an axis is the line of trace-zero generators of a non-split field, so the axes correspond bijectively to Cartan structures.

Every contributing order has units \(\{\pm1\}\). Trace zero gives one kernel up to sign, and positive trace gives two conjugate kernels since an equal kernel would identify the maps by an automorphism. Thus writing Y for the sum of internal markings and O for the sum of the anti-commuting markings, each over all ideal classes, gives lower bounds as effective divisors
\[
\begin{aligned}
F_2&\ge 2Y_{-7}+O_{-8},\\
F_5&\ge Y_{-20}+O_{-20}+2Y_{-11},\\
F_{13}&\ge Y_{-52}+O_{-52}+2Y_{-51}+2Y_{-43},\\
F_{20}&\ge Y_{-80}+O_{-80}+2Y_{-44}+2Y_{-31}.
\end{aligned}
\]
Every branch meeting the diagonal contributes at least one, with distinct kernels retained even if their targets coincide. The degrees on the right are \(38,78,82,164\), respectively. The diagonal class formula for a symmetric correspondence gives \(2(d-\mathrm{tr})\), with \(d=3,6,14,36\) and traces from the independent calculation in RANK.md. Equality of the degrees proves equality of the divisors, including the absence of further diagonal contributions.

## 3. Translation and logarithm weights

For each supplied lift \(u\) in \((\mathbf Z/q^2)[\sqrt2]\), the script checks its class polynomial, the nonzero derivative modulo q and the complete root count with conjugates. Here 2 is a nonsquare. The lift is forced by Hensel's lemma, up to the displayed choice of conjugate. All 20 listed orbits of underlying invariants, including collisions between different discriminants, pass. For the seven ordinary points the script also counts the short-curve traces by the quadratic character and checks that their Frobenius characteristic polynomials on 73-torsion are irreducible.

Here is the reason for the direction of translation. Write \(x\) for a lift with the desired full marking and target invariant u, and \(\sigma\) for unramified Frobenius. For an orbit of degree at most two in the marked divisor, take source \(\sigma x\) and target centre x. For good reduction the q-isogenies reduce to Frobenius or its dual, with marking transported, so every target reduces to \(\bar x\) in the marked curve. Indeed in the ordinary case the two order-q subgroup schemes are the connected and étale ones, giving Frobenius and the dual of Frobenius from the inverse twist. In the supersingular case the unique subgroup is the kernel of Frobenius. Prime-to-q torsion specializes compatibly and the dual composite is scalar. This reasoning requires that the **marked** point has residue degree dividing two. It is not enough to inspect j alone. One must first check that the full orbit has been used. For the seven ordinary points, the unique Frobenius-stable non-split Cartan is the internal marking. For the other CM packets used here, the special curves are supersingular over \(\mathbf F_{q^2}\) with non-elliptic invariant. Their \(q^2\)-Frobenius is scalar up to isomorphism. To see this, the two successive Frobenius maps and multiplication by q are purely inseparable maps of degree \(q^2\), so each factors through relative \(q^2\)-Frobenius with the last map an isomorphism. With an \(\mathbf F_{q^2}\)-model, the isomorphism is \(\pm1\). Thus every marking is defined over that residue field, even when its field is larger than the field of j. All CM sections here lift unramified because the j-map is étale at these invariants and the full marking is prime-to-q. The reductions are ordinary or supersingular by the usual CM splitting criterion, which applies since q is prime to the orders' discriminants.

With parameter \(T=j-u\), write the integral differential \(\omega=\sum_{r\ge0}c_rT^r\,dT\) on the target disc. Let \(\lambda_i\) be the parameter values of the \(q+1\) quotient targets, including multiplicities. Then
\[
 \Phi_q(\sigma u,u+T)=\prod_i(T-\lambda_i)
   =T^{q+1}+\sum_{i=1}^{q+1} b_i T^{q+1-i},\qquad b_i\in q\mathcal O .
\]
For an orbit sum of centres the divisor \(B_q\) can be grouped by subtracting these targets from \((q+1)x\) for each x, since the sources are just permuted. Pairing its logarithm with \(\omega\) therefore contributes
\[
 -\sum_{r\ge1}c_{r-1}\sum_i\lambda_i^r/r .
\]
This equality follows from the formal primitive on the disc and converges for all the possibly ramified targets. The coefficient of \(Z^r\) in \(\log(1+\sum b_i Z^i)\) is exactly \(-\sum_i\lambda_i^r/r\). Every term of logarithmic degree \(k\ge2\) has valuation at least \(k-v_q(k)\ge2\), including \(q\mid k\). The valuations tend to infinity even as the index r increases, because the degree k must be at least \(r/(q+1)\). Consequently after division by q and reduction the weight of \(c_{i-1}\) is \(b_i/q\bmod q\), and all \(i>q+1\) disappear. This establishes both sign and truncation without a denominator exception.

The script recomputes \(\Phi_q(\sigma u,u+T)\) by repeated synthetic division, comparing every supplied weight. For \(D=-43,-31,-83\) all seven last **two** coefficients vanish modulo \(q^2\). The archived 293-term convention is therefore sufficient. For the four supersingular centres of discriminants \(-7,-11,-28,-163\), the weight at \(i=294\) is respectively \(228,170,272,104\). Dropping it is unjustified. Every one of the nine remaining fixed-packet orbits also requires the last term. The logs list the comparisons and record all 294 entries per orbit, with both coordinates in the quadratic case. For instance the lifts for \(-28\) and \(-51\) over 212 are 12518 and 44162 modulo \(q^2\) respectively.

**Boundary of this verification.** A weight check alone does not identify a chosen internal or external axis among many supersingular markings, nor show that the vector of \(c_r\)'s supplied by an Eisenstein calculation represents the required integral regular differential. Those identifications and the pairing matrix remain separate from this certificate.
