# The geometry behind the 293-adic logarithm rows at level 73

## Scope and dependencies

This note concerns the good model of the nonsplit normalizer quotient at
\(q=293\), of level \(p=73\), genus \(193\), with its 36 cusps \(C\).
We take this modular interpretation and the usual smooth model at a
prime outside the level as basic inputs. Write \(M=K_X+C\), of degree 420.
All calculations below concern its special fibre unless specified otherwise.

The actual inputs for the high jets are Tate products, projective points,
the lifted CM invariants and a candidate classical modular polynomial.
In particular no high torsion jets are used. We check the polynomial,
the point equations, the finite field of each point and the complete
ordinary labels. Supersingular label identification uses the maps below
together with the separate torsion-coordinate calculation in
[marks.log](../logs/marks.log). The CM class polynomial inputs and lifts
are in [class.json](../height/class.json) and [cm.log](../height/cm.log).
The direct \(-44,-80\) labels serve as extra checks. Their log sums can
be obtained without any label input at those two discriminants.

I inspected [Jaswal, arXiv:2611.25183v1](https://arxiv.org/pdf/2611.25183v1),
pp. 3, 6–10 and 13–17, including the conditions on the integral splitting,
the power sum argument and the construction of the Eisenstein products.
Its Proposition 5.1 concerns level 121. The following gives the changes
needed here. I use the standard theorems of Riemann–Roch, Serre duality,
Clifford, and the q-expansion principle, with no claim of consulting
original editions of those general theorems.

## 1. Geometric basis and Hecke conventions

Write \(v=(c,d)\) for \(d+c\sqrt5\) over \(\mathbf F_{73}\) and
\(N(v)=d^2-5c^2\). Use the weight-one Eisenstein series \(e_v\) of
Jaswal §5, with denominator 73. Put \(z=Q^{1/73}\) for the Tate
parameter \(Q\). For a primitive 73rd root \(\zeta\), the constant term
is \(c/73-1/2\) when \(0<c<73\), and
\((\zeta^d+1)/(2(\zeta^d-1))\) for \(c=0\).
The remaining terms are
\[
 -\sum_{s=\pm1}s\sum_{m,r\ge1,\ m\equiv sc\bmod 73}\zeta^{srd} z^{mr}.
\]
The products in use are
\[
 F_{b,k}=\sum_{v\ne0}(\zeta^{kN(v)}+\zeta^{-kN(v)})
 e_v(e_{(b+\sqrt5)v}+e_{(b-\sqrt5)v}).
\]
The analytic formula via the Weierstrass zeta function is unchanged
under replacement of 121 by 73. Subtracting the quasiperiods gives the
weight-one transformation law on indices. The determinant action on
the coefficient field sends \(\zeta\) to its determinant power.
Multiplication by a nonzero field element has determinant its norm, so
the summation is invariant by reindexing. Conjugation exchanges the
two factors inside parentheses and changes the sign in the character,
also leaving the sum unchanged. These are thus weight-two forms on the
quotient. At noncuspidal ramification, invariant regular differentials
descend since the quotient is tame at 293. At each cusp the full-level
parameter remains a parameter since there are no nontrivial unipotents
in the normalizer. The coefficients are 293-integral. The good fibre
is geometrically integral, so an integral expansion at a cusp excludes
a vertical pole.

For clarity use \(f_i=F_i\,dz/z\) at the cusp as the projective basis.
The actual weight-two differentials \(F_i\,dQ/Q\) are \(73 f_i\).
The index pairs come from wave 2 curve/chosen.json.
At the 36 cusps substitute \(\zeta=16^a\) for \(1\le a\le36\).
The operators on the coefficients have the rule
\[
 (T_\ell f)_{a,k}=f_{a/\ell,\ell k}
       +\ell\,\mathbf 1_{\ell\mid k} f_{a\ell,k/\ell}
\]
for primes outside the level. Indeed the index-\(\ell\) overlattices
of the lattice at \(\tau\) give \((\tau+b)/\ell\), with \(b\equiv0\)
modulo 73 representing the residues modulo \(\ell\), and \(\ell\tau\).
Summing the former picks out multiples of \(\ell\). The transported
bases give the two determinant actions as in Proposition 5.1(d),
since the scalar \(\ell I\) belongs to the normalizer.

[check_basis.py](check_basis.py) obtains rank 228 from the first 421
coefficients at one cusp. This is \(h^0(M)\). The residue matrix has
rank 35. The supplied kernel matrix \(B\) yields regular forms
\(\omega=73 f B\), with the first 193 positive coefficients of
\(fB\) having determinant 92. The reduced regular space lifts by smooth
proper base change. The same script independently checks \(T_2,T_3,T_5\).
[bridge.py](bridge.py) computes these and \(T_{13}\) from the shorter
expansions at all cusps. On regular forms \(T_q\) is Cartier because
\(q\equiv1\pmod{73}\) and the second term vanishes modulo \(q\).
The resulting equality of expansions identifies the operators by injectivity.
The match to the supplied matrix for \(T_q\) is checked below.

## 2. An elementary point certificate

[quadrics.py](quadrics.py) checks all 26,106 products on 203 supplied
representatives, including the 18 redundant conjugates from \(-8\).
Jets through degree 23 at 36 cusps suffice since \(36\cdot24>840\).
The 648 chosen independent products form a basis by Riemann–Roch.
For each row \(l\) on \(V=H^0(M)\), the evaluation of every product
agrees with one linear functional \(\lambda\) on \(H^0(2M)\)
defined by these 648 values.

Here is a proof that this test suffices, even without using a theorem on
generators of the ideal. Work over the algebraic closure. By duality,
\(\lambda\) defines
\[
 0\to K_X-M\to E\to M\to0.
\]
The connecting map \(V\to V^*\) is cup product by the extension class.
Its pairing on \(V\times V\) is \(\lambda(st)=l(s)l(t)\).
Thus \(h^0(E)=227\), since \(\deg(K_X-M)<0\). Saturate the line spanned
by a nonzero section to a line subbundle \(A\subset E\). Wedge with
that section maps into \(H^0(K_X)\), giving \(h^0(A)\ge34\). If
\(h^1(A)>0\), Clifford and duality would give
\(227\le h^0(A)+h^0(K_X-A)\le194\). Hence \(A\) is nonspecial and
\(h^0(A)=227\) because \(E/A=K_X-A\) has no sections. It follows
that \(\deg A=419\). Its map to \(M\) is nonzero since the kernel
has negative degree. Consequently \(A=M(-P)\) for a point \(P\), and
\(\ker l=H^0(M(-P))\). This proves membership. The complete linear
series is an embedding by the degree bound, so the point is unique.

## 3. Independent coordinates, jets and differential scale

[chart.py](chart.py) constructs a new set of equations from
\(f_b f_i\) for \(0\le b<4,\ 0\le i<228\). There are 264 linear
relations among these 912 ordered products, including the commutativity
relations. In the affine chart \(f_0\ne0\), write \(r_i=f_i/f_0\).
At each tested point the Jacobian of the relations together with
\(r_0=1,\ r_1=r_1(P)+t\) has full column rank, verified by elimination
over \(\mathbf F_{293}\) on real and imaginary components with
\(\iota^2=2\). Since the point is on a smooth embedded curve, this
implies \(t\) is a parameter. The actual curve expansions therefore
exist. Full column rank makes each next coefficient unique. If
\(\sum R_{bi} r_b r_i=0\), then in degree \(m\ge2\) the known part
is \(\sum R_{bi}\sum_{0<k<m} r_{b,k}r_{i,m-k}\).
[matrix.cpp](matrix.cpp) applies a left inverse to those sums up through
degree **294**.

In the cusp frame with \(\theta=z\,d/dz\) interpolate
\(W=f_0\theta f_1-f_1\theta f_0\in H^0(3M)\), equivalently
\(f_0^2 d(f_1/f_0)\). The 1,296 jet rows exceed degree 1,260 and have
rank 1,068. Thus \(W(r)=dt/f_0\) and
\(\omega/dt=73 r B/W(r)\) exactly. This fixes both sign and factor.
For \(7M\) multiply the 648 product basis by
\(f_0^{5-k}f_1^k\) for \(0\le k\le5\). Impose the first 73
coefficients zero at all cusps on a denominator \(D\), rank 2,628,
and interpolate \(N=jD\) using 82 terms at each cusp, rank 2,748.
The identity follows since \(36\cdot82>2940\), using
\(j=z^{-73}+744+O(z^{73})\) and the imposed vanishing. It needs
155 coefficients of each input. Five candidate denominators suffice
for the entire set. Inverting one unit denominator at each point
gives the desired \(j\), with nonzero linear term. The points avoid
the cusps since every denominator vanishes there. The reconstructed
invariants also avoid \(0,1728\).

For the ordinary rows from \(-43,-31,-83\), the rational invariants
and Frobenius traces on the standard short models are respectively
\((61,-22)\), \((224,-26),(225,-26),(249,-26)\), and
\((103,-33),(122,33),(182,33)\). Direct point counts in
[jets.py](jets.py) check this. The characteristic polynomial on
73-torsion is irreducible in each case and the trace is nonzero
modulo 73. A stable nonsplit Cartan must therefore be the centralizer
of Frobenius, which contains the reduced CM order. Since the supplied
points are rational in this fibre, they have exactly that label.

## 4. Small supersingular endomorphisms without choosing kernels

[maps.py](maps.py) constructs [five maps](maps.json) for \(-8,-20,-51,
-51,-52\) on the models with coefficients
\(a=-3k\iota^2,b=-2k\iota^3, k=j/(j-1728)\).
For \(t=D\bmod2\) and \(n=(t^2-D)/4\), a CM endomorphism
and its conjugate have tangent scalars the two roots of
\(U^2-tU+n\) after reduction. They are distinct. Choose one \(\mu\).
With \(F=x^3+ax+b\) we construct a reduced fraction \(r=f/g\)
of degree \(n\) with leading behaviour \(x/\mu^2\) satisfying
\[
 F(x)r'(x)^2=\mu^2 F(r(x)).
\]
Set \(z=1/x\), \(R=zr\). The equation becomes
\((1+az^2+bz^3)(R-zR')^2=\mu^2(R^3+az^2R+bz^3)\).
The multiplier of \(R_l\) in the difference is
\(-(2l+1)/\mu^2\) for \(l>0\), a unit in the required range
\(l<2n\). Padé interpolation in bidegree \((n,n-1)\) produces the
candidate. The polynomial identity, gcd and degrees are checked.

The induced morphism \((x,y)\mapsto(r,yr'/\mu)\) fixes infinity,
has degree \(n\) by the two degree-two maps to the line and has
differential scalar \(\mu\). It equals the corresponding reduced
CM endomorphism. Indeed their difference has zero differential and
degree at most \(4n\) by the quadratic degree law. Here
\(4n\le52<293\), so a nonzero inseparable difference is impossible.
Thus the action on the 73-torsion identifies the correct CM axis
even at \(j=212\), where the two orders \(-28,-51\) collide.

## 5. An exact certificate for the modular polynomial

[check_phi.py](check_phi.py) verifies wave 2 logs/phi.json modulo
\(q^2\). By the classical Kronecker congruence,
symmetry and monicity, write
\[
 \Phi_q(X,Y)=(X^q-Y)(X-Y^q)+qR(X,Y)\pmod {q^2}
\]
with symmetric \(R\) of bidegree at most \((q,q)\).
One can also get the congruence by reducing the Tate branch
\((j(Q),j(Q^q))\), giving divisibility modulo \(q\) by \(Y-X^q\),
and using symmetry and monicity. In characteristic zero put
\(x=j(Q),y=j(Q^q)\) and \(\delta=(x^q-y)/q\bmod q\).
Substitution gives
\(R(x,x^q)=(x^{q^2}-x)\delta\).

From the supplied polynomial subtract the displayed leading part
and divide by \(q\) to get \(R_0\). Verify the symmetry, bounds and
\[
 S(X) R_0(X,X^q)=(X^{q^2}-X)G(X)
\]
exactly using the candidate \(G,S\) of degrees 316, 24.
Independently calculate \(Qx\) modulo \(q^2\) from
\(1728 E_4^3/(E_4^3-E_6^2)\), using integer divisor sums.
The equality
\[
 (Q^{24}S(x))(Q^q\delta)=Q^{24+q}G(x)\pmod {Q^{86167}}
\]
is checked over the residue field. The truncation exponent is
\(q^2+q+24+1\), so multiplying \(S(x)\delta-G(x)\) by
\(x^{q^2}-x\) yields a series of strictly positive order. This
is also a polynomial in \(x\), hence zero. Thus \(R-R_0\) vanishes
at \((X,X^q)\) and \((Y^q,Y)\), forcing divisibility by two relatively
prime factors with product of bidegree \((q+1,q+1)\), and equality.
This certificate uses the rational reconstruction idea of the
repository's 71 appendix, with independent exact arithmetic.

## 6. Why all 294 coefficients and the full residue fields occur

Let \(A\) be any of the Galois-stable CM divisors used here, and
\(B_q=q+1-T_q\). Work with each geometric target \(P\) of \(A\),
counting its multiplicity, and let \(u=j(P)\) in the unramified
lift. In this argument \(P\) denotes the CM section and its reduction
when indicating the target residue disc. Every point has degree
one or two on the special fibre. The lifts have the same Frobenius
orbits, since the class roots are simple, \(j\) is étale here,
and the prime-to-293 level lifts uniquely up to the scalar
automorphisms. The CM divisors in question, including the outer sums,
are stable as whole sets. Thus \(\sigma P\) is a section of the
divisor, for arithmetic Frobenius \(\sigma\).

The Eichler–Shimura specialization on divisors is the sum of the
Frobenius graph and its transpose. This is the formulation following
Lemma 2.8 of Jaswal for modular curves with scalars in the level
group and full determinant, with \(q\) outside the level. Equivalently
for these points, on an ordinary curve the two possible special
kernels correspond to Frobenius and its dual, and on a supersingular
curve there is just the Frobenius kernel. Level transport by the dual
inverts the transport up to a scalar. Hence *all* \(q+1\) images
of \(\sigma P\) specialize to \(P\), since \(\sigma^2P=P\) at the
level of the complete point. No other source orbit is needed. This is
why the same displacement calculation suffices in the ordinary and
supersingular packets here. The assertion would require modification
for a point of higher orbit length.

Set \(X=j-u\), an integral parameter. The \(q+1\) displacements
\(s_i\) of the quotients, counted with multiplicity, have polynomial
\[
 \Phi_q(\sigma u,u+X)=X^{294}+\sum_{m=1}^{294}b_m X^{294-m}.
\]
The nonleading coefficients lie in \(q\mathcal O\) for unramified
\(\mathcal O\). In the formal logarithm of
\(\prod_i(1-s_i Z)=1+\sum b_m Z^m\), powers of order \(a\ge2\)
contribute zero modulo \(q^2\), as \(a-v_q(a)\ge2\). It follows
that \(-\sum_i s_i^m/m\equiv b_m\pmod{q^2}\) for every \(m>0\)
where \(b_m=0\) beyond 294. The series obtained by evaluating
primitives converges since each displacement has positive valuation.
This sign comes from the minus sign in \(B_q\). Dividing the integral
by \(q\), the per-target row is
\[
 \sum_{m=1}^{294}\bar b'_m[X^{m-1}](\omega/dX),
 \qquad \bar b'_m=(b_m/q)\bmod q .
\]
Thus lifts modulo \(q^2\) suffice. The weights at index 294 for
the five centres in order are \(228,170,272,0,104\). On \(-8\)
they are 239. Its 36 labels at rational \(j=89\) are 18 conjugate
pairs. A representative of each pair contributes twice its real
part in the sum. Rational labels contribute once.

Here is our independent calculation of the displayed functional.
Substitute \(X=X(t)\) from §3, \(U=X/t\) and
\(V(X)=\sum\bar b'_m X^{294-m}\). By invariance of differential
residues the answer is
\[
 [t^{293}]\frac{73\,r(t)B\,V(X(t))}{W(r(t))\,U(t)^{294}}.
\]
In particular the excess order in the coordinate is essential:
\(U\bmod t^{294}\) requires \(X\bmod t^{295}\). In the code the
293rd power of \(U\) uses just the constant and the linear
coefficient with Frobenius applied. The tangent is
\(73r(0)B/(W(r(0))U(0))\). This calculation never differentiates
a 293rd power to try to recover the missing coefficient.

The [second jet run](jets2.log) checks all 185 closed points,
356 geometric points, giving 68,708 entries for each of logarithms
and tangents after conjugation. It also checks
\[
 [t^{292}](\omega/dt)
    = \big((\omega/dt)(0) T_q\big)^q
\]
for every representative in this new parameter. This equation is
the local Cartier rule. Each of the seven ordinary tangent rows
is cyclic under \(T_5\) by direct determinant tests. As Cartier
commutes with \(T_5\), these identities already determine \(T_q\).
The supplied \(T_q\) commutes with \(T_5\) and passes the tests.
The [matrix bridge](bridge.log) verifies the power coordinates
\(T_2,T_3,T_5,T_{13},T_{293}\) against the supplied modular-symbol
polynomial expressions via a cyclic row of determinant 272.
Checking a polynomial identity on this row suffices for any operator
commuting with \(T_5\). The characteristic polynomial is the monic
degree-193 polynomial verified on that row.

## 7. Height interpolation and precise conditional status

For a rational CM divisor \(A\), its complete trace gives
\(v(A)=q^{-1}\log_J[B_q A]\bmod q\) by §6.
For \(A=Y_D\), \(D=-43,-31,-83\), the Krylov matrices with rows
\(v(A)T_5^i\), \(0\le i<193\), have determinants \(64,6,180\).
The bridge verifies the agreement of the independently traced sums
with wave 2. It also checks the index-two transport identities for
\(-28,-44,-80\). The latter two sums may be replaced by
\(v(Y_{-11})T_2\) and \(v(Y_{-20}+O_{-20})(T_2-I)\) respectively.
Indeed at \(-11\) the prime 2 is inert, at \(-20\) ramified.
The sole horizontal kernel in the latter case permutes ideal classes.
Every descending target has its unique ascending kernel, and transport
is invertible on 73-torsion and preserves the pure CM line. This
explains why labels at \(-44,-80\) are redundant here.

The following conclusions require the arithmetic rank upper bound
193 and the independent geometric calculation of the mixed heights.
The supplied Hecke polynomial for \(T_5\) has squarefree reduction
as checked in the rank calculation. Then \(\mathbf Z_q[T_5]\) is
a product of unramified integer rings and the regular lattice and its
dual are free of rank one over it, factor by factor by the simple
spectrum. The commuting integral endomorphisms are this ring.
Hecke endomorphisms over \(\mathbf Q\) act faithfully on the
rational tangent space in characteristic zero and retain this
faithfulness by tensoring. Thus assumption (M) of Jaswal holds.
The determinant of \(1-T_q\) modulo \(q\) is 195, so (B) holds
by Eichler–Shimura. The determinant of \(T_q\) is 71.
Lemmas 2.1 and 2.2 supply an isotropic Hecke-stable integral
complement and self-adjointness. Proposition 2.6 applies to divisors
of degree zero on each geometric residue disc, including ramified
points. For mixed heights the two special supports are disjoint since
the ordinary reductions have distinct geometric endomorphism fields
and cannot be isogenous. Their local term at 293 vanishes modulo
\(293^2\). For general degree-zero divisors the missing-disc
integrality is precisely Lemma 2.8 under (B).

The Mordell–Weil lattice has integral normalized logarithm by (B).
The unit determinants and rank bound give three integral bases and
the isomorphism onto the full dual lattice. For an ordered pair
of these bases, each mixed height divided by \(q\) is assumed
integral for the 211 supplied indices. Their operator-coordinate
matrix has an invertible 193-row submatrix, determinant 48.
Nakayama therefore gives generation over \(\mathbf Z_q\) before
reduction. Self-adjointness gives all mixed values on the two bases
by interpolation in \(T_5\), proving integrality of \(\beta\).
This reasoning avoids invoking Jaswal's Proposition 2.9 or its
component-group hypothesis.

[basis.log](basis.log) checks every one of the 633 mixed equations
against the supplied horizontal sums and Brandt inputs, reconstructing
the vertical correction for the given intersection matrix. The
checks evaluate \(v(Y_a)\beta(v(Y_b)T_m)^t\) directly, with no
saved moments. Since the bases are invertible, a passing matrix
is unique. The supplied symmetric matrix has determinant 263.
[bridge.log](bridge.log) re-evaluates all fifteen \(H,Q\) entries
from the independent logarithms, recomputed Hecke actions and
this matrix. All agree. These checks test linear algebra and the
logarithm scale. The intersection formulas, identification of
Brandt coordinates, modular-symbol rank computation and separate
third-kind construction are external to this note.

## Reproduction and bounds

Run **bash rerun.sh** from this directory, with Python 3, NumPy,
a C++ compiler and GMP headers. The script assumes the verified
repository at ../evidence/source and ../height/class.json. The
comparison to the other cusp calculation is optional when those
files are absent. [compare.log](compare.log) checks 1,272,240 input
coefficients across the 36 cusps with that computation.

The arithmetic in [check_basis.py](check_basis.py) uses exact
Kronecker substitution with 64-bit lanes, bounded by
\(148N\cdot292^2\) per shell. [poly.cpp](poly.cpp) similarly
uses lanes bounded by \(86168(293^2-1)^2<2^{63}\).
The quadratic verification uses binary64 for sums of nonnegative
integer products bounded by \(648\cdot292^2<2^{53}\). The 32-bit
jet recurrence in [matrix.cpp](matrix.cpp) has accumulators bounded
by \(\max(3\cdot293,1368)292^2<2^{31}\). Remainders in the
linear solver use nonnegative inputs. Operations in the quadratic
field in maps.py use ordered pairs of small exactly represented
integers in the two slots of Python complex, with multiplication
explicitly implemented for \(\iota^2=2\). All external files
are read as data.

### Direct check of the 211 mixed-height operators

[all_hecke.py](all_hecke.py) uses the other Tate calculation in
../logs/cusp*.bin, allowing enough terms to check every mixed index
geometrically. For \(m\) prime to the level and \(q\), summing all
subgroups of order \(m\) gives
\[
 (T_m f)_{a,k}=\sum_{bc=m,\ b\mid k}
 b f_{[ab/c],kc/b}.
\]
This follows by multiplying the prime formula in §1 and using
\(T_{\ell^{h+1}}=T_\ell T_{\ell^h}-\ell T_{\ell^{h-1}}\).
Indeed the first prime summand gives the terms with the old divisor
\(b\) dividing \(k\ell\). The second gives the ones with new
divisor \(\ell b\) dividing \(k\), and the subtraction removes the
excess terms as follows. For \(b=\ell^j\) in the first summand,
\(1\le j\le h\), the condition is
\(\ell^{j-1}\mid k\), the coefficient is \(\ell^j\), the cusp
multiplier is \(\ell^{2j-h-1}\), and the index is
\(k\ell^{h+1-2j}\). These are precisely the terms of
\(\ell T_{\ell^{h-1}}\) at divisor \(\ell^{j-1}\). Hence just
the first summand at \(j=0\) and the second summand remain.
The coprime formula follows by independent divisors.

Using \(1\le k\le7\) at 36 cusps needs at most \(7\cdot229\)
terms after the constant term. The resulting 252-row evaluation map
has rank 193. Compare its image under the displayed rule with the
given polynomial in the geometric \(T_5\), evaluated in a cyclic
basis. The [comparison](all_hecke.log) checks 10,262,196 entries
by integer-valued matrix products of length at most 228 with entries
initially below 293. This also checks the link between the coordinate
inputs for \(-8,-20\) used in the torsion identifier and in the
logarithm calculation. All comparisons passed. The optional step of
rerun.sh uses these extra cusp files if present.
