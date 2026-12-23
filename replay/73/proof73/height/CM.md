# Exact CM and unmarked isogeny checks at 293

All numbers below were derived here. The only use of packets.json was a comparison at the end of cm.py. The two scripts use different descriptions of modular functions. The argument uses the classical complex uniformization of elliptic curves, the fundamental domain of the modular group and the standard Fourier expansions of the normalized Eisenstein series of weights 4 and 6. These background facts are used as standard results. No claim is made to have checked their original historical sources.

## Why the approximations determine exact integers

Write \(D=-d\), \(\epsilon=D\bmod 2\) in \(\{0,1\}\), and \(\omega=(\epsilon+\sqrt D)/2\). A lattice with multiplier order of discriminant \(D\) has exactly one representative
\(\mathbf Z+\mathbf Z\tau\), \(\tau=(-b+i\sqrt d)/(2a)\), for each primitive reduced form \([a,b,c]\) of discriminant \(D\). Indeed, in the standard fundamental domain, a primitive integral quadratic relation \(a\tau^2+b\tau+c=0\) with \(a>0\) has \(|b|\le a\le c\), taking \(b\ge0\) on paired boundaries. Its multiplier ring is \(\mathbf Z+\mathbf Z a\tau\), since a multiplier \(m+n\tau\) must satisfy \(a\mid nb,nc\), or equivalently \(a\mid n\). This gives the discriminant and the converse. In particular \(3a^2\le d\).

Here \(d=7,8,11,20,28,31,43,44,51,52,80,83,163\). In all cases the norm \(n=(d+\epsilon^2)/4\) of \(\omega\) is nonsquare. Multiplication by \(\omega\) has cyclic kernel. Otherwise the kernel would contain \(E[\ell]\) for some prime \(\ell\), forcing divisibility by \(\ell\) in the multiplier ring, impossible by the coefficient of \(\omega\). Thus \(j(\tau)\) is a root of \(\Phi_n(X,X)\) for the cyclic modular polynomial.

For completeness, the product giving \(\Phi_n(j(\tau),Y)\) is
\[
 \prod_{ae=n}\prod_{\substack{0\le b<e\\(a,b,e)=1}}
       \bigl(Y-j((a\tau+b)/e)\bigr).
\]
These are precisely the cyclic sublattices up to the indicated bases, by triangular reduction of a two by two integer matrix of determinant \(n\) and its first Smith divisor. Duality identifies the corresponding set of quotient targets. The coefficients are invariant modular functions regular off infinity, hence polynomials in \(j\) by the description of \(X(1)\). In \(u=\exp(2\pi i\tau)\), the coefficients have integral Laurent expansions. The individual series use roots of unity and fractional exponents, translation removes the fractional terms and cyclotomic conjugation permutes each set of indices \(b\). The integrality of \(j\) follows already from \(j=1728E_4^3/(E_4^3-E_6^2)\). In fact \((E_4^3-E_6^2)/1728=u+\cdots\) has integral coefficients by expanding the two powers and using \(12\mid 5m^3+7m^5\). Triangular subtraction using \(j=u^{-1}+O(1)\) gives polynomial coefficients in \(\mathbf Z\). When \(n\) is nonsquare, \(a/e\ne1\) in every factor. Substituting \(Y=j(\tau)\), every factor has a leading coefficient which is a root of unity up to sign. The diagonal polynomial therefore has leading coefficient \(\pm1\). Each CM value is an algebraic integer. Conjugation of the algebraic maps on a complex elliptic curve preserves its endomorphism ring, so the set of all these \(j\)'s for given \(D\) is invariant under every automorphism of \(\mathbf C\) over \(\mathbf Q\). Thus
\[
 H_D(X)=\prod_{[a,b,c]}(X-j(\tau))
\]
has integer coefficients. This needs no assertion about transitivity of the class group on the special fibre.

## Integer interval certificate

The program cm.py works with triples \((a,b,r)\) in which the centre is \((a+ib)/S\) and the distance bound in the complex one-norm is \(r/S\), \(S=10^{120}\). This norm is submultiplicative. For multiplication one bounds the two linear error terms and their product and adds two units of the last place for the floor operations. For reciprocation take any trial complex rational \(w\) and rigorously bound \(\|1-wz\|_1\le \rho<1\). Then \(\|z^{-1}-w\|_1\le\|w\|_1\rho/(1-\rho)\). The implementation uses only integers and rational fractions.

* Machin's identity and the first 160 terms of each alternating arctangent series bound \(\pi\), with the next term bounding each error. Integer square root gives \(\sqrt d\) to within \(1/S\).
* To compute \(u=\exp(-\pi(\sqrt d+ib)/a)\), the input norm is checked to be at most 48. After degree 380 the tail is at most \(2\cdot48^{381}/381!<1/S\).
* The norm of \(u\) is checked to be below \(1/200\). The tails of both Eisenstein series after degree 80 are at most \(1008\cdot81^6/200^{81}<1/S\), since \(\sigma_5(k)\le k^6\) and the upper bounds decrease by more than a factor of two.
* After multiplying the factors for \(H_D\), every coefficient ball contains an integer and has diameter less than 1. The centres and radii, reduced forms and recovered coefficients in ascending order are in class.json. The preceding integrality argument certifies the rounding.
* A pair \((a,b)\) denotes \(a+b\sqrt t\), where \(t=5\) at 73 and \(t=2\) at 293. Each identified root is divided out over the base field using its linear or quadratic factor until the remaining factor is 1. All roots at 293 are simple. One Newton correction lifted each root modulo \(293^2\), and substitution checked it. The reductions of \(H_{-80}\) at 73 do include a double 9. That discriminant is absent from the mixed heights.
* For \(k=j/(j-1728)\) point counting on \(y^2=x^3-3kx-2k\) uses the quadratic character of the norm for a quadratic field, and ordinary base field counts followed by the formula \(t_2=t_1^2-2q\) for rational \(j\). The two quadratic \(j\)'s with the same first coordinate 229 across \(-44,-80\) have \(t_2=+586\), whereas the roots for \(-20,-52\) have \(t_2=-586\). This distinction matters for linear actions even though both Frobenius endomorphisms are scalar over the quadratic field.

| \(D\) | roots at 293 with \(\iota^2=2\) |
|---:|---|
| −7 | 141 |
| −8 | 89 |
| −11 | 48 |
| −20 | \(292\pm\iota\) |
| −28 | 212 |
| −31 | 224, 225, 249 |
| −43 | 61 |
| −44 | \(127,\ 229\pm47\iota\) |
| −51 | 212, 243 |
| −52 | \(233\pm34\iota\) |
| −80 | \(62\pm23\iota,\ 229\pm47\iota\) |
| −83 | 103, 122, 182 |
| −163 | 88 |

The five rational centre values in the order \(-7,-11,-28,-43,-163\) are
\(-3375,-32768,16581375,-884736000,-262537412640768000\).
A repeated \(j\) across discriminants does not identify the complete marked points. These calculations certify the unmarked underlying curves only.

## Direct evaluation of the cyclic polynomial of degree 36

The calculation in modular.py derives \(\Phi_n(j,Y)\) directly, including \(\Phi_{20}\), without using the proposed row coefficients or any tabulated modular polynomial. For \(r\ge1\) let \(P_r\) be the power sum of the roots in the product above. It is a polynomial in \(j\) of degree at most \(nr\). Write \(A_{r,k}=[u^{-k}]j(u)^r\). For each \(ae=n\) and \(0\le k\le r\), the contribution to the nonpositive powers of \(P_r\) is
\[
 A_{r,k}\,u^{-ak/e}
 \sum_{\substack{c\mid(a,e)\\ e/c\mid k}}\mu(c)e/c.
\]
This follows from inclusion-exclusion on \(b\) and a geometric series over the roots of unity. A nonzero sum forces \(e\mid ak\). Subtracting \(j^h\) from the most negative exponent down through the constant term recovers every coefficient of \(P_r\). If \(d_n\) is the degree in \(Y\), then \(1\le r\le d_n\) suffices by Newton's identities, invertible here since \(d_n\le36<293\). Only the series \(u j\) through degree \(\max_n n d_n=720\) is required, obtained from the Eisenstein series through degree 721. All array calculations use integer convolution modulo 293, reducing between operations. Each convolution or dot product has at most 722 terms of size at most \(292^2\) after reduction, well inside signed 64-bit arithmetic. The unreduced cube and symbolic divisor sums are also within this range or use Python integers.

| \(D\) | \(\Phi_2\) | \(\Phi_4\) | \(\Phi_5\) | \(\Phi_{13}\) | \(\Phi_{20}\) | \(\operatorname{Res}(\Phi_4,\Phi_5)\) |
|---:|---:|---:|---:|---:|---:|---:|
| −7 | 0 | 0 | 6 | 9 | 23 | 23 |
| −11 | 9 | 50 | 0 | 61 | 227 | 227 |
| −28 | 168 | 187 | 34 | 0 | 111 | 111 |
| −43 | 285 | 152 | 26 | 0 | 268 | 268 |
| −163 | 79 | 0 | 18 | 0 | 60 | 60 |

The polynomial columns are evaluated on the diagonal. The last column was computed independently of the diagonal evaluation, from the common-root test in \(Y\). The complete specializations are stored in modular.json in descending powers of \(Y\). Any cyclic isogeny of these degrees in characteristic 293 lifts along a good lift of the source by finite étaleness of its torsion. Thus a loop, even after forgetting the marking, would force a zero of the corresponding polynomial. The selected three columns at every centre are nonzero. A zero in an unused column does not by itself give a marked loop.

Run python3 -B cm.py and python3 -B modular.py from this directory. The latter uses NumPy. Logs are cm.log and modular.log.
