# Mixed height, arithmetic checks and reproduction

Read [the local proof](PROOF.md) first for notation, scope, sources and status.

## 1. Assembly of the height

At a good prime \(r\ne 73,q\) apply J Thm. 1.3(a) with \(\ell=73,e=1\), which includes \(r\mid nD\). The fields are distinct with coprime fundamental discriminants, \(p\nmid n\) and \(p\) inert in both. The Cartan test \(p^2\mid M_x\) excludes \(x=0\). Folding the two signs converts \(w_1w_2/8=1/2\) to 1. The contribution at \(r\) is
\[
  H_r(n)=\sum_{\mathfrak v(x)\mid r,\ p^2\mid M_x}R_x (b_x+1)/2 .
\]
For clarity the following points in the proof of the cited theorem matter here.

1. If either imaginary field splits at \(r\), ordinary reductions in distinct fields or an ordinary and a supersingular reduction cannot be isogenous. If neither splits, use the fixed CM-type argument in Lemma 1. For \(r\mid D\) the reflex prime is unique, so both signs contribute to it, and the two lifts together have base ramification index 2. HY Lem. 2.24 gives length \((\operatorname{ord}\alpha+\operatorname{ord}\mathfrak d_F+1)/2=(b_x+1)/2\) in that ramified ring. Division by 2 for the valuation normalized at \(r\) compensates for the two signs. If \(r\nmid D\), exactly one sign and HY Lem. 2.23 suffice.
2. For \(r\mid n\), a reduced homomorphism need not give a unique lifted kernel. J Lem. 12.3(d) sums the lengths of all characteristic-zero lifts with their isomorphisms. J Lem. 12.5 tests the transported \(p\)-Cartan condition on the reduced homomorphism, valid since \(r\ne p\) and \(p\nmid nD\). Dividing the resulting homomorphism count by two accounts for the universal \(\pm1\). The coarse parameter already counts the extra isomorphisms at elliptic reductions. In the local description \(W[[t]]^\Gamma\) of J's proof of Thm. 1.3(a), take \(u=\prod_{\gamma\in\Gamma}\gamma(t)\) for the effective automorphisms modulo sign. Modulo the uniformizer \(u=t^{|\Gamma|}\) times a unit. Weierstrass division gives rank \(|\Gamma|\) over \(W[[u]]\), and the field degree of invariants and normality give equality with this ring. In two formal variables, \(u(t)-u(a)\) is a unit times \(\prod_\gamma(t-\gamma(a))\), by division along each distinct graph before specialization and comparison of degrees modulo \((a,r)\). This remains valid if the specialized graphs collide or \(r=2,3\).
3. At these primes the step moved between the two slots is \(T_q\), with \(r\nmid q\). For the CM sections one can apply symmetry directly. On the smooth good model product, the horizontal closure of the correspondence is Cartier. Restricting along a CM section cannot introduce an entire special fibre since the image in \(j\) satisfies the prime-\(q\) modular polynomial, monic in the other variable, and \(j\) on the good special fibre is nonconstant. This argument uses the usual good integral modular model with its finite forgetful map, as in the moduli description in J Thm. 1.3(a). It remains true after a finite extension splitting the sections. Thus evaluation of the same Cartier equation in the two orders proves the projection identity, dividing by the extension ramification index. No prime-to-\(r\) assertion about \(m\) is needed.

For the \(q\)-adic local term assume the integral isotropic splitting of J §2. Here all three CM fields split at \(q\), witnessed by
\[
  4q=22^2+43\cdot4^2=26^2+31\cdot4^2=33^2+83 .
\]
The CM reductions are ordinary and every quotient stays in its own ordinary isogeny class, so opposite supports meet disjoint geometric discs. The reduction of \(T_q\) on these divisors is Frobenius plus \(q\) times inverse Frobenius, with transport on the marking. Indeed the unique connected subgroup of the ordinary reduction lifts canonically over the complete good lifting ring, and the \(q\) other generic order-\(q\) kernels specialize to the unique étale one over the geometric special fibre. Quotient by the connected subgroup is Frobenius and quotient by the étale subgroup is dual to Frobenius on the inverse twist. The scalar \(q\) does not change a Cartan marking. Each rational divisor reduces to a Frobenius-stable multiset. Hence \(BY_a\) and \(BT_mY_b=T_m BY_b\) have degree zero **in each geometric disc**. J Prop. 2.6(b), Cor. 2.7 apply, including ramified conjugate points. At the finite places away from \(q\) the only denominator introduced above is 72, a \(q\)-unit.

Put \(f(r)=(r^{q-1}-1)/q\bmod q\), \(H(n)=\sum_{r\ne q}f(r)H_r(n)\), with \(H_p\) from the local proof. Since \(\log_q r=\log_q(1+q f(r)+O(q^2))/(q-1)\), one has \(-\log_q r/q\equiv f(r)\). The minus sign is the convention in J §2 p. 6. Finally
\[
 h(BY_a,T_m BY_b)/q\equiv
 H(m)-2H(mq)+H(mq^2)+124\,U(m)\pmod{293}.
\]
Here \(U(m)\) is the **integer** from the local proof. Direct exponentiation gives \(f(73)=138\), hence \(138/72=124\bmod293\). The horizontal coefficient of \(T_m\) before reduction is \((q+1)^2+q\) and that of \(T_{mq}\) is \(-2(q+1)\).

**Identifiability limitation.** Adding one unit to each common-reduction horizontal length adds \(138U(m)\) modulo \(q\) in the mixed height. Subtracting 138 from the vertical coefficient hides that change in every row. Thus consistency of 54 nonzero slope relations detects the sign or a duplicate term **given** a fixed horizontal convention. It cannot prove the length subtraction and vertical coefficient separately. The alternate erroneous coefficient would be \(124-138=279\bmod293\). The script explicitly tests this compensation.

## 2. Independent arithmetic

[Run script](run.sh) with Bash, GNU C++17, Python 3 and NumPy, assertions enabled. From this directory use

~~~sh
bash run.sh
~~~

The output is checked against [exact hashes](reference.log). [Replay log](replay.log) includes the checks. The tree under ../source/level73 is used for comparisons and the conditional matrix step only. For a computation without that tree the two C++ files and the small witness search suffice for the raw heights. [norms.cpp](norms.cpp) emits [mixed.log](mixed.log) for argument 2, [unmarked.log](unmarked.log) for argument 1. The latter counts the 73 obstruction only and its total_mod293 column records just the horizontal term at 73. [all73.cpp](all73.cpp) computes the full \(mq^2\) count for each pair. Its nine columns are \(a,b,m,2,\#\mathrm{candidates},\#\mathrm{valid},K_1,K_3,K_5\) where the last three sum \(R_x\) by exponent. The field hother_than73 in mixed.log includes all the other primes including 2 and the ramified ones, before Fermat weighting. [verify.py](verify.py) writes [633 values](rebuilt.log) and a [matrix](rebuilt_beta.log).

**Progression and factor certificate.** Let \(k=p^2\) for horizontal sums or \(k=p\) for counts. Enumerate \(y=(x-n)/2\) in one progression
\[
 y\equiv n(z-1)/2\bmod k,\qquad z^2\equiv D\bmod k,
\]
with \(|n+2y|<n\sqrt D\). The bounds use integer square root with exact correction. This signed choice selects one of each eligible pair, since \(p\nmid 2nD\). The cutoff \(p^2\) is exact in the first pass since positive \(H_p\) requires \(b_x\ge3\). The polynomial \(M_x=((D-1)/4)n^2-ny-y^2\) is factored on progressions indexed by primes. Powers of \(p\) are restored in full for ideal counting.

For a rational prime \(r\) use the two Kronecker symbols \((-a/r),(-b/r)\) computed by reciprocity as \((r/a),(r/b)\), including \(r=2\). Let their sum be \(s_r\).

* If \(s_r=0\), \(r\) is inert in \(F\), so the single exponent is \(V_r(M_x)/2\) and the place splits relatively. This case requires \(r\mid n\), since \(r\mid\nu_x\) in the integral basis \((1,(1+\sqrt D)/2)\). Every prime divisor of \(n\) is at most 293.
* If \(|s_r|=1\), \(r\) ramifies in \(F\). Its exponent is \(V_r(M_x)\) and its relative split character is the nonzero symbol.
* If \(|s_r|=2\), the two exponents are \(c,V_r(M_x)-c\) with \(c=V_r(\gcd(n,y))\). Indeed \(c\) is the greatest integer for which \(r^c\mid\nu_x\) in the integral basis. The sign gives the relative splitting in both branches. Each inert odd exponent is recorded separately, even over the same rational prime.

The sieve strips all possible prime powers up to \(\lfloor\sqrt{Dn^2/(4k)}\rfloor\), using the roots of \(x^2\equiv Dn^2\bmod r\) for odd \(r\ne p\). Every surviving residual larger than one is therefore prime. For the large \(mq^2\) pass, the early discard of even \(p\)-exponents and of odd exponents at other inert places is exact for \(K\). The large-prime loop starts beyond 4096, so its two roots are distinct and the content is zero. The \(2\)-adic special case uses the trailing zero count of either \(M_x/p\) or \(n\operatorname{\,OR\,}y\), the latter giving the minimum of the two valuations.

**Bounds.** \(D\le3569,\ n\le229\cdot293^2\). Thus \(Dn^2<1.4\cdot10^{18}\), all unscaled norms fit signed 64 bits, the largest sieve cutoff is below \(7\cdot10^7\), and all root products and shifts use signed 64-bit arithmetic. The number of candidate indices per row is below \(1.7\cdot10^7\). Each running positive ideal weight is bounded by \(\tau(u)\tau(v)\) for positive integers \(uv\le M_x\), by collecting at most two split exponents per rational prime. Hence it is at most \(4\sqrt{M_x}<2.4\cdot10^9\), safe in the unsigned 32-bit field of all73.cpp. Even the product of the row count, this bound and 31 as length bound fits signed 64 bits. Matrix entries are reduced between products. The largest unreduced triple product in verify.py is bounded by \(193^2\cdot292^3\).

**Results.** The horizontal pass has 58,581,600 representatives. The count pass has 49,651, 14,545,598 and 4,261,862,342 by powers of \(q\), for a total of **4,276,457,591**. Weighted kernel counts for \(b=3,5\), summed over the three powers and the 211 indices, are \((325139,34),(325874,80),(981468,177)\). No higher odd exponent contributes. Each counted row also checks the \(b=3,5\) contributions against the horizontal pass. All 1899 unmarked counts agree with the repository Brandt evaluation on six geometric points. All 1899 Fermat-weighted sums agree with the archived sums. No Brandt entry is read to construct the 633 mixed heights.

**Conditional matrix reconstruction.** Use the 211 Hecke coordinate rows in descending order with Gaussian pivoting. The unused 18 indices are \(22,21,20,19,18,17,15,14,13,12,11,10,8,7,6,5,3,2\). Denote the log row for \(BY_a\) by \(u_a\) and \(T_5\) by \(T\). Solve for one column \(c=\bar\beta u_b^t\) from \(Xc=h\) where \(X_m=u_aT_m\). The Hecke self-adjointness of J Lem. 2.2 for the stable complement gives \(\bar\beta T^t=T\bar\beta\). Hence the columns \(T^i c\) equal \(\bar\beta\) times the columns \((u_bT^i)^t\). Inversion recovers the matrix. The same equations over \(\mathbf Z_q\) show integrality before reducing if the rational lattice is identified by the logarithm and the received lifts are integral. Each calculation tests symmetry, self-adjointness and all 211 rows. All three matrices coincide, with determinant 263. All 54 unused relations have nonzero slope and separately force 124 when the horizontal input is kept fixed. See [verify.log](verify.log).

## 3. Negative controls

[witnesses.py](witnesses.py) uses trial division and orders all \(n=mq^j\) increasingly with the three pairs in the stated order and then increasing positive \(x\). [minimal.log](minimal.log) contains detailed prime-ideal exponents. Minimality here refers only to that finite test set.

| \(n\) | \(a,b\) | \(x\) | Observation |
|---:|:---|---:|:---|
| 2 | 43,31 | 52 | \(M=657=9\cdot73,\ R=1\). One matching kernel but horizontal length zero. |
| 12 | 43,83 | 296 | \(M=2^2\cdot5\cdot73^2\). Two odd inert branches above 2 and another above 5. Discard. |
| 21 | 43,31 | 111 | \(M=3^3\cdot73^2\). Branch exponents \(1,2\) above 3. Correct length 1. Rational valuation alone gives 2. |
| 28 | 31,83 | 498 | \(M=83\cdot73^2\). Unique ramified obstruction, total folded length 1. |
| 29 | 43,83 | 1061 | Two-adic exponent 3 in one branch and \(R=2\). Contribution 4 before Fermat weighting. |
| 61 | 43,31 | 1845 | \(M=73^3\), first positive horizontal 73 contribution, length 1. |
| 66 | 43,83 | 1628 | The two 11-branches have exponents \(1,1\), split weight 4, whereas the rational exponent rule gives 3. |
| \(20q^2\) | 43,83 | 44698818 | \(M=73^5\cdot1027883,\ R=2\). Each kernel has horizontal length 2. |

No claim of independence is made concerning the underlying HY local theory, the regular model or the original source of the logarithm rows. In particular, matrix agreement cannot certify that the chosen \(q\)-adic splitting or the global rank assumptions apply.


## 4. The additional base case in the full 211-index range

[bounds.py](bounds.py) independently counts Hensel progressions before any ideal test, with one signed root of \(D\) modulo \(73^k\). For each power it counts representatives by the two floor divisions at the endpoints. It also checks the first two counts against every row of the C++ output. [bounds.log](bounds.log) has 12 base candidates for \(k=3\), including one more than the old 193-index calculation. For \(k=6\) only \((31,83),m=101,202\) at \(mq^2\) remain, both of exact exponent six. At \(k=7\) all counts are zero. There is no need to extrapolate a precision bound.

The extra base candidate is \((43,83),m=217,x=3529\), with \(M_x=100\cdot73^3\). Its 2 and 5 branches have exponents \((0,2)\), both relatively inert and hence allowed. This predicts horizontal length 1. The following check uses the ordinary modular polynomials on the unmarked line independently of HY and the sieve. The two Hilbert polynomials are received from level73/serre73_wave1/loops.out.

[Pure Python calculation](resultant217.py) and [result](resultant217.log). Work modulo \(73^{128}\). For \(l=7,31\), write \(j(t)=E_4(t)^3/\Delta(t)\), where \(1728\Delta=E_4^3-E_6^2\). Use the usual Tate description of the prime modular polynomial, whose roots are \(j(t^l)\) and the \(l\) series \(j(\zeta_l^i t^{1/l})\). This follows by listing the cyclic subgroups of \(\mathbf C^*/t^{\mathbf Z}\), the roots of unity and the lines generated by the indicated roots of \(t\). Symmetric coefficients are modular functions for the full group holomorphic off the cusp, hence polynomials in \(j\), with pole order at most \(l+1\). For the latter \(l\) roots, Newton sums of degree \(k\le l\) have coefficient of \(t^i\) equal to \(l[t^{li}]j(t)^k\). The sole negative-power term in these Newton sums is \(lt^{-1}\) at \(k=l\). Thus the monic polynomial of those roots has only a \(-t^{-1}\) pole in its constant term. Compute the nonnegative coefficients through degree \(l\) by Newton recursion, valid since \(l<73\). The needed source precision for \(tj(t)\) is through degree \(l^2+l\). Multiplication by \(Y-j(t^l)\) now determines all terms through degree zero. Triangular subtraction of powers of \(j\) determines every coefficient polynomial, and symmetry in the variables is tested. Polynomial convolution sometimes uses integer packing with a radix greater than the maximum possible convolution coefficient, so no digit carries are lost.

Put
\[
 A(Y)=\Phi_7(-884736000,Y),\qquad
 B(Y)=\operatorname{Norm}_{H_{-83}}\Phi_{31}(X,Y).
\]
Their degrees are 8 and 96. The norm is the determinant on the rank-three quotient by the monic class polynomial. Similarly the determinant of multiplication by \(B\) modulo \(A\) gives the resultant
\[
  \operatorname{Res}(A,B)\equiv65\cdot73^{127}\pmod{73^{128}}.
\]
The common factors modulo 73, with multiplicities in \(A,B\), are
\[
 (Y+17;1,19),\ (Y+64;1,17),\
 (Y^2+57Y+8;2,15),\ (Y^2+68Y+9;1,15).
\]
They exhaust \(A\). Therefore the matching count is \(19+17+2\cdot2\cdot15+2\cdot15=126\). Coprimality and duality move the 7-step to the other slot by the same argument as for the \(q\)-step. This gives \(H_{73}(217)=127-126=1\). Dropping either conjugate pair would spoil this check.
