# Third-kind normalization and a finite certificate at 293

We work at \(q=293\), always using \(dz/z\) as the *cusp* frame for \(M=K_X+C\) with \(C\) the reduced sum of the 36 cusps. Write \(f\) for the row of 228 sections with coefficients described in [jets/local293.md](../jets/local293.md), and B for the \(228\times193\) kernel matrix for the cuspidal residues. The logarithm basis is \(73 fB\), because \(Q_{\rm Tate}=z^{73}\). In particular a coordinate row y and the tangent row e in parameter \(j-j(y)\) determine the conversion scalar \(\rho\) by
\[
 e=73\rho\, yB .
\]
It is essential to include 73 when obtaining this scalar and to multiply an evaluated M-section in that frame by \(\rho\) only. The independently calculated tangent in the jet note fixes the scale.

## 1. Justification of the special-fibre calculation

Use an integral isotropic Hecke-stable splitting as in the main note. For an integral degree-zero rational divisor D away from the centre disc let \(N_0=\#J(\mathbf F_q)\), prime to q. There is a rational function \(\bar f\) on the reduced curve with divisor \(N_0\bar D\), because the multiple is trivial in the degree-zero Picard group. Lift the poles with sufficiently large multiplicity to a horizontal effective divisor A in the same discs so \(H^1(\mathcal O(\bar A))=0\). A lift of \(\bar f\) as a section of \(\mathcal O(A)\) gives a rational function f that is a unit at the centre and whose divisor has the indicated degree on each disc. For a constant choose \(f=1\). Now \(N_0D-\mathrm{div}(f)\) has degree zero on every geometric residue disc and misses the centre disc. Jaswal, arXiv:2611.25183v1, Proposition 2.6(a) and the proof of Lemma 2.8, imply on that disc
\[
 \bar\omega_D=N_0^{-1}d\log\bar f.
\]
This uses \(\Psi(df/f)=0\) in the normalization of the third kind. It works for ramified supports as well. In particular the right side is Cartier fixed. The normalizing condition is **not** a choice of an arbitrary differential with the right residues.

For any simple-pole differential defined over \(\mathbf F_q\) whose geometric residues lie in \(\mathbf F_q\), \(\mathcal C\eta-\eta\) is regular by the local Laurent formula for Cartier. On regular forms over the ground field \(\mathcal C=T_q\), since \(q\equiv1\bmod73\) in the Hecke expansion. It follows from \(\det(1-T_q)=195\) modulo q that there is a unique ground-field correction by a regular form making \(\eta\) Cartier fixed. This proves uniqueness of a normalized simple-pole form with prescribed residues. For intermediate nonzero-degree divisors A we balance their residues by \(-(\deg A)C/36\), and write \(\eta_A\) for that Cartier-fixed form. Existence for the particular A follows by the computations below. These maps are linear over the ground field. On the selected prime-to-q correspondences pullback and separable trace preserve simple poles and commute with Cartier. One can see the latter from the residue characterization
\(\mathrm{res}(g\mathcal C\eta)^q=\mathrm{res}(g^q\eta)\)
and trace compatibility of residues, and for pullback from the local formula on exact forms and logarithmic generators. Ramification indices here are tame. At a cusp the Hecke constant-term formula multiplies a common constant by the degree. Hence these operations preserve the balancing rule. The residues transported at noncusps are precisely the pullback followed by pushforward of the residue cycle, using the symmetric correspondence.

For a combination \(Z=\sum a_n C_n\) of exact trace zero, \(D_Z=\sum a_n(F_n-2C_n(y))\) has degree zero in characteristic zero. The balance of the individual differences is \(2t_n C/36\). In the combination it disappears. The computed sum of \(\eta_{F_n}-2C_n\eta_{[y]}\) therefore agrees on the centre disc with the required reduction of \(\omega_{D_Z}\). In particular the 15 separate entries are an extension of the linear functional on the trace kernel.

## 2. Verification of the raw residue forms

The verifier scripts/differentials.py takes proposed sections and identities from the wave 3 files, then tests them using freshly computed cusp products. It reads no published \(\nu\) to choose a correction. Here are the exact tests.

1. In \(H^0(M),H^0(2M),H^0(3M)\) the 228, 648, 1068 proposed products are linearly independent by 421, 841, 1261 coefficients at the first cusp. The dimensions equal the Riemann–Roch values since \(\deg M=420>2g-2\).
2. For two nonzero sections \(s,t\) in M the solutions \(U,V\in H^0(2M)\) to \(tU=sV\) identify by \(U/s=V/t\) with \(H^0(M+B_0)\), where \(B_0\) is the minimum of their zero divisors. This follows at each point by taking orders. The dimension is \(228+\deg B_0\). Testing the identity through 1261 coefficients is sufficient by the degree of \(3M\). For each of five single-centre forms the common zeros include the given point and the dimension is 229. For the shared pair the dimension is 424, and both vanish on exactly the exhibited 196 distinct geometric points counted once. No further common zeros or multiplicities are possible. In all cases s is nonzero at each cusp. The check includes solvability for V for each proposed U.
3. The five single forms have constant \(-1/36\) at every cusp. With only one other possible simple pole the residue theorem forces residue 1 there. For the four shared forms one needs more information. Normalize all 196 rows so \(f_0(P)=1\) in their chosen frames. Interpolate \(W=f_0\,\theta s-s\,\theta f_0\) at one cusp, \(\theta=z\,d/dz\). This denotes \(f_0^2d(s/f_0)\), a section of \(3M\). Its value is nonzero at each of the 196 points. Since s vanishes simply there, the residue of \(U/s\) is \(U(P)/W(P)\) in these frames. The script verifies equality without division in both components over \(\mathbf F_q[\iota]\), \(\iota^2=2\).
4. The four residue packets are \(F_2,F_5,F_{13}\) and
\(R=-(Y_{-20}+O_{-20})+2Y_{-31}\). Their degrees are 38, 78, 82, −70. The entire support is the union described in [Correspondences.md](Correspondences.md), including the three inner points of discriminant −31. All other residues there must vanish. The constant at every cusp is checked to be minus degree divided by 36. The identity \(F_{20}=T_2F_5+R\) is used before taking the reduced pole bound. These steps verify the raw forms even though the saved fixed-packet file only records one numerator for each form.

## 3. Cartier equations and point evaluation

Let a raw form have coefficients \(u_{b,j}\) at cusp b. For \(i=1,\ldots,6\) at each cusp and also \(i=7\) at cusp 11 let X and Y have the coefficient rows of \(fB\) in degrees i and \(qi\), respectively. We verify
\(Y=XT_q\) in 217 rows. Solve
\[
 (X-Y)c=(u_{b,qi}-u_{b,i})_{b,i}
\]
for all nine forms. Rank is 193 and all rows are checked. This suffices since the Cartier defect is regular, X is injective, and \(I-T_q\) is invertible. The corrected series are those of \(\eta+fBc\). Only \(1759\) terms are needed at 35 cusps and \(2052\) at cusp 11.

For \(\ell=2,5,13\) a prime step is
\[
 (T_\ell u)_{b,i}=u_{[b/\ell],\ell i}
     +\ell\,{\bf1}_{\ell\mid i} u_{[b\ell],i/\ell}.
\]
This follows by summing the \(\ell\) branches of the lattice with parameter \((\tau+r)/\ell\), taking r divisible by 73 to run through the classes modulo \(\ell\), and the remaining branch \(\ell\tau\). The differentials contribute factors \(1/\ell,\ell\), respectively. The first family transports the basis by \(\operatorname{diag}(\ell,1)\), acting on coefficients through \(1/\ell\) modulo 73 since scalar matrices belong to the level group. The other acts by \(\ell\). This argument uses only the Laurent expansion near the cusps and works also for these meromorphic forms. For 20 the program composes the prime steps as \(T_2^2T_5-3T_5\). It checks the constant terms and two separate pole-clearing certificates on all 36 cusps.

* For the pure images \(C_n\eta_{[y]}\) verify \(\lambda C_n\eta_{[y]}=U\) with \(\lambda(y)=1\), using the last coordinates indicated by distributed_cert.json. The difference is a section of \(2M+C_n(y)\), of degree at most 876. We check \(36\cdot25=900\) coefficients.
* For the full difference \(\eta_{F_n}-2C_n\eta_{[y]}\) the same test uses joined_cert.json with \(36\cdot34=1224\) coefficients. This exceeds \(840+164+36\), and even \(840+3\cdot78+76+6+36\) before the fixed-part cancellation.

In each case the section is zero by its number of zeros. Existence of the required denominator follows from its explicit certificate, even for the cyclic 20 operator, where \(\deg M-36=384<2g=386\) and the degree-only sufficient test fails. The evaluated value is \(\rho U(y)\) since \(\lambda(y)=1\). The scalar \(\rho\) is checked on all 193 coordinates. The results in logs/differentials.log are as follows.

|D|order|images divided by \(dj\)|full normalized values divided by \(dj\)|
|---|---|---|---|
|−7|5,13,20|229,59,244|57,272,242|
|−11|2,13,20|281,262,173|224,218,161|
|−28|2,5,20|173,162,123|201,63,143|
|−43|2,5,20|199,116,104|256,59,35|
|−163|2,5,20|240,107,265|54,106,114|

## 4. Arithmetic implementation

The C++ program scripts/tate.cpp implements the explicit weight-one formula of jets/local293.md §1 by exact convolution. It uses two auxiliary primes 998244353 and 1004535809, with powers of 3 of the checked orders, for cyclic transforms of lengths 4096 and 8192. Zero padding prevents wraparound. Only one representative of \(\pm v\) is summed before doubling, using the oddness of each weight-one form. A shell sum in each coefficient before restoration is bounded by \(148N\cdot292^2\) for N input terms, below the product of the auxiliary primes. Each recovered integer is checked against this bound and reduced modulo 293. Substituting \(v\mapsto av\) on the second label in the weight-one expansion at cusp a reuses the same transforms. The first 155 terms in all 228 coordinates at all 36 cusps agree with the independent packed-integer calculation. In the Python verifier, products are packed with 32-bit digits, with \(2052\cdot292^2<2^{32}\) for reduced inputs. Matrix elimination uses residues modulo 293 and exact integer row operations. The only data used for the final solve from this stage are the newly obtained values in evidence/nu.json.

