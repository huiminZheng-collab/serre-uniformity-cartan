# Evidence and replay guide

Read [Proof73.md](Proof73.md) for the argument, [Proof73-complete.md](Proof73-complete.md) for the combined text, and [Conclusion-zh.md](Conclusion-zh.md) for the Chinese report. Every path below is relative to the proof73 directory. The proof is computer-assisted. Its mathematical trust boundary is the cited literature, the standard foundations identified in the notes, and the correctness of the arithmetic verifiers and their ordinary software stack. The work has no independent peer review or proof-assistant certification.

## Provenance and replay

The repository [huiminZheng-collab/serre-uniformity-cartan](https://github.com/huiminZheng-collab/serre-uniformity-cartan/tree/e713c3ff48163c4f59357b260868720b4204297b) was consulted read-only. The requested commit is e713c3ff48163c4f59357b260868720b4204297b. Its root tree is 80c572967f6f61893266aa5a4cdba9d90d5b9b4c. See logs/revision.txt. The selective checkout under evidence/source includes level73, papers/tex/61, papers/tex/71 and the specific comparison files at 79. An unmaterialized path in the partial clone is irrelevant to the verifier. Source scripts are treated as research material. The offline driver checks HEAD and diffs of the relevant paths and runs the new verifiers outside the source tree.

Use a 64-bit little-endian Linux environment. The saved run used Python 3.12.14 with NumPy 2.3.5 and SymPy 1.14.0, g++ 14.2.0 with C++17 and GMP including its C++ bindings, Bash, Git and GNU coreutils. Python and C++ assertions are essential. Neither GP nor Sage is needed. The full driver rebuilds compiled products in this directory. Run in a writable copy of this directory if retaining the delivery snapshot. These are the commands from its root.

~~~sh
sha256sum -c checksums.sha256
sha256sum -c logs/source.sha256
(cd rank && sha256sum -c logs/manifest.sha256)
(cd height && sha256sum -c evidence.sha256)
(cd jets && sha256sum -c evidence.sha256)
bash replay.sh 73
bash replay.sh 79
~~~

The 73 run finishes with **PASS complete 73 replay**. The 79 run is separate and checks localization only. The three partial modes **local**, **residues** and **final** in replay.sh allow selective repetition. The latter two use dependencies already built by the full run. Mathematical checks use exact identities, finite field arithmetic or rigorously directed enclosures. In a few large array operations binary64 carries integers exactly within the bounds in the respective notes. The independent finite field searches are seeded or verify the resulting witnesses directly. No probability estimate certifies a result. The digests describe the saved snapshot. Elapsed times in log files, compressed archives and build products can change on rerun. Digest agreement is an integrity check only.

For a fast independent arithmetic check run **python3 -B scripts/short_check.py**. Only the standard library is needed. It verifies primality by trial division, recomputes the counterexample at k=2 by ordinary power-series inversion and direct negative powering, enumerates the 79 elliptic fibre, and tests all 17 pairing conditions and five affine systems from evidence/tables.txt and evidence/reconstructed.json. See [short_check.log](logs/short_check.log). The last two steps use saved summaries. The full verifier reconstructs those inputs. To rebuild the collected English note run **python3 -B scripts/bundle.py**.

## Dependency map

**Derived** means the argument is given here and the finite computation has been run. A **witness** is an input selected by the original investigators whose defining identities, rank, or uniqueness are checked. A **comparison** is an agreement test against their answer. A computation can have both witnesses and comparisons. A **citation** is a mathematical input, subject to the conditions listed below. The **open** items concern transfer or external validation.

| Question | Derivation and computational entry points | Decisive output and status |
|---|---|---|
| Real units and full coarse reductions | [Localization](notes/Localization.md) A–C, scripts/tables.cpp, scripts/locate.py | Derived from torsion and cusp calculations in evidence/tables.txt, logs/tables.log, logs/locate.log. The two wave 1 tables are comparisons. The 21,352 symbols agree. |
| Bad component and normalization | [Localization](notes/Localization.md) D, [Parameters](notes/Parameters.md), scripts/locate.py | Derived for all 146 parameters and six exponents in evidence/raw_gamma.json. Comparison to wave 1 bad73.json after correcting its scale. No absolute local pairing assumption. |
| CM centres, lifts, loops and fixed cycles | [CM](height/CM.md), [PHI](rank/PHI.md) §2, [Correspondences](notes/Correspondences.md) §2 | height/cm.py and height/modular.py give class.json, modular.json and modular.log. Second enclosures in rank/logs/classes.json. The 13 essential discriminants and 26-discriminant enlarged test overlap. The marked fixed cycles use the independent Hecke traces. |
| Rational module and rank | [RANK](rank/RANK.md), rank/manin.py, operators.cpp, check.py, derivative.py | Derived symbols and operators, rank/logs/manin.out, check.out, derivative.out and derivative-bounds.json. Polynomial coefficients from wave 1 rank are witnesses for exact equations on the entire cyclic block. rank/archived.py checks the original ambient matrices separately. |
| Classical polynomial and power sums | [PHI](rank/PHI.md) §§1,3, rank/laurent.cpp, rank/phi.py, jets/check_phi.py | The wave 2 logs/phi.json and phi_rat.json are polynomial witnesses. Exact Laurent and symmetry checks in rank/logs/laurent.out, weights.json, phi.out and jets/phi.log. The lifts and translated coefficients are verified independently. |
| Identification of the projective points | [Correspondences](notes/Correspondences.md) §1, [jets](jets/local293.md) §§1–4, scripts/marks.py | Given packet rows and basis choices are witnesses. Verified embedding, degree-seven chart, rational maps on the torsion basis and new comparisons against full symbols in jets/quadrics.log, chart.log, maps.json and logs/marks.log. For −44 and −80 the proof uses the labelled 2-isogeny identity, independent of their direct labels. |
| Geometric Hecke rows and logarithms | jets/rerun.sh, scripts/tate.cpp, [jets](jets/local293.md) §§5–7 and appendix | Two cusp calculations, jets/compare.log. All 211 operators checked in jets/all_hecke.log. Actual degree-294 expansions rebuilt in jets/jets.py, with results in jets/jets2.log, traced.npz, verified_logs.json and bridge.log. These checks discharge the Hecke and logarithm assumptions of height/HEIGHT.md §7. |
| Intersections and height matrix | [HEIGHT](height/HEIGHT.md), [table formats](height/README.md), height/run.sh | Independent CM counts in height/horizontal.tsv, invariant.json, mixed.tsv and vertical.log. Operator and log witnesses verified in the preceding rows. Three solutions in beta.log, output beta-recovered.json. Original h*.out, moments.json and beta.json are comparisons. These calculations discharge the mixed-height assumptions in jets/local293.md §7. |
| Residues, Cartier, images | [ThirdKind](notes/ThirdKind.md), scripts/tate.cpp, scripts/differentials.py | Wave 2 and 3 basis lists, raw sections and clearing equations including distributed_cert.json and joined_cert.json are witnesses. Fresh 36-cusp expansions, ranks, residues, corrections and values in logs/cusp*.bin, logs/tate.log, logs/differentials.log and evidence/nu.json. |
| Height identity and every depth | [Correspondences](notes/Correspondences.md) §3 and [Proof73](Proof73.md) §§3–4, scripts/finish.py | Derived from traced.npz, beta-recovered.json, the checked operators and nu.json. evidence/reconstructed.json and logs/finish.log. The original five.json is compared in this solver only after solving all systems. The independently found vectors have opposite signs to the displayed ones, with equal norms. |
| Transfer to 79 | [Transfer79](notes/Transfer79.md), scripts/build79.py, cm79.py and locate79.py | Derived tables and localization in evidence/good79.txt, gamma79.json, logs/cm79.log, good79.log and locate79.log. The comparison data at 79 are inputs/local79/table317.txt and sieve/psi5_{317,1423}.txt. No 79 uniqueness assertion. |

For the consolidated execution see logs/full73.log, logs/progress-*.log and the stage-specific logs above. The empty jets progress file is expected because jets/rerun.sh redirects individual checks. The first development build for 79 had a wrong exponent in modular inversion and immediately failed its nonzero-shell assertion. Its obsolete executable, error log and empty table are isolated in logs/early79. The actual generator uses inversion exponent 77 at 79. The corrected output filenames begin with good79.

## Original texts and scope of reliance

The listed statements and relevant context were inspected in copies of the original texts. Standard general facts of modular curves, complex multiplication, homology, elliptic formal groups, Picard varieties, the theory of newforms and intersection theory are named where used. There is no claim to have inspected all their historical sources or proved results cited by the following works.

| Saved source | Input and conditions |
|---|---|
| [J. C. Miller, 1407.2373v1](evidence/Miller.pdf) | Theorem 1.1. Both 73 and 79 are prime conductors in the unconditional range. No GRH step. |
| [B. Edixhoven and P. Parent, Doc. Math. 29 (2024)](height/EP.pdf) | Theorem 3.4, Figure 6, prime at least 13. Use the branch 1 modulo 12 at 73 and 7 modulo 12 at 79. The journal numbering differs from some earlier citations. |
| [S. Hashimoto, G. M. Lido, D. Lombardo, N. Mascot and P. Parent, 2608.10919v2](height/HLLMP.pdf) | §5.1, Propositions 5.2.1 and 5.2.9, Corollary 5.2.10, §5.4 Table 1. All six arms at 73 are nonexceptional. See [Parameters](notes/Parameters.md) for a second parameter argument and the correction to the printed elliptic ramification multiplicity needed at 79. |
| [N. Dogra and S. Le Fourn, 1906.08751v3](rank/sources/Dogra.pdf) | §4.1 (21) for background and Appendix Proposition 7.1 for each normalized new weight-two eigenform of trivial character and Fricke sign plus at odd level \(73^2\) with nonzero central derivative. The equivariant isogeny is proved here. Chen was not independently read. |
| [M. Jaswal, 2611.25183v1](height/Jaswal.pdf) | §§2–3, Lemmas 2.1–2.2, Proposition 2.6, Lemma 2.8 and equation (3.2). Integral isotropic splitting, conditions (M),(B), discwise degree and support checked as required. §5 supplies the weight-one construction, adapted and checked here at 73. Theorem 1.3(a) for \(v\ne73\) with prime-to-73 index, pairwise coprime fundamental negative discriminants and inert level. Lemmas 12.2, 12.4 for unmarked counts at 73. No use of Theorem 1.3(b) at 73 or transfer of the level-121 numerical results. |
| [B. Howard and T. Yang, 1202.6410](height/HY.pdf) | §2, especially Proposition 2.18, Theorem 2.21, Lemmas 2.23–2.24, underlying oriented counts and deformation lengths for coprime fundamental discriminants. The conversion to the x-sum uses Jaswal. |

**Open scope.** No further numerical or geometric lemma specific to 73 is left as a conjectural premise of this argument. The conclusion depends on the stated mathematical inputs, in particular the cited preprint results, and the correctness of the verifiers. External review of those dependencies and of this proof remains appropriate. At 79 only the complete localization and transferable cancellation have been obtained here. The 73 length formula fails on the exceptional component. No uniformity statement over other levels follows.

