# Serre uniformity and non-split Cartan curves

## Proof drafts and programs for levels 73 and 79

The [level 73 draft](replay/73/proof73/Proof73-complete.md) and [level 79 draft](replay/79/output/serre79_unconditional_review/README.md) give proposed CM-only classifications of five and seven rational points, respectively. They include arguments for uniqueness inside the residue discs and do not assume Wang's bound, BSD or GRH. See the [evidence map and second proof at 73](papers/73-79.md) and the [replay instructions](REPRODUCING.md#levels-73-and-79). The drafts are primarily AI-generated and await independent review. These two case studies leave the scope of the sixty-prime paper unchanged.

## Conditional reduction at sixty primes

**23 December 2026.** [The non-split Cartan case of Serre uniformity at the sixty primes between 37 and 367](papers/sixty-primes.pdf) · [TeX source](papers/tex/sixty/main.tex) · [Reproducible calculations](replay/sixty/README.md)

The new English working paper gives a conditional reduction at all 60 primes in the open interval. The first 35 levels involve 230 candidate CM centres. The next 14 use a degree-20 weight and four height bounds per level. The remaining 11 use fixed-prime diagonal comparisons. For primes at least 367, the paper explains the implication of Section 12 of [Wang v2](https://hexagonmath.org/2612.05154v2) via a quadratic twist.

**We do not claim a proof of strong Serre uniformity.** The arithmetic checks start from stated data and explicit mathematical assumptions. In particular, the complete marked fibres, height and rank inputs, and the transfer of bounds to new primes and weights require independent verification. The paper and its mathematical analysis were generated primarily by AI under Huimin Zheng's direction. No full human or formal verification is claimed.

The new calculation includes the seven discs at 79 and the six at 211. The earlier report below records the state before the new disc calculations. In particular the older note on a height gap at 211 concerns a different approach.

## Archived snapshot from 22 December

[中文说明](README.zh-CN.md) · [Two-level manuscript v2](papers/cartan-41-43-v2.pdf) · [Four-level manuscript v3](papers/cartan-41-43-47-53-v3.pdf) · [Reproduction guide](REPRODUCING.md)

**Research snapshot · 22 December 2026.** We study the rational points of $X_{\mathrm{ns}}^+(p)$ and the non-split Cartan case of Serre's uniformity problem over $\mathbf Q$. The working papers report CM-only classifications at eight prime levels. The later notes give a conditional computation at 73, a localization at 79, and a separate finite-interval investigation using height estimates.

**Strong Serre uniformity remains open in this project.** The results below have different scopes and verification histories. These are AI-assisted working manuscripts and computational records. No complete independent human review or formal verification is claimed.

## The question

For an elliptic curve $E/\mathbf Q$ without complex multiplication (CM), can the image of its action on $E[p]$ lie in the normalizer of a non-split Cartan subgroup for $p>37$? Such an image would give a rational point on $X_{\mathrm{ns}}^+(p)$. A classification showing that all rational points are CM excludes this case at that particular prime. The reduction from a full surjectivity statement uses additional subgroup results, as explained in the papers.

## Papers and evidence

The number in the last column is the number of rational CM points in the stated classification. Each link in the first column opens a paper or research note.

| Document | Levels | Genus, in order | CM points, in order |
|---|---|---|---|
| [v2 · two levels](papers/cartan-41-43-v2.pdf) | 41, 43 | 54, 60 | 8, 4 |
| [v3 · expanded and corrected](papers/cartan-41-43-47-53-v3.pdf) | 41, 43, 47, 53 | 54, 60, 73, 96 | 8, 4, 8, 6 |
| [Level 59](papers/cartan-level-59.pdf) | 59 | 121 | 9 |
| [Level 61](papers/cartan-level-61.pdf) | 61 | 131 | 6 |
| [Separation at 67](papers/cartan-separation-67.pdf) and [level 67](papers/cartan-level-67.pdf) | 67 | 160 | 4 |
| [Level 71](papers/cartan-level-71.pdf) | 71 | 181 | 8 |
| [Level 73 · conditional calculation](level73/serre73_wave3/README_zh.md) | 73 | 193 | 5 |

**Version history.** The first working version treated level 41 and located four residue discs at 43. [v2](papers/tex/v2/main.tex) supplies the within-disc argument at 43. For current use, read [v3](papers/tex/v3/main.tex). It revises the earlier arguments and adds 47 and 53. In particular the outer discriminant $-28$ at level 53 has $j=13\bmod107$. The old value 14 is kept in the replay only as a negative control. The later papers are supplements. The archived manuscript PDFs retain their original bylines and disclosures.

## What the computations do

1. **Locate complete modular points.** Modular units and Kummer descent give global constraints on local characters. We enumerate the elliptic curve together with its Cartan marking, including twists and cusp cases. Comparing only the $j$-invariant can merge distinct points.
2. **Match the bad fibre.** Formal-group coefficients and the geometry of a regular model identify compatible reductions at the level prime. Matching the component is needed for cancellation in local height differences.
3. **Exclude a second point in a disc.** Modular symbols and interval estimates for central derivatives supply rank evidence. Hecke translates of CM divisors give logarithm bases and mixed heights. Trace-zero combinations of correspondences, fixed divisors and differentials of the third kind yield local equations in quadratic Chabauty.
4. **Check the calculation from several directions.** The packages include alternative coordinates, scalar reconstructions, redundant height equations and negative controls. Some checks share theoretical inputs or underlying data.

At **73**, the two good primes are 293 and 439. The five candidate discriminants are $-7,-11,-28,-43,-163$. After choosing combinations that cancel the quadratic term, the first-order obstructions modulo 293 are respectively **52, 81, 242, 11, 80**. Dividing by the nonzero displacement before reducing also covers deeper points. See the [five-disc check](level73/serre73_wave3/check_final.py) and the [assumptions and calculations](level73/serre73_wave3/README_zh.md).

## Work still in progress

- **[Level 79](level79/README.md).** The tables at 317 and 1423 reduce 424,235 pairs to seven marked CM pairs using three character indices. The two centres with discriminants $-8$ and $-163$ share $j=75\bmod317$ but have different markings. The cyclic correspondences of degrees 12, 14 and 16 are promising common choices. Seven surviving pairs do not imply uniqueness in seven discs.
- **[Finite interval](interval/README.md).** The project records conditional exclusions for the 71 primes $223\le p<653$. The public extract checks the index at all 71, selected numerical assertions at 55, and only coverage at 16. The [earlier height screen](screen/README_zh.md) uses weighted modular relations, local pole estimates and archimedean bounds. These calculations depend on the stated height and local inputs. They do not reproduce every original finite-field enumeration.
- **[Level 211](notes/level211.md).** This case is unresolved. An erroneous progression of auxiliary primes invalidated the earlier stopping forecast. The corrected list and the remaining numerical gap are recorded separately.

## Reproduce a small check

With Python 3.12 and assertions enabled, run from the repository root.

~~~sh
python -B level73/serre73_wave3/check_final.py
python -B level79/check.py
python -B interval/verify.py --self-test
~~~

These checks use the standard library. For paper replays, see [instructions, dependencies and limitations](REPRODUCING.md). The [TeX sources](papers/tex/) are browsable, and the [archives](replay/) include the ancillary computations.

## Provenance and collaboration

The project used AI extensively for mathematics, programming, drafting and adversarial checks. The documents describe contributions from OpenAI Codex, Google Gemini and Anthropic Claude. Later computational work also used Kimi and DeepSeek. A successful replay is evidence about the supplied data and code. It cannot certify the geometric hypotheses of the proof. No priority claim is made here.

Independent checks, counterexamples and collaboration are welcome. Please open an issue with the prime, file, equation or command, and enough information to reproduce the discrepancy. In particular, checks of the bad-fibre calculations, CM multiplicities, height normalizations and completeness of the local tables would be valuable.
