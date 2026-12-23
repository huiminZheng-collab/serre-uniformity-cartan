# How to check the snapshot

## Sixty-prime working paper

See [the six standard-library checks and the optional 283 example](replay/sixty/README.md). These calculations are separate from the older interval extract. To compile the new paper, run pdfLaTeX three times on `main.tex` in `papers/tex/sixty`, keeping the nine TeX files together.

## Earlier archive

The repository contains frozen paper archives, source files for reading, selected finite computations and some exploratory work. The quickest way to check the release is to use a fresh checkout. Run each command below from the repository root. Use a short writable temporary path on Windows. Python assertions must remain enabled.

## Quick checks

Use Python 3.12. The commands in this group use the standard library.

~~~sh
python -B tools/check_files.py
python -B level73/serre73_wave1/check73.py
python -B level73/serre73_wave3/alt5/cross5.py
python -B level73/serre73_wave3/check_final.py
python -B level79/check.py
python -B interval/verify.py --self-test
~~~

The first checks the released files against [SHA256SUMS.txt](SHA256SUMS.txt). The level 73 checks use saved inputs and include the zero value of the reduced disc parameter. The [79 check](level79/README.md) tests selected finite calculations. The [interval check](interval/README.md) also exercises four rejection cases. A successful check does not prove a general uniformity theorem.

## Paper archives

The [replay wrapper](tools/replay.py) unpacks a fresh temporary copy for each run. Several legacy verifiers write intermediate files, so avoid running them on an irreplaceable working copy. For the default replays use 64-bit Python 3.12, python-flint 0.9.0 and NumPy 2.2.0. PARI/GP 2.15.5 and PowerShell with C# support are used in longer regeneration stages. Refer to the included guides before attempting those. Run the scripts in a trusted environment after inspecting them.

~~~sh
python -m pip install python-flint==0.9.0 numpy==2.2.0
~~~

| Input archive | Command from this checkout | What to look for |
|---|---|---|
| [v2](replay/cartan-41-43-v2-source.zip) | `python -B tools/replay.py v2` | The level 41 certificate and all four discs at 43 |
| [v3](replay/cartan-41-43-47-53-v3-source.zip) | `python -B tools/replay.py v3` | Four-level replay and comparisons with the typeset rows |
| [59](replay/cartan-level-59-replay.zip) | `python -B tools/replay.py 59` | Nine discs |
| [61](replay/cartan-level-61-replay.zip) | `python -B tools/replay.py 61` | Six discs |
| [67, separation](replay/cartan-separation-67-replay.zip) | `python -B tools/replay.py 67-separation` | Separation and localization |
| [67, closure](replay/cartan-level-67-replay.zip) | `python -B tools/replay.py 67` | Four discs |
| [71](replay/cartan-level-71-replay.zip) | `python -B tools/replay.py 71` | Eight discs |

The [level 59 postscript](replay/level59-diagonal-postscript.zip) provides an additional diagonal check. Extract it alongside a fresh copy of the level 59 archive and follow the enclosed note. The level 71 package replaces one machine-specific log path in codex71_inner/checks.out with a relative path and updates the corresponding INPUT_SHA256 entry. The numerical values and paper PDFs are unchanged. The original manuscript TeX is also available in [papers/tex](papers/tex/). For compilation with ancillary inputs use the full archive.

## Further experiments

- **73.** The three directories are chronological. The [third notebook](level73/serre73_wave3/README_zh.md) specifies the final test and dependencies. The first two describe intermediate states. For a deeper run, regenerate the 36 cusp-expansion caches with `python -B level73/serre73_wave3/third_audit/plans.py` in a disposable checkout. These large, derived binary files are omitted. The quick checks do not need them. The notebooks use repository-relative references. Their manifests were refreshed after path normalization.
- **79.** See [the dedicated guide](level79/README.md). The outer packet at discriminant −48 is an experimental reconstruction. A basis change is a useful consistency check, but the conjugation and normalization require independent review before using it to close a disc.
- **Height screen.** `python -B screen/test_prime.py --scan --bits 256` runs an earlier sufficient criterion. It passes 41 of the 46 inputs, namely the primes from 397 through 647. An OPEN line reports a limitation of that criterion. The broader interval record uses additional tests and assumptions. [Method notes in Chinese](screen/README_zh.md).
- **211.** See [the correction](notes/level211.md). No failed stopping estimate has been used to extend the interval.

## Inputs and sources

The manuscript bibliographies and local notes specify the mathematical inputs. Useful entry points include [the v3 bibliography](papers/tex/v3/biblio.tex), [the level 71 criterion](papers/tex/71/criterion.tex), [HLLMP on equationless quadratic Chabauty](https://arxiv.org/abs/2608.10919) and [Jaswal on CM heights](https://arxiv.org/abs/2611.25183). The separate height screen adapts arguments from [Wang, version 1](https://hexagonmath.org/2612.05154v1) and uses the [spectral height manuscript at the recorded commit](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L16272-L16394). No verification of another release is being attributed to this repository.
