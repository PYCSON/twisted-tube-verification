# Spectral rigidity at the minimum counting density of a rapidly twisted tube

**Puyi Sun** · 28 December 2026 · Preprint RC4 (0.1.0-rc.4) · **Not peer reviewed**

[Zenodo archive](https://zenodo.org/records/25706533) · [Read the paper (PDF)](waveguides.pdf) · [LaTeX source](waveguides.tex) · [Licences](LICENSE.md)

How much can changes in the direction of twisting reduce the number of Dirichlet eigenvalues below a given energy? The paper studies a rapidly twisted annular sector. It describes how attaining the minimum along a sequence constrains counts at lower frequencies, gives a sharp square-root stability estimate, and presents a two-layer cross-section where the rigidity fails.

## Citation

Sun, P. (2026). *Spectral rigidity at the minimum counting density of a rapidly twisted tube* (Version 0.1.0-rc.4) [Preprint]. Zenodo. [https://doi.org/10.5281/zenodo.25706533](https://doi.org/10.5281/zenodo.25706533)

Use the DOI above to cite the exact version. The [all-versions DOI](https://doi.org/10.5281/zenodo.25706532) identifies the work across revisions.

## Reproduce the computations

Download the repository and run the following command from its root.

```sh
python3 -I -B reproduce.py waveguides.tex
```

To rebuild the paper, run `pdflatex -no-shell-escape waveguides.tex` three times with a full TeX Live installation.

Use CPython 3.10 or later in ordinary mode with assertions enabled. The reference run used CPython 3.12.16. No dependencies outside the standard library and no network access are needed. Use LF line endings.

The runner compares SHA-256 digests, checks the fourteen finite parameter rows against the primary implementation, executes the checks in isolated subprocesses and compares their standard output with the logs under `expected/`. Stop on any nonzero exit, failed assertion or output mismatch. Do not run with -O. `rows.txt` is the exact 14-line excerpt of the finite part of Table 1. The analytic last row is handled separately in the paper.

## Which conclusions use the calculations?

| Script | Role and limits |
| --- | --- |
| verify.py | Primary finite inequalities in Sections 3, 5 and 6, plus scalar checks. The historical 100-interval test yields the weaker lower bound .007 in units of K-star. It does not establish the new shape assertion. |
| reference.py | Proposition 8.1. Reference threshold and a 20-cell upper trial, scaled by 100 million. The elementary strict gap K-star/4000 needs no script. |
| band2.py | Theorem 1.1, Section 8.3. Quadratic root enclosures, geometric series, three secants in squared frequency and the comparison of .598 with .600. Also bounds the three main ratios and re-evaluates the reference threshold via a cubic and a shorter tail. |
| profiles.py | Uses bisection and logarithm enclosures. Checks the numerical comparisons by a second route, with the same finite list and analytic tail estimates. Ratios and the interior advantage are scaled by ten million, secants by a million. |
| bernstein.py | Cross-check of the mixed difference in Proposition 5.1. Cubic control ratios, a different starting partition and allowance of 10^(-8). Counts include internal nodes. |
| other.py | Alternative finite enclosures for trial, height, slope and large-delay bounds. Uses helper functions from bernstein.py. |
| paths.py | Diagnostic on 120 seeded polygonal inputs and their reflections. |
| walks.py | Diagnostic on all 13-step unit walks at integer widths 2 to 6, including reversal of time. Crossing groups are tested on open wall cells. Orientation counts are not counts of distinct mathematical paths. |

The last two scripts are finite tests. They cannot certify any assertion about all paths. The enclosures also rely on the analytic proof connecting the spectral problem to the scalar estimates. Separate implementations do not constitute independent peer review.

## Research direction and verification

Puyi Sun directed the research and set its priorities. He made the behaviour of the counting function at lower frequencies along a minimizing sequence the central question. He called for tests of nonperiodic competitors and changes of cross-section, and required separate checks of the analytic arguments and the finite computations.

OpenAI ChatGPT and Codex were used in developing mathematical arguments, exploring counterexamples, preparing and testing verification code, comparing literature, and drafting and revising the manuscript. These uses included substantive mathematical work.

## Licences

The manuscript, including its LaTeX source, documentation, tables and reference outputs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original Python programs are licensed under the [MIT License](LICENSE-MIT.txt). Third-party material retains its own terms.
