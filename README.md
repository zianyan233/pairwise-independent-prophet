# Sharper Bounds for Pairwise-Independent Prophet Inequalities

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24927837.svg)](https://doi.org/10.5281/zenodo.24927837)

**Yuanhongde Wang** · December 7, 2026 · cs.DS · [ORCID 0009-0002-0915-1481](https://orcid.org/0009-0002-0915-1481)

[Read the paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Verification transcript](scripts/results.txt) · [Build status](BUILD_STATUS.txt)

The gambler can accept one reward and competes against the expected maximum. The results sharpen two bounds in version 1 of *Price of Ignorance in Pairwise-Independent Prophet Inequalities*. Section 7 of that preprint mentions unpublished adversarial improvements. Comparisons here use its explicit bounds. [Abdallah and Wajc, v1](https://arxiv.org/abs/2612.01408v1)

| Setting | Result | Scope |
| --- | --- | --- |
| Adversarial order | Upper bound $3/(11-\sqrt{21})<0.467478$, improving $525/1109$ | Limit of a family with growing horizon |
| Seven arrivals | Optimal online value $1$, prophet value $55/26$, ratio $26/55$ | Attained by a 16-atom law and optimal for its marginals |
| Prophet secretary | Blind randomized threshold guarantees $530799/10^6$ | Every horizon, independent uniform order, including marginals with atoms |
| Three known-order arrivals | Blind and aware minimax ratios both equal $1/2$ | Lower bound by mixing two policies, upper bound by independent inputs |
| Four known-order arrivals | A finite ratio of $42/85$ and a family tending to $28/57$ | Upper bounds on the four-arrival optimum |

The exact all-horizon constants and the exact four-arrival constant remain open. Table 1 of the paper lists all 17 certified optima over pairwise-independent couplings of given marginal lists.

## Reproduce the exact computations

Run from the repository root with Python 3 and assertions enabled. The default verification uses the standard library and the bundled rational certificates.

~~~bash
mkdir -p .build
OPENBLAS_NUM_THREADS=1 python3 -B scripts/verify.py > .build/results.actual
diff -u scripts/results.txt .build/results.actual
~~~

The suite checks pair probabilities and optimal stopping values on the explicit finite laws, rational enclosures of the constants, a scan over collision sizes, and both branches of the random-order policy. For each LP it checks primal feasibility, dual feasibility and equality of the objectives. A separate routine reconstructs the marginals and the optimal stopping value from the certified joint law. [Certificates](scripts/lp_certificates.json) · [LP checker](scripts/certificates.py) · [Stopping recursion](scripts/stopping.py)

To replay only the LPs, run the following command. The optional `--regenerate` flag uses NumPy and SciPy's HiGHS solver to propose fresh certificates and replaces the JSON after exact checks pass. A solver may choose a different optimal law, changing the atom counts in its transcript.

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B scripts/certificates.py
~~~

## Check the Lean proofs

The project pins Lean 4.33.1 and the corresponding Mathlib revision. With Elan on the path, these commands fetch the dependencies and compiled Mathlib cache for a standalone checkout, check the source, and compare its axiom report.

~~~bash
export PATH="$HOME/.elan/bin:$PATH"
lake exe cache get
mkdir -p .build
lake env lean lean/PairwiseProphet.lean > .build/lean.actual
diff -u lean/verification.log .build/lean.actual
~~~

The preinstalled Mathlib environment on the build host supports this equivalent command from the repository root.

~~~bash
PATH="$HOME/.elan/bin:$PATH" lake --dir "$HOME/open-math-agents/.oma/formal-conjectures" env lean lean/PairwiseProphet.lean
~~~

Lean checks the limiting mixture calculation, the quadratic and rational enclosure of the upper bound, the seven- and four-arrival arithmetic, the three-arrival pointwise and limiting inequalities, and bounds on both logarithmic threshold costs. The probability arguments are in the manuscript. [Lean source](lean/PairwiseProphet.lean) · [Axiom report](lean/verification.log)

## Build the paper

~~~bash
cd paper && pdflatex -halt-on-error main.tex && bibtex main && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error main.tex
~~~

The distribution includes the generated bibliography and cross-reference file so the first pass already resolves citations and references. The build regenerates both from the manuscript and bibliography database.

## Citation and licenses

Cite Yuanhongde Wang, *Sharper Bounds for Pairwise-Independent Prophet Inequalities*, preprint, December 2026, [https://doi.org/10.5281/zenodo.24927837](https://doi.org/10.5281/zenodo.24927837). [Citation metadata](CITATION.cff) · [Zenodo metadata](.zenodo.json)

The manuscript and its source are © 2026 Yuanhongde Wang, licensed under CC BY 4.0. The software, certificates and accompanying repository documentation use the MIT License. [Paper license](paper/LICENSE) · [MIT License](LICENSE)
