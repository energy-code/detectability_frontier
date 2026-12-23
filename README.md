# Detectability Frontier

Code for **"A Detectability Frontier for Excess-Relative-Rate Models of Rare Outcomes, with Application to Low-Dose Radiation Epidemiology"**
(A. Stein, *BMC Medical Research Methodology*, in press, https://doi.org/10.1186/s12874-026-03139-x).

The code reproduces the numerical results, tables, and figures in the main text of
the article. There are no input data files: the only data are published INWORKS
confidence intervals and mean dose, hard-coded in the scripts. The simulation in
Additional file 1 is published with the article, with its code.

A browser calculator for the frontier is at
**https://energy-code.github.io/detectability_frontier/** (see [Web calculator](#web-calculator)).

## Reproduce the paper

| Script | Reproduces |
|---|---|
| `detectability_frontier.py` | Tables 1–5, the in-text checks, Figure 2 |
| `floor_figure.R` | Figure 1 |

```bash
pip install numpy scipy matplotlib
python detectability_frontier.py
```

```r
install.packages(c("ggplot2", "geomtextpath", "scales"))
Rscript floor_figure.R
```

`detectability_frontier.py` prints Tables 1–5 and these in-text checks:

- the detectable effect at INWORKS' <20 mGy range against its published upper
  confidence limit;
- the <50 mGy range: significant but underpowered, its expected estimate given
  significance, and full-cohort power at the reference slope;
- the threshold bound of equation (6) for the hypothetical cohort of Section 3.5: the
  death-weighted dose standard deviation, the dose below which a threshold needs
  more deaths than the slope, and the multiple of deaths needed at 20 mGy.

It writes `detectability_frontier.png` (Figure 2) and two auxiliary figures not in
the article (`possibility_floor.png`, `inworks_calibration.png`).
`floor_figure.R` writes `floor_heatmap.png` (Figure 1).

Only these scripts are needed to reproduce the paper. The `web/`, `tools/` and
`.github/` folders hold the calculator and its tests, and can be ignored.

## Web calculator

The calculator answers two questions for any study that fits a linear
excess-relative-rate model to a rare outcome: how many people (or expected
outcome events) the study needs for a decisive result, and the smallest effect
or exposure it can detect. It solves the frontier `K² = N·p·Z_rms²·β²`
(equation 5), where `N·p` is the expected outcome events and `β·Z_rms` the effect
at the RMS exposure; the exposure unit cancels. Each answer is shown
with the paper's equation and the user's values substituted, and the frontier can be read from a lookup table, a
log-log chart, or an alignment nomogram. Four buttons load the paper's worked
examples (Tables 1–4).

The page runs in any browser with no server, install, or internet connection:
open `web/index.html` directly, or use the published copy above.

`web/frontier.js` ports the closed forms of `detectability_frontier.py` to
JavaScript in unit-free form. `tools/make_golden.py` writes reference values
from the Python to `web/golden.js`, and `web/test_frontier.js` checks the port
against them (`node web/test_frontier.js`); the page runs the same check on
load. After any change to `detectability_frontier.py`, run
`python tools/make_golden.py`; CI fails until `golden.js` is current and the
port matches. `web/vendor/` holds the STIX Two Text font (SIL Open Font
License 1.1) and KaTeX 0.16.9 (MIT), with their licenses.

## Repository layout

| Path | Contents |
|---|---|
| `detectability_frontier.py`, `floor_figure.R` | the paper's results and figures |
| `graphical_abstract.py` | the graphical abstract |
| `web/` | the browser calculator, published to GitHub Pages |
| `tools/make_golden.py` | writes the calculator's reference values from the Python |
| `.github/workflows/` | `web-check.yml` tests the calculator against the Python; `pages.yml` publishes `web/` (original repository only) |
| `CITATION.cff` | citation metadata |

## Method

Under the stratified Poisson linear excess-relative-rate (ERR) model
`rate = λ₀·(1 + βZ)`, the low-dose Fisher information for the slope is
`I(β) ≈ D·⟨Z²⟩` (expected deaths × death-weighted mean-square dose), so the
standard error is the Cramér–Rao bound `SE(β) = 1/√(D·⟨Z²⟩)`. A study returns a
decisive result (significant at one-sided `α` and powered at `1−η`) when
`MDE = (z_α + z_pow)·SE ≤ β`, giving the closed-form frontier
`(z_α + z_pow)² = N·p·Z_rms²·β²`. For a threshold at `τ` that produces the same
fitted slope, the same information bounds the deaths needed to tell it from a
linear response: `D_τ ≥ (4σ_D²/τ² − 1)·D_β`, where `σ_D` is the death-weighted
standard deviation of dose and `D_β` the deaths needed to detect the slope with
baselines estimated.

## Data

No new data are used. The calibration relies on published 90% confidence
intervals from the International Nuclear Workers Study (Richardson et al., *BMJ*
2023;382:e074520, Table C of the supplementary appendix). `β` is a free
parameter throughout, and no INWORKS conclusion is adopted.

## Citation

Please cite the article: Stein A. A Detectability Frontier for Excess-Relative-Rate
Models of Rare Outcomes, with Application to Low-Dose Radiation Epidemiology. BMC
Medical Research Methodology. In press. https://doi.org/10.1186/s12874-026-03139-x.

GitHub's "Cite this repository" button uses `CITATION.cff`.

## License

MIT. See [LICENSE.md](LICENSE.md).
