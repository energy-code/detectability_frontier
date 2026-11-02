# Detectability Frontier

Code for **"A Detectability Frontier for Excess-Relative-Rate Models of Rare Outcomes, with Application to Low-Dose Radiation Epidemiology"** (A. Stein).

The code reproduces the numerical results, tables, and figures in the main text of
the article. There are no input data files: the only data are published INWORKS
confidence intervals and mean dose, hard-coded in the scripts. The scripts for the
simulation in Additional file 1 are available from the author on reasonable request.

| Script | Reproduces |
|---|---|
| `detectability_frontier.py` | Tables 1–5, the in-text checks, Figure 2 |
| `floor_figure.R` | Figure 1 |

## Run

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
- the threshold bound of equation (6) for INWORKS: the death-weighted dose
  standard deviation, the dose below which a threshold needs more deaths than the
  slope, and the multiple of deaths needed at 20 mGy.

It writes `detectability_frontier.png` (Figure 2) and two auxiliary figures not in
the article (`possibility_floor.png`, `inworks_calibration.png`).
`floor_figure.R` writes `floor_heatmap.png` (Figure 1).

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
standard deviation of dose and `D_β` the deaths needed to detect the slope.

## Data

No new data are used. The calibration relies on published 90% confidence
intervals from the International Nuclear Workers Study (Richardson et al., *BMJ*
2023;382:e074520, Table C of the supplementary appendix). `β` is a free
parameter throughout, and no INWORKS conclusion is adopted.

## License

MIT. See [LICENSE.md](LICENSE.md).
