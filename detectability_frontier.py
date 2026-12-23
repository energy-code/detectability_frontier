#!/usr/bin/env python
"""
A Detectability Frontier for Excess-Relative-Rate Models of Rare Outcomes
=========================================================================
Reproduces every main-text numerical result, table, and Figure 2 of
"A Detectability Frontier for Excess-Relative-Rate Models of Rare Outcomes,
with Application to Low-Dose Radiation Epidemiology" (A. Stein).

Run:
    python detectability_frontier.py

Outputs (to the working directory):
    - console tables: INWORKS calibration (Table 1), detectability frontier (Table 2),
      minimum detectable dose / possibility floor (Table 3), bounded consequences
      (Table 4), parameter sensitivity (Table 5), and the in-text checks;
    - figures: detectability_frontier.png/.pdf, possibility_floor.png,
      inworks_calibration.png.

Requires: numpy, scipy, matplotlib. No data files.
"""
import numpy as np
from scipy import stats

# --- conventions ------------------------------------------------------------
ALPHA_1SIDED, POWER = 0.05, 0.80
K = stats.norm.ppf(1 - ALPHA_1SIDED) + stats.norm.ppf(POWER)
P_BASE = 0.20              # baseline lifetime solid-cancer mortality
LIFETIME_YEARS = 70
N_US, N_WORLD = 3.35e8, 8.0e9
N_COHORT_LO, N_COHORT_HI = 1e5, 1e6   # 10-mile nuclear-plant cohort band
BETA_LNT = 0.5            # nominal LNT-scale ERR per Gy (reference magnitude only)
FIG2_LABEL_MGY = {0.1: 15.0, 0.5: 5.0, 1.0: 0.8, 5.0: 0.15}   # where each Fig 2 curve is labelled
Z95 = stats.norm.ppf(0.95)
INWORKS_MEAN_DOSE_MGY = 20.9   # published mean cumulative colon dose

# INWORKS restricted-range results (Richardson et al., BMJ 2023, suppl. Table C):
# (label, deaths D, ERR/Gy, lower 90% CL, upper 90% CL)
INWORKS_ROWS = [
    ("Full",     28089, 0.52,  0.27, 0.77),
    ("<400 mGy", 27960, 0.63,  0.34, 0.92),
    ("<200 mGy", 27429, 0.97,  0.55, 1.39),
    ("<100 mGy", 26283, 1.12,  0.45, 1.80),
    ("<50 mGy",  24518, 1.38,  0.20, 2.60),
    ("<20 mGy",  21293, 1.30, -1.33, 4.06),
]

# --- closed forms (Zrms in Gy unless noted) ---------------------------------
def sci(x):                   return f"{x:.3g}".replace("e+0", "e").replace("e+", "e")
def n_required(zrms, beta):   return (K / (zrms * beta)) ** 2 / P_BASE
def min_dose_mGy(N, beta):    return 1e3 * K / (beta * np.sqrt(N * P_BASE))
def max_hidden_rate(N):       return K / np.sqrt(N * P_BASE)
def K_of(alpha, power):       return stats.norm.ppf(1 - alpha) + stats.norm.ppf(power)
def floor_mGy(beta, N, p, Kv):return 1e3 * Kv / (beta * np.sqrt(N * p))

def se_from_ci(lo, hi):       return (hi - lo) / (2 * Z95)
def zrms_from_ci(D, lo, hi):  return 1.0 / (se_from_ci(lo, hi) * np.sqrt(D))   # Gy


# === Table 1: INWORKS calibration ===========================================
def table1_calibration():
    print("TABLE 1  INWORKS calibration (recover Zrms from published 90% CIs)")
    print(f"{'Range':<10}{'Deaths':>8}{'ERR':>6}{'SE':>8}{'Zrms(mGy)':>11}{'%deaths':>9}")
    full = INWORKS_ROWS[0][1]
    for label, D, err, lo, hi in INWORKS_ROWS:
        se = se_from_ci(lo, hi)
        zrms = zrms_from_ci(D, lo, hi) * 1e3
        print(f"{label:<10}{D:>8d}{err:>6.2f}{se:>8.3f}{zrms:>11.1f}{100*D/full:>8.1f}%")
    print()


# === Table 2: detectability frontier (people required)=========================
def table2_frontier():
    doses = [0.07, 0.2, 0.7, 3.5, 20.0, 100.0]
    betas = [0.1, 0.5, 1.0, 5.0]
    print("TABLE 2  Detectability frontier: people required (rows = mGy, cols = beta/Gy)")
    print(f"{'dose\\beta':<10}" + "".join(f"{b:>12g}" for b in betas))
    for d in doses:
        print(f"{d:<10g}" + "".join(f"{n_required(d*1e-3, b):>12.2g}" for b in betas))
    print()


# === Table 3: minimum detectable RMS dose by effect x study size ===========
def table3_floor():
    betas = [0.1, 0.5, 1.0, 5.0]
    sizes = [("1e5", 1e5), ("1e6", 1e6), ("US", N_US), ("World", N_WORLD)]
    print("TABLE 3  Min detectable RMS dose (mGy): rows = beta/Gy, cols = study size")
    print(f"{'beta':<8}" + "".join(f"{lab:>12}" for lab, _ in sizes))
    for b in betas:
        print(f"{b:<8g}" + "".join(f"{min_dose_mGy(N, b):>12.3g}" for _, N in sizes))
    print()


# === Table 4: bounded consequences =========================================
def table4_consequences():
    sizes = [1e5, 3e5, 1e6, 3e7, N_US, N_WORLD]
    print("TABLE 4  Bounded consequences (largest undetectable effect by study size)")
    print(f"{'N':>12}{'maxRate':>10}{'deaths/M/yr':>14}{'ind.risk':>12}")
    for N in sizes:
        r = max_hidden_rate(N)
        deaths_per_M_yr = r * (P_BASE / LIFETIME_YEARS) * 1e6
        ind_risk = r * P_BASE
        print(f"{N:>12.2g}{100*r:>9.3g}%{deaths_per_M_yr:>14.3g}{ind_risk:>12.2g}")
    print()


# === Table 5: sensitivity of the US-ceiling LNT floor to p and K ===========
def table5_sensitivity():
    base = floor_mGy(BETA_LNT, N_US, 0.20, K)
    print(f"TABLE 5  US-ceiling LNT-scale floor sensitivity (base {base:.3f} mGy)")
    rows = [
        ("p = 0.10",                0.10, K),
        ("p = 0.20 (base)",         0.20, K),
        ("p = 0.30",                0.30, K),
        ("power 0.70",              0.20, K_of(0.05, 0.70)),
        ("two-sided 0.05",          0.20, K_of(0.025, 0.80)),
        ("power 0.95",              0.20, K_of(0.05, 0.95)),
        ("alpha 0.01, power 0.95",  0.20, K_of(0.01, 0.95)),
        ("joint worst case",        0.10, K_of(0.01, 0.95)),
    ]
    for lab, p, Kv in rows:
        f = floor_mGy(BETA_LNT, N_US, p, Kv)
        print(f"  {lab:<24}{f:>8.2f} mGy   x{f/base:>5.2f}")
    print()


# === significance != power (INWORKS <50 mGy stratum) ======================
def check_significance_vs_power():
    D, ERR, lo, hi = 24518, 1.38, 0.20, 2.60
    se = se_from_ci(lo, hi)
    mde = K * se
    power_at_lnt = stats.norm.cdf(BETA_LNT / se - Z95)
    print("INWORKS <50 mGy: statistically significant yet underpowered")
    print(f"  ERR={ERR}/Gy (90% CI {lo}-{hi}); SE={se:.3f}/Gy; "
          f"MDE(80% power)={mde:.2f}/Gy ({mde/BETA_LNT:.1f}x LNT slope); "
          f"power at beta=0.5: {power_at_lnt:.2f}")
    # expected estimate given significance (Gelman & Carlin 2014)
    theta = BETA_LNT / se
    e_sig = BETA_LNT + se * stats.norm.pdf(Z95 - theta) / (1 - stats.norm.cdf(Z95 - theta))
    print(f"  E[beta_hat | significant] at beta=0.5: {e_sig:.2f}/Gy "
          f"({e_sig/BETA_LNT:.1f}x exaggeration; published {ERR}/Gy)")
    _, _, _, flo, fhi = INWORKS_ROWS[0]
    full_power = stats.norm.cdf(BETA_LNT / se_from_ci(flo, fhi) - Z95)
    print(f"  full cohort, power at beta=0.5: {full_power:.2f}")
    print()


# === threshold vs linear: equation (6), hypothetical cohort of Section 3.5 ======
def check_threshold_bound(tau_mGy=20.0):
    """Deaths to resolve a threshold at tau, as a multiple of those to detect the slope:
    at least 4 sigma_D^2 / tau^2 - 1. Hypothetical cohort (Section 3.5): death-weighted
    doses with mean 20.9 mGy (INWORKS published mean) and RMS equal to the Table 1 full-cohort
    Zrms. The two INWORKS summaries are weighted differently; the cohort is illustrative."""
    _, D, _, lo, hi = INWORKS_ROWS[0]
    zrms = round(1e3 * zrms_from_ci(D, lo, hi), 1)
    sd = np.sqrt(zrms ** 2 - INWORKS_MEAN_DOSE_MGY ** 2)
    print(f"Hypothetical cohort (Section 3.5) threshold bound: sigma_D = {sd:.1f} mGy, sqrt(2) sigma_D = {np.sqrt(2) * sd:.0f} mGy; "
          f"at {tau_mGy:.0f} mGy, D_tau >= {4 * sd ** 2 / tau_mGy ** 2 - 1:.1f} x D_beta")
    print()


# === MDE = published upper CL at <20 mGy ==================================
def check_mde_vs_upper_cl():
    D, lo, hi = 21293, -1.33, 4.06
    se = se_from_ci(lo, hi)
    mde = K * se
    print(f"INWORKS <20 mGy: SE={se:.3f}/Gy, MDE=K*SE={mde:.2f}/Gy "
          f"(= published upper 90% CL {hi}/Gy; ~{mde/BETA_LNT:.0f}x LNT slope)")
    print()


# === Figures ===============================================================
def figures():
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams["pdf.fonttype"] = 42   # TrueType, not Type 3
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator, NullFormatter
    betas = [0.1, 0.5, 1.0, 5.0]

    # Fig 2: detectability frontier, dose vs N, each curve labelled on the line
    doses = np.logspace(np.log10(0.02), np.log10(200), 400) * 1e-3   # Gy
    fig, ax = plt.subplots(figsize=(8, 6))
    labels = []
    for b in betas:
        line, = ax.plot(doses * 1e3, n_required(doses, b), lw=2)
        x = FIG2_LABEL_MGY[b]
        p0, p1 = (x / 1.6, n_required(x / 1.6e3, b)), (x * 1.6, n_required(x * 1.6 / 1e3, b))
        t = ax.text(x, n_required(x / 1e3, b), rf"$\beta$ = {b:g} Gy$^{{-1}}$", color=line.get_color(),
                    fontsize=9.5, ha="center", va="center", rotation_mode="anchor", zorder=4,
                    bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
        labels.append((t, p0, p1))
    ax.axhline(N_US, ls="--", color="grey", lw=1.2)
    ax.axhline(N_WORLD, ls="--", color="black", lw=1.2)
    ax.text(180, N_US * 1.4, f"US population ({sci(N_US)})", fontsize=8, color="grey", ha="right")
    ax.text(180, N_WORLD * 1.4, f"world population ({sci(N_WORLD)})", fontsize=8, color="black", ha="right")
    ax.axhspan(N_COHORT_LO, N_COHORT_HI, color="tab:orange", alpha=0.12)
    ax.text(0.025, np.sqrt(N_COHORT_LO * N_COHORT_HI),
            f"typical 10-mile NPP cohort ({sci(N_COHORT_LO)}-{sci(N_COHORT_HI)})", fontsize=8, color="tab:orange")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("RMS cumulative dose (mGy)")
    ax.set_ylabel("People required for a decisive result")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(LogLocator(base=10.0, subs=(1.0,), numticks=20))
        axis.set_minor_locator(LogLocator(base=10.0, subs=tuple(range(2, 10)), numticks=80))
        axis.set_minor_formatter(NullFormatter())
    ax.grid(which="major", ls="-", lw=0.7, alpha=0.55)
    ax.set_ylim(1e2, 1e13)
    fig.tight_layout()
    for t, p0, p1 in labels:
        a, c = ax.transData.transform([p0, p1])
        t.set_rotation(np.degrees(np.arctan2(c[1] - a[1], c[0] - a[0])))
    fig.savefig("detectability_frontier.png", dpi=600)
    fig.savefig("detectability_frontier.pdf")
    plt.close(fig)

    # Fig 2: possibility floor vs effect size
    bb = np.logspace(np.log10(0.05), np.log10(10.0), 400)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(bb, floor_mGy(bb, N_US, P_BASE, K), lw=2, color="tab:blue",
            label=f"US population ceiling ({sci(N_US)})")
    ax.plot(bb, floor_mGy(bb, N_WORLD, P_BASE, K), lw=2, color="tab:red",
            label=f"world population ceiling ({sci(N_WORLD)})")
    for Nc, col in [(N_US, "tab:blue"), (N_WORLD, "tab:red")]:
        f = floor_mGy(BETA_LNT, Nc, P_BASE, K)
        ax.plot(0.5, f, "o", color=col, ms=7, zorder=5)
        ax.annotate(f"{f:.3g} mGy", (0.5, f), textcoords="offset points",
                    xytext=(8, 6), fontsize=9, color=col)
    ax.axvline(BETA_LNT, ls=":", color="grey", lw=1.0)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("True effect size  beta  (ERR per Gy)")
    ax.set_ylabel("Possibility floor: RMS cumulative dose (mGy)")
    ax.set_title("Possibility floor: dose below which detection is impossible")
    ax.grid(which="both", ls=":", lw=0.4, alpha=0.4)
    ax.legend(fontsize=9); fig.tight_layout()
    fig.savefig("possibility_floor.png", dpi=140); plt.close(fig)

    # Fig 3: INWORKS calibration collapse
    labels = [r[0] for r in INWORKS_ROWS]
    zrms = [zrms_from_ci(D, lo, hi) * 1e3 for _, D, _, lo, hi in INWORKS_ROWS]
    half = [(hi - lo) / 2.0 for _, _, _, lo, hi in INWORKS_ROWS]
    x = np.arange(len(labels))
    fig, ax1 = plt.subplots(figsize=(8, 6))
    ax1.plot(x, zrms, "o-", color="tab:blue", lw=2, ms=7, label="recovered Zrms (mGy)")
    ax1.set_xticks(x); ax1.set_xticklabels(labels)
    ax1.set_xlabel("Restricted dose range (progressively narrower)")
    ax1.set_ylabel("recovered Zrms (mGy)", color="tab:blue"); ax1.set_ylim(0, 45)
    ax2 = ax1.twinx()
    ax2.plot(x, half, "s--", color="tab:red", lw=2, ms=7, label="90% CI half-width (/Gy)")
    ax2.set_ylabel("90% CI half-width (ERR per Gy)", color="tab:red"); ax2.set_ylim(0, 3.0)
    ax1.set_title("INWORKS calibration: information collapses with dose range")
    lines = ax1.get_lines() + ax2.get_lines()
    ax1.legend(lines, [l.get_label() for l in lines], fontsize=9, loc="upper center")
    fig.tight_layout(); fig.savefig("inworks_calibration.png", dpi=140); plt.close(fig)


def main():
    print(f"K = z(0.95) + z({POWER}) = {K:.3f};  p = {P_BASE};  "
          f"ceilings: US = {N_US:g}, world = {N_WORLD:g}\n")
    table1_calibration()
    table2_frontier()
    table3_floor()
    table4_consequences()
    table5_sensitivity()
    check_significance_vs_power()
    check_mde_vs_upper_cl()
    check_threshold_bound()
    figures()
    print("figures written: detectability_frontier.png/.pdf, possibility_floor.png, "
          "inworks_calibration.png")


if __name__ == "__main__":
    main()
