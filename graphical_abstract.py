"""Graphical abstract: minimum detectable RMS dose vs study size N.

Run:  python graphical_abstract.py   ->   graphical_abstract.png
"""
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]

# constants (identical to detectability_frontier.py)
K = stats.norm.ppf(0.95) + stats.norm.ppf(0.80)
P_BASE = 0.20
BETA_LNT = 0.5
N_US, N_WORLD = 3.35e8, 8e9
ROUTINE_LO, ROUTINE_HI = 0.07, 3.5   # routine NPP public lifetime dose, mGy
DPI = 200

def zfloor_mGy(N, beta=BETA_LNT, p=P_BASE, k=K):
    return k / (beta * np.sqrt(N * p)) * 1e3

def short(n):
    for div, suffix in ((1e9, "B"), (1e6, "M"), (1e3, "k")):
        if n >= div:
            return f"{n / div:.0f}{suffix}"
    return f"{n:.0f}"

fig, ax = plt.subplots(figsize=(11.0, 5.8))

Nn = np.logspace(4, np.log10(N_WORLD), 500)
floor = zfloor_mGy(Nn)
world_floor = zfloor_mGy(N_WORLD)
us_floor = zfloor_mGy(N_US)

ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e4, 9.5e9); ax.set_ylim(0.03, 200)

# below the world floor
ax.axhspan(0.03, world_floor, color="#d62728", alpha=0.13, zorder=0)
ax.text(1.6e4, 0.052, "Undetectable by ANY study\n— even the entire world population",
        fontsize=11, color="#7c1414", va="center", ha="left", fontweight="bold")

# routine public dose band
ax.axhspan(ROUTINE_LO, ROUTINE_HI, color="#1f77b4", alpha=0.10, zorder=0)
ax.text(1e5, 0.5, f"routine NPP public dose ({ROUTINE_LO:g}–{ROUTINE_HI:g} mGy)", fontsize=9.5,
        color="#11507e", va="center", ha="center")

# floor curve
ax.plot(Nn, floor, color="black", lw=3.2, zorder=4,
        label="minimum detectable dose (LNT-scale effect)")

# study-size markers
pts = [(1e5, f"{short(1e5)}\ncohort"), (1e6, short(1e6)),
       (N_US, f"US\n{short(N_US)}"), (N_WORLD, f"world\n{short(N_WORLD)}")]
for N, lab in pts:
    f = zfloor_mGy(N)
    ax.plot(N, f, "o", ms=9, color="black", zorder=5)
    ax.annotate(f"{f:.3g} mGy", (N, f), textcoords="offset points", xytext=(0, 11),
                ha="center", fontsize=10.5, fontweight="bold")
    ax.annotate(lab, (N, f), textcoords="offset points", xytext=(0, -26),
                ha="center", fontsize=9.5, color="#333333")

# world floor
ax.plot([1e4, N_WORLD], [world_floor, world_floor], ls="--", lw=1.4,
        color="#7c1414", zorder=3)
ax.text(1.6e4, world_floor * 1.28, f"absolute floor ≈ {world_floor:.2g} mGy", fontsize=10.5,
        color="#7c1414", fontweight="bold", ha="left", va="bottom")

ax.set_xlabel("study size  N  (people)", fontsize=12.5)
ax.set_ylabel("RMS cumulative dose (mGy)", fontsize=12.5)
ax.set_title("Low-dose radiation: a detectability floor no study can cross",
             fontsize=15.5, fontweight="bold", pad=12)
ax.grid(True, which="major", ls=":", lw=0.5, alpha=0.4)
ax.tick_params(labelsize=10.5)

fig.tight_layout()
fig.savefig("graphical_abstract.png", dpi=DPI)
print("wrote graphical_abstract.png")
w, h = fig.get_size_inches() * DPI
print(f"size: {int(w)} x {int(h)} px")
print(f"US floor {us_floor:.3f} mGy; world floor {world_floor:.3f} mGy")
