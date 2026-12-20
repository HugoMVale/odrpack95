"""Generate doc/odr_vs_ols.svg, the figure shown in the README.

Requires numpy, matplotlib and odrpack (pip install odrpack).
Usage (from the repository root): python scripts/make_readme_figure.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from odrpack import odr_fit

OUT = Path(__file__).resolve().parent.parent / "doc" / "odr_vs_ols.svg"

def model(x, beta):
    return beta[0] * np.exp(beta[1] * x)

# Synthetic data with errors in both variables
rng = np.random.default_rng(3)
beta_true = np.array([1.0, 1.2])
sx, sy = 0.2, 0.7
n = 12
x_true = np.linspace(0.1, 2.5, n)
x = x_true + rng.normal(0, sx, n)
y = model(x_true, beta_true) + rng.normal(0, sy, n)

beta0 = np.array([1.0, 1.0])
kw = dict(weight_x=1/sx**2, weight_y=1/sy**2)
ols = odr_fit(model, x, y, beta0, task="OLS", **kw)
odr = odr_fit(model, x, y, beta0, **kw)

# Colors (mid-tones that read on light and dark backgrounds)
C_DATA, C_OLS, C_ODR, C_TRUE, C_TXT = "#7f8c9a", "#e07b39", "#2a7fd4", "#9aa5b1", "#6b7785"

xx = np.linspace(-0.3, 3.0, 300)
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True, sharey=True)

for ax, res, color, title, sub in [
    (axs[0], ols, C_OLS, "Ordinary least squares",
     "minimizes vertical distances\n(assumes x is exact)"),
    (axs[1], odr, C_ODR, "Orthogonal distance regression",
     "minimizes weighted orthogonal distances\n(accounts for errors in x and y)"),
]:
    ax.plot(xx, model(xx, beta_true), color=C_TRUE, lw=1.2, ls=(0, (1, 2)), label="true curve", zorder=1)
    ax.plot(xx, model(xx, res.beta), color=color, lw=2.4, label="fit", zorder=3)
    xf = x + res.delta  # foot points on the curve (zero shift for OLS)
    yf = model(xf, res.beta)
    for xi, yi, xj, yj in zip(x, y, xf, yf):
        ax.plot([xi, xj], [yi, yj], color=color, lw=1.4, alpha=0.9, zorder=2)
    if res is odr:
        ax.plot(xf, yf, "o", mfc="none", mec=color, ms=5, mew=1.3, zorder=4)
    ax.errorbar(x, y, xerr=sx, yerr=sy, fmt="none", ecolor=C_DATA, elinewidth=1, capsize=2, alpha=0.7, zorder=2)
    ax.plot(x, y, "o", color=C_DATA, ms=6, zorder=5, label="data")
    ax.set_title(title, fontsize=12, fontweight="bold", color=color, pad=30)
    ax.text(0.5, 1.02, sub, transform=ax.transAxes, ha="center", va="bottom", fontsize=9, color=C_TXT)
    ax.text(0.04, 0.95, f"$b_2$ = {res.beta[1]:.2f}  (true: {beta_true[1]:.2f})",
            transform=ax.transAxes, va="top", fontsize=10, color=color)
    ax.set_xlabel("x")
    ax.grid(alpha=0.2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

axs[0].set_ylabel("y")
axs[0].legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), frameon=False, fontsize=9)
axs[0].set_xlim(-0.3, 3.0)
axs[0].set_ylim(-2, 1.05 * (y + sy).max())
fig.tight_layout()
fig.savefig(OUT, transparent=True)
print(f"wrote {OUT}; OLS beta={ols.beta}, ODR beta={odr.beta}")
