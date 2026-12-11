"""Figures for docs/physics/energy-straggling.md: the compiled STRAGG 2 sampler
against the exact distribution.

Builds the C samplers (as validate.py does) and plots the CDF error
du = |F_exact(λ_eff(u)) − u| of what transport samples:

- straggling_du_vs_kappa.png: max over u ∈ (0, 1) against κ, one line per β²,
  through the truncated-Landau branch, the blend window and the Vavilov fit;
- straggling_du_vs_u.png: du against u at three κ, β² = 0.5.

Usage:
    python3 tools/vavilov_fit/plot_docs.py [--png-dir docs/physics/img]
"""

import argparse
import os
import sys
import tempfile
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate import KAPPA_BLEND, KAPPA_LANDAU, ROOT, U_DU, Strag, build_lib, du_metric  # noqa: E402

TARGET_DU = 2e-4
FLOOR = 1e-9  # du below this is drawn at the floor (the reference's own accuracy)
SERIES = ["#257de0", "#f47230", "#00b894"]  # categorical slots 1–3
INK, INK2, GRID, SHADE = "#191919", "#666666", "#e4e4e4", "#efefef"


def _style(ax):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK2, labelsize=9)
    ax.grid(True, which="major", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def du_vs_kappa(S, pool, png):
    betas = [0.06, 0.5, 0.97]
    kappas = np.geomspace(1e-4, 9.5, 26)
    fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=150)
    _style(ax)
    ax.axvspan(KAPPA_LANDAU, KAPPA_BLEND, color=SHADE, zorder=0)
    ax.axhline(TARGET_DU, color=INK2, linewidth=1.0, linestyle=(0, (4, 3)))
    rows = []
    for col, be in zip(SERIES, betas):
        worst = []
        for ka in kappas:
            du = du_metric(pool, float(ka), be, U_DU, S.lam_eff(ka, be, U_DU))
            worst.append(du.max())
            rows.append((ka, be, du.max()))
        ax.plot(kappas, worst, color=col, linewidth=1.6, marker="o", markersize=3.5, label=f"β² = {be}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(8e-5, 12)
    ax.set_xlabel("κ = ξ / E_max", color=INK, fontsize=10)
    ax.set_ylabel("max over u of |F_exact(λ(u)) − u|", color=INK, fontsize=10)
    ymax = ax.get_ylim()[1]
    for x, s in ((2.8e-4, "truncated Landau"), (0.1, "Vavilov fit")):
        ax.text(x, ymax, s, ha="center", va="top", fontsize=8.5, color=INK2)
    ax.text(
        np.sqrt(KAPPA_LANDAU * KAPPA_BLEND), 4e-5, "blend", rotation=90, ha="center", va="center", fontsize=8.5, color=INK2
    )
    ax.text(9.5, TARGET_DU * 1.15, "target 2·10⁻⁴", ha="right", va="bottom", fontsize=8.5, color=INK2)
    ax.legend(frameon=False, fontsize=8.5, loc="lower left", labelcolor=INK)
    fig.tight_layout()
    fig.savefig(png, facecolor="white")
    plt.close(fig)
    return rows


def du_vs_u(S, pool, png):
    beta2 = 0.5
    kappas = [0.003, 0.1, 3.0]
    fig, ax = plt.subplots(figsize=(7.2, 3.6), dpi=150)
    _style(ax)
    ax.axhline(TARGET_DU, color=INK2, linewidth=1.0, linestyle=(0, (4, 3)))
    ax.text(1.0 - 2e-6, TARGET_DU * 1.15, "target 2·10⁻⁴", ha="right", va="bottom", fontsize=8.5, color=INK2)
    z = np.linspace(np.log(1e-6 / (1 - 1e-6)), -np.log(1e-6 / (1 - 1e-6)), 121)
    uu = 1.0 / (1.0 + np.exp(-z))  # logit-uniform u grid
    rows = []
    for col, ka in zip(SERIES, kappas):
        du = du_metric(pool, ka, beta2, uu, S.lam_eff(ka, beta2, uu))
        du = np.maximum(du, FLOOR)
        rows += [(ka, u, d) for u, d in zip(uu, du)]
        ax.plot(uu, du, color=col, linewidth=1.4, label=f"κ = {ka:g}")
    ax.set_xscale("logit")
    ax.set_yscale("log")
    ax.set_ylim(FLOOR * 0.7, 1e-3)
    ticks = [1e-6, 1e-4, 1e-2, 0.5, 1 - 1e-2, 1 - 1e-4, 1 - 1e-6]
    ax.set_xticks(ticks, ["10⁻⁶", "10⁻⁴", "10⁻²", "0.5", "1 − 10⁻²", "1 − 10⁻⁴", "1 − 10⁻⁶"])
    ax.minorticks_off()
    ax.set_xlabel("u (logit scale: both tails resolved)", color=INK, fontsize=10)
    ax.set_ylabel("|F_exact(λ(u)) − u|", color=INK, fontsize=10)
    ax.legend(frameon=False, fontsize=8.5, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, labelcolor=INK)
    ax.set_title(f"β² = {beta2}", fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(png, facecolor="white")
    plt.close(fig)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--png-dir", default=os.path.join(ROOT, "docs", "physics", "img"))
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as td, Pool(os.cpu_count()) as pool:
        S = Strag(build_lib(ROOT, td))
        rk = du_vs_kappa(S, pool, os.path.join(args.png_dir, "straggling_du_vs_kappa.png"))
        du_vs_u(S, pool, os.path.join(args.png_dir, "straggling_du_vs_u.png"))
    print("kappa    beta2  max du")
    for ka, be, d in rk:
        print(f"{ka:8.2e} {be:5.2f}  {d:.2e}")


if __name__ == "__main__":
    main()
