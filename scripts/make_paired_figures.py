"""Figures for the paired BP1/BP2 analysis."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

INK = "#1f2933"
MUTED = "#8a94a3"
GRID = "#e3e8ef"
BLUE = "#1f4e9c"
BLUE_L = "#6f96d1"
GREEN = "#166534"
RED = "#9b1c1c"
AMBER = "#b45309"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.8, "legend.frameon": False,
    "savefig.dpi": 200, "savefig.bbox": "tight", "savefig.pad_inches": 0.08,
})

HERE = Path(__file__).resolve().parents[1]


def finish(ax, ygrid=True, xgrid=False):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if ygrid:
        ax.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
        ax.set_axisbelow(True)
    if xgrid:
        ax.xaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax.tick_params(length=2.5, width=0.7)


def fig_paired(out: Path):
    w = pd.read_csv(HERE / "results/tables/paired_wide.csv")
    w = w.dropna(subset=["BP1", "BP2", "hac"])
    w["delta"] = w.BP2 - w.BP1

    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.0))

    # (a) paired per-compound
    a = axes[0]
    order = w.sort_values("delta").reset_index(drop=True)
    x = np.arange(len(order))
    for i, r in order.iterrows():
        col = BLUE if r.delta < 0 else AMBER
        a.plot([i, i], [r.BP1, r.BP2], color=col, lw=0.8, alpha=0.75, zorder=3)
    a.scatter(x, order.BP1, s=9, color=RED, zorder=4, label="BP1")
    a.scatter(x, order.BP2, s=9, color=BLUE, zorder=4, label="BP2")
    a.set_xlabel("compounds, sorted by preference")
    a.set_ylabel("Vina score (kcal/mol)")
    a.legend(loc="lower left", ncol=2, fontsize=7.6)
    a.set_title(f"(a) BP2 better in {int((w.delta<0).sum())}/{len(w)}", loc="left",
                fontsize=9.6)
    finish(a)

    # (b) preference vs size
    a = axes[1]
    a.scatter(w.hac, w.delta, s=22, color=BLUE_L, edgecolor="white", lw=0.5, zorder=3)
    sl, ic, r, p, se = stats.linregress(w.hac, w.delta)
    xs = np.linspace(w.hac.min(), w.hac.max(), 50)
    a.plot(xs, sl * xs + ic, color=RED, lw=1.6, zorder=4)
    a.axhline(0, color=MUTED, lw=0.8)
    a.set_xlabel("heavy atoms")
    a.set_ylabel("BP2 − BP1 (kcal/mol)")
    a.text(0.03, 0.06, f"Spearman {stats.spearmanr(w.hac, w.delta).statistic:+.3f}\n"
                       f"p = {p:.1e}", transform=a.transAxes, fontsize=7.8,
           color=RED, fontweight="bold")
    a.set_title("(b) the preference is size", loc="left", fontsize=9.6)
    finish(a, ygrid=True, xgrid=True)

    # (c) do the pockets agree?
    a = axes[2]
    a.scatter(w.BP1, w.BP2, s=22, color=BLUE, edgecolor="white", lw=0.5, alpha=0.8,
              zorder=3)
    lo = min(w.BP1.min(), w.BP2.min()) - 0.3
    hi = max(w.BP1.max(), w.BP2.max()) + 0.3
    a.plot([lo, hi], [lo, hi], ls="--", color=MUTED, lw=1.0, zorder=2)
    rs = stats.spearmanr(w.BP1, w.BP2).statistic
    a.text(0.05, 0.90, f"Spearman {rs:+.3f}", transform=a.transAxes,
           fontsize=8.0, color=INK, fontweight="bold")
    a.text(0.05, 0.80, "pockets disagree:\nthe premise for a dual design",
           transform=a.transAxes, fontsize=7.4, color=MUTED)
    a.set_xlabel("BP1 score (kcal/mol)")
    a.set_ylabel("BP2 score (kcal/mol)")
    a.set_title("(c) the two pockets rank differently", loc="left", fontsize=9.6)
    finish(a, ygrid=True, xgrid=True)

    fig.suptitle("Every compound into both pockets: a real preference, and it is accommodation",
                 x=0.01, ha="left", fontsize=10.6, y=1.03)
    fig.tight_layout()
    fig.savefig(out / "fig16_paired_analysis.png")
    fig.savefig(out / "fig16_paired_analysis.svg")
    plt.close(fig)
    print("  fig16_paired_analysis")


def fig_size_bins(out: Path):
    w = pd.read_csv(HERE / "results/tables/paired_wide.csv").dropna(subset=["BP1", "BP2", "hac"])
    w["delta"] = w.BP2 - w.BP1
    bins = [(8, 15, "≤15"), (16, 19, "16–19"), (20, 23, "20–23"), (24, 30, "24–30")]
    data, labels, frac = [], [], []
    for lo, hi, lab in bins:
        s = w[(w.hac >= lo) & (w.hac <= hi)]
        if len(s):
            data.append(s.delta.to_numpy())
            labels.append(f"{lab}\nn={len(s)}")
            frac.append((s.delta < 0).mean())

    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    parts = ax.boxplot(data, patch_artist=True, widths=0.5, showfliers=False,
                       medianprops=dict(color=INK, lw=1.3),
                       whiskerprops=dict(color=MUTED, lw=0.9),
                       capprops=dict(color=MUTED, lw=0.9))
    for patch in parts["boxes"]:
        patch.set_facecolor(BLUE_L)
        patch.set_alpha(0.28)
        patch.set_edgecolor(BLUE_L)
    rng = np.random.default_rng(0)
    for i, v in enumerate(data, start=1):
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=13, color=BLUE,
                   alpha=0.65, edgecolor="none", zorder=3)
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels)
    ax.set_xlabel("heavy atoms")
    ax.set_ylabel("BP2 − BP1 (kcal/mol)")
    for i, f in enumerate(frac, start=1):
        ax.annotate(f"{f*100:.0f}%\nBP2 better", xy=(i, ax.get_ylim()[1] * 0.82),
                    ha="center", fontsize=7.4, color=MUTED)
    ax.set_title("Below 16 heavy atoms the two pockets are indistinguishable",
                 loc="left", fontsize=10)
    finish(ax)
    fig.tight_layout()
    fig.savefig(out / "fig17_size_bins.png")
    fig.savefig(out / "fig17_size_bins.svg")
    plt.close(fig)
    print("  fig17_size_bins")


if __name__ == "__main__":
    out = HERE / "results/figures"
    out.mkdir(parents=True, exist_ok=True)
    fig_paired(out)
    fig_size_bins(out)
