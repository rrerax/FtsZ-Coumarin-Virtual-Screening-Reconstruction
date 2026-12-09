"""Figures for the FtsZ dual-pocket analysis."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle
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
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.8,
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

HERE = Path(__file__).resolve().parent


def finish(ax, ygrid=True, xgrid=False):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if ygrid:
        ax.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
        ax.set_axisbelow(True)
    if xgrid:
        ax.xaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax.tick_params(length=2.5, width=0.7)


def fig_geometry(out: Path):
    """The distance a molecule would have to span."""
    d = pd.read_csv(HERE / "dual_pocket_feasibility.csv")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 2.9),
                                 gridspec_kw={"width_ratios": [1, 1.15]})

    # (a) schematic: two pockets 23.4 A apart, longest molecule 15.9 A
    a1.set_xlim(-16, 16)
    a1.set_ylim(-9, 9)
    a1.axis("off")
    r1, r2 = 3.2, 3.9      # equivalent-sphere radii from the ezPocket volumes
    cx1, cx2 = -7.6, 7.6
    a1.add_patch(Circle((cx1, 0), r1, facecolor=BLUE_L, alpha=0.28, edgecolor=BLUE_L, lw=1.2))
    a1.add_patch(Circle((cx2, 0), r2, facecolor=BLUE, alpha=0.24, edgecolor=BLUE, lw=1.2))
    a1.text(cx1, 0, "BP1", ha="center", va="center", fontsize=9.5, color=INK, fontweight="bold")
    a1.text(cx2, 0, "BP2", ha="center", va="center", fontsize=9.5, color=INK, fontweight="bold")
    a1.text(cx1, -4.6, "24 Å³ (dynamic)\n104 Å³ (crystal)", ha="center", fontsize=7.4, color=MUTED)
    a1.text(cx2, -5.4, "119 Å³ (dynamic)\n147 Å³ (crystal)", ha="center", fontsize=7.4, color=MUTED)

    # connector with the centre-to-centre distance
    a1.annotate("", xy=(cx2, 4.6), xytext=(cx1, 4.6),
                arrowprops=dict(arrowstyle="<->", color=RED, lw=1.2))
    a1.text(0, 5.15, "23.4 Å centre to centre", ha="center", fontsize=8.6,
            color=RED, fontweight="bold")
    # longest molecule drawn to scale
    a1.plot([-7.9, 7.9], [-7.4, -7.4], color=GREEN, lw=3.2, solid_capstyle="round",
            alpha=0.85)
    a1.text(0, -8.4, "longest molecule in the library: 15.9 Å",
            ha="center", fontsize=8.2, color=GREEN, fontweight="bold")
    a1.set_title("(a) the gap no ligand in the library crosses", loc="left", fontsize=10)

    # (b) distribution of spans
    a2.hist(d.max_span, bins=18, color=BLUE_L, edgecolor="white", lw=0.8, zorder=3)
    a2.axvline(23.43, color=RED, lw=1.6, ls="--", zorder=4)
    a2.text(23.2, a2.get_ylim()[1] * 0.72, " 23.4 Å\nto BP2", fontsize=8.2,
            color=RED, va="top")
    a2.axvline(d.max_span.max(), color=GREEN, lw=1.4, ls=":", zorder=4)
    a2.text(d.max_span.max() - 0.4, a2.get_ylim()[1] * 0.94,
            f"longest {d.max_span.max():.1f} Å ", fontsize=8.2, color=GREEN,
            ha="right", va="top")
    a2.set_xlim(5, 26)
    a2.set_xlabel("longest end-to-end heavy-atom span (Å)")
    a2.set_ylabel("compounds")
    a2.set_title("(b) every compound falls short", loc="left", fontsize=10)
    finish(a2)

    fig.suptitle("Dual occupation is a geometry question before it is an affinity question",
                 x=0.01, ha="left", fontsize=10.8, y=1.02)
    fig.tight_layout()
    fig.savefig(out / "fig12_dual_pocket_geometry.png")
    fig.savefig(out / "fig12_dual_pocket_geometry.svg")
    plt.close(fig)
    print("  fig12_dual_pocket_geometry")


def fig_size_anatomy(out: Path):
    """The BP1/BP2 score difference is mostly cavity size."""
    d = pd.read_csv(HERE / "bp1_bp2_score_anatomy.csv")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 3.1),
                                 gridspec_kw={"width_ratios": [1.35, 1]})

    for pocket, colour, marker in (("BP1", BLUE_L, "o"), ("BP2", BLUE, "s")):
        g = d[d.pocket == pocket]
        a1.scatter(g.hac, g.new_vina_score_kcal_mol, s=26, marker=marker,
                   facecolor=colour, edgecolor="white", lw=0.5, alpha=0.85,
                   label=f"{pocket} (n={len(g)})", zorder=3)
        slope, intercept, r, p, se = stats.linregress(g.hac, g.new_vina_score_kcal_mol)
        xs = np.linspace(g.hac.min(), g.hac.max(), 50)
        a1.plot(xs, slope * xs + intercept, color=colour, lw=1.5, zorder=4)
        a1.annotate(f"{slope:+.3f} per atom\nr = {r:+.2f}",
                    xy=(g.hac.max(), slope * g.hac.max() + intercept),
                    xytext=(g.hac.max() - 1.2, slope * g.hac.max() + intercept + 0.55),
                    fontsize=7.6, color=colour, ha="right")

    a1.set_xlabel("heavy atoms")
    a1.set_ylabel("Vina score (kcal/mol)")
    a1.legend(loc="lower left")
    a1.set_title("(a) BP2 rewards size twice as steeply", loc="left", fontsize=10)
    finish(a1, ygrid=True, xgrid=True)

    # (b) the composition difference, which is why the comparison is confounded
    groups = [d.loc[d.pocket == "BP1", "hac"], d.loc[d.pocket == "BP2", "hac"]]
    parts = a2.boxplot(groups, patch_artist=True, widths=0.44, showfliers=False,
                       medianprops=dict(color=INK, lw=1.2),
                       whiskerprops=dict(color=MUTED, lw=0.9),
                       capprops=dict(color=MUTED, lw=0.9))
    for patch, colour in zip(parts["boxes"], (BLUE_L, BLUE)):
        patch.set_facecolor(colour)
        patch.set_alpha(0.28)
        patch.set_edgecolor(colour)
        patch.set_linewidth(1.0)
    rng = np.random.default_rng(0)
    for i, (g, colour) in enumerate(zip(groups, (BLUE_L, BLUE)), start=1):
        x = i + rng.uniform(-0.14, 0.14, len(g))
        a2.scatter(x, g, s=13, color=colour, alpha=0.65, edgecolor="none", zorder=3)
    a2.set_xticks([1, 2])
    a2.set_xticklabels([f"BP1\nn={len(groups[0])}", f"BP2\nn={len(groups[1])}"])
    a2.set_ylabel("heavy atoms")
    a2.set_title("(b) the two libraries are not alike", loc="left", fontsize=10)
    a2.text(0.5, 0.96, "Mann-Whitney p = 1.9e-5", transform=a2.transAxes,
            ha="center", fontsize=8.2, color=RED, fontweight="bold")
    finish(a2)

    fig.suptitle("BP2 scores better partly because it holds larger molecules",
                 x=0.01, ha="left", fontsize=10.8, y=1.02)
    fig.tight_layout()
    fig.savefig(out / "fig13_size_anatomy.png")
    fig.savefig(out / "fig13_size_anatomy.svg")
    plt.close(fig)
    print("  fig13_size_anatomy")


if __name__ == "__main__":
    fig_geometry(HERE)
    fig_size_anatomy(HERE)
