"""Figure: the thesis claim, the confound, and the collapse."""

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
RED = "#9b1c1c"
GREEN = "#166534"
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

HERE = Path(__file__).resolve().parents[1]


def finish(ax, ygrid=True, xgrid=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if ygrid:
        ax.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    if xgrid:
        ax.xaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=2.5, width=0.7)


def main(out: Path):
    d = pd.read_csv(HERE / "results/tables/pose_contact_features.csv")
    res = pd.read_csv(HERE / "results/tables/thesis_claims_reevaluated.csv")

    fig = plt.figure(figsize=(8.0, 4.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.62, wspace=0.34)

    # --- top row: the scatter that produces the apparent correlation
    for j, (col, title) in enumerate([
        ("hydrophobic_residues", "hydrophobic residues"),
        ("residues_touched", "residues touched"),
        ("hbonds", "hydrogen bonds"),
    ]):
        ax = fig.add_subplot(gs[0, j])
        g = d[d.pocket == "BP2"]
        ax.scatter(g[col], g.score, s=20, color=BLUE, alpha=0.62,
                   edgecolor="white", lw=0.4, zorder=3)
        r = stats.spearmanr(g[col], g.score)
        if abs(r.statistic) > 0.2:
            colour = RED
            label = f"ρ = {r.statistic:+.2f}"
        else:
            colour = GREEN
            label = f"ρ = {r.statistic:+.2f} (none)"
        ax.set_xlabel(title, fontsize=8.6)
        ax.set_ylabel("Vina score" if j == 0 else "")
        ax.set_title(label, fontsize=9.4, color=colour, loc="left")
        finish(ax)

    # --- bottom left: the confound
    ax = fig.add_subplot(gs[1, 0])
    g = d[d.pocket == "BP2"]
    ax.scatter(g.hac, g.hydrophobic_residues, s=20, color=AMBER, alpha=0.62,
               edgecolor="white", lw=0.4, zorder=3)
    r = stats.spearmanr(g.hac, g.hydrophobic_residues)
    ax.set_xlabel("heavy atoms", fontsize=8.6)
    ax.set_ylabel("hydrophobic\nresidues", fontsize=8.6)
    ax.set_title(f"the confound: ρ = {r.statistic:+.2f}", fontsize=9.4,
                 color=AMBER, loc="left")
    finish(ax)

    # --- bottom middle: the collapse, as bars
    ax = fig.add_subplot(gs[1, 1])
    labels = ["hydrophobic\nresidues", "residues\ntouched", "H-bonds",
              "polar\npairs"]
    keys = ["hydrophobic_residues", "residues_touched", "hbonds", "polar_pairs"]
    raw = [float(res[(res.pocket == "BP2") &
                     (res.claim.str.contains(k.replace("_", " ")) |
                      res.claim.str.contains(k))]["rho_score_vs_quantity"].iloc[0])
           if len(res[(res.pocket == "BP2") &
                      (res.claim.str.contains(k.replace("_", " ")) |
                       res.claim.str.contains(k))]) else 0.0
           for k in keys]
    # fall back to the raw table ordering, which matches `keys`
    sub = res[res.pocket == "BP2"].reset_index(drop=True)
    # map by claim text
    mapping = {
        "hydrophobic_residues": "more hydrophobic residues",
        "residues_touched": "more residues contacted",
        "hbonds": "more hydrogen bonds",
        "polar_pairs": "more polar contacts",
    }
    raw, partial = [], []
    for k in keys:
        row = sub[sub.claim.str.startswith(mapping[k])]
        raw.append(float(row.rho_score_vs_quantity.iloc[0]))
        partial.append(float(row.partial_rho_given_size.iloc[0]))

    x = np.arange(len(keys))
    w = 0.36
    ax.bar(x - w / 2, raw, w, color=BLUE, zorder=3, label="raw ρ")
    ax.bar(x + w / 2, partial, w, color=GREEN, zorder=3, label="after size")
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.4)
    ax.set_ylabel("Spearman ρ with score")
    ax.set_ylim(-0.6, 0.15)
    ax.legend(loc="lower left", fontsize=7.6)
    ax.set_title("BP2: what survives size", fontsize=9.4, loc="left")
    finish(ax, xgrid=False)

    # --- bottom right: the same for BP1, which has no confound and no signal
    ax = fig.add_subplot(gs[1, 2])
    sub1 = res[res.pocket == "BP1"].reset_index(drop=True)
    raw1, part1 = [], []
    for k in keys:
        row = sub1[sub1.claim.str.startswith(mapping[k])]
        raw1.append(float(row.rho_score_vs_quantity.iloc[0]))
        part1.append(float(row.partial_rho_given_size.iloc[0]))
    ax.bar(x - w / 2, raw1, w, color=BLUE, zorder=3)
    ax.bar(x + w / 2, part1, w, color=GREEN, zorder=3)
    ax.axhline(0, color=INK, lw=0.8)
    ax.axhspan(-0.05, 0.05, color=GRID, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels(["hyd", "res", "H-b", "pol"], fontsize=7.6)
    ax.set_ylabel("Spearman ρ with score")
    ax.set_ylim(-0.6, 0.15)
    ax.set_title("BP1: nothing either way", fontsize=9.4, loc="left")
    finish(ax, xgrid=False)

    fig.suptitle("The thesis's discussion claim, re-measured from poses: "
                 "the correlation was molecular size",
                 x=0.01, ha="left", fontsize=10.6, y=0.99)

    fig.savefig(out / "fig16_thesis_claim_test.png")
    fig.savefig(out / "fig16_thesis_claim_test.svg")
    plt.close(fig)
    print("  fig16_thesis_claim_test")

    print("\nvalues used in the figure:")
    for k, a, b in zip(keys, raw, partial):
        print(f"  BP2 {k:24s} raw {a:+.3f}  partial {b:+.3f}")


if __name__ == "__main__":
    main(HERE / "results/figures")
