"""Figures comparing the two dual-occupancy designs."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

INK = "#1f2933"
MUTED = "#8a94a3"
GRID = "#e3e8ef"
BLUE = "#1f4e9c"
BLUE_L = "#6f96d1"
GREEN = "#166534"
RED = "#9b1c1c"
AMBER = "#b45309"
PURPLE = "#5b21b6"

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
R, T = 1.98720425864083e-3, 298.15
RT = R * T
NA = 6.02214076e23


def c_eff(span: float) -> float:
    v = (4 / 3) * math.pi * span ** 3 * 1e-27
    return 1.0 / (NA * v)


def joint(conc, kd, alpha):
    def denom(p):
        return p + p * conc / kd + p * conc / kd + p * conc * conc * alpha / kd ** 2
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if denom(mid) > 1:
            hi = mid
        else:
            lo = mid
    p = (lo + hi) / 2
    return p * conc * conc * alpha / kd ** 2


def fig_designs(out: Path):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 3.2))

    # (a) avidity vs linker length
    spans = np.linspace(9, 26, 120)
    gains = [-RT * math.log(1 + c_eff(s) / 10e-6) for s in spans]
    a1.plot(spans, gains, color=BLUE, lw=2.0, label="upper bound", zorder=3)
    net = [g + 2.5 for g in gains]      # + 1.5 desolvation + 1.0 entropy
    a1.plot(spans, net, color=BLUE, lw=1.6, ls="--",
            label="after linker costs", zorder=3)
    a1.axvline(17.2, color=RED, lw=1.3, ls=":", zorder=4)
    a1.annotate("required\n17 Å", xy=(17.2, -4.4), xytext=(19.5, -4.2),
                fontsize=8, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED, lw=0.9))
    a1.axhline(0, color=MUTED, lw=0.8)
    a1.set_xlabel("linker end-to-end span (Å)")
    a1.set_ylabel("affinity gain from tethering (kcal/mol)")
    a1.set_ylim(-7.5, 0.4)
    a1.legend(loc="lower right")
    a1.set_title("(a) design A: one molecule, two heads", loc="left", fontsize=10)
    a1.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    a1.set_axisbelow(True)
    for s in ("top", "right"):
        a1.spines[s].set_visible(False)
    a1.tick_params(length=2.5, width=0.7)

    # (b) joint occupancy vs concentration
    concs = np.logspace(-0.5, 2.5, 200) * 1e-6
    f_ind = [joint(c, 10e-6, 1.0) for c in concs]
    f_coop = [joint(c, 10e-6, 10.0) for c in concs]
    a2.plot(concs * 1e6, f_ind, color=AMBER, lw=2.0, label="independent (α = 1)",
            zorder=3)
    a2.plot(concs * 1e6, f_coop, color=GREEN, lw=2.0,
            label="BP2 opens BP1 (α = 10)", zorder=3)
    a2.axhline(0.8, color=MUTED, ls=":", lw=1.0)
    a2.annotate("80%", xy=(0.42, 0.80), fontsize=8, color=MUTED, va="bottom")
    a2.axvline(86, color=AMBER, lw=1.1, ls="--", zorder=2)
    a2.axvline(12, color=GREEN, lw=1.1, ls="--", zorder=2)
    a2.annotate("86 µM", xy=(86, 0.30), xytext=(112, 0.20), fontsize=8,
                color=AMBER, arrowprops=dict(arrowstyle="->", color=AMBER, lw=0.9))
    a2.annotate("12 µM", xy=(12, 0.55), xytext=(2.2, 0.86), fontsize=8,
                color=GREEN, arrowprops=dict(arrowstyle="->", color=GREEN, lw=0.9))
    a2.set_xscale("log")
    a2.set_xlabel("concentration of each compound (µM)")
    a2.set_ylabel("probability both sites occupied")
    a2.set_ylim(0, 1.02)
    a2.legend(loc="upper left")
    a2.set_title("(b) design B: two molecules, both at 10 µM Kd", loc="left",
                 fontsize=10)
    a2.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    a2.set_axisbelow(True)
    for s in ("top", "right"):
        a2.spines[s].set_visible(False)
    a2.tick_params(length=2.5, width=0.7)

    fig.suptitle("The two designs fail in different ways, and only one is constrainable",
                 x=0.01, ha="left", fontsize=10.8, y=1.02)
    fig.tight_layout()
    fig.savefig(out / "fig14_dual_occupancy_designs.png")
    fig.savefig(out / "fig14_dual_occupancy_designs.svg")
    plt.close(fig)
    print("  fig14_dual_occupancy_designs")


def fig_volume(out: Path):
    """BP1 is mostly closed, which constrains design A's head."""
    fig, ax = plt.subplots(figsize=(6.4, 2.5))
    labels = ["BP1", "BP2", "nucleotide\nsite"]
    crystal = [104.4, 146.6, np.nan]
    dynamic = [24, 119, 201]
    x = np.arange(len(labels))
    w = 0.34
    b1 = ax.bar(x - w / 2, [c if not np.isnan(c) else 0 for c in crystal], w,
                color=BLUE_L, label="crystal (Haider 2021)", zorder=3,
                edgecolor="white", linewidth=0.6)
    b2 = ax.bar(x + w / 2, dynamic, w, color=BLUE, label="MD average", zorder=3,
                edgecolor="white", linewidth=0.6)
    for i, (c, d) in enumerate(zip(crystal, dynamic)):
        if not np.isnan(c):
            ax.annotate(f"{c:.0f}", xy=(i - w / 2, c + 4), ha="center", fontsize=8.4)
        ax.annotate(f"{d:.0f}", xy=(i + w / 2, d + 4), ha="center", fontsize=8.4,
                    color=BLUE if i == 0 else INK,
                    fontweight="bold" if i == 0 else "normal")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("volume (Å³)")
    ax.set_ylim(0, 225)
    ax.legend(loc="upper left")
    ax.set_title("BP1 is four times smaller in motion than in the crystal",
                 loc="left", fontsize=10)
    ax.annotate("4-hydroxycoumarin itself\noccupies ~104 Å³",
                xy=(0.34, 104), xytext=(0.62, 150), fontsize=7.8, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED, lw=0.9))
    ax.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=2.5, width=0.7)
    fig.tight_layout()
    fig.savefig(out / "fig15_pocket_volumes.png")
    fig.savefig(out / "fig15_pocket_volumes.svg")
    plt.close(fig)
    print("  fig15_pocket_volumes")


if __name__ == "__main__":
    out = HERE / "results/figures"
    out.mkdir(parents=True, exist_ok=True)
    fig_designs(out)
    fig_volume(out)
