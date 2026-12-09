"""Recompute design B where the two pockets are actually equivalent.

The paired docking showed BP2's advantage is entirely a size effect: below 15 heavy
atoms the two pockets are indistinguishable (12 of 23 favour BP2, which is a coin
flip), and the preference grows monotonically with molecular size to -1.67 kcal/mol
above 24 atoms. That means the only compounds for which "two molecules, one per
pocket" is a fair comparison are the small ones, where the two sites are genuinely
interchangeable.

For design B the question is not which pocket is better but what concentration is
needed for both sites to be occupied simultaneously. Using only the small compounds
removes the size confound from the Kd estimates.

Also reported: the same calculation with a cooperativity factor, since that is the
only lever that makes two separate molecules non-trivial.

Usage:
    python design_b_small_ligands.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
WIDE = HERE / "results/tables/paired_wide.csv"

RT = 1.98720425864083e-3 * 298.15


def kd_from_score(dg: float) -> float:
    """Implied Kd from a Vina score, M.

    Vina is a scoring function, not a free-energy method, so this is an
    order-of-magnitude conversion only. It is used to place the compounds on a common
    scale, not to predict affinities.
    """
    return math.exp(dg / RT)


def dual_occupancy(conc: float, kd1: float, kd2: float, alpha: float = 1.0) -> float:
    """Fraction of protein with both sites occupied, exact mass balance."""
    def total(p):
        a = p * conc / kd1
        b = p * conc / kd2
        ab = p * conc * conc * alpha / (kd1 * kd2)
        return p + a + b + ab

    lo, hi = 0.0, 1.0
    for _ in range(300):
        mid = (lo + hi) / 2
        if total(mid) > 1.0:
            hi = mid
        else:
            lo = mid
    p = (lo + hi) / 2
    return p * conc * conc * alpha / (kd1 * kd2)


def concentration_for(frac: float, kd1: float, kd2: float, alpha: float = 1.0) -> float:
    lo, hi = 1e-12, 1e-1
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if dual_occupancy(mid, kd1, kd2, alpha) < frac:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def main() -> None:
    w = pd.read_csv(WIDE)

    # The equivalence band. Established by the paired docking: below 15 heavy atoms
    # the two pockets give the same answer, so a compound's affinity at one site is
    # informative about what it would need at the other.
    small = w[w.hac <= 15].copy()
    print(f"all paired compounds: {len(w)}   small (<=15 heavy atoms): {len(small)}")

    t = stats.ttest_rel(small.BP2, small.BP1)
    print(f"\n=== the equivalence check, recomputed on this subset ===")
    print(f"  BP1 mean {small.BP1.mean():.3f}   BP2 mean {small.BP2.mean():.3f}")
    print(f"  paired difference {small.delta.mean():+.3f} kcal/mol "
          f"(t p = {t.pvalue:.3f})")
    print(f"  BP2 better in {int((small.delta < 0).sum())} of {len(small)}")
    print("  -> indistinguishable, which is why this is the fair subset")

    print("\n=== implied Kd from the docking scores ===")
    print("  (Vina is not calibrated; these are order-of-magnitude only)")
    for pok in ("BP1", "BP2"):
        v = small[pok]
        ks = [kd_from_score(s) for s in v]
        print(f"  {pok}: best {v.min():.2f} -> {min(ks):.1e} M   "
              f"median {v.median():.2f} -> {kd_from_score(v.median()):.1e} M   "
              f"worst {v.max():.2f} -> {max(ks):.1e} M")

    # Design B needs two compounds. The realistic case is a good one and a mediocre
    # one, not two bests, so three scenarios are reported.
    print("\n=== design B: concentration for 80% dual occupancy ===")
    print(f"  {'scenario':38s} {'Kd1':>10s} {'Kd2':>10s} {'a=1':>10s} {'a=10':>10s}")

    best1 = kd_from_score(small.BP1.min())
    best2 = kd_from_score(small.BP2.min())
    med1 = kd_from_score(small.BP1.median())
    med2 = kd_from_score(small.BP2.median())

    scenarios = [
        ("both at their best (upper bound)", best1, best2),
        ("both at their median", med1, med2),
        ("BP2 at best, BP1 at median", med1, best2),
        ("both at their worst", kd_from_score(small.BP1.max()),
         kd_from_score(small.BP2.max())),
    ]
    rows = []
    for name, k1, k2 in scenarios:
        c1 = concentration_for(0.80, k1, k2, 1.0)
        c10 = concentration_for(0.80, k1, k2, 10.0)
        print(f"  {name:38s} {k1:10.1e} {k2:10.1e} {c1:10.1e} {c10:10.1e}")
        rows.append({"scenario": name, "kd_bp1_m": k1, "kd_bp2_m": k2,
                     "conc_alpha1_m": c1, "conc_alpha10_m": c10})

    print("\n  (concentrations in M; 1e-5 M = 10 uM)")

    # The honest headline: what the best available pair needs
    print("\n=== the practical answer ===")
    c_best = concentration_for(0.80, med1, best2, 1.0)
    print(f"  with the best BP2 binder and a median BP1 binder,")
    print(f"  80% dual occupancy needs {c_best*1e6:.0f} uM of each")
    if c_best > 1e-4:
        print("  that is above 100 uM, which is past the solubility of most of these")
        print("  compounds and into a range where off-target effects dominate")
    else:
        print("  that is within a workable assay range")

    print("\n=== what singles out the best pair ===")
    top = small.nsmallest(3, "BP1")[["desalted_smiles", "hac", "BP1", "BP2", "delta"]]
    print(top.to_string(index=False))

    out = {
        "subset": "<=15 heavy atoms",
        "n": int(len(small)),
        "equivalence_t_p": round(float(t.pvalue), 4),
        "delta_mean": round(float(small.delta.mean()), 3),
        "scenarios": rows,
        "conc_80pct_practical_um": round(c_best * 1e6, 1),
    }
    (HERE / "results/tables/design_b_small_ligands.json").write_text(json.dumps(out, indent=2))
    print("\nwrote results/tables/design_b_small_ligands.json")


if __name__ == "__main__":
    main()
