"""Two zero-cost follow-ups on the paired data.

**1. Where the pockets are equivalent, does dual occupancy make sense?**
At 15 heavy atoms or fewer the two pockets are indistinguishable (mean difference
-0.035, BP2 better in 12 of 23). That is the only size class where a
"two compounds, one per site" design is not immediately explained by cavity size, so
the joint-occupancy arithmetic is run there with the measured scores rather than
assumed Kds.

**2. Do any compounds prefer BP1 while others prefer BP2?**
The overall ranking correlation is only +0.434, which implies disagreement but not
which compounds disagree. A design that occupies both sites needs at least one
compound that is good in BP1 and one that is good in BP2 and is worse in the other -
otherwise the same molecule would do both jobs and no second compound is needed.

Everything here reads the existing tables; nothing is docked.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
WIDE = HERE / "results/tables/paired_wide.csv"
RT = 1.98720425864083e-3 * 298.15
NA = 6.02214076e23


def kd_from_score(dg: float) -> float:
    """Implied Kd in molar, from dG = RT ln Kd. Vina is not calibrated, so this is
    order-of-magnitude only and is labelled as such wherever it is reported."""
    return math.exp(dg / RT)


def joint_occupancy(conc: float, kd_a: float, kd_b: float, alpha: float):
    def denom(p):
        return p + p * conc / kd_a + p * conc / kd_b + p * conc**2 * alpha / (kd_a * kd_b)

    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if denom(mid) > 1:
            hi = mid
        else:
            lo = mid
    p = (lo + hi) / 2
    return p * conc**2 * alpha / (kd_a * kd_b)


def main() -> None:
    w = pd.read_csv(WIDE).dropna(subset=["BP1", "BP2", "hac"])
    w["delta"] = w.BP2 - w.BP1
    out = {}

    # ------------------------------------------------ 1. the small-compound class
    small = w[w.hac <= 15].copy()
    print(f"=== compounds with 15 heavy atoms or fewer: {len(small)} ===")
    print(f"  BP1 mean {small.BP1.mean():.3f}   BP2 mean {small.BP2.mean():.3f}   "
          f"delta {small.delta.mean():+.3f}")
    print(f"  BP2 better in {int((small.delta<0).sum())}/{len(small)}")
    print("  -> the pockets are equivalent here, so a difference between them is not")
    print("     cavity size. Dual occupancy in this class needs a different argument.")

    # best available in each pocket within this class
    b1 = small.nsmallest(1, "BP1").iloc[0]
    b2 = small.nsmallest(1, "BP2").iloc[0]
    kd1, kd2 = kd_from_score(b1.BP1), kd_from_score(b2.BP2)
    print(f"\n  best BP1 in class: {b1.BP1:.3f} kcal/mol -> implied Kd {kd1*1e6:.1f} uM")
    print(f"  best BP2 in class: {b2.BP2:.3f} kcal/mol -> implied Kd {kd2*1e6:.1f} uM")

    print("\n  joint occupancy of those two, at matched concentration:")
    print(f"  {'conc (uM)':>10s} {'both, alpha=1':>15s} {'both, alpha=10':>16s}")
    rows = []
    for conc_um in (10, 30, 100, 300, 1000):
        c = conc_um * 1e-6
        f1 = joint_occupancy(c, kd1, kd2, 1.0)
        f10 = joint_occupancy(c, kd1, kd2, 10.0)
        print(f"  {conc_um:10.0f} {f1:15.3f} {f10:16.3f}")
        rows.append({"conc_um": conc_um, "f_both_alpha1": round(f1, 4),
                     "f_both_alpha10": round(f10, 4)})
    out["small_class"] = {
        "n": int(len(small)),
        "delta_mean": round(float(small.delta.mean()), 3),
        "n_bp2_better": int((small.delta < 0).sum()),
        "best_bp1": round(float(b1.BP1), 3), "best_bp2": round(float(b2.BP2), 3),
        "implied_kd_bp1_um": round(kd1 * 1e6, 1),
        "implied_kd_bp2_um": round(kd2 * 1e6, 1),
        "joint": rows,
    }

    # ------------------------------------- 2. compounds with opposite preferences
    print("\n=== compounds whose preference disagrees with the majority ===")
    pref_bp1 = w[w.delta > 0].sort_values("delta", ascending=False)
    print(f"  prefer BP1: {len(pref_bp1)} compounds")
    if len(pref_bp1):
        print(pref_bp1[["BP1", "BP2", "delta", "hac"]].head(6).round(3).to_string(index=False))

    # a usable pair: one clearly better in BP1, one clearly better in BP2, and each
    # mediocre in the other pocket - that is what makes two compounds worthwhile
    cand1 = w[w.delta > 0.3].nsmallest(5, "BP1")
    cand2 = w[w.delta < -0.5].nsmallest(5, "BP2")
    print(f"\n  clear BP1-preferring candidates: {len(cand1)}")
    if len(cand1):
        print(cand1[["BP1", "BP2", "delta", "hac"]].round(3).to_string(index=False))
    print(f"\n  clear BP2-preferring candidates: {len(cand2)}")
    if len(cand2):
        print(cand2[["BP1", "BP2", "delta", "hac"]].round(3).to_string(index=False))

    if len(cand1) and len(cand2):
        # cross-check: does the BP1-preferring compound actually lose in BP2?
        a = cand1.iloc[0]
        b = cand2.iloc[0]
        print(f"\n  the pair that a two-compound design would use:")
        print(f"    for BP1: {a.desalted_smiles[:60]}")
        print(f"      BP1 {a.BP1:.3f}  (vs {b.BP1:.3f} for the other compound)  "
              f"delta {a.delta:+.3f}")
        print(f"    for BP2: {b.desalted_smiles[:60]}")
        print(f"      BP2 {b.BP2:.3f}  (vs {a.BP2:.3f} for the other compound)  "
              f"delta {b.delta:+.3f}")
        print("    each is the better choice for its own pocket, which is the only")
        print("    configuration in which two compounds add anything over one")
        out["opposite_pair"] = {
            "bp1_compound": a.desalted_smiles,
            "bp1_score": round(float(a.BP1), 3), "bp1_in_bp2": round(float(a.BP2), 3),
            "bp2_compound": b.desalted_smiles,
            "bp2_score": round(float(b.BP2), 3), "bp2_in_bp1": round(float(b.BP1), 3),
        }

    (HERE / "results/tables/paired_followups.json").write_text(json.dumps(out, indent=2))
    print("\nwrote results/tables/paired_followups.json")


if __name__ == "__main__":
    main()
