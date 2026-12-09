"""Complete paired analysis of the BP1/BP2 redock.

Every structure has now been docked into both pockets with identical protocol and
14 A boxes centred on the crystallographic reference ligands. That converts the
BP1-versus-BP2 question from confounded to paired.

Four questions, and the fourth is the one that matters for dual-site design:

Q1  Is there a real preference, and how large? Paired test on within-compound
    differences, because a comparison of two libraries is what the old data allowed
    and it confounded pocket with compound identity.
Q2  Does the preference track molecular size? BP2 is 4x larger in motion, so a
    preference that grows with heavy-atom count is accommodation rather than affinity.
Q3  Is anything good in both pockets? Dual occupancy needs one compound to clear a
    threshold in each, which is a different requirement from ranking well in either.
Q4  How much do the two pockets agree on ranking? If they rank independently then a
    compound good in one is not good in the other, which is the premise the
    dual-occupancy idea rests on - and the premise can fail.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy import stats

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parents[1]
SCORES = HERE / "results/tables/paired_docking_scores.csv"
OLD = HERE / "results/tables/vina_rerun_unique_structures.csv"


def main() -> None:
    d = pd.read_csv(SCORES)
    used = d.dropna(subset=["new_score", "desalted_smiles"])
    wide = used.pivot_table(index="desalted_smiles", columns="pocket",
                            values="new_score", aggfunc="first").dropna()
    report = {"n_paired": int(len(wide)),
              "excluded_for_size": int((d.status == "excluded_hac_over_30").sum() // 2)}

    props = {}
    for s in wide.index:
        m = Chem.MolFromSmiles(s)
        props[s] = {
            "hac": rdMolDescriptors.CalcNumHeavyAtoms(m) if m else np.nan,
            "mw": Descriptors.MolWt(m) if m else np.nan,
            "rotb": rdMolDescriptors.CalcNumRotatableBonds(m) if m else np.nan,
        }
    P = pd.DataFrame.from_dict(props, orient="index")
    wide = wide.join(P)
    wide["delta"] = wide.BP2 - wide.BP1
    print(f"paired compounds: {len(wide)}")
    print(f"excluded as too large for the pocket: {report['excluded_for_size']}")

    # ------------------------------------------------------------------ Q1
    print("\n=== Q1: is the preference real? ===")
    t = stats.ttest_rel(wide.BP1, wide.BP2)
    w = stats.wilcoxon(wide.BP1, wide.BP2)
    nb2, nb1 = int((wide.delta < 0).sum()), int((wide.delta > 0).sum())
    # effect size
    dz = wide.delta.mean() / wide.delta.std(ddof=1)
    print(f"  BP1 mean {wide.BP1.mean():.3f}   BP2 mean {wide.BP2.mean():.3f}")
    print(f"  within-compound delta mean {wide.delta.mean():+.3f} "
          f"+- {wide.delta.std():.3f} (median {wide.delta.median():+.3f})")
    print(f"  BP2 better in {nb2}/{len(wide)}, BP1 better in {nb1}")
    print(f"  paired t p = {t.pvalue:.3g}   Wilcoxon p = {w.pvalue:.3g}   "
          f"Cohen dz = {dz:.2f}")
    report["q1"] = {"bp1_mean": round(float(wide.BP1.mean()), 3),
                    "bp2_mean": round(float(wide.BP2.mean()), 3),
                    "delta_mean": round(float(wide.delta.mean()), 3),
                    "delta_sd": round(float(wide.delta.std()), 3),
                    "n_bp2_better": nb2, "n_bp1_better": nb1,
                    "t_p": float(t.pvalue), "wilcoxon_p": float(w.pvalue),
                    "cohen_dz": round(float(dz), 2)}

    # ------------------------------------------------------------------ Q2
    print("\n=== Q2: is the preference size-driven? ===")
    rho, prho = stats.spearmanr(wide.hac, wide.delta)
    print(f"  Spearman(HAC, delta) = {rho:+.3f} (p = {prho:.3g})")
    for lo, hi in ((0, 16), (16, 20), (20, 24), (24, 31)):
        sub = wide[(wide.hac >= lo) & (wide.hac < hi)]
        if len(sub) >= 3:
            print(f"  HAC {lo:2d}-{hi-1:2d}  n={len(sub):2d}  "
                  f"mean delta {sub.delta.mean():+.3f}  "
                  f"BP2 better {int((sub.delta<0).sum())}/{len(sub)}")
    # regression of delta on size
    sl, ic, r, p, se = stats.linregress(wide.hac, wide.delta)
    print(f"  delta = {ic:+.3f} {sl:+.4f}*HAC   r={r:+.3f} (p={p:.3g})")
    report["q2"] = {"spearman_hac_delta": round(float(rho), 3), "p": float(prho),
                    "slope": round(float(sl), 4)}

    # ------------------------------------------------------------------ Q3
    print("\n=== Q3: is anything good in both? ===")
    for thr in (-9.0, -8.0, -7.5):
        n1 = int((wide.BP1 <= thr).sum())
        n2 = int((wide.BP2 <= thr).sum())
        nb = int(((wide.BP1 <= thr) & (wide.BP2 <= thr)).sum())
        print(f"  score <= {thr}: BP1 {n1:2d}   BP2 {n2:2d}   both {nb:2d}")
    best1, best2 = wide.BP1.min(), wide.BP2.min()
    print(f"  best BP1 {best1:.3f}   best BP2 {best2:.3f}")
    # the compound that is best in both, by worst-of-two
    wide["worst"] = wide[["BP1", "BP2"]].max(axis=1)
    top = wide.nsmallest(5, "worst")
    print("\n  best by worst-of-two (the compound a dual design would start from):")
    print(top[["BP1", "BP2", "delta", "hac", "worst"]].round(3).to_string())
    report["q3"] = {"best_bp1": round(float(best1), 3),
                    "best_bp2": round(float(best2), 3),
                    "thresholds": {str(t): {"bp1": int((wide.BP1 <= t).sum()),
                                            "bp2": int((wide.BP2 <= t).sum()),
                                            "both": int(((wide.BP1 <= t) & (wide.BP2 <= t)).sum())}
                                   for t in (-9.0, -8.0, -7.5)},
                    "best_worst_of_two": {s: round(float(v), 3)
                                          for s, v in top.worst.items()}}

    # ------------------------------------------------------------------ Q4
    print("\n=== Q4: do the two pockets rank compounds the same way? ===")
    r, pr = stats.pearsonr(wide.BP1, wide.BP2)
    rs, prs = stats.spearmanr(wide.BP1, wide.BP2)
    print(f"  Pearson {r:+.3f} (p={pr:.3g})   Spearman {rs:+.3f} (p={prs:.3g})")
    print("  a low correlation means the pockets disagree, so being good in one")
    print("  says little about the other - which is what makes a dual design worth")
    print("  considering in the first place")
    report["q4"] = {"pearson": round(float(r), 3), "spearman": round(float(rs), 3)}

    # ------------------------------------------------------- old vs new boxes
    print("\n=== the pocket-sized box against the original 22.5 A box ===")
    old = pd.read_csv(OLD).dropna(subset=["desalted_smiles"])
    ob = (old[old.pocket.isin(["BP1", "BP2"])]
          .groupby(["desalted_smiles", "pocket"]).new_vina_score_kcal_mol.min()
          .unstack().dropna())
    shared = wide.index.intersection(ob.index)
    print(f"  compounds with both: {len(shared)}")
    if len(shared) >= 5:
        for pk in ("BP1", "BP2"):
            rho, pp = stats.spearmanr(wide.loc[shared, pk], ob.loc[shared, pk])
            shift = wide.loc[shared, pk].mean() - ob.loc[shared, pk].mean()
            print(f"  {pk}: rank correlation old vs new {rho:+.3f} (p={pp:.3g}), "
                  f"mean shift {shift:+.3f} kcal/mol")
        od = ob.loc[shared, "BP2"] - ob.loc[shared, "BP1"]
        nd = wide.loc[shared, "delta"]
        rho, pp = stats.spearmanr(od, nd)
        print(f"  within-compound delta: old {od.mean():+.3f} -> new {nd.mean():+.3f}, "
              f"correlation {rho:+.3f} (p={pp:.3g})")
        report["box_change"] = {"n_shared": int(len(shared)),
                                "old_delta_mean": round(float(od.mean()), 3),
                                "new_delta_mean": round(float(nd.mean()), 3),
                                "delta_corr": round(float(rho), 3)}

    wide.reset_index().to_csv(HERE / "results/tables/paired_wide.csv", index=False)
    (HERE / "results/tables/paired_analysis.json").write_text(json.dumps(report, indent=2))
    print("\nwrote results/tables/paired_wide.csv and paired_analysis.json")


if __name__ == "__main__":
    main()
