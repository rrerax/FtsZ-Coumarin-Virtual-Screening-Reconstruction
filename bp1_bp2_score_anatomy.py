"""Is the BP2 score advantage a pocket effect or a ligand-size effect?

The question
------------
The FtsZ project docked into BP1 and BP2, which Haider et al. showed are two cryptic
pockets at opposite ends of one super-pocket in nucleotide-free FtsZ. BP2 gives more
negative scores than BP1 in this dataset. That could mean BP2 binds better, or it
could mean BP2 is a larger cavity that accommodates larger ligands, which Vina rewards
through contact count. Those two explanations must be separated before anything is
said about dual occupation.

Why this cannot be a clean comparison
-------------------------------------
Only 2 of 88 structures were screened against both pockets, so the two score sets come
from almost disjoint compound libraries. Any pocket-vs-pocket difference is therefore
confounded with compound identity, and no paired test is possible. What can be measured
is whether the size confound explains the gap.

Method
------
Within each pocket, regress the Vina score on heavy-atom count. That gives the size
slope for that cavity. If BP2's slope is similar to BP1's but its intercept is more
favourable, the pocket is genuinely better. If BP2 simply contains larger ligands and
the slope is the same, the apparent advantage is size.

Also reported: the two shared compounds, as the only paired observations that exist.

Usage:
    python bp1_bp2_score_anatomy.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy import stats

RDLogger.DisableLog("rdApp.*")

FTSZ = r"D:/repositories/_ftsZ_read"
TABLES = f"{FTSZ}/results/tables/vina_rerun_unique_structures.csv"


def main() -> None:
    d = pd.read_csv(TABLES)
    d = d.dropna(subset=["desalted_smiles", "new_vina_score_kcal_mol"])

    props = []
    for s in d.desalted_smiles:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            props.append((np.nan, np.nan))
            continue
        props.append((rdMolDescriptors.CalcNumHeavyAtoms(mol), Descriptors.MolWt(mol)))
    d["hac"] = [p[0] for p in props]
    d["mw"] = [p[1] for p in props]
    d = d.dropna(subset=["hac"])

    print("=== composition of the two screens ===")
    for p, g in d.groupby("pocket"):
        print(f"  {p}: n={len(g):2d}  HAC {g.hac.mean():5.1f}+-{g.hac.std():4.1f}  "
              f"MW {g.mw.mean():6.1f}  score {g.new_vina_score_kcal_mol.mean():6.3f}"
              f"  range [{g.new_vina_score_kcal_mol.min():.2f}, "
              f"{g.new_vina_score_kcal_mol.max():.2f}]")

    a = d[d.pocket == "BP1"]
    b = d[d.pocket == "BP2"]
    print()
    print("=== are the two libraries comparable in size? ===")
    u = stats.mannwhitneyu(a.hac, b.hac)
    print(f"  heavy atoms: BP1 {a.hac.mean():.2f} vs BP2 {b.hac.mean():.2f}   "
          f"Mann-Whitney p = {u.pvalue:.3g}")
    u2 = stats.mannwhitneyu(a.new_vina_score_kcal_mol, b.new_vina_score_kcal_mol)
    print(f"  score:       BP1 {a.new_vina_score_kcal_mol.mean():.3f} vs "
          f"BP2 {b.new_vina_score_kcal_mol.mean():.3f}   p = {u2.pvalue:.3g}")

    print()
    print("=== score ~ heavy atoms, fitted separately per pocket ===")
    fits = {}
    for p, g in d.groupby("pocket"):
        slope, intercept, r, pval, se = stats.linregress(g.hac, g.new_vina_score_kcal_mol)
        fits[p] = (slope, intercept)
        print(f"  {p}: slope {slope:+.4f} kcal/mol per heavy atom   "
              f"intercept {intercept:+.3f}   r={r:+.3f} (p={pval:.3g})")

    # Residuals: what each ligand scores beyond what its size predicts in its own pocket
    d["resid"] = np.nan
    for p, g in d.groupby("pocket"):
        slope, intercept = fits[p]
        d.loc[g.index, "resid"] = g.new_vina_score_kcal_mol - (slope * g.hac + intercept)
    ra = d.loc[d.pocket == "BP1", "resid"].dropna()
    rb = d.loc[d.pocket == "BP2", "resid"].dropna()
    print()
    print("  residuals are zero by construction within each pocket; the size slope is")
    print(f"  {'steeper' if abs(fits['BP2'][0]) > abs(fits['BP1'][0]) else 'shallower'} in "
          f"BP2 ({fits['BP2'][0]:+.4f} vs {fits['BP1'][0]:+.4f})")

    # The comparison that holds compound size fixed: predict BP1's score at BP2's mean size
    hac_bp2 = b.hac.mean()
    pred_bp1_at_bp2_size = fits["BP1"][0] * hac_bp2 + fits["BP1"][1]
    print()
    print("=== size-adjusted comparison ===")
    print(f"  BP2 mean heavy atoms: {hac_bp2:.2f}")
    print(f"  BP1 score predicted at that size: {pred_bp1_at_bp2_size:.3f}")
    print(f"  BP2 observed mean score:          {b.new_vina_score_kcal_mol.mean():.3f}")
    print(f"  gap after size adjustment:        "
          f"{b.new_vina_score_kcal_mol.mean() - pred_bp1_at_bp2_size:+.3f} kcal/mol")

    print()
    print("=== the only paired observations: compounds screened in both pockets ===")
    both = d.groupby("desalted_smiles").pocket.nunique()
    dual = both[both == 2].index
    for s in dual:
        sub = d[d.desalted_smiles == s]
        bp1 = sub.loc[sub.pocket == "BP1", "new_vina_score_kcal_mol"]
        bp2 = sub.loc[sub.pocket == "BP2", "new_vina_score_kcal_mol"]
        hac = sub.hac.iloc[0]
        if len(bp1) and len(bp2):
            print(f"  {s}")
            print(f"    HAC {hac:.0f}   BP1 {bp1.iloc[0]:.3f}   BP2 {bp2.iloc[0]:.3f}   "
                  f"BP1 better by {bp2.iloc[0] - bp1.iloc[0]:+.3f}")
    print("  n = 2. This is an anecdote, not a test.")

    d.to_csv("bp1_bp2_score_anatomy.csv", index=False)
    print("\nwrote bp1_bp2_score_anatomy.csv")


if __name__ == "__main__":
    main()
