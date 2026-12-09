"""Paired BP1/BP2 analysis on whatever docking has completed so far.

The point of the paired design is that the same molecule is scored in both pockets,
so the difference between pockets can be estimated with the molecule held fixed. That
is the comparison the original dataset could not make: only 2 of 88 structures had
been screened against both.

This reads the pose files directly rather than waiting for a summary table, so it can
be run at any point while docking continues.

Usage:
    python analyze_paired.py
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
POSES = HERE / "work/paired_poses"
LIGANDS = HERE / "results/tables/vina_rerun_unique_structures.csv"
SCORE = re.compile(r"^REMARK VINA RESULT:\s*(-?\d+\.\d+)")


def parse(pose: Path) -> float | None:
    """Vina writes the affinity as a REMARK inside each MODEL; take the first."""
    if not pose.exists() or pose.stat().st_size == 0:
        return None
    for line in pose.read_text(errors="replace").splitlines():
        m = SCORE.match(line)
        if m:
            return float(m.group(1))
    return None


def main() -> None:
    src = pd.read_csv(LIGANDS).dropna(subset=["desalted_smiles"])
    lig = src.drop_duplicates("desalted_smiles").reset_index(drop=True)
    lig["name"] = [f"L{i:03d}" for i in range(len(lig))]
    smi = dict(zip(lig.name, lig.desalted_smiles))

    rows = []
    for pok in ("BP1", "BP2"):
        for p in sorted((POSES / pok).glob("*.pdbqt")):
            s = parse(p)
            if s is not None:
                rows.append({"name": p.stem, "pocket": pok, "score": s})
    d = pd.DataFrame(rows)

    # A large positive affinity means Vina could not place the ligand without a severe
    # clash, i.e. the molecule does not fit the box. Those are failures to accommodate,
    # not bad scores, and are counted separately.
    FITS_LIMIT = 0.0
    d["fits"] = d.score <= FITS_LIMIT
    n_bad = int((~d.fits).sum())
    print(f"poses parsed: {len(d)}   scores above 0 (no clash-free pose): {n_bad}")
    if n_bad:
        print(d[~d.fits].groupby("pocket").size().to_string())

    good = d[d.fits]
    wide = good.pivot(index="name", columns="pocket", values="score")
    print(f"\nusable ligands: {len(wide)}")
    for pok in ("BP1", "BP2"):
        n = int(wide[pok].notna().sum()) if pok in wide else 0
        print(f"  {pok}: {n}")

    # how often each pocket cannot take the molecule at all
    allw = d.pivot(index="name", columns="pocket", values="score")
    print("\n=== accommodation, which is a result in itself ===")
    for pok in ("BP1", "BP2"):
        if pok not in allw:
            continue
        v = allw[pok].dropna()
        print(f"  {pok}: {int((v <= 0).sum())} / {len(v)} docked without a clash")

    if "BP1" not in wide or "BP2" not in wide:
        print("not both pockets yet")
        return

    both = wide.dropna(subset=["BP1", "BP2"]).copy()
    print(f"\npaired ligands: {len(both)}")
    if len(both) < 5:
        print("too few pairs for statistics")
        return

    both["delta"] = both.BP2 - both.BP1  # negative means BP2 scores better
    print(f"  BP1 mean {both.BP1.mean():.3f}   BP2 mean {both.BP2.mean():.3f}")
    print(f"  delta (BP2 - BP1): mean {both.delta.mean():+.3f}  "
          f"sd {both.delta.std():.3f}  median {both.delta.median():+.3f}")

    t = stats.ttest_rel(both.BP2, both.BP1)
    w = stats.wilcoxon(both.BP2, both.BP1)
    print(f"  paired t-test p = {t.pvalue:.3g}   Wilcoxon p = {w.pvalue:.3g}")
    print(f"  BP2 better in {int((both.delta < 0).sum())} / {len(both)} ligands")

    rho = stats.spearmanr(both.BP1, both.BP2)
    print(f"\n  Spearman between the two pockets' rankings: "
          f"rho {rho.statistic:+.3f} (p = {rho.pvalue:.3g})")
    print("  (low correlation means the pockets rank compounds differently, which is")
    print("   the premise for wanting both)")

    # how good is the best BP1 binder
    print(f"\n  best BP1 score: {both.BP1.min():.3f} kcal/mol")
    print(f"  best BP2 score: {both.BP2.min():.3f} kcal/mol")
    for pok in ("BP1", "BP2"):
        v = both[pok]
        print(f"  {pok}: n<=-8.0: {int((v <= -8).sum())}, "
              f"n<=-9.0: {int((v <= -9).sum())}")

    both["smiles"] = [smi.get(i, "") for i in both.index]
    both.sort_values("BP1").to_csv(HERE / "results/tables/paired_preliminary.csv")
    print("\nwrote results/tables/paired_preliminary.csv")


if __name__ == "__main__":
    main()
