"""Can any compound in this library bind both FtsZ pockets at once?

The question
------------
The FtsZ project docked into two separate pockets, BP1 and BP2. Haider et al.
(J Mol Biol 2021, doi:10.1016/j.jmb.2021.167061) showed both are cryptic pockets that
exist only in nucleotide-free FtsZ, and that 4-hydroxycoumarin occupies BOTH in the
same crystal structure. A natural next question is whether occupying both improves
binding.

The test that has to come first is geometric, not statistical: a single molecule can
only bind two sites simultaneously if it is long enough to reach from one to the
other. This script measures that, because it decides whether the rest of the
question is answerable at all with the existing library.

Three quantities:
  1. the distance between the two pocket centres, from the reconstructed boxes
  2. each compound's maximum intramolecular heavy-atom distance, i.e. its longest
     possible end-to-end span
  3. the gap left over, which is what a linker would have to cover

Usage:
    python dual_pocket_feasibility.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

FTSZ = r"D:/repositories/_ftsZ_read"
BOXES = f"{FTSZ}/data_processed_pocket_boxes.csv"
LIGANDS = f"{FTSZ}/results/tables/vina_rerun_unique_structures.csv"

# Haider 2021 reports these; used to comment on how tight the real sites are.
CRYSTAL_VOLUME = {"BP1": 104.4, "BP2": np.nan}
DYNAMIC_VOLUME = {"BP1": 24.0, "BP2": 119.0}


def max_span(mol: Chem.Mol) -> float:
    """Longest heavy-atom to heavy-atom distance in the lowest-energy conformer."""
    from rdkit.Chem import AllChem

    mh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xC0FFEE
    if AllChem.EmbedMolecule(mh, params) != 0:
        return float("nan")
    conf = mh.GetConformer()
    idx = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
    xyz = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                     conf.GetAtomPosition(i).z] for i in idx])
    # pairwise distances; the maximum is the end-to-end span
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    return float(d.max())


def main() -> None:
    boxes = pd.read_csv(BOXES).set_index("pocket")
    c1 = boxes.loc["BP1", ["center_x", "center_y", "center_z"]].to_numpy(float)
    c2 = boxes.loc["BP2", ["center_x", "center_y", "center_z"]].to_numpy(float)
    centre_gap = float(np.linalg.norm(c1 - c2))

    side = float(boxes.loc["BP1", "size_x"])
    print("=== the two boxes, as reconstructed ===")
    for p in ("BP1", "BP2"):
        row = boxes.loc[p]
        print(f"  {p}: centre ({row.center_x:8.2f}, {row.center_y:8.2f}, {row.center_z:8.2f})"
              f"  box {row.size_x} A cube = {row.size_x**3:.0f} A3"
              f"  ezPocket volume {row.volume_a3:.0f} A3")
    print(f"\n  centre-to-centre distance: {centre_gap:.2f} A")
    print(f"  gap between the two cubes:  {centre_gap - side:.2f} A")
    print(f"  box volume / ezPocket volume: BP1 {side**3/boxes.loc['BP1','volume_a3']:.1f}x, "
          f"BP2 {side**3/boxes.loc['BP2','volume_a3']:.1f}x")

    print("\n=== pocket size from the literature (Haider 2021) ===")
    for p in ("BP1", "BP2"):
        print(f"  {p}: dynamic average {DYNAMIC_VOLUME[p]:.0f} A3"
              + (f", crystal {CRYSTAL_VOLUME[p]:.1f} A3" if not np.isnan(CRYSTAL_VOLUME[p]) else ""))

    d = pd.read_csv(LIGANDS)
    smis = sorted(d.desalted_smiles.dropna().unique())
    print(f"\n=== {len(smis)} unique structures ===")

    rows = []
    for s in smis:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            continue
        rows.append({
            "smiles": s,
            "mw": round(Descriptors.MolWt(mol), 1),
            "heavy": rdMolDescriptors.CalcNumHeavyAtoms(mol),
            "max_span": round(max_span(mol), 2),
        })
    t = pd.DataFrame(rows).dropna(subset=["max_span"])
    print(t.max_span.describe().round(2).to_string())

    span_max = t.max_span.max()
    print(f"\nlongest end-to-end span in the library: {span_max:.2f} A")
    print(f"centre-to-centre distance of the two pockets: {centre_gap:.2f} A")
    print(f"shortfall for the most extended molecule:     {centre_gap - span_max:.2f} A")

    reach = int((t.max_span >= centre_gap).sum())
    print(f"\ncompounds that could geometrically span both centres: {reach} / {len(t)}")

    # even the loosest possible criterion: reach the box edges rather than centres
    loose = centre_gap - side  # gap between cube faces
    print(f"compounds that could bridge the gap between the two boxes ({loose:.1f} A): "
          f"{int((t.max_span >= loose).sum())} / {len(t)}")

    t.to_csv("dual_pocket_feasibility.csv", index=False)

    # the paired subset, for completeness
    both = d.groupby("desalted_smiles").pocket.nunique()
    dual = both[both == 2].index.tolist()
    print(f"\n=== compounds appearing in both pocket screens: {len(dual)} ===")
    for s in dual:
        sub = d[d.desalted_smiles == s]
        span = t.loc[t.smiles == s, "max_span"]
        print(f"  {s[:60]}")
        print(f"    span {float(span.iloc[0]):.1f} A" if len(span) else "    span n/a")
        for r in sub.itertuples(index=False):
            print(f"    {r.pocket}: {r.new_vina_score_kcal_mol:.3f} kcal/mol")


if __name__ == "__main__":
    main()
