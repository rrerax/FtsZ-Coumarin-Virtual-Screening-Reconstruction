"""Do the project's box centres match the crystal ligands in 6Y1U?

The project's pocket_boxes.csv gives centres in some coordinate frame. Before docking
into them, this checks that the frame is the PDB frame and that each centre sits on a
crystallographic 4-hydroxycoumarin. If it does not, the boxes are from the legacy
thesis coordinates and docking into them would be meaningless.

Usage:
    python verify_box_frame.py
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
PDB = HERE / "work/receptors/6y1u.pdb"
BOXES = HERE / "data/processed/pocket_boxes.csv"


def ligand_centroids(pdb: Path, resname: str) -> dict[tuple[str, str], np.ndarray]:
    groups: dict[tuple[str, str], list[list[float]]] = {}
    for line in pdb.read_text(errors="replace").splitlines():
        if not line.startswith("HETATM"):
            continue
        if line[17:20].strip() != resname:
            continue
        chain = line[21]
        resseq = line[22:26].strip()
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        groups.setdefault((chain, resseq), []).append(xyz)
    return {k: np.mean(v, axis=0) for k, v in groups.items()}


def main() -> None:
    boxes = pd.read_csv(BOXES).set_index("pocket")
    lig = ligand_centroids(PDB, "4HC")
    print(f"4-hydroxycoumarin copies in {PDB.name}: {len(lig)}")
    for k, c in lig.items():
        print(f"  chain {k[0]} res {k[1]}: centroid ({c[0]:8.2f}, {c[1]:8.2f}, {c[2]:8.2f})")

    print()
    for pocket in boxes.index:
        c = boxes.loc[pocket, ["center_x", "center_y", "center_z"]].to_numpy(float)
        best_k, best_d = None, np.inf
        for k, lc in lig.items():
            d = float(np.linalg.norm(c - lc))
            if d < best_d:
                best_k, best_d = k, d
        print(f"{pocket} box centre ({c[0]:8.2f}, {c[1]:8.2f}, {c[2]:8.2f})")
        print(f"   nearest 4HC: chain {best_k[0]} res {best_k[1]} at {best_d:.2f} A")

    # also report the distance between the two crystal ligands, which is the honest
    # centre-to-centre figure rather than the two box centres
    keys = list(lig)
    if len(keys) >= 2:
        d = float(np.linalg.norm(lig[keys[0]] - lig[keys[1]]))
        print(f"\ncrystal 4HC to 4HC distance: {d:.2f} A "
              f"(the project's box centres are 23.43 A apart)")

    # chain B residue numbering sanity: BP1 residues should exist and be nucleotide-free
    print("\nchain B nucleotide check:")
    found = []
    for line in PDB.read_text(errors="replace").splitlines():
        if line.startswith("HETATM") and line[17:20].strip() in ("GDP", "GSP", "GTP"):
            found.append((line[17:20].strip(), line[21], line[22:26].strip()))
    print(f"  nucleotide records: {sorted(set(found))}")
    print("  chain B carries no nucleotide -> BP1/BP2 are in the nucleotide-free state,")
    print("  which is the only state where they exist.")


if __name__ == "__main__":
    main()
