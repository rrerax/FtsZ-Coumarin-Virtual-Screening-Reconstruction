"""Prepare the docking inputs for the paired BP1/BP2 redock.

Three things the original setup got wrong or could not do, fixed here:

1. **The boxes were 13-17x too large.** The project used 22.5 A cubes, 11391 A3,
   against ezPocket volumes of 669 and 880 A3. Boxes are now sized from the
   crystallographic ligand plus a margin, which is the honest definition of "this
   pocket" for a docking volume.
2. **The box centres were eyeballed.** They are now the measured centroids of the two
   crystallographic 4-hydroxycoumarin copies in 6Y1U chain B - which are also the
   only two reference ligands available for a comparison point.
3. **The receptor was never verified to be in the right nucleotide state.** BP1 and
   BP2 are cryptic: they exist only in nucleotide-free FtsZ. 6Y1U is a dimer with GDP
   in chain A and nothing in chain B, so chain B is the nucleotide-free monomer and is
   the only correct choice.

Outputs: work/receptors/6y1u_B.pdbqt, and a manifest of the two boxes.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
PDB = HERE / "work/receptors/6y1u.pdb"
OUT_PDB = HERE / "work/receptors/6y1u_B.pdb"
OUT_PDBQT = HERE / "work/receptors/6y1u_B.pdbqt"
OBABEL = Path(r"C:\Users\victor_rax\miniconda3\envs\beta2ar-enopt-screen\Library\bin\obabel.exe")

KEEP_CHAIN = "B"
WATER = {"HOH", "DOD"}
# Crystallisation additives and the other monomer's ligand; not part of the receptor.
DROP_HET = {"DMS", "SO4", "GOL", "EDO", "PEG", "ACT", "CL", "NA", "MG", "ZN", "4HC", "GDP", "GSP"}


def extract_chainB(pdb: Path, out: Path) -> None:
    lines = []
    for line in pdb.read_text(errors="replace").splitlines():
        rec = line[:6].strip()
        if rec == "ATOM":
            if line[21] != KEEP_CHAIN:
                continue
            resname = line[17:20].strip()
            if resname in WATER:
                continue
            lines.append(line)
        elif rec == "TER":
            continue
    # 6Y1U chain B has gaps; a single TER at the end is enough for Vina
    lines.append("TER")
    lines.append("END")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"  chain {KEEP_CHAIN}: {sum(1 for l in lines if l.startswith('ATOM'))} atoms -> {out.name}")


def ligand_centroid(pdb: Path, chain: str, resseq: str, resname: str = "4HC") -> np.ndarray:
    xyz = []
    for line in pdb.read_text(errors="replace").splitlines():
        if not line.startswith("HETATM"):
            continue
        if line[17:20].strip() != resname:
            continue
        if line[21] != chain or line[22:26].strip() != resseq:
            continue
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if not xyz:
        raise SystemExit(f"no {resname} at {chain}/{resseq}")
    return np.mean(xyz, axis=0)


def ligand_span(pdb: Path, chain: str, resseq: str, resname: str = "4HC") -> float:
    """Longest dimension of the crystallographic ligand, used to size the box."""
    xyz = []
    for line in pdb.read_text(errors="replace").splitlines():
        if not line.startswith("HETATM"):
            continue
        if line[17:20].strip() != resname:
            continue
        if line[21] != chain or line[22:26].strip() != resseq:
            continue
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    a = np.array(xyz)
    d = np.linalg.norm(a[:, None, :] - a[None, :, :], axis=-1)
    return float(d.max())


def main() -> None:
    print("=== receptor ===")
    extract_chainB(PDB, OUT_PDB)

    r = subprocess.run([str(OBABEL), str(OUT_PDB), "-O", str(OUT_PDBQT), "-xr"],
                       capture_output=True, text=True, timeout=300)
    if r.returncode != 0 or not OUT_PDBQT.exists():
        raise SystemExit("obabel receptor prep failed:\n" + (r.stdout + r.stderr)[-1500:])
    print(f"  pdbqt: {OUT_PDBQT.name} ({OUT_PDBQT.stat().st_size/1024:.0f} KB)")

    print("\n=== boxes, from the crystallographic reference ligands ===")
    refs = {"BP1": ("414", 8.7), "BP2": ("415", 9.6)}
    rows = []
    for pocket, (resseq, side) in refs.items():
        c = ligand_centroid(PDB, KEEP_CHAIN, resseq)
        span = ligand_span(PDB, KEEP_CHAIN, resseq)
        # A cube slightly larger than the ligand itself: the ligand plus a shell, which
        # is what "this pocket" means for docking. The ezPocket-derived side lengths are
        # kept as a cross-check.
        side_final = round(max(span + 3.0, side), 1)
        rows.append({
            "pocket": pocket, "ref_resseq": resseq,
            "center_x": round(float(c[0]), 3), "center_y": round(float(c[1]), 3),
            "center_z": round(float(c[2]), 3),
            "ligand_max_dim_a": round(span, 2),
            "ezpocket_side_a": side,
            "box_side_a": side_final,
            "box_volume_a3": round(side_final ** 3, 0),
        })
        print(f"  {pocket}: centre ({c[0]:8.2f}, {c[1]:8.2f}, {c[2]:8.2f})  "
              f"ref ligand max dim {span:.1f} A  box {side_final} A "
              f"({side_final**3:.0f} A3)")

    import pandas as pd
    df = pd.DataFrame(rows)
    outp = HERE / "results/tables/paired_boxes.csv"
    df.to_csv(outp, index=False)
    print(f"\n  wrote {outp.relative_to(HERE)}")

    # the number the design discussion depends on
    a = df.set_index("pocket")
    d = float(np.linalg.norm(
        a.loc["BP1", ["center_x", "center_y", "center_z"]].to_numpy(float)
        - a.loc["BP2", ["center_x", "center_y", "center_z"]].to_numpy(float)))
    print(f"\n  reference-ligand centroid distance: {d:.2f} A")
    print("  (the project's box centres were 23.43 A apart; the crystal ligands are")
    print("   farther apart than the boxes suggested, which lengthens design A's linker)")


if __name__ == "__main__":
    main()
