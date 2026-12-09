"""Dock every compound into both FtsZ pockets with pocket-sized boxes.

Why a new docking run rather than reusing the old scores
-------------------------------------------------------
The project's original docking had two problems for this question: only 2 of 88
compounds were screened against both pockets, so no paired comparison exists, and the
boxes were 22.5 A cubes (11391 A3) against ezPocket volumes of 669 and 880 A3, which
means the "BP1 score" described a volume 17 times larger than BP1 and overlapping BP2.

This run fixes both: all 88 structures go into both pockets, with 9.1 and 9.6 A boxes
centred on the crystallographic reference ligands.

Settings match the project for comparability where it matters: exhaustiveness 4, seed
20260728, one mode. The box size differs because that is the defect being fixed.

Resume: a pose whose output exists and parses is skipped, so the run is interruptible.

Usage:
    python dock_paired.py --cores 4
"""

from __future__ import annotations

import argparse
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parents[1]
VINA = Path(r"D:\repositories\Beta2AR_SupervisedEnOpt_Screening\tools\vina.exe")
RECEPTOR = HERE / "work/receptors/6y1u_B.pdbqt"
BOXES = HERE / "results/tables/paired_boxes.csv"
LIGAND_TABLE = HERE / "results/tables/vina_rerun_unique_structures.csv"
LIGDIR = HERE / "work/paired_ligands"
POSEDIR = HERE / "work/paired_poses"

EXHAUSTIVENESS = 4
SEED = 20260728
TIMEOUT = 600
# Vina 1.2 writes the score as a REMARK inside the pose file. The stdout affinity
# table is not redistributed into the output, so parsing stdout would silently yield
# None for every ligand while the docking had in fact succeeded.
SCORE = re.compile(r"^REMARK VINA RESULT:\s+(-?\d+\.\d+)")


def prepare_ligand(name: str, smiles: str, out: Path) -> tuple[bool, str]:
    if out.exists() and out.stat().st_size > 0:
        return True, "cached"
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False, "parse"
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        if AllChem.EmbedMolecule(mol, randomSeed=SEED, useRandomCoords=True) != 0:
            return False, "embed"
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=300)
    try:
        setups = MoleculePreparation().prepare(mol)
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    except Exception as exc:  # noqa: BLE001
        return False, f"meeko:{type(exc).__name__}"
    if not ok:
        return False, f"meeko_write:{str(err)[:60]}"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(pdbqt, encoding="utf-8")
    return True, "ok"


def parse_first_mode(pose: Path) -> float | None:
    if not pose.exists() or pose.stat().st_size == 0:
        return None
    for line in pose.read_text(errors="replace").splitlines():
        m = SCORE.match(line)
        if m:
            return float(m.group(1))
    return None


def dock(receptor: Path, ligand: Path, centre, size, out: Path) -> float | None:
    existing = parse_first_mode(out)
    if existing is not None:
        return existing
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(VINA), "--receptor", str(receptor), "--ligand", str(ligand),
        "--center_x", f"{centre[0]:.3f}", "--center_y", f"{centre[1]:.3f}",
        "--center_z", f"{centre[2]:.3f}",
        "--size_x", f"{size:.1f}", "--size_y", f"{size:.1f}", "--size_z", f"{size:.1f}",
        "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", "1",
        "--seed", str(SEED), "--cpu", "1", "--out", str(out),
    ]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return None
    if r.returncode != 0:
        return None
    return parse_first_mode(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cores", type=int, default=4)
    args = ap.parse_args()

    boxes = pd.read_csv(BOXES).set_index("pocket")
    src = pd.read_csv(LIGAND_TABLE).dropna(subset=["desalted_smiles"])
    # one row per unique structure; the same molecule can appear in both old pockets
    lig = src.drop_duplicates("desalted_smiles")[["desalted_smiles"]].reset_index(drop=True)
    lig["name"] = [f"L{i:03d}" for i in range(len(lig))]
    print(f"unique structures: {len(lig)}   pockets: {len(boxes)}   "
          f"runs: {len(lig)*len(boxes)}")

    t0 = time.time()
    prepared = {}
    with ThreadPoolExecutor(max_workers=args.cores) as ex:
        futs = {ex.submit(prepare_ligand, r.name, r.desalted_smiles,
                          LIGDIR / f"{r.name}.pdbqt"): r.name for r in lig.itertuples(index=False)}
        for f in as_completed(futs):
            name = futs[f]
            ok, msg = f.result()
            if ok:
                prepared[name] = LIGDIR / f"{name}.pdbqt"
    print(f"prepared {len(prepared)} / {len(lig)} in {time.time()-t0:.0f}s")

    jobs = []
    for name, path in prepared.items():
        for pocket in boxes.index:
            b = boxes.loc[pocket]
            jobs.append((pocket, name, RECEPTOR, path,
                         (b.center_x, b.center_y, b.center_z), b.box_side_a))
    print(f"docking {len(jobs)} jobs on {args.cores} threads")

    rows = []
    done = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.cores) as ex:
        futs = {ex.submit(dock, rec, p, c, s, POSEDIR / pk / f"{name}.pdbqt"):
                (pk, name) for pk, name, rec, p, c, s in jobs}
        for f in as_completed(futs):
            pk, name = futs[f]
            score = f.result()
            rows.append({"name": name, "pocket": pk, "new_score": score})
            done += 1
            if done % 25 == 0:
                rate = done / max(time.time() - t0, 1e-6)
                print(f"  {done}/{len(jobs)}  {rate*3600:.0f}/h  "
                      f"eta {(len(jobs)-done)/rate/60:.0f} min", flush=True)

    out = pd.DataFrame(rows)
    out = out.merge(lig, on="name", how="left")
    out.to_csv(HERE / "results/tables/paired_docking_scores.csv", index=False)
    ok = int(out.new_score.notna().sum())
    print(f"\ndocked {ok} / {len(out)} in {time.time()-t0:.0f}s")
    print(out.groupby("pocket").new_score.describe().round(3).to_string())


if __name__ == "__main__":
    main()
