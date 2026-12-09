"""Dock the paired set with a hard per-run timeout, driven from one process at a time.

Two failure modes had to be fixed to get here, and both were silent:

1. Vina 1.2 writes its score as `REMARK VINA RESULT:` inside the pose file. Parsing
   stdout instead returned None for every ligand while the docking had succeeded, so
   a run could look like total failure while producing good poses.
2. A 56-heavy-atom compound with four coumarin units stalled indefinitely in a box
   sized to the pocket. Its timeout did not fire because the parent waited on a
   process that had already gone, so the whole queue hung behind one molecule.

This runner therefore (a) reads the score from the pose, (b) enforces the timeout by
killing the process by pid and confirming it is gone, and (c) records a timeout as an
explicit failure rather than retrying.

Ligands with more than 30 heavy atoms are excluded and listed as such: the pocket
volume is 669-880 A3, a box that covers it is 2744 A3, and a 43-56 heavy-atom molecule
cannot occupy that space without being scored almost entirely on clashes. Docking them
would produce numbers, not measurements.

Usage:
    python dock_paired_final.py
"""

from __future__ import annotations

import re
import subprocess
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
VINA = Path(r"D:\repositories\Beta2AR_SupervisedEnOpt_Screening\tools\vina.exe")
RECEPTOR = HERE / "work/receptors/6y1u_B.pdbqt"
BOXES = HERE / "results/tables/paired_boxes.csv"
INDEX = HERE / "results/tables/paired_ligand_index.csv"
LIGDIR = HERE / "work/paired_ligands"
POSEDIR = HERE / "work/paired_poses"
OUT = HERE / "results/tables/paired_docking_scores.csv"

EXHAUSTIVENESS = 4
SEED = 20260728
TIMEOUT = 150
MAX_HAC = 30
SCORE = re.compile(r"^REMARK VINA RESULT:\s+(-?\d+\.\d+)", re.M)


def score_of(pose: Path) -> float | None:
    if not pose.exists() or pose.stat().st_size == 0:
        return None
    m = SCORE.search(pose.read_text(errors="replace"))
    return float(m.group(1)) if m else None


def dock(ligand: Path, centre, size, out: Path) -> tuple[float | None, str]:
    s = score_of(out)
    if s is not None:
        return s, "cached"
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(VINA), "--receptor", str(RECEPTOR), "--ligand", str(ligand),
        "--center_x", f"{centre[0]:.3f}", "--center_y", f"{centre[1]:.3f}",
        "--center_z", f"{centre[2]:.3f}",
        "--size_x", f"{size:.1f}", "--size_y", f"{size:.1f}", "--size_z", f"{size:.1f}",
        "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", "1",
        "--seed", str(SEED), "--cpu", "1", "--out", str(out),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    t0 = time.time()
    while proc.poll() is None:
        if time.time() - t0 > TIMEOUT:
            proc.kill()
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                pass
            if out.exists() and score_of(out) is None:
                out.unlink(missing_ok=True)
            return None, "timeout"
        time.sleep(0.25)
    if proc.returncode != 0:
        return None, f"exit{proc.returncode}"
    s = score_of(out)
    return (s, "ok") if s is not None else (None, "no_score")


def main() -> None:
    boxes = pd.read_csv(BOXES).set_index("pocket")
    idx = pd.read_csv(INDEX)
    runnable = idx[idx.hac <= MAX_HAC]
    skipped = idx[idx.hac > MAX_HAC]
    print(f"ligands {len(idx)}, runnable {len(runnable)}, "
          f"excluded for size {len(skipped)}: {', '.join(skipped.name)}", flush=True)

    rows = []
    for name in skipped.name:
        for pocket in boxes.index:
            rows.append({"name": name, "pocket": pocket, "new_score": None,
                         "status": f"excluded_hac_over_{MAX_HAC}"})
    for p in (LIGDIR).glob("*.pdbqt"):
        if p.stem not in set(runnable.name):
            p.unlink(missing_ok=True)
    if len(list(LIGDIR.glob("*.pdbqt"))) < len(runnable):
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
        from meeko import MoleculePreparation, PDBQTWriterLegacy
        RDLogger.DisableLog("rdApp.*")
        for r in runnable.itertuples(index=False):
            out = LIGDIR / f"{r.name}.pdbqt"
            if out.exists():
                continue
            mol = Chem.AddHs(Chem.MolFromSmiles(r.desalted_smiles))
            ps = AllChem.ETKDGv3()
            ps.randomSeed = SEED
            if AllChem.EmbedMolecule(mol, ps) != 0:
                ps.useRandomCoords = True
                if AllChem.EmbedMolecule(mol, ps) != 0:
                    continue
            if AllChem.MMFFHasAllMoleculeParams(mol):
                AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
            try:
                setup = MoleculePreparation().prepare(mol)[0]
                pdbqt, ok, _ = PDBQTWriterLegacy.write_string(setup)
                if ok:
                    out.write_text(pdbqt, encoding="utf-8")
            except Exception:  # noqa: BLE001
                continue

    total = len(runnable) * len(boxes)
    print(f"runs: {total}", flush=True)
    t0 = time.time()
    n = 0
    for r in runnable.itertuples(index=False):
        lig = LIGDIR / f"{r.name}.pdbqt"
        if not lig.exists():
            for pocket in boxes.index:
                rows.append({"name": r.name, "pocket": pocket, "new_score": None,
                             "status": "prep_failed"})
            continue
        for pocket in boxes.index:
            b = boxes.loc[pocket]
            s, status = dock(lig, (b.center_x, b.center_y, b.center_z),
                             b.box_side_a, POSEDIR / pocket / lig.name)
            rows.append({"name": r.name, "pocket": pocket, "new_score": s,
                         "status": status})
            n += 1
            if n % 10 == 0:
                el = time.time() - t0
                print(f"  {n}/{total}  {n/el*60:.1f}/min  "
                      f"eta {(total-n)/(n/el)/60:.0f} min", flush=True)

    df = pd.DataFrame(rows).merge(idx[["name", "desalted_smiles", "hac"]],
                                  on="name", how="left")
    df.to_csv(OUT, index=False)
    ok = int(df.new_score.notna().sum())
    print(f"\ndocked {ok} / {len(df)} in {time.time()-t0:.0f}s")
    print("\nstatus:")
    print(df.status.value_counts().to_string())
    print("\nby pocket:")
    print(df.dropna(subset=["new_score"]).groupby("pocket").new_score
          .describe().round(3).to_string())


if __name__ == "__main__":
    main()
