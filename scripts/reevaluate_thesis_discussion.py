"""Re-evaluate the MSc thesis's discussion claims with contacts measured from pose.

The thesis argued, in its discussion, that "more hydrophobic residues and more
hydrogen bonds result in a lower binding energy". That is a causal claim: contact
count causes affinity. It was made by reading 2D interaction diagrams.

This measures it. For every compound with a pose in both pockets, it counts

  hydrophobic contacts   ligand C/F and receptor C within 4.0 A
  polar pairs            ligand N/O/S and receptor N/O/S within 3.5 A
  hydrogen bonds         H...acceptor <= 2.5 A with D-H...A >= 120 deg
  residues touched       distinct residues within 4.0 A

then asks the question the thesis did not ask: does the contact count predict a
better score once molecular size is controlled? Size is the obvious alternative
explanation, because a bigger molecule makes more contacts by construction.

Two models per quantity:
  raw            score ~ quantity
  size-adjusted  score ~ quantity + heavy atoms   (and report the partial effect)

Usage:
    python reevaluate_thesis_discussion.py
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from scipy import stats

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parents[1]
RECEPTOR = HERE / "work/receptors/6y1u_B.pdb"
POSES = HERE / "work/paired_poses"
TABLE = HERE / "results/tables/vina_rerun_unique_structures.csv"
OUT = HERE / "results/tables/thesis_claims_reevaluated.csv"

HYDROPHOBIC = {"C", "A", "F", "CL", "BR", "I"}
POLAR = {"N", "O", "S", "NA", "OA", "SA", "NS", "OS"}
CONTACT_CUTOFF = 4.0
POLAR_CUTOFF = 3.5
HBOND_CUTOFF = 2.5
HBOND_ANGLE = 120.0


def read_pdb_atoms(path: Path) -> list[dict]:
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1].upper()
        if not element:
            continue
        atoms.append({
            "xyz": np.array([float(line[30:38]), float(line[38:46]),
                             float(line[46:54])]),
            "element": element,
            "resname": line[17:20].strip(),
            "resseq": line[22:26].strip(),
            "name": line[12:16].strip(),
            "is_h": element == "H",
        })
    return atoms


def read_pdbqt_pose(path: Path) -> list[dict]:
    """First MODEL only; PDBQT carries the AutoDock type in the last column."""
    atoms = []
    started = False
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("MODEL"):
            if started:
                break
            started = True
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        adtype = line[77:79].strip().upper() if len(line) > 77 else ""
        name = line[12:16]
        element = "".join(ch for ch in name if ch.isalpha())[:1].upper()
        if not element and adtype:
            element = adtype[0]
        if not element:
            continue
        is_h = adtype.startswith("H") or element == "H"
        atoms.append({
            "xyz": np.array([float(line[30:38]), float(line[38:46]),
                             float(line[46:54])]),
            "element": element,
            "adtype": adtype,
            "is_h": is_h,
        })
    return atoms


def score_pose(pose_atoms: list[dict], rec_atoms: list[dict]) -> dict:
    lig = [a for a in pose_atoms if not a["is_h"]]
    rec = [a for a in rec_atoms if not a["is_h"]]
    if not lig or not rec:
        return {}

    L = np.array([a["xyz"] for a in lig])
    R = np.array([a["xyz"] for a in rec])
    d = np.linalg.norm(L[:, None, :] - R[None, :, :], axis=-1)

    lig_hydro = np.array([a["element"] in HYDROPHOBIC for a in lig])
    rec_hydro = np.array([a["element"] in HYDROPHOBIC for a in rec])
    lig_polar = np.array([a["element"] in POLAR for a in lig])
    rec_polar = np.array([a["element"] in POLAR for a in rec])

    under = d <= CONTACT_CUTOFF
    hydro = under & lig_hydro[:, None] & rec_hydro[None, :]
    polar = (d <= POLAR_CUTOFF) & lig_polar[:, None] & rec_polar[None, :]

    reskeys = np.array([f"{a['resname']}{a['resseq']}" for a in rec])
    touched = set()
    for i in range(len(lig)):
        for j in np.where(under[i])[0]:
            touched.add(reskeys[j])

    # residue-level hydrophobic contact count: how many distinct residues make at
    # least one hydrophobic contact, which is what the thesis counted by eye
    hydro_res = set()
    for i in range(len(lig)):
        for j in np.where(hydro[i])[0]:
            hydro_res.add(reskeys[j])

    # hydrogen bonds with geometry: ligand donor -> receptor acceptor
    hb = 0
    for a in pose_atoms:
        if not a["is_h"]:
            continue
        # find its parent heavy atom (nearest heavy atom in the ligand)
        dists = np.linalg.norm(L - a["xyz"], axis=1)
        donor = L[int(np.argmin(dists))]
        for j, r_atom in enumerate(rec):
            if not (r_atom["element"] in POLAR):
                continue
            h_to_a = np.linalg.norm(a["xyz"] - r_atom["xyz"])
            if h_to_a > HBOND_CUTOFF:
                continue
            v1 = donor - a["xyz"]
            v2 = r_atom["xyz"] - a["xyz"]
            n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
            if n1 < 1e-6 or n2 < 1e-6:
                continue
            cosang = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1, 1))
            if np.degrees(np.arccos(cosang)) >= HBOND_ANGLE:
                hb += 1

    return {
        "hydrophobic_atom_pairs": int(hydro.sum()),
        "hydrophobic_residues": len(hydro_res),
        "polar_pairs": int(polar.sum()),
        "hbonds": hb,
        "residues_touched": len(touched),
        "n_ligand_heavy": len(lig),
    }


def main() -> None:
    rec = read_pdb_atoms(RECEPTOR)
    print(f"receptor atoms (heavy + H): {len(rec)}")

    src = pd.read_csv(TABLE).dropna(subset=["desalted_smiles"])
    lig = src.drop_duplicates("desalted_smiles").reset_index(drop=True)
    lig["name"] = [f"L{i:03d}" for i in range(len(lig))]
    smi = dict(zip(lig.name, lig.desalted_smiles))

    rows = []
    for pocket in ("BP1", "BP2"):
        for p in sorted((POSES / pocket).glob("*.pdbqt")):
            pose = read_pdbqt_pose(p)
            if not pose:
                continue
            feats = score_pose(pose, rec)
            if not feats:
                continue
            rows.append({"name": p.stem, "pocket": pocket, **feats})

    d = pd.DataFrame(rows)
    print(f"poses analysed: {len(d)}")

    # the score, from the pose file itself
    def parse_score(p: Path) -> float | None:
        for line in p.read_text(errors="replace").splitlines():
            m = re.match(r"^REMARK VINA RESULT:\s*(-?\d+\.\d+)", line)
            if m:
                return float(m.group(1))
        return None

    scores = {}
    for pocket in ("BP1", "BP2"):
        for p in (POSES / pocket).glob("*.pdbqt"):
            s = parse_score(p)
            if s is not None:
                scores[(p.stem, pocket)] = s
    d["score"] = [scores.get((r.name, r.pocket)) for r in d.itertuples()]
    d = d.dropna(subset=["score"])
    d = d[d.score <= 0]          # drop the ones Vina could not place

    # ligand descriptors
    props = {}
    for name, s in smi.items():
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            continue
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
        props[name] = {
            "hac": rdMolDescriptors.CalcNumHeavyAtoms(mol),
            "logp": Crippen.MolLogP(mol),
            "mw": Descriptors.MolWt(mol),
        }
    p_df = pd.DataFrame.from_dict(props, orient="index")
    d = d.join(p_df, on="name")
    d = d.dropna(subset=["hac"])
    print(f"usable rows: {len(d)}  (BP1 {int((d.pocket=='BP1').sum())}, "
          f"BP2 {int((d.pocket=='BP2').sum())})")

    print("\n=== the thesis claims, tested ===")
    quantities = [
        ("hydrophobic_residues", "more hydrophobic residues -> stronger binding"),
        ("hbonds", "more hydrogen bonds -> stronger binding"),
        ("residues_touched", "more residues contacted -> stronger binding"),
        ("polar_pairs", "more polar contacts -> stronger binding"),
    ]

    results = []
    for col, claim in quantities:
        print(f"\n--- {claim} ---")
        for pocket in ("BP1", "BP2"):
            g = d[d.pocket == pocket]
            if len(g) < 10:
                continue
            r_raw = stats.spearmanr(g[col], g.score)
            r_size = stats.spearmanr(g[col], g.hac)
            # partial correlation of score and col, controlling for hac
            def partial(x, y, z):
                rx = stats.rankdata(x)
                ry = stats.rankdata(y)
                rz = stats.rankdata(z)
                rxy = np.corrcoef(rx, ry)[0, 1]
                rxz = np.corrcoef(rx, rz)[0, 1]
                ryz = np.corrcoef(ry, rz)[0, 1]
                num = rxy - rxz * ryz
                den = np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
                return num / den if den > 0 else float("nan")
            pr = partial(g[col].to_numpy(float), g.score.to_numpy(float),
                         g.hac.to_numpy(float))
            print(f"  {pocket}: rho(score, {col}) = {r_raw.statistic:+.3f} "
                  f"(p={r_raw.pvalue:.3g})")
            print(f"        rho({col}, heavy atoms) = {r_size.statistic:+.3f} "
                  f"<- the confound")
            print(f"        partial rho(score, {col} | size) = {pr:+.3f}")
            results.append({
                "claim": claim, "pocket": pocket, "n": len(g),
                "rho_score_vs_quantity": round(float(r_raw.statistic), 3),
                "p_value": round(float(r_raw.pvalue), 4),
                "rho_quantity_vs_size": round(float(r_size.statistic), 3),
                "partial_rho_given_size": round(float(pr), 3),
            })

    res = pd.DataFrame(results)
    res.to_csv(OUT, index=False)
    d.to_csv(HERE / "results/tables/pose_contact_features.csv", index=False)

    print("\n=== summary ===")
    print(res.to_string(index=False))
    print(f"\nwrote {OUT.relative_to(HERE)}")
    print(f"wrote results/tables/pose_contact_features.csv  ({len(d)} rows)")

    print("\n=== reading ===")
    print("  A positive raw rho matches the thesis: more contact, lower score.")
    print("  But if rho(quantity, size) is large and the partial rho collapses,")
    print("  the contact count was a proxy for molecular size, and the causal")
    print("  claim in the discussion is not supported by these data.")


if __name__ == "__main__":
    main()
