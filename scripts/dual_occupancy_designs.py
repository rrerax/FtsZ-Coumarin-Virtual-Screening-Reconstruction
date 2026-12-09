"""Quantitative comparison of two dual-occupancy designs for FtsZ BP1 + BP2.

Design A: one bivalent molecule, one head per pocket.
Design B: two separate small molecules, one per pocket.

These are not two versions of the same idea. A's cooperativity is intramolecular and
comes from effective concentration: once the first head is bound, the second head is
tethered nearby at a very high local concentration. B's cooperativity is
intermolecular and, without a protein conformational coupling, is simply the product
of two independent binding probabilities. The two therefore scale completely
differently with concentration, and only one of them can be constrained by this
project's docking scores.

All numbers below are order-of-magnitude estimates with the assumptions named.

Usage:
    python dual_occupancy_designs.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
TABLES = HERE / "results/tables"

R = 1.98720425864083e-3   # kcal/(mol K)
T = 298.15
RT = R * T                # kcal/mol
NA = 6.02214076e23


def effective_concentration(linker_len_a: float) -> float:
    """Molar effective concentration of a chain end near its other end.

    Spherical-volume approximation: the second head explores a sphere of radius equal
    to the linker's end-to-end length. This overestimates for a flexible chain, since
    the real end-to-end distribution is broader than a hard sphere, so the result is
    reported as an upper bound. Published tethers of 10-20 A give 1-100 mM, which
    brackets what this produces.
    """
    v_a3 = (4.0 / 3.0) * math.pi * linker_len_a ** 3
    v_l = v_a3 * 1e-27          # A^3 -> L
    return 1.0 / (NA * v_l)     # mol/L


def avidity_gain(c_eff_m: float, kd_second_m: float) -> float:
    """Free-energy gain from tethering, kcal/mol. dG = -RT ln(1 + C_eff/Kd)."""
    return -RT * math.log(1.0 + c_eff_m / kd_second_m)


def joint_occupancy(conc_a: float, kd_a: float, conc_b: float, kd_b: float,
                    alpha: float = 1.0) -> tuple[float, float, float]:
    """Fractions of protein with A only, B only, and both.

    alpha is the cooperativity factor: alpha > 1 means binding one site raises the
    affinity of the other. Mass balance is done exactly rather than by assuming the
    free concentrations equal the total.
    """
    # equilibrium: P, PA, PB, PAB
    # Kd_a = [P][A]/[PA], Kd_b = [P][B]/[PB], Kd_a*Kd_b/alpha = [P][A][B]/[PAB]
    # solve for [P] by bisection on total protein = 1
    def denom(p):
        a = p * conc_a / kd_a
        b = p * conc_b / kd_b
        ab = p * conc_a * conc_b * alpha / (kd_a * kd_b)
        return p + a + b + ab

    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        tot = denom(mid)
        if tot > 1.0:
            hi = mid
        else:
            lo = mid
    p = (lo + hi) / 2
    fa = p * conc_a / kd_a
    fb = p * conc_b / kd_b
    fab = p * conc_a * conc_b * alpha / (kd_a * kd_b)
    return fa, fb, fab


def main() -> None:
    out = {}

    # ---------------------------------------------------------------- geometry
    boxes = pd.read_csv(HERE / "data/processed/pocket_boxes.csv").set_index("pocket")
    c1 = boxes.loc["BP1", ["center_x", "center_y", "center_z"]].to_numpy(float)
    c2 = boxes.loc["BP2", ["center_x", "center_y", "center_z"]].to_numpy(float)
    centre_gap = float(np.linalg.norm(c1 - c2))

    # Equivalent-sphere radii from the crystal volumes in Haider 2021
    v_bp1, v_bp2 = 104.4, 146.6     # A^3, crystal
    r_bp1 = (3 * v_bp1 / (4 * math.pi)) ** (1 / 3)
    r_bp2 = (3 * v_bp2 / (4 * math.pi)) ** (1 / 3)

    # The linker runs between the two heads where they exit their pockets, so it
    # spans the centre distance minus roughly one pocket radius at each end.
    linker_span = centre_gap - r_bp1 - r_bp2

    print("=== geometry ===")
    print(f"  centres: {centre_gap:.2f} A apart")
    print(f"  equivalent-sphere radii from crystal volume: "
          f"BP1 {r_bp1:.2f} A, BP2 {r_bp2:.2f} A")
    print(f"  linker must therefore span about {linker_span:.1f} A")
    n_bonds = linker_span / 1.27    # projected C-C advance along an extended chain
    print(f"  ~{n_bonds:.0f} collinear bonds, i.e. ~{n_bonds:.0f} atoms in the linker")

    # ------------------------------------------------------- design A: avidity
    print("\n=== design A: one bivalent molecule ===")
    print("  tether length vs effective concentration vs affinity gain")
    print(f"  {'span (A)':>9s} {'C_eff (mM)':>12s} {'gain at Kd2=10 uM':>20s} "
          f"{'gain at Kd2=100 uM':>21s}")
    rows_a = []
    for span in (10, 12, 14, 16, 18, 20, 23):
        ce = effective_concentration(span)
        g10 = avidity_gain(ce, 10e-6)
        g100 = avidity_gain(ce, 100e-6)
        print(f"  {span:9.0f} {ce*1e3:12.1f} {g10:20.1f} {g100:21.1f}")
        rows_a.append({"span_a": span, "c_eff_mm": round(ce * 1e3, 2),
                       "gain_kd10um": round(g10, 2), "gain_kd100um": round(g100, 2)})

    ce_actual = effective_concentration(linker_span)
    gain_upper = avidity_gain(ce_actual, 10e-6)
    print(f"\n  at the required {linker_span:.1f} A linker: C_eff = {ce_actual*1e3:.1f} mM,")
    print(f"  upper-bound gain {gain_upper:.1f} kcal/mol for a 10 uM second head")
    # Costs that cancel part of it. gain_upper is negative when favourable, so the
    # costs are added back toward zero rather than subtracted.
    cost_desolv, cost_entropy = 1.5, 1.0
    net = gain_upper + cost_desolv + cost_entropy
    print(f"  minus linker desolvation ~{cost_desolv} and residual entropy ~{cost_entropy}:")
    print(f"  net expected gain {net:.1f} kcal/mol  =  {10**(-net/1.36):.1f}x tighter")
    print(f"  (upper bound before costs: {10**(-gain_upper/1.36):.0f}x)")

    # ---------------------------------------------------------- design B: pair
    print("\n=== design B: two separate molecules, independent binding ===")
    print("  probability of simultaneous occupancy, both at the same concentration,")
    print("  each Kd assumed 10 uM")
    kd = 10e-6
    print(f"  {'conc (uM)':>10s} {'f_A':>7s} {'f_B':>7s} {'f_both':>8s} {'f_both, alpha=10':>18s}")
    rows_b = []
    for conc_um in (1, 3, 10, 30, 100, 300):
        conc = conc_um * 1e-6
        fa, fb, fab = joint_occupancy(conc, kd, conc, kd, alpha=1.0)
        _, _, fab10 = joint_occupancy(conc, kd, conc, kd, alpha=10.0)
        print(f"  {conc_um:10.0f} {fa:7.3f} {fb:7.3f} {fab:8.3f} {fab10:18.3f}")
        rows_b.append({"conc_um": conc_um, "f_a": round(fa, 4), "f_b": round(fb, 4),
                       "f_both": round(fab, 4), "f_both_alpha10": round(fab10, 4)})

    # concentration needed for 80% dual occupancy
    target = 0.80
    needed = []
    for conc_um in np.logspace(-1, 4, 400):
        conc = conc_um * 1e-6
        _, _, fab = joint_occupancy(conc, kd, conc, kd, alpha=1.0)
        if fab >= target:
            needed.append(conc_um)
            break
    print(f"\n  independent case: {needed[0]:.0f} uM each is needed for {target:.0%} dual occupancy,")
    print(f"  i.e. {needed[0]/10:.1f}x the Kd. That is usually past the solubility limit.")

    # with cooperativity
    needed_alpha = []
    for conc_um in np.logspace(-1, 4, 400):
        conc = conc_um * 1e-6
        _, _, fab = joint_occupancy(conc, kd, conc, kd, alpha=10.0)
        if fab >= target:
            needed_alpha.append(conc_um)
            break
    print(f"  with alpha = 10 (BP2 occupancy stabilising BP1): "
          f"{needed_alpha[0] if needed_alpha else float('nan'):.0f} uM each")

    # -------------------------------------------------- the project's own numbers
    print("\n=== what this project's docking can and cannot constrain ===")
    an = pd.read_csv(TABLES / "bp1_bp2_score_anatomy.csv")
    # convert the best score in each pocket to an implied Kd via dG = RT ln Kd
    best = an.loc[an.groupby("pocket").new_vina_score_kcal_mol.idxmin()]
    for r in best.itertuples(index=False):
        dg = r.new_vina_score_kcal_mol
        kd_impl = math.exp(dg / RT)
        print(f"  {r.pocket} best score {dg:+.2f} kcal/mol -> implied Kd "
              f"{kd_impl:.2e} M (Vina is not calibrated for this, order-of-magnitude only)")

    print("\n  Design B is estimable: its joint occupancy needs only the two Kds,")
    print("  and the docking scores give order-of-magnitude values for both.")
    print("  Design A is not estimable from docking at all: the tether's entropic")
    print("  cost and preferred conformation are not in any score this project has.")

    out = {
        "centre_gap_a": round(centre_gap, 2),
        "linker_span_a": round(linker_span, 1),
        "equivalent_radii_a": {"BP1": round(r_bp1, 2), "BP2": round(r_bp2, 2)},
        "design_A": {"c_eff_mm": round(ce_actual * 1e3, 2),
                     "gain_upper_kcal": round(gain_upper, 2),
                     "net_after_costs_kcal": round(net, 2),
                     "fold_in_kd_upper": round(10 ** (-gain_upper / 1.36), 1),
                     "fold_in_kd_net": round(10 ** (-net / 1.36), 1),
                     "table": rows_a},
        "design_B": {"table": rows_b,
                     "conc_for_80pct_independent_um": round(float(needed[0]), 1),
                     "conc_for_80pct_alpha10_um":
                         round(float(needed_alpha[0]), 1) if needed_alpha else None},
    }
    (HERE / "results/tables/dual_occupancy_designs.json").write_text(json.dumps(out, indent=2))
    print("\nwrote results/tables/dual_occupancy_designs.json")


if __name__ == "__main__":
    main()
