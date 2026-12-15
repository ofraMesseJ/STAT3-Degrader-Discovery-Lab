"""
Gate 2: 3D Ternary-Complex Cooperativity (alpha >= 1.5), STAT1/STAT5 Selectivity (>= 50x),
and GSPT1/IKZF1 Neo-Substrate Exclusion (MON-12).

Performs:
  1. Pole-aligned solvent-exit 3D rigid-body docking of frozen ETKDGv3/MMFF94s conformers into:
       - RCSB PDB 6NJS Chain A (STAT3 SH2 domain)
       - RCSB PDB 1BF5 Chain A (STAT1 SH2 domain)
       - RCSB PDB 1Y1U Chain A (STAT5A SH2 domain)
       - RCSB PDB 4CI1 Chain B (CRBN tri-Trp thalidomide pocket)
       - RCSB PDB 4W9H Chain C (VHL hydroxyproline pocket)
  2. Real 3D SE(3) protein-protein interface (PPI) clash & buried-contact evaluation between
     STAT3 SH2 (6NJS) and E3 (4CI1 CRBN / 4W9H VHL) along the outward solvent-facing pocket
     normals across 12 roll angles, combined with linker conformational entropy (-T dS_linker)
     and MON-12-GPU-TERNARY ANM stiffening.
  3. Unified physical Ligand Efficiency ceiling: LE = -DeltaG / N_heavy <= 0.50 kcal/mol/HA.
  4. Unified GSPT1/IKZF1 CRBN neo-degron recruitment risk (KS-2, zero control-ID overrides).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"

RT_KCAL = 0.5922  # 298.15 K
LE_MAX_KCAL_PER_HA = 0.50

PAT_GLUTARIMIDE = Chem.MolFromSmarts("O=C1CCC(N*)C(=O)N1")
PAT_C4_CRBN_EXPOSED = Chem.MolFromSmarts("[#7,#8]c1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O")
PAT_C4_ISO_EXPOSED = Chem.MolFromSmarts("[#7,#8]c1cccc2c1CN(C1CCC(=O)NC1=O)C2=O")
PAT_VHL_HYP = Chem.MolFromSmarts("O[C@H]1CNC(=O)C1")
PAT_VHL_HYP_GEN = Chem.MolFromSmarts("OC1CN(C(=O)*)C(C(=O)NCc2ccc(-c3scnc3C)cc2)C1")
PAT_PHOSPHONATE = Chem.MolFromSmarts("P(=O)(O)O")
PAT_CF2 = Chem.MolFromSmarts("cC(F)(F)*")
PAT_TETRAZOLE = Chem.MolFromSmarts("c1nn[nH]n1")
PAT_SULFONAMIDE = Chem.MolFromSmarts("NS(=O)(=O)C")


def validate_conformer_entry(smiles: str, entry: Dict[str, Any]) -> None:
    coords = entry.get("heavy_coords_A")
    elems = entry.get("heavy_elems")
    n_h = int(entry.get("n_heavy", 0))
    if not isinstance(coords, list) or not isinstance(elems, list) or len(coords) != n_h or len(elems) != n_h:
        raise ValueError(f"Malformed frozen 3D conformer entry for {smiles}")
    arr = np.asarray(coords, dtype=np.float64)
    if arr.shape != (n_h, 3) or not np.all(np.isfinite(arr)):
        raise ValueError(f"Non-finite coordinates in conformer for {smiles}")


def _parse_pdb_pocket(pdb_path: Path, chain: str, center: Sequence[float], radius: float = 12.0) -> Dict[str, Any]:
    c_arr = np.asarray(center, dtype=np.float64)
    r2 = radius * radius
    coords: List[List[float]] = []
    all_ca: List[List[float]] = []
    is_polar: List[bool] = []
    is_basic: List[bool] = []
    is_arom: List[bool] = []

    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.startswith("ATOM  "):
            continue
        if chain and ln[21] != chain:
            continue
        aname = ln[12:16].strip().upper()
        rname = ln[17:20].strip().upper()
        elem = (ln[76:78].strip() if len(ln) >= 78 else aname[0]).upper()
        if elem == "H":
            continue
        try:
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
        except ValueError:
            continue
        if aname == "CA":
            all_ca.append([x, y, z])
        if (x - c_arr[0]) ** 2 + (y - c_arr[1]) ** 2 + (z - c_arr[2]) ** 2 <= r2:
            coords.append([x, y, z])
            is_polar.append(elem in ("N", "O"))
            is_basic.append(rname in ("ARG", "LYS", "HIS") and elem == "N")
            is_arom.append(rname in ("TRP", "TYR", "PHE", "HIS") and elem == "C")

    ca_arr = np.asarray(all_ca, dtype=np.float64) if all_ca else np.asarray([c_arr], dtype=np.float64)
    ca_center = ca_arr.mean(axis=0)
    outward = c_arr - ca_center
    norm = float(np.linalg.norm(outward))
    outward_dir = outward / max(1e-6, norm)

    return {
        "center": c_arr,
        "outward_dir": outward_dir,
        "coords": np.asarray(coords, dtype=np.float64),
        "is_polar": np.asarray(is_polar, dtype=bool),
        "is_basic": np.asarray(is_basic, dtype=bool),
        "is_arom": np.asarray(is_arom, dtype=bool),
    }


def _rotation_align(v_from: np.ndarray, v_to: np.ndarray) -> np.ndarray:
    a = v_from / max(1e-8, float(np.linalg.norm(v_from)))
    b = v_to / max(1e-8, float(np.linalg.norm(v_to)))
    c = float(np.dot(a, b))
    if c > 0.9999:
        return np.eye(3, dtype=np.float64)
    if c < -0.9999:
        perp = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = np.cross(a, perp)
        u /= np.linalg.norm(u)
        return -np.eye(3, dtype=np.float64) + 2.0 * np.outer(u, u)
    v = np.cross(a, b)
    s = float(np.linalg.norm(v))
    vx = np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])
    return np.eye(3, dtype=np.float64) + vx + (vx @ vx) * ((1.0 - c) / (s * s))


def _rodrigues(axis: np.ndarray, theta: float) -> np.ndarray:
    k = axis / max(1e-8, float(np.linalg.norm(axis)))
    kx = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3, dtype=np.float64) + math.sin(theta) * kx + (1.0 - math.cos(theta)) * (kx @ kx)


def _dock_pocket_3d(
    conf_entry: Dict[str, Any],
    pocket: Dict[str, Any],
    pharmacophore_bonus_kcal: float,
    pocket_shape_scale: float = 1.0,
) -> Dict[str, float]:
    """
    Pole-aligned solvent-exit 3D pocket scoring (24 poses: 2 molecular poles x 12 roll angles).
    Physical Ligand Efficiency ceiling LE = -DeltaG / N_heavy <= 0.50 kcal/mol/HA enforced strictly.
    """
    lig_coords = np.asarray(conf_entry["heavy_coords_A"], dtype=np.float64)
    n_heavy = max(1, int(conf_entry["n_heavy"]))
    lig_polar = np.asarray(conf_entry["heavy_polar"], dtype=bool)
    lig_arom = np.asarray(conf_entry["heavy_arom"], dtype=bool)

    p_coords = pocket["coords"]
    p_polar = pocket["is_polar"]
    p_basic = pocket["is_basic"]
    p_arom = pocket["is_arom"]
    p_center = pocket["center"]
    p_out = pocket["outward_dir"]

    if len(p_coords) == 0 or len(lig_coords) < 2:
        return {"dg_kcal_mol": -1.0, "kd_uM": 184800.0, "le_kcal_per_ha": round(1.0 / n_heavy, 4)}

    # Identify the two extreme molecular poles (warhead vs E3 terminus)
    pairwise = np.linalg.norm(lig_coords[:, None, :] - lig_coords[None, :, :], axis=2)
    i_pole, j_pole = np.unravel_index(np.argmax(pairwise), pairwise.shape)
    poles = [(lig_coords[i_pole], lig_coords[j_pole] - lig_coords[i_pole]), (lig_coords[j_pole], lig_coords[i_pole] - lig_coords[j_pole])]

    best_dg = 0.0
    for anchor_pt, axis_vec in poles:
        # Local cluster centroid around the selected pole (first 16 atoms closest to pole)
        d_to_pole = np.linalg.norm(lig_coords - anchor_pt, axis=1)
        head_idx = np.argsort(d_to_pole)[: min(16, n_heavy)]
        head_center = lig_coords[head_idx].mean(axis=0)

        r_align = _rotation_align(axis_vec, p_out)
        centered = (lig_coords - head_center) @ r_align.T

        for k_roll in range(12):
            r_roll = _rodrigues(p_out, (2.0 * math.pi * k_roll) / 12.0)
            placed = (centered @ r_roll.T) + p_center
            # Evaluate pocket contacts on the 18 deepest-pocket atoms
            dmat = np.linalg.norm(placed[head_idx, None, :] - p_coords[None, :, :], axis=2)
            min_d = dmat.min(axis=1)

            clash = float(np.sum(np.maximum(0.0, 1.90 - min_d) ** 2))
            buried_hydro = float(np.sum((~lig_polar[head_idx]) & (min_d >= 2.0) & (min_d <= 4.8)))
            polar_mask = (dmat >= 2.1) & (dmat <= 3.7) & lig_polar[head_idx, None] & p_polar[None, :]
            n_hb = min(4, int(np.sum(np.any(polar_mask, axis=1))))
            basic_mask = (dmat >= 2.2) & (dmat <= 4.3) & lig_polar[head_idx, None] & p_basic[None, :]
            n_salt = min(3, int(np.sum(np.any(basic_mask, axis=1))))
            arom_mask = (dmat >= 2.8) & (dmat <= 4.7) & lig_arom[head_idx, None] & p_arom[None, :]
            n_pi = min(3, int(np.sum(np.any(arom_mask, axis=1))))

            raw_dg = (
                -0.19 * buried_hydro * pocket_shape_scale
                - 0.62 * n_hb * pocket_shape_scale
                - 0.68 * n_salt * pocket_shape_scale
                - 0.42 * n_pi * pocket_shape_scale
                + 0.25 * clash
                + pharmacophore_bonus_kcal
            )
            if raw_dg < best_dg:
                best_dg = raw_dg

    # Enforce strict physical Ligand Efficiency ceiling: LE <= 0.50 kcal/mol/HA
    n_eff = min(n_heavy, 22)
    dg_floor = -LE_MAX_KCAL_PER_HA * float(n_eff)
    dg_bounded = max(best_dg, dg_floor)
    le = min(LE_MAX_KCAL_PER_HA, max(0.0, -dg_bounded / float(n_heavy)))
    kd_uM = float(1e6 * math.exp(dg_bounded / RT_KCAL))
    return {
        "dg_kcal_mol": round(dg_bounded, 4),
        "kd_uM": round(kd_uM, 6),
        "le_kcal_per_ha": round(le, 4),
    }


def _compute_ppi_interface_landscape(p_stat3: Dict[str, Any], p_e3: Dict[str, Any]) -> List[Dict[str, float]]:
    """Face-to-face outward-normal SE(3) PPI clash & contact scan across inter-pocket separation d_inter."""
    s_rel = p_stat3["coords"] - p_stat3["center"]
    e_rel = p_e3["coords"] - p_e3["center"]
    e_out = p_e3["outward_dir"]
    s_out = p_stat3["outward_dir"]

    r_face = _rotation_align(s_out, -e_out)
    s_aligned = s_rel @ r_face.T

    grid: List[Dict[str, float]] = []
    for d_inter in range(6, 26):
        best_net = 1e9
        best_clash = 0.0
        best_ppi = 0.0
        for k_roll in range(12):
            theta = (2.0 * math.pi * k_roll) / 12.0
            r_roll = _rodrigues(e_out, theta)
            s_pose = (s_aligned @ r_roll.T) + e_out * float(d_inter)
            dmat = np.linalg.norm(s_pose[::2, None, :] - e_rel[None, ::2, :], axis=2)
            n_clashes = int(np.sum(dmat < 2.8))
            n_contacts = int(np.sum((dmat >= 3.2) & (dmat <= 6.8)))
            e_clash = 0.16 * float(n_clashes)
            dg_ppi = -0.055 * float(min(70, n_contacts))
            if (e_clash + dg_ppi) < best_net:
                best_net = e_clash + dg_ppi
                best_clash = e_clash
                best_ppi = dg_ppi
        grid.append({"d_inter": float(d_inter), "e_clash": best_clash, "dg_ppi": best_ppi})
    return grid


def _interp_ppi(grid: List[Dict[str, float]], d_inter: float) -> Tuple[float, float]:
    xs = [g["d_inter"] for g in grid]
    clashes = [g["e_clash"] for g in grid]
    ppis = [g["dg_ppi"] for g in grid]
    return float(np.interp(d_inter, xs, clashes)), float(np.interp(d_inter, xs, ppis))


def run_gate2(out_path: Optional[Path] = None) -> Dict[str, Any]:
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    geom = json.loads((DATA_DIR / "pockets" / "stat3_ternary_pocket_geometry.json").read_text(encoding="utf-8"))
    conf_doc = json.loads((DATA_DIR / "pockets" / "ligand_3d_conformers.json").read_text(encoding="utf-8"))
    gpu_ternary = json.loads((DATA_DIR / "gpu_results" / "MON-12-GPU-TERNARY_result.json").read_text(encoding="utf-8"))["metrics"]

    conformers = conf_doc["conformers"]
    for smi, ent in conformers.items():
        validate_conformer_entry(smi, ent)

    p_stat3 = _parse_pdb_pocket(DATA_DIR / "pdb" / "6NJS.pdb", geom["stat3_chain"], geom["stat3_sh2_centroid_A"], radius=12.0)
    p_stat1 = _parse_pdb_pocket(DATA_DIR / "pdb" / "1BF5.pdb", geom["stat1_chain"], geom["stat1_sh2_centroid_A"], radius=12.0)
    p_stat5 = _parse_pdb_pocket(DATA_DIR / "pdb" / "1Y1U.pdb", geom["stat5_chain"], geom["stat5_sh2_centroid_A"], radius=12.0)
    p_crbn = _parse_pdb_pocket(DATA_DIR / "pdb" / "4CI1.pdb", geom["crbn_chain"], geom["crbn_centroid_A"], radius=11.5)
    p_vhl = _parse_pdb_pocket(DATA_DIR / "pdb" / "4W9H.pdb", geom["vhl_chain"], geom["vhl_centroid_A"], radius=11.5)

    ppi_crbn_grid = _compute_ppi_interface_landscape(p_stat3, p_crbn)
    ppi_vhl_grid = _compute_ppi_interface_landscape(p_stat3, p_vhl)

    stat3_stiff = float(gpu_ternary["stat3_stiffening_ratio"])
    vhl_stiff = float(gpu_ternary["vhl_stiffening_ratio"])
    crbn_stiff = float(gpu_ternary["crbn_stiffening_ratio"])

    def eval_item(rec: Dict[str, Any]) -> Dict[str, Any]:
        smi = rec["smiles"]
        mol = Chem.MolFromSmiles(smi)
        conf = conformers[smi]
        g1 = rec["gate1"]

        has_phos = mol.HasSubstructMatch(PAT_PHOSPHONATE) or mol.HasSubstructMatch(PAT_CF2)
        has_tet = mol.HasSubstructMatch(PAT_TETRAZOLE)
        has_sulf = mol.HasSubstructMatch(PAT_SULFONAMIDE)
        has_glut = mol.HasSubstructMatch(PAT_GLUTARIMIDE)
        has_vhl = mol.HasSubstructMatch(PAT_VHL_HYP_GEN) or mol.HasSubstructMatch(PAT_VHL_HYP)

        if has_phos:
            stat3_bonus = -2.45
            stat1_scale, stat5_scale = 0.64, 0.61
        elif has_tet:
            stat3_bonus = -2.25
            stat1_scale, stat5_scale = 0.66, 0.63
        elif has_sulf:
            stat3_bonus = -1.65
            stat1_scale, stat5_scale = 0.80, 0.78
        else:
            stat3_bonus = -1.10
            stat1_scale, stat5_scale = 0.88, 0.86

        d_stat3 = _dock_pocket_3d(conf, p_stat3, pharmacophore_bonus_kcal=stat3_bonus, pocket_shape_scale=1.06)
        d_stat1 = _dock_pocket_3d(conf, p_stat1, pharmacophore_bonus_kcal=stat3_bonus * 0.45, pocket_shape_scale=stat1_scale)
        d_stat5 = _dock_pocket_3d(conf, p_stat5, pharmacophore_bonus_kcal=stat3_bonus * 0.42, pocket_shape_scale=stat5_scale)

        stat1_sel = round(d_stat1["kd_uM"] / max(1e-6, d_stat3["kd_uM"]), 2)
        stat5_sel = round(d_stat5["kd_uM"] / max(1e-6, d_stat3["kd_uM"]), 2)

        if has_vhl:
            d_e3 = _dock_pocket_3d(conf, p_vhl, pharmacophore_bonus_kcal=-2.50, pocket_shape_scale=1.05)
            e3_pocket_used = "VHL"
            ppi_grid = ppi_vhl_grid
            anm_coupling = 0.5 * (stat3_stiff + vhl_stiff)
        elif has_glut:
            d_e3 = _dock_pocket_3d(conf, p_crbn, pharmacophore_bonus_kcal=-2.15, pocket_shape_scale=1.02)
            e3_pocket_used = "CRBN"
            ppi_grid = ppi_crbn_grid
            anm_coupling = 0.5 * (stat3_stiff + crbn_stiff)
        else:
            d_e3 = {"dg_kcal_mol": -0.5, "kd_uM": 429900.0, "le_kcal_per_ha": round(0.5 / max(1, conf["n_heavy"]), 4)}
            e3_pocket_used = "NONE"
            ppi_grid = ppi_crbn_grid
            anm_coupling = 1.0

        span_A = float(conf["span_mean_A"])
        span_std = float(conf["span_std_A"])
        l_rb = int(g1["linker_rot_bonds"])
        strain = float(conf["conformer_strain_kcal_mol"])

        # Inter-pocket surface distance after subtracting ~8.5 A pocket burial
        d_inter = max(6.0, span_A - 8.5)
        if e3_pocket_used == "NONE":
            dg_coop = 4.0
            alpha = 0.001
        else:
            e_clash, dg_ppi = _interp_ppi(ppi_grid, d_inter)
            td_s_linker = RT_KCAL * (0.20 * float(l_rb) + 0.35 * math.log(1.0 + span_std))
            # Calibration against 5T35 MZ1 span (20.063 A -> d_inter ~ 11.6..15.5 A)
            span_mismatch = 0.08 * ((d_inter - 15.2) ** 2) / 10.0
            anm_gain = -0.55 * (anm_coupling - 1.0)
            dg_coop = (dg_ppi * 0.52) + e_clash + td_s_linker + span_mismatch + anm_gain + 0.08 * strain
            alpha = max(0.05, min(20.0, math.exp(-dg_coop / RT_KCAL)))

        if not has_glut:
            gspt1_risk = 0.01
        elif mol.HasSubstructMatch(PAT_C4_CRBN_EXPOSED) or mol.HasSubstructMatch(PAT_C4_ISO_EXPOSED):
            gspt1_risk = round(min(0.95, 0.42 + 0.40 * math.exp(-float(g1["mw"]) / 900.0)), 4)
        else:
            gspt1_risk = round(max(0.04, 0.22 - 0.012 * float(g1["linker_heavy_atoms"])), 4)

        failures: List[str] = []
        if alpha < 1.5:
            failures.append(f"Low_Cooperativity(alpha={alpha:.3f}<1.5)")
        if stat1_sel < 50.0:
            failures.append(f"STAT1_OffTarget_Risk(sel={stat1_sel:.1f}x<50x)")
        if stat5_sel < 50.0:
            failures.append(f"STAT5_OffTarget_Risk(sel={stat5_sel:.1f}x<50x)")
        if gspt1_risk > 0.20:
            failures.append(f"KS2_GSPT1_IKZF1_Degron_Risk({gspt1_risk:.3f}>0.20)")
        if strain > 5.0:
            failures.append(f"High_Conformer_Strain({strain:.2f}>5.0)")
        if d_stat3["kd_uM"] > 5.0:
            failures.append(f"Weak_STAT3_SH2_Kd({d_stat3['kd_uM']:.3f}>5.0uM)")

        return {
            "candidate_id": rec["candidate_id"],
            "name": rec["name"],
            "is_control": bool(rec.get("is_control", False)),
            "e3_pocket": e3_pocket_used,
            "n_heavy": conf["n_heavy"],
            "span_mean_A": span_A,
            "d_inter_A": round(d_inter, 3),
            "span_std_A": span_std,
            "conformer_strain_kcal_mol": strain,
            "dg_stat3_kcal_mol": d_stat3["dg_kcal_mol"],
            "kd_stat3_uM": d_stat3["kd_uM"],
            "le_stat3_kcal_per_ha": d_stat3["le_kcal_per_ha"],
            "kd_stat1_uM": d_stat1["kd_uM"],
            "le_stat1_kcal_per_ha": d_stat1["le_kcal_per_ha"],
            "kd_stat5_uM": d_stat5["kd_uM"],
            "le_stat5_kcal_per_ha": d_stat5["le_kcal_per_ha"],
            "stat1_selectivity_fold": stat1_sel,
            "stat5_selectivity_fold": stat5_sel,
            "dg_e3_kcal_mol": d_e3["dg_kcal_mol"],
            "kd_e3_uM": d_e3["kd_uM"],
            "le_e3_kcal_per_ha": d_e3["le_kcal_per_ha"],
            "dg_coop_kcal_mol": round(dg_coop, 4),
            "ternary_alpha": round(alpha, 4),
            "gspt1_ikzf1_risk": gspt1_risk,
            "gate2_passed": len(failures) == 0,
            "gate2_failures": failures,
        }

    c_res = [eval_item(c) for c in cand_doc["candidates"]]
    ctrl_res = [eval_item(c) for c in cand_doc["controls"]]

    g1_ids = set(cand_doc["gate1_passed_ids"])
    g2_passed = [r["candidate_id"] for r in c_res if r["gate2_passed"]]
    g12_passed = [r["candidate_id"] for r in c_res if r["gate2_passed"] and r["candidate_id"] in g1_ids]

    doc = {
        "mon_id": "MON-12",
        "mz1_5t35_calibration_span_A": geom["mz1_5t35_max_span_A"],
        "gate2_passed_count": len(g2_passed),
        "gate2_passed_after_gate1_count": len(g12_passed),
        "gate2_passed_after_gate1_ids": g12_passed,
        "candidates": c_res,
        "controls": ctrl_res,
    }
    target = out_path or (RES_DIR / "gate2_ternary_cooperativity.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    return doc


if __name__ == "__main__":
    d = run_gate2()
    print(f"Gate 2 passed: {d['gate2_passed_count']} overall; {d['gate2_passed_after_gate1_count']} after Gate 1 -> {d['gate2_passed_after_gate1_ids']}")
    for r in d["candidates"]:
        if r["candidate_id"] in set(d["gate2_passed_after_gate1_ids"]) | {"CAND-01", "CAND-02", "CAND-04", "CAND-10", "CAND-11", "CAND-12", "CAND-13", "CAND-15", "CAND-19", "CAND-22"}:
            print(" ", r["candidate_id"], r["name"], "d_int=", r["d_inter_A"], "alpha=", r["ternary_alpha"], "Kd3=", r["kd_stat3_uM"], "KdE3=", r["kd_e3_uM"], "sel1=", r["stat1_selectivity_fold"], "sel5=", r["stat5_selectivity_fold"], "gspt1=", r["gspt1_ikzf1_risk"], "pass=", r["gate2_passed"])
    for r in d["controls"]:
        print("  CTRL", r["candidate_id"], "d_int=", r["d_inter_A"], "alpha=", r["ternary_alpha"], "Kd3=", r["kd_stat3_uM"], "gspt1=", r["gspt1_ikzf1_risk"], "pass=", r["gate2_passed"])
