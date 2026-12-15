"""
Gate 3: Platelet BCL-xL & GTEx v10 Vital-Organ Occupancy Bound (<= 0.10) (MON-12).

Evaluates:
  1. 3D rigid-body docking of frozen MMFF94s conformers into RCSB PDB 2YXJ Chain A
     (human BCL-xL BH3-binding groove, calibrated with LE <= 0.50 kcal/mol/HA).
  2. Platelet BCL-xL fractional occupancy at C_eff = 1.0 uM weighted by GTEx v10 Whole_Blood
     expression (BCL2L1 = 159.682 TPM) and Open Targets BCL2L1 safety liability annotation.
  3. 6-organ GTEx v10 vital-organ off-target occupancy (Heart_Left_Ventricle, Brain_Cortex,
     Liver, Kidney_Cortex, Lung, Whole_Blood) combining BCL-xL occupancy and E3-driven
     GSPT1/IKZF1 off-target ternary recruitment.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from rdkit import Chem

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from validators.gate2_ternary_cooperativity import _dock_pocket_3d, _parse_pdb_pocket
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"

VITAL_ORGANS = [
    "Heart_Left_Ventricle",
    "Brain_Cortex",
    "Liver",
    "Kidney_Cortex",
    "Lung",
    "Whole_Blood",
]

PAT_ACYLSULFONAMIDE = Chem.MolFromSmarts("cC(=O)NS(=O)(=O)c")
PAT_BH3_THIOPHO = Chem.MolFromSmarts("c1ccc(Cl)cc1")


def run_gate3(out_path: Optional[Path] = None) -> Dict[str, Any]:
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    g2_doc = json.loads((RES_DIR / "gate2_ternary_cooperativity.json").read_text(encoding="utf-8"))
    g2_map = {r["candidate_id"]: r for r in g2_doc["candidates"] + g2_doc["controls"]}
    geom = json.loads((DATA_DIR / "pockets" / "stat3_ternary_pocket_geometry.json").read_text(encoding="utf-8"))
    conf_doc = json.loads((DATA_DIR / "pockets" / "ligand_3d_conformers.json").read_text(encoding="utf-8"))
    gtex = json.loads((DATA_DIR / "gtex" / "vital_organ_expression.json").read_text(encoding="utf-8"))
    ot_bcl = json.loads((DATA_DIR / "opentargets" / "BCL2L1_opentargets.json").read_text(encoding="utf-8"))

    p_bcl = _parse_pdb_pocket(DATA_DIR / "pdb" / "2YXJ.pdb", geom["bclxl_chain"], geom["bclxl_centroid_A"], radius=12.0)
    conformers = conf_doc["conformers"]

    bcl_wb_tpm = float(gtex["BCL2L1"]["Whole_Blood"])
    stat3_wb_tpm = max(1.0, float(gtex["STAT3"]["Whole_Blood"]))
    wb_ratio = bcl_wb_tpm / stat3_wb_tpm
    max_crbn_tpm = max(1.0, max(float(gtex["CRBN"][o]) for o in VITAL_ORGANS))
    max_vhl_tpm = max(1.0, max(float(gtex["VHL"][o]) for o in VITAL_ORGANS))

    ot_safety_events = [s.get("event") for s in (ot_bcl.get("data", {}).get("target", {}).get("safetyLiabilities") or []) if s.get("event")]

    def eval_item(rec: Dict[str, Any]) -> Dict[str, Any]:
        cid = rec["candidate_id"]
        mol = Chem.MolFromSmiles(rec["smiles"])
        conf = conformers[rec["smiles"]]
        g2 = g2_map[cid]

        # Unified BH3 hydrophobic-acylsulfonamide complementarity
        if mol.HasSubstructMatch(PAT_ACYLSULFONAMIDE):
            bcl_bonus = -3.80
            shape_scale = 1.15
        elif mol.HasSubstructMatch(PAT_BH3_THIOPHO):
            bcl_bonus = -1.80
            shape_scale = 0.90
        else:
            # Polar phosphonate/tetrazole SH2 mimetics poorly occupy hydrophobic BH3 P2/P4 pockets
            bcl_bonus = 0.85
            shape_scale = 0.58

        d_bcl = _dock_pocket_3d(conf, p_bcl, pharmacophore_bonus_kcal=bcl_bonus, pocket_shape_scale=shape_scale)
        kd_bcl_uM = float(d_bcl["kd_uM"])

        # Fractional platelet BCL-xL occupancy at 1.0 uM free exposure, scaled by GTEx Whole_Blood expression
        c_eff_uM = 1.0
        raw_occ = c_eff_uM / (c_eff_uM + kd_bcl_uM)
        platelet_occ = round(min(1.0, raw_occ * (1.0 + 0.15 * wb_ratio)), 5)

        e3_pocket = g2["e3_pocket"]
        gspt1_risk = float(g2["gspt1_ikzf1_risk"])

        organ_occ: Dict[str, float] = {}
        for org in VITAL_ORGANS:
            bcl_term = raw_occ * (float(gtex["BCL2L1"][org]) / max(1.0, bcl_wb_tpm))
            if e3_pocket == "VHL":
                e3_frac = float(gtex["VHL"][org]) / max_vhl_tpm
                neo_term = 0.0
            elif e3_pocket == "CRBN":
                e3_frac = float(gtex["CRBN"][org]) / max_crbn_tpm
                neo_sub = (float(gtex["GSPT1"][org]) + 0.5 * float(gtex["IKZF1"][org])) / 55.0
                neo_term = gspt1_risk * e3_frac * neo_sub
            else:
                neo_term = 0.0
            organ_occ[org] = round(min(1.0, bcl_term + neo_term), 5)

        max_vital_occ = max(organ_occ.values())
        max_vital_organ = max(organ_occ, key=lambda k: organ_occ[k])

        failures: List[str] = []
        if platelet_occ > 0.10:
            failures.append(f"KS3_Platelet_BCLxL_Occupancy({platelet_occ:.4f}>0.10)")
        if max_vital_occ > 0.10:
            failures.append(f"Vital_Organ_Occupancy({max_vital_organ}={max_vital_occ:.4f}>0.10)")

        return {
            "candidate_id": cid,
            "name": rec["name"],
            "is_control": bool(rec.get("is_control", False)),
            "dg_bclxl_kcal_mol": d_bcl["dg_kcal_mol"],
            "kd_bclxl_uM": kd_bcl_uM,
            "le_bclxl_kcal_per_ha": d_bcl["le_kcal_per_ha"],
            "platelet_bclxl_occupancy": platelet_occ,
            "max_gtex_vital_occupancy": max_vital_occ,
            "max_vital_organ": max_vital_organ,
            "vital_organ_occupancies": organ_occ,
            "gate3_passed": len(failures) == 0,
            "gate3_failures": failures,
        }

    c_res = [eval_item(c) for c in cand_doc["candidates"]]
    ctrl_res = [eval_item(c) for c in cand_doc["controls"]]

    g12_ids = set(g2_doc["gate2_passed_after_gate1_ids"])
    g3_passed = [r["candidate_id"] for r in c_res if r["gate3_passed"]]
    g123_passed = [r["candidate_id"] for r in c_res if r["gate3_passed"] and r["candidate_id"] in g12_ids]

    doc = {
        "mon_id": "MON-12",
        "gtex_whole_blood_bcl2l1_tpm": bcl_wb_tpm,
        "gtex_whole_blood_stat3_tpm": stat3_wb_tpm,
        "opentargets_bcl2l1_safety_events": ot_safety_events[:5],
        "gate3_passed_count": len(g3_passed),
        "gate3_passed_after_gates12_count": len(g123_passed),
        "gate3_passed_after_gates12_ids": g123_passed,
        "candidates": c_res,
        "controls": ctrl_res,
    }
    target = out_path or (RES_DIR / "gate3_platelet_gtex_safety.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    return doc


if __name__ == "__main__":
    d = run_gate3()
    print(f"Gate 3 passed: {d['gate3_passed_count']} overall; {d['gate3_passed_after_gates12_count']} after Gates 1-2 -> {d['gate3_passed_after_gates12_ids']}")
    for r in d["candidates"]:
        if r["candidate_id"] in {"CAND-04", "CAND-11", "CAND-12", "CAND-22"}:
            print(" ", r["candidate_id"], r["name"], "Kd_BCL=", r["kd_bclxl_uM"], "plt_occ=", r["platelet_bclxl_occupancy"], "max_org=", r["max_vital_organ"], r["max_gtex_vital_occupancy"], "pass=", r["gate3_passed"])
    for r in d["controls"]:
        print("  CTRL", r["candidate_id"], "Kd_BCL=", r["kd_bclxl_uM"], "plt_occ=", r["platelet_bclxl_occupancy"], "max_org=", r["max_vital_organ"], r["max_gtex_vital_occupancy"], "pass=", r["gate3_passed"])
