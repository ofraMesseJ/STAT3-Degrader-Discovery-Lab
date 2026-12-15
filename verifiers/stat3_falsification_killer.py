"""
Five-Gate STAT3 Degrader Falsification Killer & Novelty Auditor for MON-12.

Aggregates Gates 1-4 and runs ECFP4 Tanimoto prior-art deduplication against
369 ChEMBL STAT3/CRBN/VHL ligands + 4 PubChem controls. Writes:
  - experiments/survivors.json
  - DEAD_ENDS.md (all falsified candidates with 16-hex SHA-256 signature hashes)
  - SURVIVORS.md
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"


def _ecfp4(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return gen.GetFingerprint(mol)


def run_falsification_audit(
    in_path: Optional[Path] = None,
    out_path: Optional[Path] = None,
    dead_ends_path: Optional[Path] = None,
    survivors_md_path: Optional[Path] = None,
) -> Dict[str, Any]:
    cand_doc = json.loads((in_path or (EXP_DIR / "candidates.json")).read_text(encoding="utf-8"))
    g2_doc = json.loads((RES_DIR / "gate2_ternary_cooperativity.json").read_text(encoding="utf-8"))
    g3_doc = json.loads((RES_DIR / "gate3_platelet_gtex_safety.json").read_text(encoding="utf-8"))
    g4_doc = json.loads((RES_DIR / "gate4_hook_ode_mc.json").read_text(encoding="utf-8"))

    g2_map = {r["candidate_id"]: r for r in g2_doc["candidates"] + g2_doc["controls"]}
    g3_map = {r["candidate_id"]: r for r in g3_doc["candidates"] + g3_doc["controls"]}
    g4_map = {r["candidate_id"]: r for r in g4_doc["candidates"] + g4_doc["controls"]}

    # Load ChEMBL + PubChem reference ligands for ECFP4 novelty deduplication
    chembl_doc = json.loads((DATA_DIR / "chembl" / "stat3_known_ligands.json").read_text(encoding="utf-8"))
    prior_entries: List[Dict[str, Any]] = []
    seen_prior_ikey: set[str] = set()
    for rec in chembl_doc.get("ligands", []):
        ikey = rec.get("inchikey", "")
        smi = rec.get("canonical_smiles", "")
        if smi and ikey not in seen_prior_ikey:
            seen_prior_ikey.add(ikey)
            prior_entries.append({"id": rec.get("molecule_chembl_id") or ikey[:12], "inchikey": ikey, "fp": _ecfp4(smi)})
    for ctrl in cand_doc["controls"]:
        ikey = ctrl["inchikey"]
        if ikey not in seen_prior_ikey:
            seen_prior_ikey.add(ikey)
            prior_entries.append({"id": ctrl["candidate_id"], "inchikey": ikey, "fp": _ecfp4(ctrl["smiles"])})

    survivors: List[Dict[str, Any]] = []
    killed: List[Dict[str, Any]] = []
    exact_collisions = 0
    max_survivor_tan = 0.0

    for c in cand_doc["candidates"]:
        cid = c["candidate_id"]
        g1 = c["gate1"]
        g2 = g2_map[cid]
        g3 = g3_map[cid]
        g4 = g4_map[cid]

        fp = _ecfp4(c["smiles"])
        best_tan = 0.0
        nearest_id = ""
        for pr in prior_entries:
            sim = float(DataStructs.TanimotoSimilarity(fp, pr["fp"]))
            if sim > best_tan:
                best_tan = sim
                nearest_id = str(pr["id"])
        is_exact = c["inchikey"] in seen_prior_ikey
        if is_exact:
            exact_collisions += 1

        killing_gate = None
        failure_reasons: List[str] = []
        if not g1["gate1_passed"]:
            killing_gate = "Gate 1 (Linker, Warheads & Solubility)"
            failure_reasons = list(g1["gate1_failures"])
        elif not g2["gate2_passed"]:
            killing_gate = "Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity)"
            failure_reasons = list(g2["gate2_failures"])
        elif not g3["gate3_passed"]:
            killing_gate = "Gate 3 (Platelet BCL-xL & GTEx Vital-Organ Occupancy)"
            failure_reasons = list(g3["gate3_failures"])
        elif not g4["gate4_passed"]:
            killing_gate = "Gate 4 (48h Hook-Effect ODE & MC-500)"
            failure_reasons = list(g4["gate4_failures"])
        elif is_exact or best_tan >= 0.85:
            killing_gate = "Gate 5 (Novelty Deduplication)"
            failure_reasons = [f"Prior_Art_Collision(Tanimoto={best_tan:.4f},nearest={nearest_id})"]

        entry = {
            "candidate_id": cid,
            "name": c["name"],
            "scaffold_class": c["scaffold_class"],
            "smiles": c["smiles"],
            "inchikey": c["inchikey"],
            "signature_hash": c["signature_hash"],
            "gate1_metrics": g1,
            "gate2_metrics": g2,
            "gate3_metrics": g3,
            "gate4_metrics": g4,
            "novelty_metrics": {
                "max_ecfp4_tanimoto": round(best_tan, 4),
                "nearest_prior_id": nearest_id,
                "exact_prior_collision": is_exact,
            },
        }
        if killing_gate is None:
            survivors.append(entry)
            max_survivor_tan = max(max_survivor_tan, round(best_tan, 4))
        else:
            entry["killing_gate"] = killing_gate
            entry["failure_reasons"] = failure_reasons
            killed.append(entry)

    # Also summarize controls
    control_summaries = []
    for ctrl in cand_doc["controls"]:
        cid = ctrl["candidate_id"]
        control_summaries.append({
            "candidate_id": cid,
            "name": ctrl["name"],
            "scaffold_class": ctrl["scaffold_class"],
            "signature_hash": ctrl["signature_hash"],
            "gate1": ctrl["gate1"],
            "gate2": g2_map[cid],
            "gate3": g3_map[cid],
            "gate4": g4_map[cid],
        })

    surv_doc = {
        "mon_id": "MON-12",
        "total_evaluated": len(cand_doc["candidates"]),
        "total_survivors": len(survivors),
        "total_killed": len(killed),
        "literature_and_chemical_novelty": {
            "known_ligands_checked": len(prior_entries),
            "exact_prior_collisions": exact_collisions,
            "max_tanimoto_to_prior_art": round(max_survivor_tan, 4),
            "novelty_threshold_tanimoto": 0.85,
        },
        "survivors": survivors,
        "killed_summary": [
            {
                "candidate_id": k["candidate_id"],
                "name": k["name"],
                "scaffold_class": k["scaffold_class"],
                "signature_hash": k["signature_hash"],
                "killing_gate": k["killing_gate"],
                "failure_reasons": k["failure_reasons"],
            }
            for k in killed
        ],
        "controls": control_summaries,
    }

    s_out = out_path or (EXP_DIR / "survivors.json")
    s_out.parent.mkdir(parents=True, exist_ok=True)
    with open(s_out, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(surv_doc, indent=2, ensure_ascii=False) + "\n")

    # Write DEAD_ENDS.md
    de_lines = [
        "# DEAD_ENDS.md — Falsified STAT3 Degrader Candidates & Controls (MON-12)",
        "",
        f"Total Evaluated: **{surv_doc['total_evaluated']}** | Falsified: **{surv_doc['total_killed']}** | Survived: **{surv_doc['total_survivors']}**",
        "",
        "## Falsified Candidates",
        "",
        "| ID | Scaffold Class | Signature Hash | Killing Gate | Exact Failure Metrics |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    for k in killed:
        reasons = "; ".join(k["failure_reasons"]).replace("|", "/")
        de_lines.append(f"| `{k['candidate_id']}` | {k['scaffold_class']} | `{k['signature_hash']}` | {k['killing_gate']} | {reasons} |")

    de_lines += [
        "",
        "## Reference Controls (Benchmarked Under Identical Unified Equations)",
        "",
        "| Control ID | Role | Signature Hash | Key Failure / Benchmark Metrics |",
        "| :--- | :--- | :--- | :--- |",
    ]
    for cs in control_summaries:
        all_f = cs["gate1"]["gate1_failures"] + cs["gate2"]["gate2_failures"] + cs["gate3"]["gate3_failures"] + cs["gate4"]["gate4_failures"]
        f_str = "; ".join(all_f[:3]).replace("|", "/") if all_f else "Passed all gates"
        de_lines.append(f"| `{cs['candidate_id']}` ({cs['name']}) | {cs['scaffold_class']} | `{cs['signature_hash']}` | {f_str} |")

    de_path = dead_ends_path or (ROOT / "DEAD_ENDS.md")
    with open(de_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(de_lines) + "\n")

    # Write SURVIVORS.md
    sm_lines = [
        "# SURVIVORS.md — Surviving Computational STAT3 SH2 Degrader Candidates (MON-12)",
        "",
        f"Surviving Candidates: **{len(survivors)} / {surv_doc['total_evaluated']}**",
        "",
    ]
    for s in survivors:
        g1, g2, g3, g4, nv = s["gate1_metrics"], s["gate2_metrics"], s["gate3_metrics"], s["gate4_metrics"], s["novelty_metrics"]
        sm_lines += [
            f"## {s['candidate_id']} ({s['name']})",
            f"- **Scaffold Class:** {s['scaffold_class']}",
            f"- **E3 Ligase Pocket:** {g2['e3_pocket']}",
            f"- **SMILES:** `{s['smiles']}`",
            f"- **InChIKey:** `{s['inchikey']}`",
            f"- **Signature Hash:** `{s['signature_hash']}`",
            f"- **Gate 1 (Chemistry & Solubility):** `MW = {g1['mw']} Da`, `ESOL LogS = {g1['esol_logS']}`, `cLogP = {g1['clogp']}`, `TPSA = {g1['tpsa']} A^2`, `SA = {g1['sa_score']}`, `Reactive Warheads = 0`",
            f"- **Gate 2 (3D Ternary & Selectivity):** `alpha = {g2['ternary_alpha']}`, `Kd_STAT3 = {g2['kd_stat3_uM']} uM` (`LE = {g2['le_stat3_kcal_per_ha']}`), `Kd_E3 = {g2['kd_e3_uM']} uM` (`LE = {g2['le_e3_kcal_per_ha']}`), `STAT1 sel = {g2['stat1_selectivity_fold']}x`, `STAT5 sel = {g2['stat5_selectivity_fold']}x`, `GSPT1/IKZF1 risk = {g2['gspt1_ikzf1_risk']}`",
            f"- **Gate 3 (Platelet & GTEx Safety):** `Platelet BCL-xL occ = {g3['platelet_bclxl_occupancy']}`, `Max GTEx vital occ = {g3['max_gtex_vital_occupancy']} ({g3['max_vital_organ']})`",
            f"- **Gate 4 (48h ODE & MC-500):** `DC50 = {g4['dc50_nM']} nM`, `Dmax = {g4['dmax_pct']}%`, `Hook onset = {g4['hook_onset_nM']} nM`, `MC-500 = {g4['mc500_survival_probability']}`",
            f"- **Gate 5 (Novelty):** `max ECFP4 Tanimoto = {nv['max_ecfp4_tanimoto']}` (nearest: `{nv['nearest_prior_id']}`)",
            "",
        ]
    sm_path = survivors_md_path or (ROOT / "SURVIVORS.md")
    with open(sm_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(sm_lines) + "\n")

    return surv_doc


if __name__ == "__main__":
    doc = run_falsification_audit()
    print(f"Falsification audit: {doc['total_evaluated']} evaluated, {doc['total_killed']} killed, {doc['total_survivors']} survived.")
