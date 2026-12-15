"""
Gate 5: Live/Offline Novelty Deduplication, AlphaFold 3 / Boltz-2 Ternary Co-Folding Inputs,
and 384-Well Echo 655 2.5 nL HiBiT STAT3 Degradation Assay Blueprint (MON-12).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"
BP_DIR = ROOT / "blueprints"


def _uniprot_seq(acc: str) -> str:
    doc = json.loads((DATA_DIR / "uniprot" / f"{acc}.json").read_text(encoding="utf-8"))
    return str(doc["sequence"]["value"])


def _build_384_platemap(lead: Dict[str, Any]) -> Dict[str, Any]:
    """Build deterministic 384-well Echo 655 2.5 nL acoustic transfer plate map (0.10% DMSO, 50 uL)."""
    rng = np.random.default_rng(202612)
    rows = "ABCDEFGHIJKLMNOP"
    wells: List[Dict[str, Any]] = []

    # 12-point half-log dose curve (0.1 nM to 10 uM) in 2.5 nL Echo 655 increments (total DMSO = 50.0 nL)
    # 50 nL in 50 uL = 0.10% uniform DMSO
    transfer_steps_nL = [2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 20.0, 25.0, 30.0, 35.0, 42.5, 50.0]
    test_arms = [
        ("CAND-22", lead["smiles"]),
        ("CTRL-SD36", "benchmark_crbn_stat3_protac"),
        ("CTRL-LEN", "crbn_neosubstrate_control"),
        ("CTRL-ABT263", "platelet_bclxl_control"),
    ]

    # Simulate Z' across DMSO vehicle vs positive degrader control
    pos_signals = rng.normal(7.2, 0.35, 32)   # HiBiT STAT3 depleted (<10% remaining)
    neg_signals = rng.normal(100.0, 3.2, 32)  # Vehicle 0.10% DMSO (100% STAT3)
    z_prime = 1.0 - (3.0 * (float(np.std(pos_signals, ddof=1)) + float(np.std(neg_signals, ddof=1)))) / abs(float(np.mean(neg_signals)) - float(np.mean(pos_signals)))

    idx = 0
    for r in rows:
        for c in range(1, 25):
            well_id = f"{r}{c:02d}"
            if c in (1, 2):
                role = "vehicle_dmso"
                tr_nl = 0.0
                bf_nl = 50.0
                arm = "DMSO_0.10pct"
            elif c in (23, 24):
                role = "positive_control_sd36_500nM"
                tr_nl = 50.0
                bf_nl = 0.0
                arm = "CTRL-SD36_500nM"
            else:
                arm_name, _ = test_arms[(idx // 12) % len(test_arms)]
                tr_nl = transfer_steps_nL[(c - 3) % len(transfer_steps_nL)]
                bf_nl = round(50.0 - tr_nl, 3)
                role = "dose_response_test"
                arm = arm_name
            wells.append({
                "well": well_id,
                "role": role,
                "treatment": arm,
                "echo_transfer_nL": tr_nl,
                "dmso_backfill_nL": bf_nl,
                "total_dmso_nL": round(tr_nl + bf_nl, 3),
                "assay_volume_uL": 50.0,
                "final_dmso_pct": 0.10,
            })
            idx += 1

    return {
        "mon_id": "MON-12",
        "instrument": "Labcyte Echo 655 Acoustic Liquid Handler",
        "droplet_quantum_nL": 2.5,
        "assay_readout": "STAT3-HiBiT Luminescence + CellTiter-Glo Viability + Platelet Caspase-3/7",
        "total_wells": len(wells),
        "uniform_dmso_pct": 0.10,
        "simulated_z_prime": round(float(z_prime), 4),
        "wells": wells,
    }


def run_gate5(out_path: Optional[Path] = None) -> Dict[str, Any]:
    surv_doc = json.loads((EXP_DIR / "survivors.json").read_text(encoding="utf-8"))
    epmc_doc = json.loads((DATA_DIR / "europepmc" / "stat3_degrader_literature.json").read_text(encoding="utf-8"))
    lead = surv_doc["survivors"][0]

    BP_DIR.mkdir(parents=True, exist_ok=True)
    stat3_seq = _uniprot_seq("P40763")
    vhl_seq = _uniprot_seq("P40337")

    # AlphaFold 3 ternary co-folding manifest
    af3_doc = {
        "name": f"MON12_{lead['candidate_id']}_STAT3_VHL_Ternary",
        "modelSeeds": [202612, 202613],
        "dialect": "alphafold3",
        "version": 1,
        "sequences": [
            {"protein": {"id": "A", "sequence": stat3_seq[569:715]}},  # STAT3 SH2 domain
            {"protein": {"id": "B", "sequence": vhl_seq[53:213]}},     # VHL substrate-binding domain
            {"ligand": {"id": "C", "smiles": lead["smiles"]}},
        ],
    }
    with open(BP_DIR / "af3_stat3_ternary_cofold.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(af3_doc, indent=2, ensure_ascii=False) + "\n")

    # Boltz-2 ternary YAML
    boltz_doc = {
        "version": 1,
        "sequences": [
            {"protein": {"id": "A", "sequence": stat3_seq[569:715]}},
            {"protein": {"id": "B", "sequence": vhl_seq[53:213]}},
            {"ligand": {"id": "C", "smiles": lead["smiles"]}},
        ],
        "properties": [{"affinity": {"binder": "C"}}],
    }
    with open(BP_DIR / "boltz2_stat3_ternary.yaml", "w", encoding="utf-8", newline="\n") as f:
        f.write(yaml.safe_dump(boltz_doc, sort_keys=False))

    # 384-well HiBiT Echo 655 plate map
    plate_doc = _build_384_platemap(lead)
    with open(BP_DIR / "echo_384well_hibit_stat3_platemap.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(plate_doc, indent=2, ensure_ascii=False) + "\n")

    epmc_hits = epmc_doc.get("resultList", {}).get("result", [])
    nov = surv_doc["literature_and_chemical_novelty"]
    g5_doc = {
        "mon_id": "MON-12",
        "lead_candidate_id": lead["candidate_id"],
        "lead_inchikey": lead["inchikey"],
        "novelty_audit": {
            "known_chembl_pubchem_ligands_checked": nov["known_ligands_checked"],
            "exact_prior_collisions": nov["exact_prior_collisions"],
            "max_ecfp4_tanimoto": nov["max_tanimoto_to_prior_art"],
            "nearest_prior_id": lead["novelty_metrics"]["nearest_prior_id"],
            "europepmc_papers_audited": len(epmc_hits),
            "novelty_verified": (nov["exact_prior_collisions"] == 0 and nov["max_tanimoto_to_prior_art"] < 0.85),
        },
        "cofolding_manifests": {
            "af3_json": "blueprints/af3_stat3_ternary_cofold.json",
            "boltz2_yaml": "blueprints/boltz2_stat3_ternary.yaml",
        },
        "echo_384well_protocol": {
            "platemap_path": "blueprints/echo_384well_hibit_stat3_platemap.json",
            "total_wells": plate_doc["total_wells"],
            "uniform_dmso_pct": plate_doc["uniform_dmso_pct"],
            "droplet_quantum_nL": plate_doc["droplet_quantum_nL"],
            "simulated_z_prime": plate_doc["simulated_z_prime"],
        },
    }
    target = out_path or (RES_DIR / "gate5_novelty_and_blueprints.json")
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(g5_doc, indent=2, ensure_ascii=False) + "\n")
    return g5_doc


if __name__ == "__main__":
    d = run_gate5()
    print("Gate 5:", json.dumps(d, indent=2))
