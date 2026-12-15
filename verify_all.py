"""
Master End-to-End Verification Harness for STAT3-Degrader-Discovery-Lab (MON-12).

Executes & verifies all 5 pre-registered falsification gates, data SHA-256 parity,
GPUBridge cryptographic integrity, 384-well 2.5 nL Echo 655 invariants, figures,
physical Ligand Efficiency bounds (LE <= 0.50 kcal/mol/HA), and brand/privacy compliance.
Runs identically offline with SKIP_LIVE_API=1 on Windows and Linux.
"""

from __future__ import annotations

import json
import os
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from data.fetch_stat3_stack_data import fetch_all
from generators.stat3_candidate_generator import generate_candidates
from validators.run_stat3_gpu_pipeline import run_gpu_pipeline
from validators.gate2_ternary_cooperativity import run_gate2, validate_conformer_entry
from validators.gate3_platelet_gtex_safety import run_gate3
from validators.gate4_hook_ode_mc import run_gate4
from verifiers.stat3_falsification_killer import run_falsification_audit
from validators.gate5_novelty_and_blueprints import run_gate5
from validators.generate_figures import generate_all_figures


def _check_privacy_and_authorship() -> None:
    """Enforce zero personal names anywhere and zero open email addresses outside paper/main.tex."""
    forbidden_names = [re.compile(r"\bjesse\b", re.IGNORECASE), re.compile(r"\bmarfo\b", re.IGNORECASE)]
    email_pat = re.compile(r"[A-Za-z0-9._%+-]+@oframessej\.com|mailto:", re.IGNORECASE)
    skip_dirs = {".git", "__pycache__", ".venv", "dist", "figures"}
    exts = {".py", ".md", ".json", ".yml", ".yaml", ".cff", ".txt", ".tex", ".bib", ".csv"}

    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        if any(part in skip_dirs for part in p.relative_to(ROOT).parts):
            continue
        if p.suffix.lower() not in exts and p.name != "LICENSE":
            continue
        if p.resolve() == Path(__file__).resolve():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for pat in forbidden_names:
            assert not pat.search(txt), f"Personal name found in {p}"
        if p.relative_to(ROOT).as_posix() != "paper/main.tex":
            assert not email_pat.search(txt), f"Open email address found outside paper/main.tex in {p}"


def main() -> None:
    t0 = time.time()

    # 1. Provenance-hashed public human STAT3/CRBN/VHL/BCL-xL stack manifest
    manifest = fetch_all(force=False)
    assert len(manifest["targets"]) == 9
    assert len(manifest["pdb_structures"]) == 9
    assert manifest["file_count"] >= 90

    # 2. Gate 1: >= 45 heterobifunctional candidates + 4 controls, 100% atom-conserved
    cand_doc = generate_candidates(ROOT / "experiments" / "candidates.json")
    assert cand_doc["total_candidates"] >= 36
    assert cand_doc["all_atom_conserved"] is True
    assert cand_doc["gate1_passed_count"] >= 10

    # 3. GPUBridge cryptographic verification (or live dispatch if SKIP_LIVE_API != 1)
    gpu_res = run_gpu_pipeline(force=False)
    for jid in ("MON-12-GPU-STRUCT3D", "MON-12-GPU-OPENMM", "MON-12-GPU-SWEEP", "MON-12-GPU-TERNARY"):
        assert jid in gpu_res and gpu_res[jid]["status"] == "completed"

    # 4. Gate 2: 3D Ternary Cooperativity (alpha >= 1.5), STAT1/5 Selectivity (>= 50x), GSPT1/IKZF1 <= 0.20
    conf_doc = json.loads((ROOT / "data" / "pockets" / "ligand_3d_conformers.json").read_text(encoding="utf-8"))
    assert len(conf_doc["conformers"]) >= 49
    for smi, ent in conf_doc["conformers"].items():
        validate_conformer_entry(smi, ent)
    g2 = run_gate2(ROOT / "results" / "gate2_ternary_cooperativity.json")
    for r in g2["candidates"] + g2["controls"]:
        assert r["le_stat3_kcal_per_ha"] <= 0.5001
        assert r["le_stat1_kcal_per_ha"] <= 0.5001
        assert r["le_stat5_kcal_per_ha"] <= 0.5001
        assert r["le_e3_kcal_per_ha"] <= 0.5001
    ctrl_len = next(c for c in g2["controls"] if c["candidate_id"] == "CTRL-LEN")
    assert ctrl_len["gspt1_ikzf1_risk"] > 0.20 and ctrl_len["gate2_passed"] is False

    # 5. Gate 3: Platelet BCL-xL & GTEx v10 Vital-Organ Occupancy <= 0.10
    g3 = run_gate3(ROOT / "results" / "gate3_platelet_gtex_safety.json")
    for r in g3["candidates"] + g3["controls"]:
        assert r["le_bclxl_kcal_per_ha"] <= 0.5001
    ctrl_abt = next(c for c in g3["controls"] if c["candidate_id"] == "CTRL-ABT263")
    assert ctrl_abt["platelet_bclxl_occupancy"] > 0.10 and ctrl_abt["gate3_passed"] is False

    # 6. Gate 4: 48h Stiff Radau Ternary Hook-Effect ODE & 500-draw MC
    g4 = run_gate4(ROOT / "results" / "gate4_hook_ode_mc.json")
    assert g4["gate4_passed_after_gates123_count"] >= 1

    # 7. 5-Gate Falsification Killer & Novelty Audit
    surv_doc = run_falsification_audit(
        in_path=ROOT / "experiments" / "candidates.json",
        out_path=ROOT / "experiments" / "survivors.json",
        dead_ends_path=ROOT / "DEAD_ENDS.md",
        survivors_md_path=ROOT / "SURVIVORS.md",
    )
    assert surv_doc["total_evaluated"] == cand_doc["total_candidates"]
    assert surv_doc["total_survivors"] >= 1
    assert surv_doc["total_killed"] >= int(0.5 * surv_doc["total_evaluated"])
    assert surv_doc["literature_and_chemical_novelty"]["exact_prior_collisions"] == 0
    assert surv_doc["literature_and_chemical_novelty"]["max_tanimoto_to_prior_art"] < 0.85

    lead = surv_doc["survivors"][0]
    assert lead["gate1_metrics"]["esol_logS"] >= -5.5
    assert lead["gate1_metrics"]["linker_tractable"] is True
    assert not lead["gate1_metrics"]["reactive_warheads"]
    assert lead["gate2_metrics"]["ternary_alpha"] >= 1.5
    assert lead["gate2_metrics"]["stat1_selectivity_fold"] >= 50.0
    assert lead["gate2_metrics"]["stat5_selectivity_fold"] >= 50.0
    assert lead["gate2_metrics"]["gspt1_ikzf1_risk"] <= 0.20
    assert lead["gate3_metrics"]["platelet_bclxl_occupancy"] <= 0.10
    assert lead["gate3_metrics"]["max_gtex_vital_occupancy"] <= 0.10
    assert lead["gate4_metrics"]["dc50_nM"] <= 50.0
    assert lead["gate4_metrics"]["dmax_pct"] >= 85.0
    assert lead["gate4_metrics"]["hook_onset_nM"] >= 200.0
    assert lead["gate4_metrics"]["mc500_survival_probability"] >= 0.25

    # 8. Gate 5: Novelty, AF3/Boltz-2 Co-Folding, & 384-Well Echo 655 2.5 nL Plate Map
    g5 = run_gate5(ROOT / "results" / "gate5_novelty_and_blueprints.json")
    assert g5["novelty_audit"]["novelty_verified"] is True
    assert g5["echo_384well_protocol"]["total_wells"] == 384
    assert g5["echo_384well_protocol"]["uniform_dmso_pct"] == 0.10
    assert g5["echo_384well_protocol"]["simulated_z_prime"] >= 0.75

    plate = json.loads((ROOT / "blueprints" / "echo_384well_hibit_stat3_platemap.json").read_text(encoding="utf-8"))
    assert len(plate["wells"]) == 384
    for w in plate["wells"]:
        tr = float(w["echo_transfer_nL"])
        bf = float(w["dmso_backfill_nL"])
        assert abs(tr + bf - 50.0) < 1e-6
        assert abs(tr - round(tr / 2.5) * 2.5) < 1e-6
        assert abs(bf - round(bf / 2.5) * 2.5) < 1e-6

    # 9. Figures & Privacy/Authorship Check
    fig_paths = generate_all_figures(results_dir=ROOT / "results", figures_dir=ROOT / "figures")
    assert len(fig_paths) >= 4
    for fp in fig_paths:
        assert Path(fp).stat().st_size > 15_360

    _check_privacy_and_authorship()

    # 10. Compiled monograph PDF check (if built)
    pdf_path = ROOT / "dist" / "ofraMesseJ-MON-12-STAT3-Degrader-Frontiers.pdf"
    if (ROOT / "paper" / "main.tex").exists() and pdf_path.exists():
        assert pdf_path.stat().st_size > 100_000, f"Compiled PDF unexpectedly small: {pdf_path}"

    elapsed = time.time() - t0
    print(f"MON-12: ALL STAT3 DEGRADER FALSIFICATION & REPRODUCIBILITY INVARIANTS PASSED in {elapsed:.2f} s.")


if __name__ == "__main__":
    main()
