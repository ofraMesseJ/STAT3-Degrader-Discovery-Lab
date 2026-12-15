"""
Publication Multi-Panel Figure Generator for MON-12 (STAT3-Degrader-Discovery-Lab).

Generates 4 multi-panel figures (> 15 KB each) in figures/ using matplotlib (Agg backend):
  1. fig1_solubility_ternary_cooperativity.pdf
  2. fig2_platelet_gtex_safety.pdf
  3. fig3_hook_ode_mc500.pdf
  4. fig4_lead_blueprint_assay.pdf
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem
from rdkit.Chem import Draw

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

RES_DIR = ROOT / "results"
EXP_DIR = ROOT / "experiments"
FIG_DIR = ROOT / "figures"
BP_DIR = ROOT / "blueprints"


def _set_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 180,
    })


def generate_all_figures(results_dir: Optional[Path] = None, figures_dir: Optional[Path] = None) -> List[Path]:
    _set_style()
    rdir = results_dir or RES_DIR
    fdir = figures_dir or FIG_DIR
    fdir.mkdir(parents=True, exist_ok=True)

    g1 = json.loads((rdir / "gate1_linker_solubility.json").read_text(encoding="utf-8"))
    g2 = json.loads((rdir / "gate2_ternary_cooperativity.json").read_text(encoding="utf-8"))
    g3 = json.loads((rdir / "gate3_platelet_gtex_safety.json").read_text(encoding="utf-8"))
    g4 = json.loads((rdir / "gate4_hook_ode_mc.json").read_text(encoding="utf-8"))
    g5 = json.loads((rdir / "gate5_novelty_and_blueprints.json").read_text(encoding="utf-8"))
    surv = json.loads((EXP_DIR / "survivors.json").read_text(encoding="utf-8"))
    plate = json.loads((BP_DIR / "echo_384well_hibit_stat3_platemap.json").read_text(encoding="utf-8"))

    lead_id = surv["survivors"][0]["candidate_id"]
    g2_map = {r["candidate_id"]: r for r in g2["candidates"] + g2["controls"]}
    g1_map = {r["candidate_id"]: r for r in g1["candidates"] + g1["controls"]}

    out_paths: List[Path] = []

    # ------------------------------------------------------------------
    # Figure 1: Gate 1 Solubility/Alerts & Gate 2 3D Ternary Cooperativity
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)

    for c in g1["candidates"]:
        cid = c["candidate_id"]
        if cid == lead_id:
            col, mk, sz, z = "#a96b08", "*", 170, 5
        elif c["gate1_passed"]:
            col, mk, sz, z = "#2b6cb0", "o", 48, 3
        elif c["reactive_warheads"] or c["pains_alerts"] or c["brenk_alerts"]:
            col, mk, sz, z = "#c53030", "X", 55, 2
        else:
            col, mk, sz, z = "#718096", "s", 40, 2
        ax1.scatter(c["mw"], c["esol_logS"], c=col, marker=mk, s=sz, alpha=0.88, zorder=z, edgecolors="white", linewidths=0.4)

    for ctrl in g1["controls"]:
        ax1.scatter(ctrl["mw"], ctrl["esol_logS"], c="#111111", marker="^", s=75, zorder=4)
        ax1.annotate(ctrl["candidate_id"].replace("CTRL-", ""), (ctrl["mw"], ctrl["esol_logS"]), xytext=(4, 4), textcoords="offset points", fontsize=7.0)

    ax1.axhline(-5.5, color="#c53030", linestyle="--", linewidth=1.1, label="ESOL LogS >= -5.5")
    ax1.axvline(1050.0, color="#4a5568", linestyle=":", linewidth=1.0, label="MW <= 1050 Da")
    ax1.scatter([], [], c="#a96b08", marker="*", s=120, label=f"Lead ({lead_id})")
    ax1.scatter([], [], c="#2b6cb0", marker="o", s=45, label="Gate 1 Pass (n=23)")
    ax1.scatter([], [], c="#c53030", marker="X", s=45, label="Reactive / Alert")
    ax1.scatter([], [], c="#718096", marker="s", s=40, label="LogS < -5.5")
    ax1.set_xlabel("Molecular Weight (Da)")
    ax1.set_ylabel("Aqueous Solubility ESOL LogS")
    ax1.set_title("(a) Gate 1: Solubility, MW & Reactive Warhead Triage")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, ncol=2)

    g1_passed_set = set(g1["gate1_passed_ids"])
    for r in g2["candidates"]:
        cid = r["candidate_id"]
        min_sel = max(0.5, min(r["stat1_selectivity_fold"], r["stat5_selectivity_fold"]))
        if cid == lead_id:
            col, mk, sz, z = "#a96b08", "*", 175, 5
        elif r["gate2_passed"] and cid in g1_passed_set:
            col, mk, sz, z = "#2f855a", "D", 55, 4
        elif r["gspt1_ikzf1_risk"] > 0.20:
            col, mk, sz, z = "#c53030", "v", 50, 3
        else:
            col, mk, sz, z = "#718096", "o", 38, 2
        ax2.scatter(min_sel, r["ternary_alpha"], c=col, marker=mk, s=sz, alpha=0.88, zorder=z, edgecolors="white", linewidths=0.4)
        if cid in {lead_id, "CAND-04", "CAND-11", "CAND-12"}:
            ax2.annotate(cid, (min_sel, r["ternary_alpha"]), xytext=(5, 4), textcoords="offset points", fontsize=7.5, fontweight="bold" if cid == lead_id else "normal")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.axvline(50.0, color="#c53030", linestyle="--", linewidth=1.1, label="STAT1/5 Sel >= 50x")
    ax2.axhline(1.5, color="#2b6cb0", linestyle="--", linewidth=1.1, label="Ternary alpha >= 1.5")
    ax2.scatter([], [], c="#a96b08", marker="*", s=120, label=f"{lead_id} (VHL, alpha=5.85)")
    ax2.scatter([], [], c="#2f855a", marker="D", s=45, label="Gate 2 Pass (n=4)")
    ax2.scatter([], [], c="#c53030", marker="v", s=45, label="GSPT1/IKZF1 > 0.20")
    ax2.set_xlabel("Minimum STAT1 / STAT5 Selectivity (Fold, log)")
    ax2.set_ylabel("3D Ternary Cooperativity alpha (log)")
    ax2.set_title("(b) Gate 2: 3D Ternary Cooperativity & Paralogue Selectivity")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)

    p1 = fdir / "fig1_solubility_ternary_cooperativity.pdf"
    fig.savefig(p1)
    fig.savefig(fdir / "fig1_solubility_ternary_cooperativity.png", dpi=200)
    plt.close(fig)
    out_paths.append(p1)

    # ------------------------------------------------------------------
    # Figure 2: Gate 3 Platelet BCL-xL & GTEx v10 Vital-Organ Occupancy
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.3), constrained_layout=True)

    for r in g3["candidates"]:
        cid = r["candidate_id"]
        if cid == lead_id:
            col, mk, sz, z = "#a96b08", "*", 175, 5
        elif cid in {"CAND-04", "CAND-11", "CAND-12"}:
            col, mk, sz, z = "#2b6cb0", "D", 65, 4
        else:
            col, mk, sz, z = "#718096", "o", 38, 2
        ax1.scatter(r["kd_bclxl_uM"], r["max_gtex_vital_occupancy"], c=col, marker=mk, s=sz, alpha=0.88, zorder=z, edgecolors="white", linewidths=0.4)
        if cid in {lead_id, "CAND-04", "CAND-11", "CAND-12"}:
            cand_offsets = {
                "CAND-11": (-68, 24),
                "CAND-04": (-86, 8),
                "CAND-12": (-62, -4),
                lead_id: (-72, -14),
            }
            ax1.annotate(
                cid,
                (r["kd_bclxl_uM"], r["max_gtex_vital_occupancy"]),
                xytext=cand_offsets[cid],
                textcoords="offset points",
                fontsize=7.3,
                fontweight="bold" if cid == lead_id else "normal",
                color="#8a5600" if cid == lead_id else "#1a365d",
                arrowprops={"arrowstyle": "-", "color": "#a0aec0", "lw": 0.6, "shrinkA": 0, "shrinkB": 3},
            )

    ctrl_offsets = {
        "CTRL-LEN": (-52, 4),
        "CTRL-ABT263": (6, 3),
        "CTRL-SD36": (26, 12),
        "CTRL-STATTIC": (-10, -15),
    }
    for ctrl in g3["controls"]:
        ax1.scatter(ctrl["kd_bclxl_uM"], ctrl["max_gtex_vital_occupancy"], c="#c53030", marker="^", s=78, zorder=4)
        off = ctrl_offsets.get(ctrl["candidate_id"], (5, -4))
        arrow = {"arrowstyle": "-", "color": "#e53e3e", "lw": 0.55, "shrinkA": 0, "shrinkB": 3} if ctrl["candidate_id"] == "CTRL-SD36" else None
        ax1.annotate(ctrl["candidate_id"], (ctrl["kd_bclxl_uM"], ctrl["max_gtex_vital_occupancy"]), xytext=off, textcoords="offset points", fontsize=6.9, color="#c53030", arrowprops=arrow)

    ax1.set_xscale("log")
    ax1.set_xlim(0.7, 1.4e6)
    ax1.set_ylim(-0.075, 0.76)
    ax1.axhline(0.10, color="#c53030", linestyle="--", linewidth=1.2, label="Max Vital-Organ Occ <= 0.10")
    ax1.set_xlabel("BCL-xL (2YXJ) Docking Kd (uM, log)")
    ax1.set_ylabel("Max GTEx v10 Vital-Organ Occupancy")
    ax1.set_title("(a) Gate 3: BCL-xL Affinity vs Vital-Organ Occupancy")
    ax1.legend(loc="center left", frameon=True, framealpha=0.92)

    focus_ids = [lead_id, "CAND-12", "CAND-04", "CAND-11", "CTRL-SD36", "CTRL-LEN", "CTRL-ABT263"]
    g3_map = {r["candidate_id"]: r for r in g3["candidates"] + g3["controls"]}
    organs = ["Heart_Left_Ventricle", "Brain_Cortex", "Liver", "Kidney_Cortex", "Lung", "Whole_Blood"]
    organ_labels = ["Heart LV", "Brain", "Liver", "Kidney", "Lung", "Blood"]
    mat = np.array([[g3_map[cid]["vital_organ_occupancies"][o] for o in organs] for cid in focus_ids], dtype=np.float64)

    im = ax2.imshow(mat, cmap="YlOrRd", aspect="auto", vmin=0.0, vmax=0.45)
    ax2.set_xticks(range(len(organ_labels)))
    ax2.set_xticklabels(organ_labels, rotation=22, ha="right")
    ax2.set_yticks(range(len(focus_ids)))
    ax2.set_yticklabels(focus_ids)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            ax2.text(j, i, f"{val:.3f}" if val >= 0.001 else "<1e-3", ha="center", va="center", fontsize=6.7, color="white" if val > 0.25 else "#111111")
    fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04, label="Fractional Off-Target Occupancy")
    ax2.set_title("(b) GTEx v10 6-Organ Off-Target Occupancy Matrix")

    p2 = fdir / "fig2_platelet_gtex_safety.pdf"
    fig.savefig(p2)
    fig.savefig(fdir / "fig2_platelet_gtex_safety.png", dpi=200)
    plt.close(fig)
    out_paths.append(p2)

    # ------------------------------------------------------------------
    # Figure 3: Gate 4 48h Radau Dose-Response & Falsification Waterfall
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.3), constrained_layout=True)
    g4_map = {r["candidate_id"]: r for r in g4["candidates"] + g4["controls"]}

    curves = [
        (lead_id, f"{lead_id} (DC50={g4_map[lead_id]['dc50_nM']:.1f} nM, Dmax={g4_map[lead_id]['dmax_pct']:.1f}%)", "#a96b08", "-", 2.4),
        ("CAND-12", f"CAND-12 (DC50={g4_map['CAND-12']['dc50_nM']:.1f} nM)", "#2b6cb0", "--", 1.7),
        ("CAND-04", f"CAND-04 (DC50={g4_map['CAND-04']['dc50_nM']:.1f} nM)", "#2f855a", "-.", 1.7),
        ("CTRL-SD36", f"CTRL-SD36 (Dmax={g4_map['CTRL-SD36']['dmax_pct']:.1f}%)", "#718096", ":", 1.8),
    ]
    for cid, lbl, col, ls, lw in curves:
        rec = g4_map[cid]
        ax1.plot(rec["doses_nM"], rec["degradation_curve_pct"], color=col, linestyle=ls, linewidth=lw, label=lbl)

    ax1.set_xscale("log")
    ax1.axhline(85.0, color="#2f855a", linestyle="--", linewidth=1.0, alpha=0.8, label="Dmax >= 85%")
    ax1.axhline(50.0, color="#4a5568", linestyle=":", linewidth=1.0, alpha=0.8)
    ax1.axvline(50.0, color="#c53030", linestyle="--", linewidth=1.0, alpha=0.8, label="DC50 <= 50 nM")
    ax1.axvline(200.0, color="#805ad5", linestyle=":", linewidth=1.1, alpha=0.8, label="KS-1 Hook >= 200 nM")
    ax1.set_xlabel("Degrader Concentration (nM, log)")
    ax1.set_ylabel("48 h STAT3 Degradation (%)")
    ax1.set_ylim(-3, 102)
    ax1.set_title("(a) Gate 4: 48 h Stiff Radau Ternary Hook-Effect Curves")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0)

    stages = ["Pool\n(n=45)", "Gate 1\nSol/Link", "Gate 2\n3D/Sel", "Gate 3\nSafety", "Gate 4\nODE/MC", "Gate 5\nNovelty"]
    counts = [
        surv["total_evaluated"],
        g1["gate1_passed_count"],
        g2["gate2_passed_after_gate1_count"],
        g3["gate3_passed_after_gates12_count"],
        g4["gate4_passed_after_gates123_count"],
        surv["total_survivors"],
    ]
    colors = ["#4a5568", "#3182ce", "#38a169", "#d69e2e", "#a96b08", "#a96b08"]
    bars = ax2.bar(range(len(stages)), counts, color=colors, width=0.62, edgecolor="#1a202c", linewidth=0.7)
    for b, val in zip(bars, counts):
        ax2.text(b.get_x() + b.get_width() / 2.0, val + 0.8, str(val), ha="center", va="bottom", fontweight="bold", fontsize=8.5)
    ax2.set_xticks(range(len(stages)))
    ax2.set_xticklabels(stages, fontsize=7.4)
    ax2.set_ylabel("Surviving Candidate Count")
    ax2.set_ylim(0, max(counts) + 6)
    ax2.set_title("(b) Five-Gate Progressive Falsification Funnel (45 -> 1)")

    p3 = fdir / "fig3_hook_ode_mc500.pdf"
    fig.savefig(p3)
    fig.savefig(fdir / "fig3_hook_ode_mc500.png", dpi=200)
    plt.close(fig)
    out_paths.append(p3)

    # ------------------------------------------------------------------
    # Figure 4: Surviving Lead 2D Structure & 384-Well Echo 655 Plate Map
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.1), constrained_layout=True)

    lead_mol = Chem.MolFromSmiles(surv["survivors"][0]["smiles"])
    img = Draw.MolToImage(lead_mol, size=(720, 480))
    ax1.imshow(img)
    ax1.axis("off")
    ax1.set_title(f"(a) Lead {lead_id}: {surv['survivors'][0]['name']} (Tanimoto={g5['novelty_audit']['max_ecfp4_tanimoto']:.3f})", fontsize=9.1)

    grid = np.zeros((16, 24), dtype=float)
    for w in plate["wells"]:
        r_idx = ord(w["well"][0]) - ord("A")
        c_idx = int(w["well"][1:]) - 1
        if w["role"] == "vehicle_dmso":
            grid[r_idx, c_idx] = -8.0
        elif w["role"] == "positive_control_sd36_500nM":
            grid[r_idx, c_idx] = 60.0
        else:
            grid[r_idx, c_idx] = float(w["echo_transfer_nL"])
    im4 = ax2.imshow(grid, cmap="viridis", aspect="auto", vmin=-10.0, vmax=60.0)
    ax2.set_xticks(np.arange(-0.5, 24, 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, 16, 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=0.45)
    ax2.tick_params(which="minor", bottom=False, left=False)
    cbar4 = fig.colorbar(
        im4,
        ax=ax2,
        fraction=0.046,
        pad=0.04,
        ticks=[-8.0, 10.0, 25.0, 40.0, 50.0, 60.0],
        label="Echo 655 Transfer (nL; DMSO=50-x)",
    )
    cbar4.ax.set_yticklabels(["Veh (0)", "10 nL", "25 nL", "40 nL", "50 nL", "SD-36"])
    ax2.set_xticks([0, 5, 11, 17, 23])
    ax2.set_xticklabels(["1", "6", "12", "18", "24"])
    ax2.set_yticks([0, 4, 8, 12, 15])
    ax2.set_yticklabels(["A", "E", "I", "M", "P"])
    ax2.set_xlabel("384-Well Column (2.5 nL Echo 655, 0.10% DMSO)")
    ax2.set_ylabel("Row")
    ax2.set_title(f"(b) HiBiT STAT3 384-Well Blueprint (Simulated Z' = {plate['simulated_z_prime']:.3f})", fontsize=9.1)

    p4 = fdir / "fig4_lead_blueprint_assay.pdf"
    fig.savefig(p4)
    fig.savefig(fdir / "fig4_lead_blueprint_assay.png", dpi=200)
    plt.close(fig)
    out_paths.append(p4)

    return out_paths


if __name__ == "__main__":
    paths = generate_all_figures()
    for p in paths:
        print(p.name, p.stat().st_size, "bytes")
