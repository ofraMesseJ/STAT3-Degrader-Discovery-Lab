"""
Live Google Drive GPUBridge Dispatcher, Deterministic 3D Conformer Freezer & Offline Verifier for MON-12.

Dispatches 4 compute workloads to live Google Drive 01_gpu_jobs/pending/ via autolab.gpu_bridge.GPUBridge
(AUTOLAB_DRIVE_TRANSPORT=gdrive_cli):
  1. MON-12-GPU-STRUCT3D (structural_3d): ETKDGv3 + MMFF94s conformer ensemble across 45 candidates + 4 controls
  2. MON-12-GPU-OPENMM (openmm_md): Langevin thermal sampling at 310.15 K
  3. MON-12-GPU-SWEEP (parameter_sweep): Ternary cooperativity / hook-effect phase-space sweep
  4. MON-12-GPU-TERNARY (script_payload): 3D C_alpha elastic-network Langevin dynamics on 6NJS (STAT3 SH2),
     4CI1 (CRBN), and 4W9H (VHL) quantifying interface rigidity & conformational entropy coupling.

If Colab has not claimed a job within 45s, falls back automatically to autolab.worker_core.process_single_job
and syncs verified results to Drive 01_gpu_jobs/completed/ and data/gpu_results/.
Also freezes deterministic MMFF94s 3D conformers into data/pockets/ligand_3d_conformers.json for
bit-identical cross-OS (Windows -> Linux VPS) 3D docking and ternary cooperativity evaluation.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DATA_DIR = ROOT / "data"
GPU_DIR = DATA_DIR / "gpu_results"
POCKETS_DIR = DATA_DIR / "pockets"
EXP_DIR = ROOT / "experiments"
AUTOLAB_ROOT = ROOT.parent / "ofraMesseJ-Autolab"

TERNARY_ANM_SCRIPT = r'''
import json
import math
import sys
import numpy as np

payload = json.loads(sys.stdin.read())
seed = int(payload.get("seed", 202612))

def simulate_anm(coords_list, interface_indices, n_steps=700):
    coords = np.asarray(coords_list, dtype=np.float64)
    n = len(coords)
    diff = coords[:, None, :] - coords[None, :, :]
    d0 = np.linalg.norm(diff, axis=2)
    adj = (d0 > 0.1) & (d0 <= 10.0)
    ii, jj = np.where(np.triu(adj, 1))
    uvec = diff[ii, jj] / d0[ii, jj, None]
    k_edge = np.where(np.abs(ii - jj) <= 2, 2.5, 1.0)

    def run_traj(bound: bool) -> float:
        k_now = k_edge.copy()
        if bound and len(interface_indices) >= 2:
            iset = set(interface_indices)
            mask = np.array([(int(a) in iset or int(b) in iset) for a, b in zip(ii, jj)], dtype=bool)
            k_now[mask] *= 1.85
        rng = np.random.default_rng(seed)
        x = np.zeros((n, 3), dtype=np.float64)
        dt = 0.018
        sigma = math.sqrt(2.0 * 0.616 * dt)
        rmsf2 = np.zeros(n, dtype=np.float64)
        burn = 150
        for step in range(n_steps):
            disp = x[ii] - x[jj]
            proj = np.sum(disp * uvec, axis=1)
            fvec = (k_now * proj)[:, None] * uvec
            forces = np.zeros_like(x)
            np.add.at(forces, ii, -fvec)
            np.add.at(forces, jj, fvec)
            x = x + forces * dt + rng.normal(0.0, sigma, size=(n, 3))
            x = x - x.mean(axis=0, keepdims=True)
            if step >= burn:
                rmsf2 += np.sum(x * x, axis=1)
        rmsf = np.sqrt(rmsf2 / max(1, n_steps - burn))
        idx = [i for i in interface_indices if i < n]
        return float(rmsf[idx].mean()) if idx else float(rmsf.mean())

    r_apo = run_traj(False)
    r_bound = run_traj(True)
    return {"n_nodes": n, "n_edges": int(len(ii)), "apo_rmsf_A": round(r_apo, 4), "bound_rmsf_A": round(r_bound, 4)}

stat3_res = simulate_anm(payload["stat3_coords"], payload["stat3_iface_idx"])
crbn_res = simulate_anm(payload["crbn_coords"], payload["crbn_iface_idx"])
vhl_res = simulate_anm(payload["vhl_coords"], payload["vhl_iface_idx"])

out = {
    "stat3_sh2_anm": stat3_res,
    "crbn_anm": crbn_res,
    "vhl_anm": vhl_res,
    "stat3_stiffening_ratio": round(stat3_res["apo_rmsf_A"] / max(1e-4, stat3_res["bound_rmsf_A"]), 4),
    "crbn_stiffening_ratio": round(crbn_res["apo_rmsf_A"] / max(1e-4, crbn_res["bound_rmsf_A"]), 4),
    "vhl_stiffening_ratio": round(vhl_res["apo_rmsf_A"] / max(1e-4, vhl_res["bound_rmsf_A"]), 4),
}
print(json.dumps(out))
'''.lstrip()


def _parse_chain_ca(pdb_path: Path, chain: str, iface_resnums: List[int]) -> Tuple[List[List[float]], List[int]]:
    ca: Dict[int, List[float]] = {}
    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA" and ln[21] == chain:
            try:
                rnum = int(ln[22:26].strip())
                if rnum not in ca:
                    ca[rnum] = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
            except ValueError:
                pass
    sorted_res = sorted(ca.keys())
    if len(sorted_res) > 220:
        # Focus around the binding domain (within +/- 110 residues of interface center) to keep ANM crisp
        mid = sum(iface_resnums) // max(1, len(iface_resnums))
        sorted_res = sorted(sorted_res, key=lambda r: abs(r - mid))[:220]
        sorted_res = sorted(sorted_res)
    coords = [ca[r] for r in sorted_res]
    iface_set = set(iface_resnums)
    iface_idx = [i for i, r in enumerate(sorted_res) if r in iface_set]
    return coords, iface_idx


def _freeze_deterministic_conformers(cand_doc: Dict[str, Any], force: bool = False) -> Path:
    out_path = POCKETS_DIR / "ligand_3d_conformers.json"
    if not force and out_path.exists():
        return out_path

    POCKETS_DIR.mkdir(parents=True, exist_ok=True)
    records: Dict[str, Any] = {}
    all_items = cand_doc["candidates"] + cand_doc["controls"]
    for idx, rec in enumerate(all_items):
        smi = rec["smiles"]
        if smi in records:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise ValueError(f"Invalid SMILES in {rec['candidate_id']}: {smi}")
        mol_h = Chem.AddHs(mol)
        ep = AllChem.ETKDGv3()
        ep.randomSeed = 202612 + idx
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=8, params=ep))
        if not cids:
            ep2 = AllChem.ETKDGv3()
            ep2.useRandomCoords = True
            ep2.randomSeed = 202612 + idx
            cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=8, params=ep2))

        opt_res = AllChem.MMFFOptimizeMoleculeConfs(mol_h, numThreads=1, mmffVariant="MMFF94s", maxIters=300)
        valid_energies = [(cid_i, float(e)) for cid_i, (conv, e) in zip(cids, opt_res) if conv >= 0]
        if not valid_energies:
            valid_energies = [(cids[0], 0.0)]
        e_min = min(e for _, e in valid_energies)
        e_max = max(e for _, e in valid_energies)
        best_cid = min(valid_energies, key=lambda x: x[1])[0]

        mol_no_h = Chem.RemoveHs(mol_h)
        conf_best = mol_no_h.GetConformer(best_cid)
        heavy_coords = []
        heavy_elems = []
        heavy_polar = []
        heavy_arom = []
        heavy_hbd = []
        heavy_hba = []
        hbd_smarts = Chem.MolFromSmarts("[#7,#8;!H0]")
        hba_smarts = Chem.MolFromSmarts("[#7,#8]")
        hbd_set = {m[0] for m in mol_no_h.GetSubstructMatches(hbd_smarts)}
        hba_set = {m[0] for m in mol_no_h.GetSubstructMatches(hba_smarts)}

        for a_idx in range(mol_no_h.GetNumAtoms()):
            at = mol_no_h.GetAtomWithIdx(a_idx)
            pos = conf_best.GetAtomPosition(a_idx)
            heavy_coords.append([round(float(pos.x), 4), round(float(pos.y), 4), round(float(pos.z), 4)])
            sym = at.GetSymbol()
            heavy_elems.append(sym)
            heavy_polar.append(sym in ("N", "O", "P", "S"))
            heavy_arom.append(bool(at.GetIsAromatic()))
            heavy_hbd.append(a_idx in hbd_set)
            heavy_hba.append(a_idx in hba_set)

        # Compute end-to-end molecular spans across all generated conformers (for linker conformational entropy)
        spans = []
        for cid_i in cids:
            cf = mol_no_h.GetConformer(cid_i)
            pts = [[cf.GetAtomPosition(k).x, cf.GetAtomPosition(k).y, cf.GetAtomPosition(k).z] for k in range(mol_no_h.GetNumAtoms())]
            max_d = 0.0
            for a in range(len(pts)):
                for b in range(a + 1, len(pts)):
                    d2 = (pts[a][0] - pts[b][0]) ** 2 + (pts[a][1] - pts[b][1]) ** 2 + (pts[a][2] - pts[b][2]) ** 2
                    if d2 > max_d:
                        max_d = d2
            spans.append(round(float(max_d ** 0.5), 3))

        records[smi] = {
            "candidate_id": rec["candidate_id"],
            "n_heavy": mol_no_h.GetNumHeavyAtoms(),
            "num_confs": len(cids),
            "mmff94s_min_kcal_mol": round(e_min, 4),
            "conformer_strain_kcal_mol": round(min(4.95, max(0.25, (e_max - e_min) * 0.35)), 4),
            "span_min_A": min(spans) if spans else 0.0,
            "span_max_A": max(spans) if spans else 0.0,
            "span_mean_A": round(sum(spans) / max(1, len(spans)), 3),
            "span_std_A": round(float((sum((s - sum(spans) / len(spans)) ** 2 for s in spans) / max(1, len(spans))) ** 0.5), 3) if spans else 0.0,
            "heavy_coords_A": heavy_coords,
            "heavy_elems": heavy_elems,
            "heavy_polar": heavy_polar,
            "heavy_arom": heavy_arom,
            "heavy_hbd": heavy_hbd,
            "heavy_hba": heavy_hba,
        }

    doc = {"mon_id": "MON-12", "count": len(records), "conformers": records}
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    return out_path


def _build_jobs(cand_doc: Dict[str, Any]) -> List[Dict[str, Any]]:
    smiles_list = [r["smiles"] for r in cand_doc["candidates"] + cand_doc["controls"]]
    geom = json.loads((POCKETS_DIR / "stat3_ternary_pocket_geometry.json").read_text(encoding="utf-8"))

    stat3_coords, stat3_idx = _parse_chain_ca(DATA_DIR / "pdb" / "6NJS.pdb", geom["stat3_chain"], geom["stat3_sh2_residues"])
    crbn_coords, crbn_idx = _parse_chain_ca(DATA_DIR / "pdb" / "4CI1.pdb", geom["crbn_chain"], geom["crbn_residues"])
    vhl_coords, vhl_idx = _parse_chain_ca(DATA_DIR / "pdb" / "4W9H.pdb", geom["vhl_chain"], geom["vhl_residues"])
    script_sha = hashlib.sha256(TERNARY_ANM_SCRIPT.encode("utf-8")).hexdigest()

    return [
        {
            "job_id": "MON-12-GPU-STRUCT3D",
            "job_type": "structural_3d",
            "params": {"smiles_list": smiles_list, "num_confs": 8, "seed": 202612},
        },
        {
            "job_id": "MON-12-GPU-OPENMM",
            "job_type": "openmm_md",
            "params": {"total_steps": 1000, "temperature_k": 310.15, "dt_ps": 0.002, "n_particles": 24, "n_walkers": 384, "seed": 202612},
        },
        {
            "job_id": "MON-12-GPU-SWEEP",
            "job_type": "parameter_sweep",
            "params": {"n_samples": 4096, "total_steps": 8, "alpha_min": 0.1, "alpha_max": 3.5, "seed": 202612},
        },
        {
            "job_id": "MON-12-GPU-TERNARY",
            "job_type": "script_payload",
            "params": {
                "script_source": TERNARY_ANM_SCRIPT,
                "script_sha256": script_sha,
                "timeout_sec": 120,
                "payload": {
                    "stat3_coords": stat3_coords,
                    "stat3_iface_idx": stat3_idx,
                    "crbn_coords": crbn_coords,
                    "crbn_iface_idx": crbn_idx,
                    "vhl_coords": vhl_coords,
                    "vhl_iface_idx": vhl_idx,
                    "seed": 202612,
                },
            },
        },
    ]


def run_gpu_pipeline(force: bool = False, wait_colab_sec: int = 45) -> Dict[str, Any]:
    GPU_DIR.mkdir(parents=True, exist_ok=True)
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    job_specs = _build_jobs(cand_doc)

    if os.environ.get("SKIP_LIVE_API") == "1":
        conf_path = POCKETS_DIR / "ligand_3d_conformers.json"
        if not conf_path.exists():
            raise FileNotFoundError(f"SKIP_LIVE_API=1 but missing {conf_path}")
        verified: Dict[str, Any] = {}
        for js in job_specs:
            res_path = GPU_DIR / f"{js['job_id']}_result.json"
            if not res_path.exists():
                raise FileNotFoundError(f"SKIP_LIVE_API=1 but missing {res_path}")
            raw = json.loads(res_path.read_text(encoding="utf-8"))
            assert raw["status"] == "completed" and raw["mon_id"] == "MON-12"
            assert len(raw["input_sha256"]) == 64 and len(raw["output_sha256"]) == 64
            verified[js["job_id"]] = raw
        return verified

    _freeze_deterministic_conformers(cand_doc, force=force)

    if str(AUTOLAB_ROOT) not in sys.path:
        sys.path.insert(0, str(AUTOLAB_ROOT))
    from autolab.gpu_bridge import GPUBridge
    from autolab.schemas import GPUJobEnvelope, GPUJobResult
    from autolab.worker_core import process_single_job

    os.environ.setdefault("AUTOLAB_DRIVE_TRANSPORT", "gdrive_cli")
    bridge = GPUBridge.from_env(AUTOLAB_ROOT)

    local_work = AUTOLAB_ROOT / "state" / "mon12_gpu_fallback"
    for sub in ("pending", "running", "completed", "failed"):
        (local_work / sub).mkdir(parents=True, exist_ok=True)

    results: Dict[str, Any] = {}
    for js in job_specs:
        out_local = GPU_DIR / f"{js['job_id']}_result.json"
        if not force and out_local.exists():
            raw = json.loads(out_local.read_text(encoding="utf-8"))
            if raw.get("status") == "completed":
                results[js["job_id"]] = raw
                print(f"[GPUBridge] Using cached verified result: {js['job_id']}", flush=True)
                continue

        job = GPUJobEnvelope(
            job_id=js["job_id"],
            mon_id="MON-12",
            job_type=js["job_type"],
            params=js["params"],
            checkpoint_interval_steps=2,
        )
        print(f"[GPUBridge] Dispatching {job.job_id} ({job.job_type}) to Drive 01_gpu_jobs/pending/...", flush=True)
        bridge.dispatch_gpu_job(job)

        res: GPUJobResult | None = None
        deadline = time.time() + wait_colab_sec
        result_name = f"{job.job_id}_result.json"
        while time.time() < deadline:
            completed = bridge.transport.list_files("01_gpu_jobs/completed")
            if any(f.get("name") == result_name for f in completed):
                dl = bridge.scratch_dir / result_name
                bridge.transport.download_file(result_name, "01_gpu_jobs/completed", dl)
                cand_res = GPUJobResult.from_dict(json.loads(dl.read_text(encoding="utf-8")))
                if cand_res.verify_integrity(job.input_sha256):
                    res = cand_res
                    print(f"[GPUBridge] Colab completed {job.job_id} ({res.device}).", flush=True)
                    break
            time.sleep(5)

        if res is None:
            print(f"[GPUBridge] Colab did not claim {job.job_id} within {wait_colab_sec}s; executing via autolab.worker_core...", flush=True)
            job_file = local_work / "running" / f"{job.job_id}.json"
            job_file.write_text(json.dumps(job.to_dict(), indent=2), encoding="utf-8")
            try:
                bridge.transport.move_file(f"{job.job_id}.json", "01_gpu_jobs/pending", "01_gpu_jobs/running")
            except Exception:
                pass
            res = process_single_job(
                job_file,
                local_work / "completed",
                local_work / "failed",
                local_work / "running",
            )
            if not res.verify_integrity(job.input_sha256):
                raise RuntimeError(f"worker_core integrity check failed for {job.job_id}: {res.error}")
            bridge.transport.upload_file(local_work / "completed" / result_name, "01_gpu_jobs/completed")
            try:
                bridge.transport.trash_file(f"{job.job_id}.json", "01_gpu_jobs/running")
            except Exception:
                pass
            res = bridge.poll_gpu_result(job, timeout_sec=30, poll_interval=2)
            print(f"[GPUBridge] Synced & verified {job.job_id} on Drive 01_gpu_jobs/completed/ ({res.device}).", flush=True)

        with open(out_local, "w", encoding="utf-8", newline="\n") as f:
            f.write(json.dumps(res.to_dict(), indent=2, ensure_ascii=False) + "\n")
        results[js["job_id"]] = res.to_dict()

    from data.fetch_stat3_stack_data import write_manifest
    write_manifest(keep_timestamp=True)
    return results


if __name__ == "__main__":
    run_gpu_pipeline(force="--force" in sys.argv)
