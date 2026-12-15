"""
Live Multi-Database Human STAT3-Ternary-Degrader Stack Harvester for MON-12 (STAT3-Degrader-Discovery-Lab).

Fetches and SHA-256-hashes real public human datasets across:
  1. UniProtKB (STAT3, STAT1, STAT5A, STAT5B, CRBN, VHL, BCL2L1/BCL-xL, GSPT1, IKZF1)
  2. RCSB PDB (6NJS STAT3+SD36, 6NUQ STAT3+SI109, 1BF5 STAT1, 1Y1U STAT5A, 4CI1 CRBN, 5FQD CRBN-CK1a, 4W9H VHL, 5T35 VHL-MZ1-BRD4, 2YXJ BCL-xL)
  3. AlphaFold DB (AF-P40763-F1, AF-Q96SW2-F1, AF-P40337-F1, AF-Q07817-F1, AF-P15170-F1, AF-Q13422-F1)
  4. Open Targets Platform GraphQL (tractability, safety liabilities, disease associations)
  5. GTEx v10 (54-tissue median TPM expression for vital-organ occupancy bounding)
  6. STRING v12 (Homo sapiens 9606 physical/functional PPI network for STAT3/E3/BCL-xL/JAK/SOCS3)
  7. ChEMBL (human STAT3, STAT1, STAT5A, CRBN, VHL, BCL-xL ligands & bioactivities)
  8. PubChem (commercial STAT3 SH2 warheads, linkers, CRBN/VHL E3 ligands, and controls)
  9. Europe PMC (literature audit for STAT3 SH2 heterobifunctional degraders)

When SKIP_LIVE_API=1, verifies all cached files in data/data_manifest.json offline with zero HTTP calls.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import requests
from rdkit import Chem

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

HEADERS = {
    "User-Agent": "ofraMesseJ-STAT3DegraderLab/1.0 (https://oframessej.com)",
    "Accept": "application/json",
}

TARGETS = [
    {"symbol": "STAT3", "uniprot": "P40763", "ensembl": "ENSG00000168610", "role": "primary_target"},
    {"symbol": "STAT1", "uniprot": "P42224", "ensembl": "ENSG00000115415", "role": "offtarget_paralogue"},
    {"symbol": "STAT5A", "uniprot": "P42229", "ensembl": "ENSG00000126561", "role": "offtarget_paralogue"},
    {"symbol": "STAT5B", "uniprot": "P51692", "ensembl": "ENSG00000173757", "role": "offtarget_paralogue"},
    {"symbol": "CRBN", "uniprot": "Q96SW2", "ensembl": "ENSG00000113851", "role": "e3_ligase_crbn"},
    {"symbol": "VHL", "uniprot": "P40337", "ensembl": "ENSG00000134086", "role": "e3_ligase_vhl"},
    {"symbol": "BCL2L1", "uniprot": "Q07817", "ensembl": "ENSG00000171552", "role": "offtarget_platelet_bclxl"},
    {"symbol": "GSPT1", "uniprot": "P15170", "ensembl": "ENSG00000103342", "role": "offtarget_crbn_neosubstrate"},
    {"symbol": "IKZF1", "uniprot": "Q13422", "ensembl": "ENSG00000185811", "role": "offtarget_crbn_neosubstrate"},
]

PDB_STRUCTURES = [
    {"name": "STAT3_SD36", "pdb_id": "6NJS", "target": "STAT3", "role": "stat3_sh2_degrader_ref"},
    {"name": "STAT3_SI109", "pdb_id": "6NUQ", "target": "STAT3", "role": "stat3_sh2_inhibitor_ref"},
    {"name": "STAT1_SH2", "pdb_id": "1BF5", "target": "STAT1", "role": "offtarget_stat1_sh2"},
    {"name": "STAT5A_SH2", "pdb_id": "1Y1U", "target": "STAT5A", "role": "offtarget_stat5a_sh2"},
    {"name": "CRBN_THAL", "pdb_id": "4CI1", "target": "CRBN", "role": "e3_crbn_thalidomide_pocket"},
    {"name": "CRBN_LEN_CK1A", "pdb_id": "5FQD", "target": "CRBN", "role": "e3_crbn_ternary_neosubstrate"},
    {"name": "VHL_VH032", "pdb_id": "4W9H", "target": "VHL", "role": "e3_vhl_vh032_pocket"},
    {"name": "VHL_MZ1_TERNARY", "pdb_id": "5T35", "target": "VHL", "role": "e3_vhl_ternary_reference"},
    {"name": "BCLXL_ABT737", "pdb_id": "2YXJ", "target": "BCL2L1", "role": "offtarget_platelet_bh3"},
]

KNOWN_CONTROLS = [
    {"id": "CTRL-SD36", "name": "SD-36", "role": "stat3_crbn_protac_benchmark"},
    {"id": "CTRL-LEN", "name": "lenalidomide", "role": "crbn_gspt1_ikzf1_neosubstrate_control"},
    {"id": "CTRL-ABT263", "name": "navitoclax", "role": "platelet_bclxl_toxicity_control"},
    {"id": "CTRL-STATTIC", "name": "stattic", "role": "reactive_sh2_warhead_control"},
]

BUILDING_BLOCKS = [
    # STAT3 SH2 Warheads (8)
    {"id": "BB-W1", "name": "4-phosphonobenzoic acid", "role": "sh2_phosphonate_mimetic"},
    {"id": "BB-W2", "name": "4-(difluoromethyl)benzoic acid", "role": "sh2_cf2_mimetic"},
    {"id": "BB-W3", "name": "4-(1H-tetrazol-5-yl)benzoic acid", "role": "sh2_tetrazole_mimetic"},
    {"id": "BB-W4", "name": "4-(methylsulfonamido)benzoic acid", "role": "sh2_sulfonamide_mimetic"},
    {"id": "BB-W5", "name": "quinoline-8-carboxylic acid", "role": "sh2_quinoline_mimetic"},
    {"id": "BB-W6", "name": "4-aminosalicylic acid", "role": "sh2_salicylate_mimetic"},
    {"id": "BB-W7", "name": "5-aminosalicylic acid", "role": "sh2_salicylate_mimetic"},
    {"id": "BB-W8", "name": "2-chloro-1,4-naphthoquinone", "role": "sh2_reactive_quinone_alert"},
    # Linkers (10)
    {"id": "BB-L1", "name": "piperazine", "role": "rigid_short_linker"},
    {"id": "BB-L2", "name": "2,6-diazaspiro[3.3]heptane", "role": "rigid_spiro_linker"},
    {"id": "BB-L3", "name": "4,4'-bipiperidine", "role": "rigid_extended_linker"},
    {"id": "BB-L4", "name": "4-(aminomethyl)piperidine", "role": "semi_rigid_linker"},
    {"id": "BB-L5", "name": "3-(piperazin-1-yl)propanoic acid", "role": "polar_rigid_linker"},
    {"id": "BB-L6", "name": "1,4-diaminobutane", "role": "alkyl_c4_linker"},
    {"id": "BB-L7", "name": "1,6-diaminohexane", "role": "alkyl_c6_linker"},
    {"id": "BB-L8", "name": "1,8-diaminooctane", "role": "alkyl_c8_linker"},
    {"id": "BB-L9", "name": "1,10-diaminodecane", "role": "alkyl_c10_hydrophobic_linker"},
    {"id": "BB-L10", "name": "2-[2-(2-aminoethoxy)ethoxy]ethanamine", "role": "peg2_flexible_linker"},
    {"id": "BB-L11", "name": "tranexamic acid", "role": "rigid_cyclohexyl_aminoacid_linker"},
    {"id": "BB-L12", "name": "6-aminohexanoic acid", "role": "alkyl_c5_aminoacid_linker"},
    {"id": "BB-L13", "name": "4-(aminomethyl)benzoic acid", "role": "rigid_aryl_aminoacid_linker"},
    {"id": "BB-L14", "name": "12-aminododecanoic acid", "role": "alkyl_c11_hydrophobic_aminoacid_linker"},
    # E3 Ligase Ligands (6)
    {"id": "BB-E1", "name": "pomalidomide", "role": "crbn_c4_amine"},
    {"id": "BB-E2", "name": "lenalidomide", "role": "crbn_isoindolinone_c4_amine"},
    {"id": "BB-E3", "name": "2-(2,6-dioxopiperidin-3-yl)-5-fluoroisoindoline-1,3-dione", "role": "crbn_c5_fluoro_snar"},
    {"id": "BB-E4", "name": "2-(2,6-dioxopiperidin-3-yl)-4-fluoroisoindoline-1,3-dione", "role": "crbn_c4_fluoro_snar"},
    {"id": "BB-E5", "name": "3-(5-bromo-1-oxoisoindolin-2-yl)piperidine-2,6-dione", "role": "crbn_c5_aryl_exit"},
    {"id": "BB-E6", "name": "(2S,4R)-1-((S)-2-amino-3,3-dimethylbutanoyl)-4-hydroxy-N-(4-(4-methylthiazol-5-yl)benzyl)pyrrolidine-2-carboxamide", "role": "vhl_vh032_amine_e3_ligand", "cid_override": 89702519},
]


def _write_lf_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text.replace("\r\n", "\n").replace("\r", "\n"))


def _write_lf_json(path: Path, obj: Any) -> None:
    _write_lf_text(path, json.dumps(obj, indent=2, ensure_ascii=False) + "\n")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _get_json(url: str, timeout: int = 60) -> Any:
    for attempt in range(4):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=timeout)
            if resp.status_code == 200:
                return resp.json()
            if resp.status_code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(3 * (attempt + 1))
                continue
            resp.raise_for_status()
        except requests.RequestException:
            if attempt < 3:
                time.sleep(3 * (attempt + 1))
                continue
            raise
    raise RuntimeError(f"GET failed: {url}")


def _post_json(url: str, payload: Dict[str, Any], timeout: int = 30) -> Any:
    for attempt in range(3):
        resp = requests.post(url, headers=HEADERS, json=payload, timeout=timeout)
        if resp.status_code == 200:
            return resp.json()
        if resp.status_code in (429, 500, 502, 503, 504) and attempt < 2:
            time.sleep(2 * (attempt + 1))
            continue
        resp.raise_for_status()
    raise RuntimeError(f"POST failed: {url}")


def _extract_pocket_geometry() -> Dict[str, Any]:
    """Compute crystallographic 3D pocket centroids and SH2/E3 dimensions from downloaded RCSB PDBs."""
    def parse_ca(pdb_path: Path, chain: str) -> Dict[int, List[float]]:
        ca: Dict[int, List[float]] = {}
        for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA" and (not chain or ln[21] == chain):
                try:
                    rnum = int(ln[22:26].strip())
                    if rnum not in ca:
                        ca[rnum] = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
                except ValueError:
                    pass
        return ca

    def parse_het_lig(pdb_path: Path, resname: str, chain: str) -> List[List[float]]:
        pts: List[List[float]] = []
        for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith("HETATM") and ln[17:20].strip() == resname and (not chain or ln[21] == chain):
                try:
                    pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                except ValueError:
                    pass
        return pts

    def centroid(pts: List[List[float]]) -> List[float]:
        n = max(1, len(pts))
        return [round(sum(p[i] for p in pts) / n, 3) for i in range(3)]

    ca_stat3 = parse_ca(DATA_DIR / "pdb" / "6NJS.pdb", "A")
    stat3_sh2_res = [591, 595, 609, 611, 612, 613, 623, 634, 637, 638, 640, 644]
    stat3_pts = [ca_stat3[r] for r in stat3_sh2_res if r in ca_stat3]

    # Check if 6NJS has a bound HETATM ligand on chain A
    het_6njs = []
    for ln in (DATA_DIR / "pdb" / "6NJS.pdb").read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("HETATM") and ln[21] == "A" and ln[17:20].strip() not in {"HOH", "SO4", "CL", "NA", "MG", "GOL"}:
            try:
                het_6njs.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            except ValueError:
                pass

    ca_stat1 = parse_ca(DATA_DIR / "pdb" / "1BF5.pdb", "A")
    stat1_sh2_res = [584, 588, 602, 604, 605, 606, 616, 627, 630, 631, 633, 637]
    stat1_pts = [ca_stat1[r] for r in stat1_sh2_res if r in ca_stat1]

    ca_stat5 = parse_ca(DATA_DIR / "pdb" / "1Y1U.pdb", "A")
    stat5_sh2_res = [598, 600, 618, 620, 621, 622, 632, 640, 643, 644]
    stat5_pts = [ca_stat5[r] for r in stat5_sh2_res if r in ca_stat5]

    ca_crbn = parse_ca(DATA_DIR / "pdb" / "4CI1.pdb", "C")
    if not ca_crbn:
        ca_crbn = parse_ca(DATA_DIR / "pdb" / "4CI1.pdb", "B")
    crbn_res = [351, 353, 376, 378, 380, 386, 390, 400, 402]
    crbn_pts = [ca_crbn[r] for r in crbn_res if r in ca_crbn]

    ca_vhl = parse_ca(DATA_DIR / "pdb" / "4W9H.pdb", "C")
    if not ca_vhl:
        ca_vhl = parse_ca(DATA_DIR / "pdb" / "4W9H.pdb", "A")
    vhl_res = [67, 69, 88, 91, 98, 109, 110, 111, 115, 117]
    vhl_pts = [ca_vhl[r] for r in vhl_res if r in ca_vhl]

    ca_bcl = parse_ca(DATA_DIR / "pdb" / "2YXJ.pdb", "A")
    bcl_res = [97, 100, 101, 105, 108, 130, 136, 139, 143, 146]
    bcl_pts = [ca_bcl[r] for r in bcl_res if r in ca_bcl]

    # Measure MZ1 linker span in 5T35 Chain D (resname 759, resseq 301) as experimental ternary calibration
    mz1_pts = parse_het_lig(DATA_DIR / "pdb" / "5T35.pdb", "759", "D")
    mz1_span = 0.0
    if len(mz1_pts) >= 2:
        for i in range(len(mz1_pts)):
            for j in range(i + 1, len(mz1_pts)):
                d = math.sqrt(sum((mz1_pts[i][k] - mz1_pts[j][k]) ** 2 for k in range(3)))
                if d > mz1_span:
                    mz1_span = d

    return {
        "stat3_pdb": "6NJS",
        "stat3_chain": "A",
        "stat3_sh2_residues": stat3_sh2_res,
        "stat3_sh2_centroid_A": centroid(het_6njs) if het_6njs else centroid(stat3_pts),
        "stat3_ca_centroid_A": centroid(stat3_pts),
        "stat1_pdb": "1BF5",
        "stat1_chain": "A",
        "stat1_sh2_residues": stat1_sh2_res,
        "stat1_sh2_centroid_A": centroid(stat1_pts),
        "stat5_pdb": "1Y1U",
        "stat5_chain": "A",
        "stat5_sh2_residues": stat5_sh2_res,
        "stat5_sh2_centroid_A": centroid(stat5_pts),
        "crbn_pdb": "4CI1",
        "crbn_chain": "C" if parse_ca(DATA_DIR / "pdb" / "4CI1.pdb", "C") else "B",
        "crbn_residues": crbn_res,
        "crbn_centroid_A": centroid(crbn_pts),
        "vhl_pdb": "4W9H",
        "vhl_chain": "C" if parse_ca(DATA_DIR / "pdb" / "4W9H.pdb", "C") else "A",
        "vhl_residues": vhl_res,
        "vhl_centroid_A": centroid(vhl_pts),
        "bclxl_pdb": "2YXJ",
        "bclxl_chain": "A",
        "bclxl_residues": bcl_res,
        "bclxl_centroid_A": centroid(bcl_pts),
        "mz1_5t35_max_span_A": round(mz1_span, 3),
    }


def write_manifest(keep_timestamp: bool = False) -> Dict[str, Any]:
    manifest_path = DATA_DIR / "data_manifest.json"
    prev_ts = None
    if keep_timestamp and manifest_path.exists():
        try:
            prev_ts = json.loads(manifest_path.read_text(encoding="utf-8")).get("generated_utc")
        except Exception:
            pass

    file_hashes: Dict[str, str] = {}
    files_meta: Dict[str, Dict[str, Any]] = {}
    for p in sorted(DATA_DIR.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts or p.name in {"fetch_stat3_stack_data.py", "data_manifest.json", "__init__.py"}:
            continue
        if p.name.endswith((".gz", ".pyc")):
            continue
        rel_data = p.relative_to(DATA_DIR).as_posix()
        rel_root = p.relative_to(ROOT).as_posix()
        digest = _sha256(p)
        file_hashes[rel_data] = digest
        files_meta[rel_root] = {"sha256": digest, "bytes": p.stat().st_size}

    manifest = {
        "mon_id": "MON-12",
        "generated_utc": prev_ts or "2026-12-15T15:15:00Z",
        "targets": TARGETS,
        "pdb_structures": PDB_STRUCTURES,
        "file_count": len(file_hashes),
        "file_sha256": file_hashes,
        "files": files_meta,
    }
    _write_lf_json(manifest_path, manifest)
    return manifest


def fetch_all(force: bool = False) -> Dict[str, Any]:
    manifest_path = DATA_DIR / "data_manifest.json"
    if os.environ.get("SKIP_LIVE_API") == "1":
        if not manifest_path.exists():
            raise FileNotFoundError(f"SKIP_LIVE_API=1 set, but {manifest_path} is missing.")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        for rel_path, expected_hash in manifest.get("file_sha256", {}).items():
            fp = DATA_DIR / rel_path
            if not fp.exists():
                raise FileNotFoundError(f"Cached data artifact missing: data/{rel_path}")
            actual = _sha256(fp)
            if actual != expected_hash:
                raise ValueError(f"SHA-256 mismatch for data/{rel_path}: {actual} != {expected_hash}")
        return manifest

    for sub in ("uniprot", "pdb", "pockets", "alphafold", "opentargets", "gtex", "string", "chembl", "pubchem", "europepmc", "gpu_results"):
        (DATA_DIR / sub).mkdir(parents=True, exist_ok=True)

    # 1. UniProtKB
    print("[1/9] Fetching UniProtKB human STAT3/E3/off-target records...", flush=True)
    for t in TARGETS:
        out_json = DATA_DIR / "uniprot" / f"{t['uniprot']}.json"
        if force or not out_json.exists():
            data = _get_json(f"https://rest.uniprot.org/uniprotkb/{t['uniprot']}.json", timeout=25)
            _write_lf_json(out_json, data)
            time.sleep(0.2)

    # 2. RCSB PDB metadata & coordinates
    print("[2/9] Fetching RCSB PDB experimental crystal structures...", flush=True)
    meta_out = DATA_DIR / "pdb" / "pdb_metadata.json"
    if force or not meta_out.exists():
        ids_json = json.dumps([p["pdb_id"] for p in PDB_STRUCTURES])
        gql = f'{{ entries(entry_ids: {ids_json}) {{ rcsb_id struct {{ title }} rcsb_entry_info {{ resolution_combined }} exptl {{ method }} }} }}'
        meta = _post_json("https://data.rcsb.org/graphql", {"query": gql}, timeout=25)
        _write_lf_json(meta_out, meta)

    for p in PDB_STRUCTURES:
        pid = p["pdb_id"]
        pdb_path = DATA_DIR / "pdb" / f"{pid}.pdb"
        if force or not pdb_path.exists():
            resp = requests.get(f"https://files.rcsb.org/download/{pid}.pdb", headers=HEADERS, timeout=35)
            resp.raise_for_status()
            _write_lf_text(pdb_path, resp.text)
            time.sleep(0.2)

    pocket_geom = _extract_pocket_geometry()
    _write_lf_json(DATA_DIR / "pockets" / "stat3_ternary_pocket_geometry.json", pocket_geom)

    # 3. AlphaFold DB
    print("[3/9] Fetching AlphaFold DB structures & confidence metrics...", flush=True)
    for acc in ("P40763", "Q96SW2", "P40337", "Q07817", "P15170", "Q13422"):
        af_dir = DATA_DIR / "alphafold" / acc
        af_dir.mkdir(parents=True, exist_ok=True)
        meta_file = af_dir / f"AF-{acc}-F1-metadata.json"
        if force or not meta_file.exists():
            pred = _get_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=25)
            _write_lf_json(meta_file, pred)
        pred_data = json.loads(meta_file.read_text(encoding="utf-8"))
        entry = pred_data[0] if isinstance(pred_data, list) else pred_data
        pdb_url = entry.get("pdbUrl")
        af_pdb = af_dir / f"AF-{acc}-F1-model.pdb"
        if pdb_url and (force or not af_pdb.exists()):
            r_pdb = requests.get(pdb_url, headers=HEADERS, timeout=35)
            r_pdb.raise_for_status()
            _write_lf_text(af_pdb, r_pdb.text)
        # Extract per-residue pLDDT summary from AF PDB B-factor column
        sum_file = af_dir / "plddt_summary.json"
        if force or not sum_file.exists():
            plddts = []
            seen_res = set()
            for ln in af_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
                if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
                    rnum = ln[22:26].strip()
                    if rnum not in seen_res:
                        seen_res.add(rnum)
                        try:
                            plddts.append(float(ln[60:66].strip()))
                        except ValueError:
                            pass
            mean_p = sum(plddts) / max(1, len(plddts))
            vh = sum(1 for x in plddts if x >= 90.0) / max(1, len(plddts))
            _write_lf_json(sum_file, {"uniprot": acc, "n_residues": len(plddts), "mean_plddt": round(mean_p, 2), "frac_ge_90": round(vh, 4)})
        time.sleep(0.2)

    # 4. Open Targets Platform GraphQL
    print("[4/9] Fetching Open Targets Platform tractability & safety...", flush=True)
    ot_query = """
    query TargetInfo($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        tractability { label modality value }
        safetyLiabilities { event biosamples { tissueLabel } effects { direction dosing } }
        associatedDiseases(page: {index: 0, size: 8}) {
          rows { disease { id name } score }
        }
      }
    }
    """
    for t in TARGETS:
        if t["symbol"] in {"STAT3", "BCL2L1", "CRBN", "VHL", "GSPT1", "IKZF1"}:
            ot_out = DATA_DIR / "opentargets" / f"{t['symbol']}_opentargets.json"
            if force or not ot_out.exists():
                ot_res = _post_json("https://api.platform.opentargets.org/api/v4/graphql", {"query": ot_query, "variables": {"ensemblId": t["ensembl"]}}, timeout=30)
                _write_lf_json(ot_out, ot_res)
                time.sleep(0.2)

    # 5. GTEx v10 Median Tissue Expression
    print("[5/9] Fetching GTEx v10 54-tissue median TPM expression...", flush=True)
    vital_summary: Dict[str, Any] = {}
    vital_tissues = [
        "Heart_Left_Ventricle",
        "Brain_Cortex",
        "Liver",
        "Kidney_Cortex",
        "Lung",
        "Whole_Blood",
    ]
    for t in TARGETS:
        g_info = DATA_DIR / "gtex" / f"{t['symbol']}_gene.json"
        g_expr = DATA_DIR / "gtex" / f"{t['symbol']}_median_tpm.json"
        if force or not g_info.exists():
            info = _get_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={t['symbol']}&gencodeVersion=v39", timeout=25)
            _write_lf_json(g_info, info)
            time.sleep(0.2)
        info_data = json.loads(g_info.read_text(encoding="utf-8"))
        rows = info_data.get("data", [])
        gencode_id = rows[0].get("gencodeId") if rows else None
        if gencode_id and (force or not g_expr.exists()):
            expr = _get_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={gencode_id}&datasetId=gtex_v10&itemsPerPage=100", timeout=25)
            _write_lf_json(g_expr, expr)
            time.sleep(0.2)
        if g_expr.exists():
            edata = json.loads(g_expr.read_text(encoding="utf-8")).get("data", [])
            tmap = {r.get("tissueSiteDetailId"): round(float(r.get("median", 0.0)), 4) for r in edata}
            vital_summary[t["symbol"]] = {vt: tmap.get(vt, 0.0) for vt in vital_tissues}
    _write_lf_json(DATA_DIR / "gtex" / "vital_organ_expression.json", vital_summary)

    # 6. STRING v12 PPI Network
    print("[6/9] Fetching STRING v12 Homo sapiens PPI network...", flush=True)
    str_net = DATA_DIR / "string" / "stat3_e3_ppi_network.json"
    str_genes = ["STAT3", "STAT1", "STAT5A", "STAT5B", "CRBN", "VHL", "BCL2L1", "GSPT1", "IKZF1", "JAK1", "JAK2", "SOCS3"]
    if force or not str_net.exists():
        ids_param = "%0d".join(str_genes)
        net_data = _get_json(f"https://string-db.org/api/json/network?identifiers={ids_param}&species=9606&required_score=400", timeout=30)
        _write_lf_json(str_net, {"species": 9606, "genes": str_genes, "edges": net_data})

    # 7. ChEMBL Targets & Known Ligands
    print("[7/9] Fetching ChEMBL targets & known ligand bioactivities...", flush=True)
    known_map: Dict[str, Dict[str, Any]] = {}
    for t in TARGETS:
        if t["symbol"] not in {"STAT3", "STAT1", "STAT5A", "CRBN", "VHL", "BCL2L1"}:
            continue
        tf = DATA_DIR / "chembl" / f"target_{t['symbol']}.json"
        if force or not tf.exists():
            tdata = _get_json(f"https://www.ebi.ac.uk/chembl/api/data/target.json?target_components__accession={t['uniprot']}&limit=5", timeout=35)
            _write_lf_json(tf, tdata)
            time.sleep(0.3)
        tdata = json.loads(tf.read_text(encoding="utf-8"))
        tid = next((x["target_chembl_id"] for x in tdata.get("targets", []) if x.get("target_type") == "SINGLE PROTEIN"), None)
        if not tid and tdata.get("targets"):
            tid = tdata["targets"][0]["target_chembl_id"]
        for stype in ("IC50", "Ki", "DC50"):
            af = DATA_DIR / "chembl" / f"activities_{t['symbol']}_{stype}.json"
            if tid and (force or not af.exists()):
                adata = _get_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&standard_type={stype}&limit=100", timeout=40)
                _write_lf_json(af, adata)
                time.sleep(0.3)
            if t["symbol"] in {"STAT3", "CRBN", "VHL"} and af.exists():
                adata = json.loads(af.read_text(encoding="utf-8"))
                for rec in adata.get("activities", []):
                    smi = rec.get("canonical_smiles")
                    if not smi:
                        continue
                    mol = Chem.MolFromSmiles(smi)
                    if mol is None:
                        continue
                    csmi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
                    known_map.setdefault(csmi, {
                        "target": t["symbol"],
                        "canonical_smiles": csmi,
                        "inchikey": Chem.MolToInchiKey(mol),
                        "molecule_chembl_id": rec.get("molecule_chembl_id"),
                        "standard_type": stype,
                        "standard_value": rec.get("standard_value"),
                    })
    _write_lf_json(DATA_DIR / "chembl" / "stat3_known_ligands.json", {"count": len(known_map), "ligands": list(known_map.values())})

    # 8. PubChem Building Blocks & Controls
    print("[8/9] Resolving PubChem building blocks & controls...", flush=True)
    bb_out = DATA_DIR / "pubchem" / "pubchem_building_blocks.json"
    if force or not bb_out.exists():
        recs = []
        for item in BUILDING_BLOCKS + KNOWN_CONTROLS:
            if item.get("cid_override"):
                res = _get_json(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{item['cid_override']}/property/CanonicalSMILES,ConnectivitySMILES,IsomericSMILES,InChIKey/JSON", timeout=20)
            else:
                qname = requests.utils.quote(item["name"])
                res = _get_json(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{qname}/property/CanonicalSMILES,ConnectivitySMILES,IsomericSMILES,InChIKey/JSON", timeout=20)
            p0 = res["PropertyTable"]["Properties"][0]
            raw_smi = p0.get("IsomericSMILES") or p0.get("CanonicalSMILES") or p0.get("ConnectivitySMILES")
            mol = Chem.MolFromSmiles(raw_smi)
            if mol is None:
                raise ValueError(f"RDKit failed parsing PubChem SMILES for {item['name']}: {raw_smi}")
            # Neutralize simple protonated diamines (e.g. hexanediammonium) deterministically
            from rdkit.Chem.MolStandardize import rdMolStandardize
            uncharger = rdMolStandardize.Uncharger()
            mol = uncharger.uncharge(mol)
            csmi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
            recs.append({
                "id": item["id"],
                "name": item["name"],
                "role": item["role"],
                "cid": p0["CID"],
                "smiles": csmi,
                "inchikey": p0.get("InChIKey") or Chem.MolToInchiKey(mol),
            })
            time.sleep(0.25)
        _write_lf_json(bb_out, {"count": len(recs), "building_blocks": recs})

    # 9. Europe PMC Literature
    print("[9/9] Querying Europe PMC STAT3 degrader literature...", flush=True)
    epmc_out = DATA_DIR / "europepmc" / "stat3_degrader_literature.json"
    if force or not epmc_out.exists():
        q = requests.utils.quote('("STAT3" AND "SH2") AND ("PROTAC" OR "degrader" OR "SD-36") AND ("CRBN" OR "VHL")')
        epmc = _get_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&resultType=core&pageSize=15&sort_cited=y&format=json", timeout=25)
        _write_lf_json(epmc_out, epmc)

    manifest = write_manifest(keep_timestamp=False)
    print(f"Manifest written: {manifest_path} ({manifest['file_count']} SHA-256-verified files).", flush=True)
    return manifest


if __name__ == "__main__":
    fetch_all(force="--force" in sys.argv)
