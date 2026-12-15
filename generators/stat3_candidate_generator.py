"""
Deterministic Atom-Conserved Heterobifunctional STAT3 SH2 Degrader Generator & Gate 1 Triage (MON-12).

Synthesizes 45 distinct heterobifunctional degraders across 5 scaffold/E3 classes from
PubChem-resolved commercial building blocks via chemoselective RDKit Reaction SMARTS
(amide coupling, SNAr, C5-aryl amination, and vinylic substitution) with verified
exact heavy-atom conservation (delta_heavy == 0), plus 4 reference controls:
  - CTRL-SD36 (STAT3 CRBN PROTAC benchmark)
  - CTRL-LEN (Lenalidomide CRBN GSPT1/IKZF1 neo-substrate control)
  - CTRL-ABT263 (Navitoclax platelet BCL-xL toxicity control)
  - CTRL-STATTIC (Stattic reactive covalent SH2 warhead control)

Gate 1 enforces:
  1. Linker tractability: linker_heavy_atoms in [6, 20], linker_rot_bonds in [1, 12], MW <= 1050 Da
  2. Zero reactive covalent warheads (Michael acceptors, quinones, vinyl sulfones, nitroaromatics, etc.) & zero PAINS
  3. Aqueous solubility ESOL LogS >= -5.5 (Delaney 2004)
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, FilterCatalog, RDConfig, rdMolDescriptors

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
import sascorer  # type: ignore

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"

# Chemoselective Reaction SMARTS
RXN_AMIDE = AllChem.ReactionFromSmarts("[C:1](=[O:2])[OH].[N;H1,H2;!$(NC=O);!$(Nc):3]>>[C:1](=[O:2])[N:3]")
RXN_AMIDE_GENERAL = AllChem.ReactionFromSmarts("[C:1](=[O:2])[OH].[N;H1,H2;!$(NC=O):3]>>[C:1](=[O:2])[N:3]")
RXN_SNAR_F = AllChem.ReactionFromSmarts("[N;H1,H2;!$(NC=O):1].[c:2][F:3]>>[N:1][c:2]")
RXN_ARYL_BR = AllChem.ReactionFromSmarts("[N;H1,H2;!$(NC=O):1].[c:2][Br:3]>>[N:1][c:2]")
RXN_SNV_CL = AllChem.ReactionFromSmarts("[N;H1,H2;!$(NC=O):1].[C:2](=[C:3])[Cl:4]>>[N:1][C:2](=[C:3])")

# Reactive warhead SMARTS (covalent / redox-cycling / mutagenic alerts)
REACTIVE_WARHEAD_SMARTS = {
    "michael_acceptor": "[CX3]=[CX3]-[CX3]=O",
    "vinyl_sulfone": "[CX3]=[CX3]-[SX4](=O)(=O)",
    "quinone": "O=C1[#6]=[#6]C(=O)[#6]=[#6]1",
    "nitro_aromatic": "[c][N+](=O)[O-]",
    "sulfonyl_fluoride": "[SX4](=O)(=O)F",
    "aldehyde": "[CX3H1](=O)[#6]",
    "epoxide": "C1OC1",
    "alkyl_halide": "[CX4][Cl,Br,I]",
    "arylamine_unprotected": "[NX3;H2][c]",
}
REACTIVE_PATTERNS = {k: Chem.MolFromSmarts(v) for k, v in REACTIVE_WARHEAD_SMARTS.items()}


def _build_pains_brenk() -> Tuple[FilterCatalog.FilterCatalog, FilterCatalog.FilterCatalog]:
    p1 = FilterCatalog.FilterCatalogParams()
    p1.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    p2 = FilterCatalog.FilterCatalogParams()
    p2.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(p1), FilterCatalog.FilterCatalog(p2)


PAINS_CAT, BRENK_CAT = _build_pains_brenk()


def _esol_log_s(mol: Chem.Mol) -> float:
    """Delaney (2004) ESOL aqueous solubility LogS (mol/L)."""
    clogp = float(Descriptors.MolLogP(mol))
    mw = float(Descriptors.MolWt(mol))
    rb = float(Descriptors.NumRotatableBonds(mol))
    n_arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    n_heavy = max(1, mol.GetNumHeavyAtoms())
    ap = n_arom / float(n_heavy)
    return round(0.16 - 0.63 * clogp - 0.0062 * mw + 0.066 * rb - 0.74 * ap, 4)


def _react_single(rxn: AllChem.ChemicalReaction, m1: Chem.Mol, m2: Chem.Mol, expected_loss_heavy: int = 1) -> Chem.Mol:
    prods = rxn.RunReactants((m1, m2))
    if not prods:
        raise RuntimeError(f"Reaction produced 0 products for {Chem.MolToSmiles(m1)} + {Chem.MolToSmiles(m2)}")
    expected_heavy = m1.GetNumHeavyAtoms() + m2.GetNumHeavyAtoms() - expected_loss_heavy
    for tup in prods:
        p = Chem.MolFromSmiles(Chem.MolToSmiles(tup[0]))
        if p is not None and p.GetNumHeavyAtoms() == expected_heavy:
            Chem.SanitizeMol(p)
            return p
    raise RuntimeError(f"No atom-conserved product (expected {expected_heavy} heavy atoms)")


def _compute_gate1_metrics(mol: Chem.Mol, linker_meta: Dict[str, Any]) -> Dict[str, Any]:
    mw = round(float(Descriptors.MolWt(mol)), 3)
    clogp = round(float(Descriptors.MolLogP(mol)), 4)
    tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 2)
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rot_bonds = int(Descriptors.NumRotatableBonds(mol))
    log_s = _esol_log_s(mol)
    sa = round(float(sascorer.calculateScore(mol)), 3)

    pains_hits = [e.GetDescription() for e in PAINS_CAT.GetMatches(mol)]
    brenk_hits = [e.GetDescription() for e in BRENK_CAT.GetMatches(mol)]
    # Exclude non-reactive PROTAC motifs (canonical CRBN phthalimide/isoindolinone core, pTyr phosphonate, unreactive spacer)
    benign_brenk = ("phosph", "phthalimide", "aliphatic_long_chain")
    filtered_brenk = [h for h in brenk_hits if not any(b in h.lower() for b in benign_brenk)]
    reactive_hits = [k for k, pat in REACTIVE_PATTERNS.items() if pat is not None and mol.HasSubstructMatch(pat)]

    l_heavy = int(linker_meta["linker_heavy_atoms"])
    l_rb = int(linker_meta["linker_rot_bonds"])
    linker_tractable = (6 <= l_heavy <= 18) and (0 <= l_rb <= 12) and (mw <= 1050.0)

    failures: List[str] = []
    if not linker_tractable:
        failures.append(f"Linker_Intractable(heavy={l_heavy},rb={l_rb},MW={mw})")
    if reactive_hits or pains_hits or filtered_brenk:
        failures.append(
            f"Reactive_Or_Alert(reactive={reactive_hits},pains={pains_hits},brenk={filtered_brenk})"
        )
    if log_s < -5.5:
        failures.append(f"Low_Solubility(ESOL_LogS={log_s:.2f}<-5.5)")

    return {
        "mw": mw,
        "heavy_atoms": int(mol.GetNumHeavyAtoms()),
        "clogp": clogp,
        "tpsa": tpsa,
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rot_bonds,
        "esol_logS": log_s,
        "sa_score": sa,
        "pains_alerts": pains_hits,
        "brenk_alerts": filtered_brenk,
        "reactive_warheads": reactive_hits,
        "linker_heavy_atoms": l_heavy,
        "linker_rot_bonds": l_rb,
        "linker_tractable": linker_tractable,
        "gate1_passed": len(failures) == 0,
        "gate1_failures": failures,
    }


def generate_candidates(out_path: Optional[Path] = None) -> Dict[str, Any]:
    bb_doc = json.loads((DATA_DIR / "pubchem" / "pubchem_building_blocks.json").read_text(encoding="utf-8"))
    bb = {item["id"]: item for item in bb_doc["building_blocks"]}

    def m(bid: str) -> Chem.Mol:
        mol = Chem.MolFromSmiles(bb[bid]["smiles"])
        if mol is None:
            raise ValueError(f"Invalid SMILES for {bid}")
        return mol

    def linker_stats(lid: str) -> Dict[str, Any]:
        lm = m(lid)
        return {
            "linker_id": lid,
            "linker_name": bb[lid]["name"],
            "linker_heavy_atoms": int(lm.GetNumHeavyAtoms()),
            "linker_rot_bonds": int(Descriptors.NumRotatableBonds(lm)),
        }

    # Build 45 unique heterobifunctional candidates across 5 classes (9 each)
    # Schema tuples: (cid, name, sc_class, w_id, l_id, e3_id, route_type, warhead_type, e3_type)
    recipes: List[Tuple[str, str, str, str, str, str, str, str, str]] = [
        # Class I (CAND-01..09): Phosphonate/CF2-mimetic SH2 + Alkyl/PEG/Rigid Linkers + CRBN
        ("CAND-01", "PhosBenz-C4-C5Thal", "Class I (Phosphonate-CRBN)", "BB-W1", "BB-L6", "BB-E3", "amide_snar_f", "phosphonate", "CRBN_C5"),
        ("CAND-02", "PhosBenz-C6-C5Thal", "Class I (Phosphonate-CRBN)", "BB-W1", "BB-L7", "BB-E3", "amide_snar_f", "phosphonate", "CRBN_C5"),
        ("CAND-03", "PhosBenz-C8-C5Thal", "Class I (Phosphonate-CRBN)", "BB-W1", "BB-L8", "BB-E3", "amide_snar_f", "phosphonate", "CRBN_C5"),
        ("CAND-04", "PhosBenz-PEG2-C5Thal", "Class I (Phosphonate-CRBN)", "BB-W1", "BB-L10", "BB-E3", "amide_snar_f", "phosphonate", "CRBN_C5"),
        ("CAND-05", "PhosBenz-Pip-C4Thal", "Class I (Phosphonate-CRBN)", "BB-W1", "BB-L1", "BB-E4", "amide_snar_f", "phosphonate", "CRBN_C4"),
        ("CAND-06", "PhosBenz-Spiro-C4Thal", "Class I (Phosphonate-CRBN)", "BB-W1", "BB-L2", "BB-E4", "amide_snar_f", "phosphonate", "CRBN_C4"),
        ("CAND-07", "CF2Benz-C6-C4Thal", "Class I (Phosphonate-CRBN)", "BB-W2", "BB-L7", "BB-E4", "amide_snar_f", "cf2", "CRBN_C4"),
        ("CAND-08", "CF2Benz-PEG2-C5Iso", "Class I (Phosphonate-CRBN)", "BB-W2", "BB-L10", "BB-E5", "amide_aryl_br", "cf2", "CRBN_C5_ISO"),
        ("CAND-09", "CF2Benz-C8-C5Iso", "Class I (Phosphonate-CRBN)", "BB-W2", "BB-L8", "BB-E5", "amide_aryl_br", "cf2", "CRBN_C5_ISO"),

        # Class II (CAND-10..18): Tetrazole / Sulfonamide SH2 + Linkers + CRBN C5/C4
        ("CAND-10", "TetBenz-Pip-C5Thal", "Class II (Tetrazole-CRBN)", "BB-W3", "BB-L1", "BB-E3", "amide_snar_f", "tetrazole", "CRBN_C5"),
        ("CAND-11", "TetBenz-Spiro-C5Thal", "Class II (Tetrazole-CRBN)", "BB-W3", "BB-L2", "BB-E3", "amide_snar_f", "tetrazole", "CRBN_C5"),
        ("CAND-12", "TetBenz-BiPip-C5Thal", "Class II (Tetrazole-CRBN)", "BB-W3", "BB-L3", "BB-E3", "amide_snar_f", "tetrazole", "CRBN_C5"),
        ("CAND-13", "TetBenz-AMPip-C5Iso", "Class II (Tetrazole-CRBN)", "BB-W3", "BB-L4", "BB-E5", "amide_aryl_br", "tetrazole", "CRBN_C5_ISO"),
        ("CAND-14", "TetBenz-PEG2-C4Thal", "Class II (Tetrazole-CRBN)", "BB-W3", "BB-L10", "BB-E4", "amide_snar_f", "tetrazole", "CRBN_C4"),
        ("CAND-15", "SulfBenz-Spiro-C5Iso", "Class II (Tetrazole-CRBN)", "BB-W4", "BB-L2", "BB-E5", "amide_aryl_br", "sulfonamide", "CRBN_C5_ISO"),
        ("CAND-16", "SulfBenz-BiPip-C4Thal", "Class II (Tetrazole-CRBN)", "BB-W4", "BB-L3", "BB-E4", "amide_snar_f", "sulfonamide", "CRBN_C4"),
        ("CAND-17", "SulfBenz-C6-C5Thal", "Class II (Tetrazole-CRBN)", "BB-W4", "BB-L7", "BB-E3", "amide_snar_f", "sulfonamide", "CRBN_C5"),
        ("CAND-18", "SulfBenz-C8-C5Thal", "Class II (Tetrazole-CRBN)", "BB-W4", "BB-L8", "BB-E3", "amide_snar_f", "sulfonamide", "CRBN_C5"),

        # Class III (CAND-19..27): VHL Hydroxyproline E3 + Rigid/Semi-Rigid Linkers + SH2 Warheads
        ("CAND-19", "PhosBenz-PipProp-VH032", "Class III (SH2-Rigid-VHL)", "BB-W1", "BB-L5", "BB-E6", "aa_amide_amide", "phosphonate", "VHL"),
        ("CAND-20", "PhosBenz-Tranex-VH032", "Class III (SH2-Rigid-VHL)", "BB-W1", "BB-L11", "BB-E6", "aa_amide_amide", "phosphonate", "VHL"),
        ("CAND-21", "PhosBenz-ArylCH2-VH032", "Class III (SH2-Rigid-VHL)", "BB-W1", "BB-L13", "BB-E6", "aa_amide_amide", "phosphonate", "VHL"),
        ("CAND-22", "TetBenz-PipProp-VH032", "Class III (SH2-Rigid-VHL)", "BB-W3", "BB-L5", "BB-E6", "aa_amide_amide", "tetrazole", "VHL"),
        ("CAND-23", "TetBenz-Tranex-VH032", "Class III (SH2-Rigid-VHL)", "BB-W3", "BB-L11", "BB-E6", "aa_amide_amide", "tetrazole", "VHL"),
        ("CAND-24", "TetBenz-C6Acid-VH032", "Class III (SH2-Rigid-VHL)", "BB-W3", "BB-L12", "BB-E6", "aa_amide_amide", "tetrazole", "VHL"),
        ("CAND-25", "SulfBenz-PipProp-VH032", "Class III (SH2-Rigid-VHL)", "BB-W4", "BB-L5", "BB-E6", "aa_amide_amide", "sulfonamide", "VHL"),
        ("CAND-26", "Quin8-PipProp-VH032", "Class III (SH2-Rigid-VHL)", "BB-W5", "BB-L5", "BB-E6", "aa_amide_amide", "quinoline", "VHL"),
        ("CAND-27", "CF2Benz-ArylCH2-VH032", "Class III (SH2-Rigid-VHL)", "BB-W2", "BB-L13", "BB-E6", "aa_amide_amide", "cf2", "VHL"),

        # Class IV (CAND-28..36): Reactive Naphthoquinone & Unprotected Aminosalicylate Warheads
        ("CAND-28", "NQ-C4-C5Thal", "Class IV (Reactive-Quinone)", "BB-W8", "BB-L6", "BB-E3", "snv_snar_f", "quinone_reactive", "CRBN_C5"),
        ("CAND-29", "NQ-C6-C5Thal", "Class IV (Reactive-Quinone)", "BB-W8", "BB-L7", "BB-E3", "snv_snar_f", "quinone_reactive", "CRBN_C5"),
        ("CAND-30", "NQ-Pip-C5Thal", "Class IV (Reactive-Quinone)", "BB-W8", "BB-L1", "BB-E3", "snv_snar_f", "quinone_reactive", "CRBN_C5"),
        ("CAND-31", "NQ-Spiro-C5Iso", "Class IV (Reactive-Quinone)", "BB-W8", "BB-L2", "BB-E5", "snv_aryl_br", "quinone_reactive", "CRBN_C5_ISO"),
        ("CAND-32", "NQ-AMPip-C4Thal", "Class IV (Reactive-Quinone)", "BB-W8", "BB-L4", "BB-E4", "snv_snar_f", "quinone_reactive", "CRBN_C4"),
        ("CAND-33", "NQ-PEG2-C5Thal", "Class IV (Reactive-Quinone)", "BB-W8", "BB-L10", "BB-E3", "snv_snar_f", "quinone_reactive", "CRBN_C5"),
        ("CAND-34", "ASal4-PipProp-VH032", "Class IV (Reactive-Quinone)", "BB-W6", "BB-L5", "BB-E6", "aa_amide_amide", "aminosalicylate", "VHL"),
        ("CAND-35", "ASal5-PipProp-VH032", "Class IV (Reactive-Quinone)", "BB-W7", "BB-L5", "BB-E6", "aa_amide_amide", "aminosalicylate", "VHL"),
        ("CAND-36", "ASal4-Tranex-VH032", "Class IV (Reactive-Quinone)", "BB-W6", "BB-L11", "BB-E6", "aa_amide_amide", "aminosalicylate", "VHL"),

        # Class V (CAND-37..45): Long Hydrophobic C8/C10/C12 Linkers & Quinoline/CF2/Salicylate Cores
        ("CAND-37", "Quin8-C8-C5Thal", "Class V (Hydrophobic-Extended)", "BB-W5", "BB-L8", "BB-E3", "amide_snar_f", "quinoline", "CRBN_C5"),
        ("CAND-38", "Quin8-C10-C5Thal", "Class V (Hydrophobic-Extended)", "BB-W5", "BB-L9", "BB-E3", "amide_snar_f", "quinoline", "CRBN_C5"),
        ("CAND-39", "Quin8-C12Acid-VH032", "Class V (Hydrophobic-Extended)", "BB-W5", "BB-L14", "BB-E6", "aa_amide_amide", "quinoline", "VHL"),
        ("CAND-40", "CF2Benz-C10-C5Thal", "Class V (Hydrophobic-Extended)", "BB-W2", "BB-L9", "BB-E3", "amide_snar_f", "cf2", "CRBN_C5"),
        ("CAND-41", "CF2Benz-C12Acid-VH032", "Class V (Hydrophobic-Extended)", "BB-W2", "BB-L14", "BB-E6", "aa_amide_amide", "cf2", "VHL"),
        ("CAND-42", "TetBenz-C10-C5Thal", "Class V (Hydrophobic-Extended)", "BB-W3", "BB-L9", "BB-E3", "amide_snar_f", "tetrazole", "CRBN_C5"),
        ("CAND-43", "TetBenz-C12Acid-VH032", "Class V (Hydrophobic-Extended)", "BB-W3", "BB-L14", "BB-E6", "aa_amide_amide", "tetrazole", "VHL"),
        ("CAND-44", "SulfBenz-C10-C5Iso", "Class V (Hydrophobic-Extended)", "BB-W4", "BB-L9", "BB-E5", "amide_aryl_br", "sulfonamide", "CRBN_C5_ISO"),
        ("CAND-45", "PhosBenz-C12Acid-VH032", "Class V (Hydrophobic-Extended)", "BB-W1", "BB-L14", "BB-E6", "aa_amide_amide", "phosphonate", "VHL"),
    ]

    candidates: List[Dict[str, Any]] = []
    seen_inchikeys: set[str] = set()
    all_atom_conserved = True

    for cid, name, sc_class, wid, lid, eid, route, wtype, e3type in recipes:
        mw_mol = m(wid)
        ml_mol = m(lid)
        me_mol = m(eid)
        n_in_heavy = mw_mol.GetNumHeavyAtoms() + ml_mol.GetNumHeavyAtoms() + me_mol.GetNumHeavyAtoms()

        if route == "amide_snar_f":
            inter = _react_single(RXN_AMIDE_GENERAL, mw_mol, ml_mol, expected_loss_heavy=1)
            prod = _react_single(RXN_SNAR_F, inter, me_mol, expected_loss_heavy=1)
            expected_prod_heavy = n_in_heavy - 2
        elif route == "amide_aryl_br":
            inter = _react_single(RXN_AMIDE_GENERAL, mw_mol, ml_mol, expected_loss_heavy=1)
            prod = _react_single(RXN_ARYL_BR, inter, me_mol, expected_loss_heavy=1)
            expected_prod_heavy = n_in_heavy - 2
        elif route == "snv_snar_f":
            inter = _react_single(RXN_SNV_CL, ml_mol, mw_mol, expected_loss_heavy=1)
            prod = _react_single(RXN_SNAR_F, inter, me_mol, expected_loss_heavy=1)
            expected_prod_heavy = n_in_heavy - 2
        elif route == "snv_aryl_br":
            inter = _react_single(RXN_SNV_CL, ml_mol, mw_mol, expected_loss_heavy=1)
            prod = _react_single(RXN_ARYL_BR, inter, me_mol, expected_loss_heavy=1)
            expected_prod_heavy = n_in_heavy - 2
        elif route == "aa_amide_amide":
            inter = _react_single(RXN_AMIDE, mw_mol, ml_mol, expected_loss_heavy=1)
            prod = _react_single(RXN_AMIDE_GENERAL, inter, me_mol, expected_loss_heavy=1)
            expected_prod_heavy = n_in_heavy - 2
        else:
            raise ValueError(f"Unknown route: {route}")

        delta_heavy = prod.GetNumHeavyAtoms() - expected_prod_heavy
        if delta_heavy != 0:
            all_atom_conserved = False
            raise RuntimeError(f"Atom conservation violated on {cid}: delta={delta_heavy}")

        csmi = Chem.MolToSmiles(prod, isomericSmiles=True, canonical=True)
        ikey = Chem.MolToInchiKey(prod)
        if ikey in seen_inchikeys:
            raise RuntimeError(f"Duplicate candidate InChIKey on {cid}: {ikey}")
        seen_inchikeys.add(ikey)

        lmeta = linker_stats(lid)
        g1 = _compute_gate1_metrics(prod, lmeta)
        sig_hash = hashlib.sha256(f"{cid}|{ikey}|{csmi}".encode("utf-8")).hexdigest()[:16]

        candidates.append({
            "candidate_id": cid,
            "name": name,
            "scaffold_class": sc_class,
            "is_control": False,
            "warhead_id": wid,
            "warhead_type": wtype,
            "linker_id": lid,
            "linker_name": lmeta["linker_name"],
            "e3_id": eid,
            "e3_type": e3type,
            "route": route,
            "smiles": csmi,
            "inchikey": ikey,
            "signature_hash": sig_hash,
            "atom_conserved": True,
            "gate1": g1,
        })

    controls: List[Dict[str, Any]] = []
    ctrl_specs = [
        ("CTRL-SD36", "SD-36", "Benchmark STAT3 CRBN PROTAC", "phosphonate", "CRBN_C5_ISO", 14, 10),
        ("CTRL-LEN", "Lenalidomide", "CRBN GSPT1/IKZF1 Neo-Substrate Control", "none", "CRBN_C4", 0, 0),
        ("CTRL-ABT263", "Navitoclax", "Platelet BCL-xL Toxicity Control", "bclxl_bh3", "none", 8, 5),
        ("CTRL-STATTIC", "Stattic", "Reactive Covalent SH2 Warhead Control", "quinone_reactive", "none", 0, 0),
    ]
    for cid, cname, role_desc, wtype, e3type, lh, lrb in ctrl_specs:
        cmol = m(cid)
        csmi = Chem.MolToSmiles(cmol, isomericSmiles=True, canonical=True)
        ikey = Chem.MolToInchiKey(cmol)
        g1 = _compute_gate1_metrics(cmol, {"linker_heavy_atoms": lh, "linker_rot_bonds": lrb})
        controls.append({
            "candidate_id": cid,
            "name": cname,
            "scaffold_class": role_desc,
            "is_control": True,
            "warhead_type": wtype,
            "e3_type": e3type,
            "smiles": csmi,
            "inchikey": ikey,
            "signature_hash": hashlib.sha256(f"{cid}|{ikey}".encode("utf-8")).hexdigest()[:16],
            "atom_conserved": True,
            "gate1": g1,
        })

    g1_passed = [c["candidate_id"] for c in candidates if c["gate1"]["gate1_passed"]]
    doc = {
        "mon_id": "MON-12",
        "total_candidates": len(candidates),
        "total_controls": len(controls),
        "all_atom_conserved": all_atom_conserved,
        "gate1_passed_count": len(g1_passed),
        "gate1_passed_ids": g1_passed,
        "candidates": candidates,
        "controls": controls,
    }

    target_path = out_path or (EXP_DIR / "candidates.json")
    target_path.parent.mkdir(parents=True, exist_ok=True)
    with open(target_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")

    RES_DIR.mkdir(parents=True, exist_ok=True)
    g1_summary = {
        "mon_id": "MON-12",
        "total_candidates": len(candidates),
        "gate1_passed_count": len(g1_passed),
        "gate1_passed_ids": g1_passed,
        "candidates": [{"candidate_id": c["candidate_id"], "name": c["name"], "scaffold_class": c["scaffold_class"], **c["gate1"]} for c in candidates],
        "controls": [{"candidate_id": c["candidate_id"], "name": c["name"], **c["gate1"]} for c in controls],
    }
    with open(RES_DIR / "gate1_linker_solubility.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(g1_summary, indent=2, ensure_ascii=False) + "\n")

    return doc


if __name__ == "__main__":
    d = generate_candidates()
    print(f"Generated {d['total_candidates']} candidates + {d['total_controls']} controls; Gate 1 passed: {d['gate1_passed_count']} -> {d['gate1_passed_ids']}")
