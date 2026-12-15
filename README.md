# STAT3-Degrader-Discovery-Lab (`MON-12`)

[![Verify MON-12](https://github.com/ofraMesseJ/STAT3-Degrader-Discovery-Lab/actions/workflows/verify.yml/badge.svg)](https://github.com/ofraMesseJ/STAT3-Degrader-Discovery-Lab/actions/workflows/verify.yml)

**Immune-Sparing STAT3 SH2 Heterobifunctional Degraders via 3D Ternary-Complex Cooperativity**

*Institutional Author:* `ofraMesseJ` (`https://oframessej.com`) · *Official Zenodo DOI:* [`10.5281/zenodo.25250009`](https://doi.org/10.5281/zenodo.25250009) · *Monograph:* [`stat3-ternary-protac-discovery-lab.html`](https://oframessej.com/monographs/stat3-ternary-protac-discovery-lab.html)

## Overview
This repository implements a five-gate computational falsification pipeline for heterobifunctional STAT3 SH2 degraders, grounded in SHA-256-verified human structural, transcriptomic, interactome, and bioactivity datasets (`UniProtKB`, `RCSB PDB`, `AlphaFold DB`, `Open Targets`, `GTEx v10`, `STRING v12`, `ChEMBL`, `PubChem`, `Europe PMC`) and deterministic `GPUBridge` workloads.

Across **45** Reaction-SMARTS heterobifunctional candidates plus **4** reference controls (`CTRL-SD36`, `CTRL-LEN`, `CTRL-ABT263`, `CTRL-STATTIC`), **44/45** candidates (`97.8%`) are falsified across:
1. **Gate 1:** Linker tractability, zero reactive warheads/PAINS, and aqueous solubility `ESOL LogS >= -5.5` (`45 -> 23`)
2. **Gate 2:** 3D SE(3) ternary cooperativity `alpha >= 1.5`, `STAT1/STAT5` selectivity `>= 50x`, and `GSPT1/IKZF1` neo-substrate exclusion `<= 0.20` (`23 -> 4`)
3. **Gate 3:** Platelet `BCL-xL` (`2YXJ`) and 6-organ `GTEx v10` vital-organ occupancy `<= 0.10` (`4 -> 3`)
4. **Gate 4:** 48 h stiff `Radau` ternary ODE (`DC50 <= 50 nM`, `Dmax >= 85%`, `hook_onset >= 200 nM`, `MC-500 >= 0.25`) (`3 -> 1`)
5. **Gate 5:** `ECFP4` novelty deduplication against `372` known ligands (`max Tanimoto < 0.85`), `AlphaFold 3`/`Boltz-2` co-folding manifests, and a 384-well `2.5 nL` Echo 655 HiBiT STAT3 degradation assay blueprint (`Z' = 0.8924`).

Sole computational lead: **`CAND-22`** (`TetBenz-PipProp-VH032`, `VPTPVWCHOPKUGA-UHFFFAOYSA-N`), queued for wet-lab experimental falsification.

## Reproducibility
```bash
SKIP_LIVE_API=1 python -u verify_all.py
```
