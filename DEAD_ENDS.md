# DEAD_ENDS.md — Falsified STAT3 Degrader Candidates & Controls (MON-12)

Total Evaluated: **45** | Falsified: **44** | Survived: **1**

## Falsified Candidates

| ID | Scaffold Class | Signature Hash | Killing Gate | Exact Failure Metrics |
| :--- | :--- | :--- | :--- | :--- |
| `CAND-01` | Class I (Phosphonate-CRBN) | `ed4eccaddc9c332c` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=25.5x<50x) |
| `CAND-02` | Class I (Phosphonate-CRBN) | `85864b6554fbfff2` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=46.8x<50x) |
| `CAND-03` | Class I (Phosphonate-CRBN) | `f232ebfaeb84740f` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=3.3x<50x); STAT5_OffTarget_Risk(sel=17.8x<50x); Weak_STAT3_SH2_Kd(33.094>5.0uM) |
| `CAND-04` | Class I (Phosphonate-CRBN) | `702b0766c2dc124f` | Gate 4 (48h Hook-Effect ODE & MC-500) | DC50_Too_High(437.36>50nM); Dmax_Below_85pct(67.05<85%); MC500_Survival_Too_Low(0.000<0.25) |
| `CAND-05` | Class I (Phosphonate-CRBN) | `049884f01f89b891` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | KS2_GSPT1_IKZF1_Degron_Risk(0.643>0.20) |
| `CAND-06` | Class I (Phosphonate-CRBN) | `63ae1d4b4d503c3a` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=8.2x<50x); KS2_GSPT1_IKZF1_Degron_Risk(0.640>0.20); Weak_STAT3_SH2_Kd(5.207>5.0uM) |
| `CAND-07` | Class I (Phosphonate-CRBN) | `1e30c74cb0bd3f04` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=0.3x<50x); STAT5_OffTarget_Risk(sel=2.5x<50x); KS2_GSPT1_IKZF1_Degron_Risk(0.643>0.20); Weak_STAT3_SH2_Kd(185.793>5.0uM) |
| `CAND-08` | Class I (Phosphonate-CRBN) | `3c00bf6a7b8328ac` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=0.4x<50x); STAT5_OffTarget_Risk(sel=2.3x<50x); Weak_STAT3_SH2_Kd(149.897>5.0uM) |
| `CAND-09` | Class I (Phosphonate-CRBN) | `ac513d9142ae27fb` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=0.8x<50x); STAT5_OffTarget_Risk(sel=3.0x<50x); Weak_STAT3_SH2_Kd(86.446>5.0uM) |
| `CAND-10` | Class II (Tetrazole-CRBN) | `7fbbe52a7ca66f51` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=49.9x<50x) |
| `CAND-11` | Class II (Tetrazole-CRBN) | `c959799f1e092286` | Gate 3 (Platelet BCL-xL & GTEx Vital-Organ Occupancy) | Vital_Organ_Occupancy(Lung=0.1239>0.10) |
| `CAND-12` | Class II (Tetrazole-CRBN) | `158c1734b03309f9` | Gate 4 (48h Hook-Effect ODE & MC-500) | DC50_Too_High(79.46>50nM); MC500_Survival_Too_Low(0.136<0.25) |
| `CAND-13` | Class II (Tetrazole-CRBN) | `5ff3690b4f33f948` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=6.9x<50x); STAT5_OffTarget_Risk(sel=24.1x<50x); Weak_STAT3_SH2_Kd(14.068>5.0uM) |
| `CAND-14` | Class II (Tetrazole-CRBN) | `3390958e860b1ba7` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | KS2_GSPT1_IKZF1_Degron_Risk(0.631>0.20) |
| `CAND-15` | Class II (Tetrazole-CRBN) | `c5bf7202255a2966` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=0.6x<50x); STAT5_OffTarget_Risk(sel=1.7x<50x); Weak_STAT3_SH2_Kd(104.998>5.0uM) |
| `CAND-16` | Class II (Tetrazole-CRBN) | `981ac9862c0bfe24` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=2.4x<50x); STAT5_OffTarget_Risk(sel=25.0x<50x); KS2_GSPT1_IKZF1_Degron_Risk(0.621>0.20); Weak_STAT3_SH2_Kd(20.133>5.0uM) |
| `CAND-17` | Class II (Tetrazole-CRBN) | `937c11a360c3625c` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=6.1x<50x); STAT5_OffTarget_Risk(sel=32.4x<50x); Weak_STAT3_SH2_Kd(10.681>5.0uM) |
| `CAND-18` | Class II (Tetrazole-CRBN) | `91811f4ed267511b` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=8.4x<50x); STAT5_OffTarget_Risk(sel=27.2x<50x); Weak_STAT3_SH2_Kd(6.224>5.0uM) |
| `CAND-19` | Class III (SH2-Rigid-VHL) | `863c79fc0830ab02` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | Weak_STAT3_SH2_Kd(5.560>5.0uM) |
| `CAND-20` | Class III (SH2-Rigid-VHL) | `a7179f6dac5f70c4` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-6.09<-5.5) |
| `CAND-21` | Class III (SH2-Rigid-VHL) | `8fb3027b606b438f` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-6.14<-5.5) |
| `CAND-23` | Class III (SH2-Rigid-VHL) | `a3c882ca2f68d3f6` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-6.32<-5.5) |
| `CAND-24` | Class III (SH2-Rigid-VHL) | `e39934f5fd349cd1` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-5.81<-5.5) |
| `CAND-25` | Class III (SH2-Rigid-VHL) | `d1ba032c795eed50` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-5.59<-5.5) |
| `CAND-26` | Class III (SH2-Rigid-VHL) | `8bd93f51c2c16b17` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-6.26<-5.5) |
| `CAND-27` | Class III (SH2-Rigid-VHL) | `8246fcd04c1bda59` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-7.31<-5.5) |
| `CAND-28` | Class IV (Reactive-Quinone) | `174f893bc254d5a3` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['michael_acceptor'],pains=['quinone_A(370)'],brenk=[]) |
| `CAND-29` | Class IV (Reactive-Quinone) | `63b14eb78bfc9a32` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['michael_acceptor'],pains=['quinone_A(370)'],brenk=[]) |
| `CAND-30` | Class IV (Reactive-Quinone) | `12008f1227906c05` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['michael_acceptor'],pains=['quinone_A(370)'],brenk=[]) |
| `CAND-31` | Class IV (Reactive-Quinone) | `3c6c8bf4171bfa0b` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['michael_acceptor'],pains=['quinone_A(370)'],brenk=[]) |
| `CAND-32` | Class IV (Reactive-Quinone) | `1c37bd003b013d61` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['michael_acceptor'],pains=['quinone_A(370)'],brenk=[]) |
| `CAND-33` | Class IV (Reactive-Quinone) | `f65d6245ca8e4253` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['michael_acceptor'],pains=['quinone_A(370)'],brenk=[]) |
| `CAND-34` | Class IV (Reactive-Quinone) | `edb6b607ea52b136` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['arylamine_unprotected'],pains=[],brenk=['aniline']) |
| `CAND-35` | Class IV (Reactive-Quinone) | `bc06a6e2c62af1c8` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['arylamine_unprotected'],pains=[],brenk=['aniline', 'hydroquinone']) |
| `CAND-36` | Class IV (Reactive-Quinone) | `329cfc6851e3dab0` | Gate 1 (Linker, Warheads & Solubility) | Reactive_Or_Alert(reactive=['arylamine_unprotected'],pains=[],brenk=['aniline']); Low_Solubility(ESOL_LogS=-6.17<-5.5) |
| `CAND-37` | Class V (Hydrophobic-Extended) | `1c770b57d5e462a5` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=1.1x<50x); STAT5_OffTarget_Risk(sel=8.3x<50x); Weak_STAT3_SH2_Kd(13.908>5.0uM) |
| `CAND-38` | Class V (Hydrophobic-Extended) | `844b26b6b96579bd` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-5.71<-5.5) |
| `CAND-39` | Class V (Hydrophobic-Extended) | `1b276f8bb6c9dd54` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-8.20<-5.5) |
| `CAND-40` | Class V (Hydrophobic-Extended) | `57dc940ce63aae20` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-5.82<-5.5) |
| `CAND-41` | Class V (Hydrophobic-Extended) | `97c38e32261cfcb6` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-8.32<-5.5) |
| `CAND-42` | Class V (Hydrophobic-Extended) | `da236abc2f0d082a` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | Low_Cooperativity(alpha=0.633<1.5) |
| `CAND-43` | Class V (Hydrophobic-Extended) | `907ebd50768e61a4` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-7.38<-5.5) |
| `CAND-44` | Class V (Hydrophobic-Extended) | `81a771ae9bb2966f` | Gate 2 (3D Ternary Cooperativity & STAT1/5 Selectivity) | STAT1_OffTarget_Risk(sel=1.1x<50x); STAT5_OffTarget_Risk(sel=5.9x<50x); Weak_STAT3_SH2_Kd(57.499>5.0uM) |
| `CAND-45` | Class V (Hydrophobic-Extended) | `8926c4ac75c2f82a` | Gate 1 (Linker, Warheads & Solubility) | Low_Solubility(ESOL_LogS=-7.16<-5.5) |

## Reference Controls (Benchmarked Under Identical Unified Equations)

| Control ID | Role | Signature Hash | Key Failure / Benchmark Metrics |
| :--- | :--- | :--- | :--- |
| `CTRL-SD36` (SD-36) | Benchmark STAT3 CRBN PROTAC | `46faa3a7845b3b79` | Linker_Intractable(heavy=14,rb=10,MW=1158.166); Reactive_Or_Alert(reactive=[],pains=[],brenk=['triple_bond']); Low_Solubility(ESOL_LogS=-8.85<-5.5) |
| `CTRL-LEN` (Lenalidomide) | CRBN GSPT1/IKZF1 Neo-Substrate Control | `fbe681e527a35895` | Linker_Intractable(heavy=0,rb=0,MW=259.265); Reactive_Or_Alert(reactive=['arylamine_unprotected'],pains=[],brenk=['aniline']); Low_Cooperativity(alpha=0.050<1.5) |
| `CTRL-ABT263` (Navitoclax) | Platelet BCL-xL Toxicity Control | `dee9dba89ff5e0e1` | Low_Solubility(ESOL_LogS=-10.66<-5.5); Low_Cooperativity(alpha=0.001<1.5); STAT1_OffTarget_Risk(sel=0.3x<50x) |
| `CTRL-STATTIC` (Stattic) | Reactive Covalent SH2 Warhead Control | `4e1cbe6ce798530a` | Linker_Intractable(heavy=0,rb=0,MW=211.198); Reactive_Or_Alert(reactive=['vinyl_sulfone', 'nitro_aromatic'],pains=[],brenk=['nitro_group', 'Oxygen-nitrogen_single_bond']); Low_Cooperativity(alpha=0.001<1.5) |
