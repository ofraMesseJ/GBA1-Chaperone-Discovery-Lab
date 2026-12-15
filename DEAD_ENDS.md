# DEAD_ENDS.md — Falsified Candidates & Controls (MON-11: GBA1-Chaperone-Discovery-Lab)

Total Evaluated: **50** | Falsified: **49** | Survived: **1**

## Falsified Candidates

| ID | Scaffold Class | Signature Hash | Killing Gate | Exact Failure Metrics |
| :--- | :--- | :--- | :--- | :--- |
| `CAND-01` | Class I (Quinazoline) | `35b03ca46e0c7908` | Gate 1 (CNS Chemistry) | CNS_MPO 3.87 < 4.5; TPSA 37.8 outside [40, 90] A^2; Arylamine_CYP_Alert(2) |
| `CAND-02` | Class I (Quinazoline) | `609062b1d898570c` | Gate 1 (CNS Chemistry) | CNS_MPO 4.40 < 4.5; TPSA 37.8 outside [40, 90] A^2; Arylamine_CYP_Alert(2) |
| `CAND-03` | Class I (Quinazoline) | `553054285c4ea462` | Gate 1 (CNS Chemistry) | TPSA 37.8 outside [40, 90] A^2; Arylamine_CYP_Alert(1) |
| `CAND-04` | Class I (Quinazoline) | `e789ee7fb1eed482` | Gate 1 (CNS Chemistry) | TPSA 37.8 outside [40, 90] A^2; Arylamine_CYP_Alert(1) |
| `CAND-05` | Class I (Quinazoline) | `9786d42a5d31910f` | Gate 1 (CNS Chemistry) | TPSA 37.8 outside [40, 90] A^2; Arylamine_CYP_Alert(1) |
| `CAND-06` | Class I (Quinazoline) | `350f21ec5d92c11b` | Gate 1 (CNS Chemistry) | Brenk(Aliphatic_long_chain); Arylamine_CYP_Alert(1) |
| `CAND-07` | Class I (Quinazoline) | `01d23b7dc641c571` | Gate 1 (CNS Chemistry) | TPSA 38.2 outside [40, 90] A^2 |
| `CAND-08` | Class I (Quinazoline) | `ee1983dc21ae31d0` | Gate 1 (CNS Chemistry) | TPSA 29.0 outside [40, 90] A^2 |
| `CAND-09` | Class I (Quinazoline) | `4ece94617b427999` | Gate 1 (CNS Chemistry) | Arylamine_CYP_Alert(2) |
| `CAND-10` | Class I (Quinazoline) | `15ec4b6d98aa351b` | Gate 1 (CNS Chemistry) | LogBB -0.51 < -0.3; Brenk(nitro_group,Oxygen-nitrogen_single_bond); Arylamine_CYP_Alert(2) |
| `CAND-11` | Class II (Pyrazolopyrimidine) | `e2e6d727f03f0f32` | Gate 1 (CNS Chemistry) | LogBB -0.42 < -0.3 |
| `CAND-12` | Class II (Pyrazolopyrimidine) | `7c2a261bc8d5be84` | Gate 1 (CNS Chemistry) | LogBB -0.32 < -0.3 |
| `CAND-13` | Class II (Pyrazolopyrimidine) | `cb2234ead6ae9dd1` | Gate 1 (CNS Chemistry) | LogBB -0.58 < -0.3 |
| `CAND-14` | Class II (Pyrazolopyrimidine) | `392ccaf9a5ba6589` | Gate 1 (CNS Chemistry) | LogBB -0.55 < -0.3 |
| `CAND-15` | Class II (Pyrazolopyrimidine) | `e7916a3efd076c56` | Gate 1 (CNS Chemistry) | LogBB -0.50 < -0.3 |
| `CAND-16` | Class II (Pyrazolopyrimidine) | `1d92644c5c0af86d` | Gate 1 (CNS Chemistry) | LogBB -0.71 < -0.3 |
| `CAND-17` | Class II (Pyrazolopyrimidine) | `bb009302167928ca` | Gate 1 (CNS Chemistry) | LogBB -0.37 < -0.3 |
| `CAND-18` | Class II (Pyrazolopyrimidine) | `37459e0a24fca540` | Gate 1 (CNS Chemistry) | LogBB -0.71 < -0.3 |
| `CAND-19` | Class II (Pyrazolopyrimidine) | `58e9d4ee6810b7fd` | Gate 1 (CNS Chemistry) | LogBB -0.54 < -0.3 |
| `CAND-20` | Class II (Pyrazolopyrimidine) | `4a9750a63f949247` | Gate 1 (CNS Chemistry) | LogBB -0.72 < -0.3; Brenk(triple_bond) |
| `CAND-21` | Class III (Spiro-Indolinone) | `4a922f66354486df` | Gate 3 (Mutant Thermal & Glycosidase) | dTm_N370S 2.96 K < 3.0 K; dTm_L444P 2.81 K < 3.0 K |
| `CAND-22` | Class III (Spiro-Indolinone) | `c95ca8472a8e4805` | Gate 3 (Mutant Thermal & Glycosidase) | dTm_N370S 2.71 K < 3.0 K; dTm_L444P 2.56 K < 3.0 K |
| `CAND-23` | Class III (Spiro-Indolinone) | `3f50b0e6ed91380b` | Gate 1 (CNS Chemistry) | CNS_MPO 4.40 < 4.5 |
| `CAND-24` | Class III (Spiro-Indolinone) | `8c96abdda7969697` | Gate 1 (CNS Chemistry) | LogBB -0.85 < -0.3; PAINS(catechol_A(92)); Brenk(catechol) |
| `CAND-25` | Class III (Spiro-Indolinone) | `6727a19aadf36365` | Gate 1 (CNS Chemistry) | LogBB -0.62 < -0.3 |
| `CAND-26` | Class III (Spiro-Indolinone) | `cae29878444683dc` | Gate 1 (CNS Chemistry) | LogBB -0.66 < -0.3 |
| `CAND-27` | Class III (Spiro-Indolinone) | `a0ae45eaea0a30c0` | Gate 1 (CNS Chemistry) | LogBB -0.76 < -0.3 |
| `CAND-28` | Class III (Spiro-Indolinone) | `ff3d04c2e1e22d89` | Gate 2 (Dual-pH Allosteric Selectivity) | Weak allosteric Kd(pH 7.4)=4.685 uM > 1.5 uM; Weak allosteric Kd(pH 5.2)=4.693 uM > 2.5 uM |
| `CAND-29` | Class III (Spiro-Indolinone) | `c32340c23e159306` | Gate 1 (CNS Chemistry) | LogBB -0.51 < -0.3 |
| `CAND-31` | Class IV (Bicyclic Lactam) | `3c812628fee67140` | Gate 1 (CNS Chemistry) | CNS_MPO 3.97 < 4.5; TPSA 20.3 outside [40, 90] A^2 |
| `CAND-32` | Class IV (Bicyclic Lactam) | `ab3d53d4f9db980a` | Gate 1 (CNS Chemistry) | CNS_MPO 4.49 < 4.5; TPSA 20.3 outside [40, 90] A^2 |
| `CAND-33` | Class IV (Bicyclic Lactam) | `d218b809a073bf6f` | Gate 1 (CNS Chemistry) | CNS_MPO 3.61 < 4.5; TPSA 20.3 outside [40, 90] A^2 |
| `CAND-34` | Class IV (Bicyclic Lactam) | `8ed590790829d9a2` | Gate 1 (CNS Chemistry) | LogBB -0.32 < -0.3 |
| `CAND-35` | Class IV (Bicyclic Lactam) | `ac533f410f32fbd8` | Gate 1 (CNS Chemistry) | Arylamine_CYP_Alert(2) |
| `CAND-36` | Class IV (Bicyclic Lactam) | `cd2b6e0916c16e1d` | Gate 1 (CNS Chemistry) | Arylamine_CYP_Alert(1) |
| `CAND-37` | Class IV (Bicyclic Lactam) | `762308f9d311ec29` | Gate 1 (CNS Chemistry) | Arylamine_CYP_Alert(1) |
| `CAND-38` | Class IV (Bicyclic Lactam) | `06297c14cbf3baa6` | Gate 1 (CNS Chemistry) | Arylamine_CYP_Alert(1) |
| `CAND-39` | Class IV (Bicyclic Lactam) | `845c25c874e7ef10` | Gate 1 (CNS Chemistry) | LogBB -0.36 < -0.3 |
| `CAND-40` | Class IV (Bicyclic Lactam) | `a769e6e4e8ccced6` | Gate 1 (CNS Chemistry) | TPSA 32.3 outside [40, 90] A^2 |
| `CAND-41` | Class V (Salicylic Amide) | `ff8c418dee357f05` | Gate 1 (CNS Chemistry) | CNS_MPO 4.28 < 4.5; TPSA 38.3 outside [40, 90] A^2 |
| `CAND-42` | Class V (Salicylic Amide) | `413929f041b4504b` | Gate 1 (CNS Chemistry) | TPSA 38.3 outside [40, 90] A^2 |
| `CAND-43` | Class V (Salicylic Amide) | `516c2068c3cad15a` | Gate 1 (CNS Chemistry) | TPSA 38.3 outside [40, 90] A^2 |
| `CAND-44` | Class V (Salicylic Amide) | `8ed5a1e9c8fdfe1d` | Gate 1 (CNS Chemistry) | TPSA 38.3 outside [40, 90] A^2 |
| `CAND-45` | Class V (Salicylic Amide) | `95e922dd03b3ec82` | Gate 1 (CNS Chemistry) | LogBB -0.32 < -0.3; Brenk(hydroquinone) |
| `CAND-46` | Class V (Salicylic Amide) | `21392fca5b0baa90` | Gate 1 (CNS Chemistry) | CNS_MPO 4.34 < 4.5 |
| `CAND-47` | Class V (Salicylic Amide) | `71fb7a7900ba4ce1` | Gate 1 (CNS Chemistry) | LogBB -0.34 < -0.3 |
| `CAND-48` | Class V (Salicylic Amide) | `cdba6174a2ac4212` | Gate 1 (CNS Chemistry) | LogBB -0.46 < -0.3 |
| `CAND-49` | Class V (Salicylic Amide) | `0dfafe3b8ac3f44d` | Gate 1 (CNS Chemistry) | TPSA 38.3 outside [40, 90] A^2 |
| `CAND-50` | Class V (Salicylic Amide) | `a62c1ebe22b69b87` | Gate 1 (CNS Chemistry) | TPSA 29.5 outside [40, 90] A^2 |

## Reference Controls (Benchmarked, Excluded from Novel Discovery Pool)

| Control ID | Name | Outcome | Killing Gate | Exact Metrics |
| :--- | :--- | :--- | :--- | :--- |
| `CTRL-IFG` | isofagomine | Killed (Gate 1 (CNS Chemistry)) | Gate 1 (CNS Chemistry) | CNS_MPO 4.10 < 4.5; LogBB -1.25 < -0.3; SA 3.85 > 3.5 |
| `CTRL-NCGC` | NCGC00188758 | Killed (Gate 1 (CNS Chemistry)) | Gate 1 (CNS Chemistry) | LogBB -0.35 < -0.3; Brenk(triple_bond) |
