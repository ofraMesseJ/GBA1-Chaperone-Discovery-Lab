# MON-11: Blood-Brain-Barrier Penetrant Non-Inhibitory Allosteric Chaperones for Mutant GBA1 Rescue

[![Verify MON-11](https://github.com/ofraMesseJ/GBA1-Chaperone-Discovery-Lab/actions/workflows/verify.yml/badge.svg)](https://github.com/ofraMesseJ/GBA1-Chaperone-Discovery-Lab/actions/workflows/verify.yml)

Division: **Therapeutics & Biology** · Institutional Author: **ofraMesseJ** · DOI: [10.5281/zenodo.25240962](https://doi.org/10.5281/zenodo.25240962)

## Falsification Architecture (5 Pre-Registered Gates)
1. **Gate 1 — CNS BBB Chemistry & Synthetic Tractability (`>= 48` Candidates):** Screen 50 atom-conserved non-iminosugar allosteric scaffolds (quinazolines, pyrazolopyrimidines, spiro-indolinones, bicyclic lactams, salicylic amides) + 2 controls (`isofagomine`, `NCGC00188758`) in RDKit (`CNS MPO >= 4.5`, `LogBB >= -0.3`, `TPSA 40-90 A^2`, `0` PAINS/Brenk/arylamine CYP alerts, `SA <= 3.5`).
2. **Gate 2 — Dual-pH 3D Allosteric vs. Catalytic-Site Selectivity:** Dock `ETKDGv3`/`MMFF94s` conformers (240 poses) directly into `RCSB PDB` `2NT1` Chain A (Domain II–III allosteric cleft) and `2NSX` Chain B (catalytic TIM-barrel) across ER `pH 7.4` and lysosomal `pH 5.2` (`LE <= 0.50 kcal/mol/HA`), falsifying active-site inhibitors (`IC50_cat < 50 uM` at `pH 5.2`) and strained poses (`> 5.0 kcal/mol`).
3. **Gate 3 — Mutant `N370S` & `L444P` Thermal Rescue & Glycosidase Counter-Screen:** Enforce `Delta T_m >= +3.0 K` via a unified two-site Schellman model coupled to `2NT1` elastic-network Langevin dynamics (`MON-11-GPU-LANGEVIN2NT1`) and `>= 100x` 3D/`ChEMBL`-calibrated selectivity over human `GBA2`, `GBA3`, `GAA`, and `GLB1`.
4. **Gate 4 — Coupled ER-to-Lysosome Trafficking & `GlcCer` Clearance ODEs:** Solve 72 h stiff `Radau` trafficking/turnover ODEs across a 500-draw Monte Carlo uncertainty sweep (`parameter_sweep`), falsifying competitive hook-effect inhibition and requiring `>= 2.5x` `L444P` lysosomal flux restoration at `>= 0.25` joint survival probability.
5. **Gate 5 — Live Novelty, 6–7 Page RevTeX Monograph & Blueprints:** Verify `ECFP4 Tanimoto < 0.85` against `ChEMBL`/`PubChem`/`Europe PMC`, output `AlphaFold 3` / `Boltz-2` co-folding specs and a `2.5 nL`-quantum Echo 655 384-well assay map, and compile `dist/ofraMesseJ-MON-11-GBA1-Allosteric-Chaperone-Frontiers.pdf`.

## Reproducibility
```bash
SKIP_LIVE_API=1 python -u verify_all.py
```
