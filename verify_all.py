"""
Master End-to-End Verification Harness for GBA1-Chaperone-Discovery-Lab (MON-11).

Executes & verifies all 5 pre-registered falsification gates, data SHA-256 parity,
GPUBridge cryptographic integrity, 384-well 2.5 nL Echo 655 invariants, figures,
and brand/privacy compliance. Runs identically offline with SKIP_LIVE_API=1 on Linux.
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

from data.fetch_gba1_stack_data import fetch_all
from generators.gba1_candidate_generator import generate_candidates
from validators.run_gba1_gpu_pipeline import run_gpu_pipeline
from validators.gate2_dual_ph_selectivity import run_gate2, validate_conformer_entry
from validators.gate3_mutant_thermal_glycosidase import run_gate3
from validators.gate4_trafficking_ode_mc import run_gate4
from verifiers.gba1_falsification_killer import run_falsification_audit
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

    # 1. Provenance-hashed public human GBA1 stack manifest
    manifest = fetch_all(force=False)
    assert len(manifest["targets"]) == 5
    assert len(manifest["pdb_structures"]) == 5
    assert manifest["file_count"] >= 35

    # 2. Gate 1: >= 48 non-iminosugar candidates + 2 controls, 100% atom-conserved
    cand_doc = generate_candidates(ROOT / "experiments" / "candidates.json")
    assert cand_doc["total_candidates"] >= 48
    assert cand_doc["all_atom_conserved"] is True
    assert cand_doc["gate1_passed_count"] >= 4

    # 3. GPUBridge cryptographic verification (or live dispatch if SKIP_LIVE_API != 1)
    gpu_res = run_gpu_pipeline(force=False)
    for jid in ("MON-11-GPU-STRUCT3D", "MON-11-GPU-OPENMM", "MON-11-GPU-SWEEP", "MON-11-GPU-LANGEVIN2NT1"):
        assert jid in gpu_res and gpu_res[jid]["status"] == "completed"

    # 4. Gate 2: Dual-pH allosteric vs catalytic-site selectivity (isofagomine must be killed!)
    conf_doc = json.loads((ROOT / "data" / "pockets" / "ligand_3d_conformers.json").read_text(encoding="utf-8"))
    assert len(conf_doc["conformers"]) >= 52
    for smi, ent in conf_doc["conformers"].items():
        validate_conformer_entry(smi, ent)
    g2 = run_gate2(ROOT / "results" / "gate2_dual_ph_selectivity.json")
    assert g2["pocket_geometry"]["inter_pocket_distance_A"] > 15.0
    assert all(r["LE_allo_pH74_kcal_per_HA"] <= 0.5001 for r in g2["candidates"] + g2["controls"])
    assert all(r["LE_cat_pH52_kcal_per_HA"] <= 0.5001 for r in g2["candidates"])
    ctrl_ifg_g2 = next(c for c in g2["controls"] if c["candidate_id"] == "CTRL-IFG")
    assert ctrl_ifg_g2["IC50_cat_pH52_uM"] < 50.0 and ctrl_ifg_g2["gate2_passed"] is False, "Isofagomine must fail Gate 2!"

    # 5. Gate 3: Mutant N370S & L444P thermal rescue + >= 100x glycosidase selectivity
    assert "CTRL-IFG" not in (ROOT / "validators" / "gate3_mutant_thermal_glycosidase.py").read_text(encoding="utf-8")
    g3 = run_gate3(ROOT / "results" / "gate3_mutant_thermal_glycosidase.json")
    assert len(g3["clinvar_variants"]) >= 2

    # 6. Gate 4: Coupled ER-to-lysosome GlcCer ODE + 500-draw MC
    g4 = run_gate4(ROOT / "results" / "gate4_trafficking_ode_mc.json")
    ctrl_ifg_g4 = next(c for c in g4["controls"] if c["candidate_id"] == "CTRL-IFG")
    assert ctrl_ifg_g4["hook_effect_detected"] is True, "Isofagomine must exhibit clinical hook effect!"

    # 7. 5-Gate Falsification Killer & Novelty Audit
    surv_doc = run_falsification_audit(
        in_path=ROOT / "experiments" / "candidates.json",
        out_path=ROOT / "experiments" / "survivors.json",
        dead_ends_path=ROOT / "DEAD_ENDS.md",
        survivors_md_path=ROOT / "SURVIVORS.md",
    )
    assert surv_doc["total_evaluated"] == cand_doc["total_candidates"]
    assert surv_doc["total_survivors"] >= 1
    assert surv_doc["total_killed"] == surv_doc["total_evaluated"] - surv_doc["total_survivors"]
    assert surv_doc["literature_and_chemical_novelty"]["exact_prior_collisions"] == 0
    assert surv_doc["literature_and_chemical_novelty"]["max_tanimoto_to_prior_art"] < 0.85

    lead = surv_doc["survivors"][0]
    assert lead["gate1_metrics"]["cns_mpo"] >= 4.5
    assert lead["gate1_metrics"]["log_bb"] >= -0.3
    assert 40.0 <= lead["gate1_metrics"]["tpsa"] <= 90.0
    assert lead["gate1_metrics"]["sa_score"] <= 3.5
    assert lead["gate1_metrics"]["arylamine_cyp_alerts"] == 0
    assert lead["gate2_metrics"]["IC50_cat_pH52_uM"] >= 50.0
    assert lead["gate2_metrics"]["max_strain_kcal_mol"] <= 5.0
    assert lead["gate3_metrics"]["delta_Tm_N370S_K"] >= 3.0
    assert lead["gate3_metrics"]["delta_Tm_L444P_K"] >= 3.0
    assert lead["gate3_metrics"]["min_glycosidase_selectivity_fold"] >= 100.0
    assert lead["gate4_metrics"]["hook_effect_detected"] is False
    assert lead["gate4_metrics"]["l444p_flux_restoration_fold"] >= 2.5
    assert lead["gate4_metrics"]["mc500_survival_probability"] >= 0.25

    # 8. Gate 5: Novelty, AF3/Boltz-2 Co-Folding, & 384-Well Echo 655 2.5 nL Plate Map
    g5 = run_gate5(ROOT / "results" / "gate5_novelty_and_blueprints.json")
    assert g5["novelty_audit"]["novelty_verified"] is True
    assert g5["echo_384well_protocol"]["total_wells"] == 384
    assert g5["echo_384well_protocol"]["uniform_dmso_pct"] == 0.10
    assert g5["echo_384well_protocol"]["simulated_z_prime"] >= 0.75

    plate = json.loads((ROOT / "blueprints" / "echo_384well_gba1_platemap.json").read_text(encoding="utf-8"))
    assert len(plate["wells"]) == 384
    for w in plate["wells"]:
        tr = float(w["echo_transfer_nL"])
        bf = float(w["dmso_backfill_nL"])
        assert abs(tr + bf - 50.0) < 1e-6
        assert abs(tr - round(tr / 2.5) * 2.5) < 1e-6
        assert abs(bf - round(bf / 2.5) * 2.5) < 1e-6

    # 9. Figures & Privacy/Authorship Check
    fig_paths = generate_all_figures(results_dir=ROOT / "results", figures_dir=ROOT / "figures")
    assert len(fig_paths) == 7
    for fp in fig_paths:
        assert Path(fp).stat().st_size > 10_000

    _check_privacy_and_authorship()

    # 10. Compiled monograph PDF check (if built)
    pdf_path = ROOT / "dist" / "ofraMesseJ-MON-11-GBA1-Allosteric-Chaperone-Frontiers.pdf"
    if (ROOT / "paper" / "main.tex").exists() and pdf_path.exists():
        assert pdf_path.stat().st_size > 100_000, f"Compiled PDF unexpectedly small: {pdf_path}"

    elapsed = time.time() - t0
    print(f"MON-11: ALL GBA1 FALSIFICATION & REPRODUCIBILITY INVARIANTS PASSED in {elapsed:.2f} s.")


if __name__ == "__main__":
    main()
