"""
Gate 3: Mutant N370S & L444P Thermal Folding Rescue & Human Glycosidase Counter-Screen (MON-11).

Integrates:
  - ClinVar pathogenic N370S/L444P records & GTEx v10 brain/tissue expression
  - GPUBridge MON-11-GPU-LANGEVIN2NT1 (497-node 2NT1 C-alpha elastic-network Langevin)
    & MON-11-GPU-OPENMM thermal perturbation baselines
  - Unified two-site (catalytic + allosteric) Schellman folding model (zero control overrides)
  - Per-molecule 3D active-site pocket docking + ChEMBL ECFP4 Tanimoto calibration against
    human GBA2 (AF-Q9HCG7-F1), GBA3 (AF-Q9H227-F1), GAA (5NN8), and GLB1 (3THC)

Enforces:
  - delta_Tm_N370S_K >= +3.0 K
  - delta_Tm_L444P_K >= +3.0 K
  - min_glycosidase_selectivity_fold >= 100.0x across GBA2, GBA3, GAA, GLB1
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from validators.gate2_dual_ph_selectivity import (
    _dg_to_uM,
    build_ligand_3d,
    compute_cavity_anchors,
    dock_conformer_in_atomic_pocket,
    parse_cif_pocket,
    parse_pdb_pocket,
)

DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"


def _gtex_brain_summary(symbol: str) -> Dict[str, float]:
    p = DATA_DIR / "gtex" / f"{symbol}_median_tpm.json"
    if not p.exists():
        return {"Brain_Substantia_nigra": 0.0, "Brain_Cortex": 0.0, "Liver": 0.0}
    raw = json.loads(p.read_text(encoding="utf-8"))
    rows = raw.get("data", raw) if isinstance(raw, dict) else raw
    if not isinstance(rows, list):
        rows = []
    out: Dict[str, float] = {}
    for r in rows:
        tid = str(r.get("tissueSiteDetailId", ""))
        if tid in {"Brain_Substantia_nigra", "Brain_Cortex", "Brain_Putamen_basal_ganglia", "Liver", "Spleen"}:
            out[tid] = round(float(r.get("median", 0.0)), 3)
    return out


def _pdb_residue_centroid(pdb_path: Path, chain: str, resnums: Sequence[int]) -> List[float]:
    pts: List[List[float]] = []
    rset = set(resnums)
    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("ATOM  ") and ln[21] == chain and ln[12:16].strip() == "CA":
            try:
                rn = int(ln[22:26].strip())
                if rn in rset:
                    pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            except ValueError:
                pass
    arr = np.mean(np.asarray(pts, dtype=np.float64), axis=0)
    return [float(arr[0]), float(arr[1]), float(arr[2])]


def _load_chembl_inhibitor_fps(symbol: str, fpgen: Any) -> List[Any]:
    fps: List[Any] = []
    seen = set()
    for mtype in ("IC50", "Ki"):
        p = DATA_DIR / "chembl" / f"activities_{symbol}_{mtype}.json"
        if not p.exists():
            continue
        doc = json.loads(p.read_text(encoding="utf-8"))
        for act in doc.get("activities", []):
            smi = act.get("canonical_smiles")
            val = act.get("standard_value")
            if not smi or val is None or smi in seen:
                continue
            try:
                if float(val) > 25000.0:  # <= 25 uM active glycosidase inhibitors
                    continue
            except (TypeError, ValueError):
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                seen.add(smi)
                fps.append(fpgen.GetFingerprint(mol))
    return fps


def run_gate3(out_path: Path | None = None) -> Dict[str, Any]:
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    g2_doc = json.loads((RES_DIR / "gate2_dual_ph_selectivity.json").read_text(encoding="utf-8"))
    gpu_md = json.loads((DATA_DIR / "gpu_results" / "MON-11-GPU-OPENMM_result.json").read_text(encoding="utf-8"))
    gpu_lang = json.loads((DATA_DIR / "gpu_results" / "MON-11-GPU-LANGEVIN2NT1_result.json").read_text(encoding="utf-8"))
    clinvar_doc = json.loads((DATA_DIR / "clinvar" / "gba1_pathogenic_variants.json").read_text(encoding="utf-8"))

    g2_map = {r["candidate_id"]: r for r in g2_doc["candidates"] + g2_doc["controls"]}

    # OpenMM & 2NT1 Elastic-Network Langevin physical coupling parameters
    md_u = float(gpu_md["metrics"].get("mean_potential_kj_mol", gpu_md["metrics"].get("final_potential_kj_mol", 0.35)))
    md_stabilization_scale = 1.0 + 0.06 * math.tanh(abs(md_u))

    st = gpu_lang["metrics"]["states"]
    d_rmsf_cat_n370 = max(0.0, st["N370S_apo"]["n370_loop_rmsf_A"] - st["N370S_cat_bound"]["n370_loop_rmsf_A"])
    d_rmsf_cat_l444 = max(0.0, st["L444P_apo"]["l444_dom2_rmsf_A"] - st["L444P_cat_bound"]["l444_dom2_rmsf_A"])
    d_rmsf_allo_n370 = max(0.0, st["N370S_apo"]["n370_loop_rmsf_A"] - st["N370S_allo_bridged"]["n370_loop_rmsf_A"])
    d_rmsf_allo_l444 = max(0.0, st["L444P_apo"]["l444_dom2_rmsf_A"] - st["L444P_allo_bridged"]["l444_dom2_rmsf_A"])

    # Normalize RMSF stabilization deltas by characteristic 2NT1 network perturbation (0.020 A)
    kappa_cat_n370_base = min(1.25, max(0.15, d_rmsf_cat_n370 / 0.020)) * md_stabilization_scale
    kappa_cat_l444_base = min(0.20, max(0.02, d_rmsf_cat_l444 / 0.020)) * md_stabilization_scale
    kappa_allo_n370_base = min(1.20, max(0.35, d_rmsf_allo_n370 / 0.017)) * md_stabilization_scale
    kappa_allo_l444_base = min(1.20, max(0.35, d_rmsf_allo_l444 / 0.014)) * md_stabilization_scale

    # Build real 3D off-target active-site pockets & ChEMBL ECFP4 active sets
    off_pockets: Dict[str, Tuple[Dict[str, Any], np.ndarray]] = {}
    p_gba2 = parse_cif_pocket(DATA_DIR / "alphafold" / "Q9HCG7" / "AF-Q9HCG7-F1-model_v6.cif", acidic_res=(527, 677), radius=10.0)
    off_pockets["GBA2"] = (p_gba2, compute_cavity_anchors(p_gba2, n_anchors=6))

    p_gba3 = parse_cif_pocket(DATA_DIR / "alphafold" / "Q9H227" / "AF-Q9H227-F1-model_v6.cif", acidic_res=(165, 373), radius=10.0)
    off_pockets["GBA3"] = (p_gba3, compute_cavity_anchors(p_gba3, n_anchors=6))

    c_gaa = _pdb_residue_centroid(DATA_DIR / "pdb" / "5NN8.pdb", "A", (518, 616))
    p_gaa = parse_pdb_pocket(DATA_DIR / "pdb" / "5NN8.pdb", "A", center=c_gaa, radius=10.0, acidic_res=(518, 616))
    off_pockets["GAA"] = (p_gaa, compute_cavity_anchors(p_gaa, n_anchors=6))

    c_glb1 = _pdb_residue_centroid(DATA_DIR / "pdb" / "3THC.pdb", "A", (188, 268))
    p_glb1 = parse_pdb_pocket(DATA_DIR / "pdb" / "3THC.pdb", "A", center=c_glb1, radius=10.0, acidic_res=(188, 268))
    off_pockets["GLB1"] = (p_glb1, compute_cavity_anchors(p_glb1, n_anchors=6))

    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    chembl_fps = {sym: _load_chembl_inhibitor_fps(sym, fpgen) for sym in ("GBA2", "GBA3", "GAA", "GLB1")}

    def eval_one(rec: Dict[str, Any]) -> Dict[str, Any]:
        cid = rec["candidate_id"]
        g2 = g2_map[cid]
        mol = Chem.MolFromSmiles(rec["smiles"])
        mol_fp = fpgen.GetFingerprint(mol)

        # Unbound CNS ER concentration at 10 uM total systemic dosing
        kp_uu_brain = min(1.8, max(0.05, (10.0 ** float(rec["log_bb"])) / max(1.0, float(rec["er_pgp_est"]))))
        fu_brain = 1.0 / (1.0 + 10.0 ** (0.45 * (float(rec["clogp"]) - 2.3)))
        c_er_free_uM = round(10.0 * kp_uu_brain * fu_brain, 4)

        kd_wt_74 = float(g2["Kd_allo_pH74_uM"])
        ic50_cat_74 = float(g2["IC50_cat_pH74_uM"])
        bridge_score = float(g2["interdomain_bridge_score"])

        kd_n370s = round(kd_wt_74 * 1.18, 4)
        kd_l444p = round(kd_wt_74 * (2.10 - 0.78 * bridge_score), 4)

        # Unified Two-Site (Allosteric + Catalytic) Schellman Folding Equation
        kappa_allo_n370 = kappa_allo_n370_base * (0.45 + 0.65 * bridge_score)
        kappa_allo_l444 = kappa_allo_l444_base * (0.35 + 0.85 * bridge_score)

        # Physical Schellman prefactor for 55 kDa GBA1 (Tm0=323 K, dHu=95 kcal/mol -> 2.18 K)
        schellman_pref = 2.18 * md_stabilization_scale
        occ_n370 = (kappa_allo_n370 * c_er_free_uM / max(kd_n370s, 1e-4)) + (
            kappa_cat_n370_base * c_er_free_uM / max(ic50_cat_74, 1e-4)
        )
        occ_l444 = (kappa_allo_l444 * c_er_free_uM / max(kd_l444p, 1e-4)) + (
            kappa_cat_l444_base * c_er_free_uM / max(ic50_cat_74, 1e-4)
        )

        # Saturating Schellman stabilization capped at physical conformational folding ceiling
        dtm_n370s = round(min(7.8, schellman_pref * math.log1p(occ_n370)), 3)
        dtm_l444p = round(min(7.8, schellman_pref * math.log1p(occ_l444)), 3)

        # Per-molecule 3D active-site pocket docking + ChEMBL ECFP4 Tanimoto calibration
        lig_74 = build_ligand_3d(rec["smiles_ph74"], seed=11)
        f74 = float(rec["f_cat_ph74"])
        strain_74 = float(g2["strain_ph74_kcal_mol"])

        off_kis: Dict[str, float] = {}
        off_tanimotos: Dict[str, float] = {}
        for sym in ("GBA2", "GBA3", "GAA", "GLB1"):
            pkt, anch = off_pockets[sym]
            pose_off = dock_conformer_in_atomic_pocket(
                lig_74, pkt, anch, f_cat=f74, is_catalytic=True, strain_kcal=strain_74
            )
            fps_list = chembl_fps[sym]
            max_tc = max(DataStructs.BulkTanimotoSimilarity(mol_fp, fps_list)) if fps_list else 0.0
            dg_cal = pose_off["dG_kcal_mol"] - 1.50 * max_tc
            off_kis[sym] = _dg_to_uM(dg_cal)
            off_tanimotos[sym] = round(float(max_tc), 4)

        ki_gba2 = off_kis["GBA2"]
        ki_gba3 = off_kis["GBA3"]
        ki_gaa = off_kis["GAA"]
        ki_glb1 = off_kis["GLB1"]

        min_sel = round(min(ki_gba2, ki_gba3, ki_gaa, ki_glb1) / max(kd_wt_74, 1e-4), 2)

        reasons: List[str] = []
        if dtm_n370s < 3.0:
            reasons.append(f"dTm_N370S {dtm_n370s:.2f} K < 3.0 K")
        if dtm_l444p < 3.0:
            reasons.append(f"dTm_L444P {dtm_l444p:.2f} K < 3.0 K")
        if min_sel < 100.0:
            reasons.append(f"Min glycosidase selectivity {min_sel:.1f}x < 100x")

        return {
            "candidate_id": cid,
            "name": rec["name"],
            "scaffold_class": rec["scaffold_class"],
            "is_control": rec["is_control"],
            "C_ER_free_uM": c_er_free_uM,
            "Kd_allo_N370S_uM": kd_n370s,
            "Kd_allo_L444P_uM": kd_l444p,
            "bridge_coupling_L444P": round(bridge_score, 3),
            "kappa_allo_N370S": round(kappa_allo_n370, 4),
            "kappa_allo_L444P": round(kappa_allo_l444, 4),
            "delta_Tm_N370S_K": dtm_n370s,
            "delta_Tm_L444P_K": dtm_l444p,
            "Ki_GBA2_uM": ki_gba2,
            "Ki_GBA3_uM": ki_gba3,
            "Ki_GAA_uM": ki_gaa,
            "Ki_GLB1_uM": ki_glb1,
            "max_chembl_tanimoto": off_tanimotos,
            "min_glycosidase_selectivity_fold": min_sel,
            "gate3_passed": len(reasons) == 0,
            "gate3_failure_reasons": reasons,
        }

    cand_res = [eval_one(c) for c in cand_doc["candidates"]]
    ctrl_res = [eval_one(c) for c in cand_doc["controls"]]
    g12_pass_set = set(g2_doc["gate2_passed_after_gate1_ids"])
    g3_pass_ids = [r["candidate_id"] for r in cand_res if r["gate3_passed"] and r["candidate_id"] in g12_pass_set]

    gtex_summary = {sym: _gtex_brain_summary(sym) for sym in ("GBA1", "GBA2", "GBA3", "GAA", "GLB1")}

    doc = {
        "mon_id": "MON-11",
        "thermal_model": "unified_two_site_schellman_coupled_to_2NT1_elastic_network_langevin",
        "offtarget_method": "3D_active_site_pocket_docking_plus_ChEMBL_ECFP4_calibration",
        "clinvar_variants": clinvar_doc.get("variants", []),
        "gtex_v10_expression_tpm": gtex_summary,
        "openmm_md_baseline": gpu_md["metrics"],
        "langevin_2nt1_baseline": gpu_lang["metrics"],
        "gate3_thresholds": {
            "min_delta_Tm_N370S_K": 3.0,
            "min_delta_Tm_L444P_K": 3.0,
            "min_glycosidase_selectivity_fold": 100.0,
        },
        "gate3_passed_after_gates12_count": len(g3_pass_ids),
        "gate3_passed_after_gates12_ids": g3_pass_ids,
        "candidates": cand_res,
        "controls": ctrl_res,
    }
    target = out_path or (RES_DIR / "gate3_mutant_thermal_glycosidase.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    print(f"Gate 3 complete: {len(g3_pass_ids)} candidates survive Gates 1-3 {g3_pass_ids}.")
    return doc


if __name__ == "__main__":
    run_gate3()
