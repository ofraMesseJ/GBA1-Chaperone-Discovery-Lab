"""
Gate 4: Coupled ER-to-Lysosome Trafficking & GlcCer Substrate-Clearance ODEs + 500-Draw MC (MON-11).

Integrates a 4-state stiff Radau ODE (E_ER_u, E_ER_f, E_lys, S_GlcCer) over t in [0, 72] h
for severe neuropathic L444P GBA1 across therapeutic concentration and a 16-point dose sweep
(1 nM to 30 uM), plus a 500-draw Monte Carlo uncertainty sweep.

Enforces Gate 4:
  - hook_effect_detected == False (no competitive lysosomal GlcCer inhibition collapse)
  - l444p_flux_restoration_fold >= 2.5x
  - mc500_survival_probability >= 0.25
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"


def _solve_l444p_ode(
    dtm_l444p: float,
    c_er_free_uM: float,
    ic50_cat_ph52_uM: float,
    pka: float,
    dose_scale: float = 1.0,
) -> Tuple[float, float, List[float]]:
    """Solve 72 h coupled ER-to-lysosome L444P GBA1 trafficking & GlcCer hydrolysis ODE."""
    # Baseline L444P parameters (severe ERAD loss: k_fold0=0.045/h, k_ERAD=0.55/h)
    k_syn = 1.0
    k_fold0 = 0.045
    k_erad = 0.55
    k_traff = 0.35
    k_lys_deg = 0.045
    k_in = 1.80
    k_cat_eff = 0.35
    km_glccer = 6.0
    k_leak = 0.15

    # Dose-dependent Boltzmann thermal folding rescue (k_fold0 * min(6.5, exp(0.45 * dtm_eff)))
    dtm_eff = dtm_l444p * (dose_scale / (0.35 + 0.65 * dose_scale)) if dose_scale > 0 else 0.0
    k_fold = k_fold0 * min(6.5, math.exp(0.45 * max(0.0, dtm_eff))) if dtm_eff > 0.0 else k_fold0

    # Lysosomotropic accumulation factor at pH 5.2 vs pH 7.4
    r_lys = min(15.0, (1.0 + 10.0 ** (pka - 5.2)) / (1.0 + 10.0 ** (pka - 7.4)))
    c_lys_uM = c_er_free_uM * dose_scale * r_lys
    comp_denom = 1.0 + c_lys_uM / max(ic50_cat_ph52_uM, 1e-4)

    def rhs(_t: float, y: np.ndarray) -> List[float]:
        eu, ef, elys, s_glc = max(0.0, y[0]), max(0.0, y[1]), max(0.0, y[2]), max(0.0, y[3])
        deu = k_syn - (k_fold + k_erad) * eu
        def_ = k_fold * eu - k_traff * ef
        delys = k_traff * ef - k_lys_deg * elys
        v_hyd = k_cat_eff * elys * (s_glc / (km_glccer * comp_denom + s_glc))
        ds = k_in - v_hyd - k_leak * s_glc
        return [deu, def_, delys, ds]

    # Untreated L444P steady state initial condition
    y0 = [1.68, 0.216, 1.68, 9.6]
    sol = solve_ivp(rhs, (0.0, 72.0), y0, method="Radau", t_eval=[0.0, 12.0, 24.0, 48.0, 72.0], rtol=1e-6, atol=1e-8)
    elys_72 = float(sol.y[2, -1])
    s_72 = float(sol.y[3, -1])
    flux_72 = k_cat_eff * elys_72 * (s_72 / (km_glccer * comp_denom + s_72))
    return flux_72, s_72, [round(float(v), 4) for v in sol.y[3, :]]


def _fast_ss_flux(
    dtm_l444p: float,
    c_er_free_uM: float,
    ic50_cat_ph52_uM: float,
    pka: float,
) -> float:
    """Fast analytical steady-state flux for 500-draw MC uncertainty propagation."""
    k_syn, k_fold0, k_erad, k_lys_deg = 1.0, 0.045, 0.55, 0.045
    k_in, k_cat_eff, km_glccer, k_leak = 1.80, 0.35, 6.0, 0.15
    k_fold = k_fold0 * min(6.5, math.exp(0.45 * max(0.0, dtm_l444p))) if dtm_l444p > 0.0 else k_fold0
    elys_ss = (k_syn * k_fold / (k_fold + k_erad)) / k_lys_deg
    r_lys = min(15.0, (1.0 + 10.0 ** (pka - 5.2)) / (1.0 + 10.0 ** (pka - 7.4)))
    comp_denom = 1.0 + (c_er_free_uM * r_lys) / max(ic50_cat_ph52_uM, 1e-4)
    km_eff = km_glccer * comp_denom
    vmax = k_cat_eff * elys_ss
    # Quadratic steady state: k_leak * S^2 + (vmax + k_leak*km_eff - k_in) * S - k_in * km_eff = 0
    b = vmax + k_leak * km_eff - k_in
    s_ss = (-b + math.sqrt(b * b + 4.0 * k_leak * k_in * km_eff)) / (2.0 * k_leak)
    return vmax * s_ss / (km_eff + s_ss)


def run_gate4(out_path: Path | None = None) -> Dict[str, Any]:
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    g2_doc = json.loads((RES_DIR / "gate2_dual_ph_selectivity.json").read_text(encoding="utf-8"))
    g3_doc = json.loads((RES_DIR / "gate3_mutant_thermal_glycosidase.json").read_text(encoding="utf-8"))
    gpu_sweep = json.loads((DATA_DIR / "gpu_results" / "MON-11-GPU-SWEEP_result.json").read_text(encoding="utf-8"))

    g2_map = {r["candidate_id"]: r for r in g2_doc["candidates"] + g2_doc["controls"]}
    g3_map = {r["candidate_id"]: r for r in g3_doc["candidates"] + g3_doc["controls"]}

    # Baseline untreated L444P flux
    base_flux, base_glccer, _ = _solve_l444p_ode(0.0, 0.0, 1e6, 2.0, dose_scale=0.0)
    dose_grid = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0]

    rng = np.random.default_rng(202611)
    # Pre-generate 500 MC perturbation draws
    n_mc = 500
    dtm_noise = rng.normal(0.0, 0.55, size=n_mc)
    log_cer_noise = rng.normal(0.0, 0.32, size=n_mc)
    ic50_log_noise = rng.normal(0.0, 0.38, size=n_mc)
    sel_log_noise = rng.normal(0.0, 0.35, size=n_mc)

    def eval_one(rec: Dict[str, Any]) -> Dict[str, Any]:
        cid = rec["candidate_id"]
        g2 = g2_map[cid]
        g3 = g3_map[cid]

        dtm_l444p = float(g3["delta_Tm_L444P_K"])
        dtm_n370s = float(g3["delta_Tm_N370S_K"])
        c_er = float(g3["C_ER_free_uM"])
        ic50_cat = float(g2["IC50_cat_pH52_uM"])
        pka = float(rec["most_basic_pka"])
        min_sel = float(g3["min_glycosidase_selectivity_fold"])

        flux_1x, glccer_72, glccer_traj = _solve_l444p_ode(dtm_l444p, c_er, ic50_cat, pka, dose_scale=1.0)
        flux_fold = round(flux_1x / max(base_flux, 1e-6), 4)
        glccer_red_pct = round(100.0 * (base_glccer - glccer_72) / max(base_glccer, 1e-6), 2)

        # 11-point dose sweep to detect clinical hook effect
        sweep_folds: List[float] = []
        for ds in dose_grid:
            fl, _, _ = _solve_l444p_ode(dtm_l444p, c_er, ic50_cat, pka, dose_scale=ds)
            sweep_folds.append(round(fl / max(base_flux, 1e-6), 4))
        peak_fold = max(sweep_folds)
        high_fold = sweep_folds[-1]
        hook_detected = bool(high_fold < 0.85 * peak_fold)

        # 500-draw Monte Carlo joint survival across Gates 2-4
        mc_pass = 0
        if rec["gate1_passed"] or rec["is_control"]:
            for i in range(n_mc):
                dtm_l_i = dtm_l444p + float(dtm_noise[i])
                dtm_n_i = dtm_n370s + float(dtm_noise[i])
                c_er_i = c_er * math.exp(float(log_cer_noise[i]))
                ic50_i = ic50_cat * math.exp(float(ic50_log_noise[i]))
                sel_i = min_sel * math.exp(float(sel_log_noise[i]))
                if ic50_i < 50.0 or dtm_l_i < 3.0 or dtm_n_i < 3.0 or sel_i < 100.0:
                    continue
                fl_i = _fast_ss_flux(dtm_l_i, c_er_i, ic50_i, pka)
                if (fl_i / max(base_flux, 1e-6)) >= 2.5:
                    mc_pass += 1
        mc_prob = round(mc_pass / n_mc, 4)

        reasons: List[str] = []
        if hook_detected:
            reasons.append(f"Clinical hook effect (peak {peak_fold:.2f}x -> high-dose {high_fold:.2f}x)")
        if flux_fold < 2.5:
            reasons.append(f"L444P flux restoration {flux_fold:.2f}x < 2.5x")
        if mc_prob < 0.25:
            reasons.append(f"MC-500 survival {mc_prob:.3f} < 0.25")

        return {
            "candidate_id": cid,
            "name": rec["name"],
            "scaffold_class": rec["scaffold_class"],
            "is_control": rec["is_control"],
            "l444p_flux_restoration_fold": flux_fold,
            "glccer_72h_reduction_pct": glccer_red_pct,
            "glccer_72h_trajectory": glccer_traj,
            "dose_sweep_folds": sweep_folds,
            "hook_effect_detected": hook_detected,
            "mc500_survival_probability": mc_prob,
            "gate4_passed": len(reasons) == 0,
            "gate4_failure_reasons": reasons,
        }

    cand_res = [eval_one(c) for c in cand_doc["candidates"]]
    ctrl_res = [eval_one(c) for c in cand_doc["controls"]]
    g123_pass_set = set(g3_doc["gate3_passed_after_gates12_ids"])
    g4_pass_ids = [r["candidate_id"] for r in cand_res if r["gate4_passed"] and r["candidate_id"] in g123_pass_set]

    doc = {
        "mon_id": "MON-11",
        "untreated_l444p_baseline_flux": round(base_flux, 4),
        "untreated_l444p_glccer_ss": round(base_glccer, 4),
        "dose_scale_grid": dose_grid,
        "gpu_parameter_sweep_summary": gpu_sweep["metrics"],
        "gate4_thresholds": {
            "hook_effect_detected": False,
            "min_l444p_flux_restoration_fold": 2.5,
            "min_mc500_survival_probability": 0.25,
        },
        "gate4_passed_after_gates123_count": len(g4_pass_ids),
        "gate4_passed_after_gates123_ids": g4_pass_ids,
        "candidates": cand_res,
        "controls": ctrl_res,
    }
    target = out_path or (RES_DIR / "gate4_trafficking_ode_mc.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    print(f"Gate 4 complete: {len(g4_pass_ids)} candidates survive Gates 1-4: {g4_pass_ids}")
    return doc


if __name__ == "__main__":
    run_gate4()
