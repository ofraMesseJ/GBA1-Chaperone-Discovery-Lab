"""
5-Gate Progressive Falsification Killer & Novelty Auditor for GBA1-Chaperone-Discovery-Lab (MON-11).

Evaluates all 50 Reaction-SMARTS candidates + 2 controls across Gates 1-5:
  - Gate 1: CNS MPO >= 4.5, LogBB >= -0.3, TPSA 40-90 A^2, 0 PAINS/Brenk/arylamine CYP alerts, SA <= 3.5
  - Gate 2: Dual-pH 3D pocket allosteric selectivity (IC50_cat_pH52 >= 50 uM, strain <= 5.0 kcal/mol, LE_allo <= 0.50)
  - Gate 3: Mutant N370S & L444P dTm >= +3.0 K & >= 100x GBA2/GBA3/GAA/GLB1 selectivity
  - Gate 4: Coupled ER-to-lysosome GlcCer ODE (no hook effect, >= 2.5x flux, MC-500 >= 0.25)
  - Gate 5: ECFP4 (r=2, 2048-bit) Tanimoto < 0.85 vs known ChEMBL/PubChem GBA1 ligands

Logs every falsified molecule with SHA-256 signature hash in DEAD_ENDS.md and surviving
computational leads in SURVIVORS.md and experiments/survivors.json.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"

MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def _ecfp4_fp(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    return MORGAN_GEN.GetFingerprint(mol)


def run_falsification_audit(
    in_path: Path | None = None,
    out_path: Path | None = None,
    dead_ends_path: Path | None = None,
    survivors_md_path: Path | None = None,
) -> Dict[str, Any]:
    cand_doc = json.loads((in_path or (EXP_DIR / "candidates.json")).read_text(encoding="utf-8"))
    g2_doc = json.loads((RES_DIR / "gate2_dual_ph_selectivity.json").read_text(encoding="utf-8"))
    g3_doc = json.loads((RES_DIR / "gate3_mutant_thermal_glycosidase.json").read_text(encoding="utf-8"))
    g4_doc = json.loads((RES_DIR / "gate4_trafficking_ode_mc.json").read_text(encoding="utf-8"))
    known_doc = json.loads((DATA_DIR / "chembl" / "gba1_known_ligands.json").read_text(encoding="utf-8"))

    g2_map = {r["candidate_id"]: r for r in g2_doc["candidates"] + g2_doc["controls"]}
    g3_map = {r["candidate_id"]: r for r in g3_doc["candidates"] + g3_doc["controls"]}
    g4_map = {r["candidate_id"]: r for r in g4_doc["candidates"] + g4_doc["controls"]}

    known_fps: List[tuple[str, str, Any]] = []
    for lig in known_doc.get("ligands", []):
        smi = lig.get("canonical_smiles")
        if smi:
            known_fps.append((lig.get("molecule_chembl_id") or "CHEMBL", lig.get("inchikey") or "", _ecfp4_fp(smi)))
    for ctrl in cand_doc["controls"]:
        known_fps.append((ctrl["name"], ctrl["inchikey"], _ecfp4_fp(ctrl["smiles"])))

    survivors: List[Dict[str, Any]] = []
    killed: List[Dict[str, Any]] = []
    controls_out: List[Dict[str, Any]] = []

    def assess(rec: Dict[str, Any], is_ctrl: bool) -> Dict[str, Any]:
        cid = rec["candidate_id"]
        g2 = g2_map[cid]
        g3 = g3_map[cid]
        g4 = g4_map[cid]

        fp = _ecfp4_fp(rec["smiles"])
        max_tan = 0.0
        nearest_ref = ""
        exact_hit = False
        for ref_id, ref_ik, ref_fp in known_fps:
            if not is_ctrl and ref_ik == rec["inchikey"]:
                exact_hit = True
            sim = float(DataStructs.TanimotoSimilarity(fp, ref_fp))
            if sim > max_tan:
                max_tan = sim
                nearest_ref = ref_id

        killing_gate = None
        failure_reasons: List[str] = []
        if not rec["gate1_passed"]:
            killing_gate = "Gate 1 (CNS Chemistry)"
            failure_reasons = list(rec["gate1_failure_reasons"])
        elif not g2["gate2_passed"]:
            killing_gate = "Gate 2 (Dual-pH Allosteric Selectivity)"
            failure_reasons = list(g2["gate2_failure_reasons"])
        elif not g3["gate3_passed"]:
            killing_gate = "Gate 3 (Mutant Thermal & Glycosidase)"
            failure_reasons = list(g3["gate3_failure_reasons"])
        elif not g4["gate4_passed"]:
            killing_gate = "Gate 4 (Trafficking & GlcCer ODE)"
            failure_reasons = list(g4["gate4_failure_reasons"])
        elif (not is_ctrl) and (exact_hit or max_tan >= 0.85):
            killing_gate = "Gate 5 (Novelty Collision)"
            failure_reasons = [f"ECFP4 Tanimoto {max_tan:.4f} >= 0.85 vs {nearest_ref}"]

        sig_hash = hashlib.sha256(f"{cid}|{rec['inchikey']}|{rec['smiles']}".encode("utf-8")).hexdigest()[:16]

        return {
            "candidate_id": cid,
            "name": rec["name"],
            "scaffold_class": rec["scaffold_class"],
            "is_control": is_ctrl,
            "smiles": rec["smiles"],
            "inchikey": rec["inchikey"],
            "signature_hash": sig_hash,
            "max_ecfp4_tanimoto": round(max_tan, 4),
            "nearest_known_ligand": nearest_ref,
            "exact_prior_collision": exact_hit,
            "survived_all_gates": killing_gate is None,
            "killing_gate": killing_gate,
            "failure_reasons": failure_reasons,
            "gate1_metrics": {
                "mw": rec["mw"],
                "clogp": rec["clogp"],
                "tpsa": rec["tpsa"],
                "cns_mpo": rec["cns_mpo"],
                "log_bb": rec["log_bb"],
                "sa_score": rec["sa_score"],
                "pains_alerts": rec["pains_alerts"],
                "brenk_alerts": rec["brenk_alerts"],
                "arylamine_cyp_alerts": rec.get("arylamine_cyp_alerts", 0),
            },
            "gate2_metrics": g2,
            "gate3_metrics": g3,
            "gate4_metrics": g4,
        }

    for rec in cand_doc["candidates"]:
        ev = assess(rec, is_ctrl=False)
        if ev["survived_all_gates"]:
            survivors.append(ev)
        else:
            killed.append(ev)

    for ctrl in cand_doc["controls"]:
        controls_out.append(assess(ctrl, is_ctrl=True))

    # Rank survivors by MC-500 survival, then L444P flux restoration, then min glycosidase selectivity
    survivors.sort(
        key=lambda x: (
            x["gate4_metrics"]["mc500_survival_probability"],
            x["gate4_metrics"]["l444p_flux_restoration_fold"],
            x["gate3_metrics"]["min_glycosidase_selectivity_fold"],
        ),
        reverse=True,
    )

    max_surv_tan = max((s["max_ecfp4_tanimoto"] for s in survivors), default=0.0)
    exact_collisions = sum(1 for s in survivors if s["exact_prior_collision"])

    doc = {
        "mon_id": "MON-11",
        "total_evaluated": len(cand_doc["candidates"]),
        "total_survivors": len(survivors),
        "total_killed": len(killed),
        "literature_and_chemical_novelty": {
            "known_gba1_ligands_checked": len(known_fps),
            "exact_prior_collisions": exact_collisions,
            "max_tanimoto_to_prior_art": round(max_surv_tan, 4),
        },
        "survivors": survivors,
        "killed": killed,
        "controls": controls_out,
    }
    target_out = out_path or (EXP_DIR / "survivors.json")
    target_out.parent.mkdir(parents=True, exist_ok=True)
    with open(target_out, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")

    # Write DEAD_ENDS.md
    de_lines = [
        "# DEAD_ENDS.md — Falsified Candidates & Controls (MON-11: GBA1-Chaperone-Discovery-Lab)",
        "",
        f"Total Evaluated: **{len(cand_doc['candidates'])}** | Falsified: **{len(killed)}** | Survived: **{len(survivors)}**",
        "",
        "## Falsified Candidates",
        "",
        "| ID | Scaffold Class | Signature Hash | Killing Gate | Exact Failure Metrics |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    for k in killed:
        reasons_str = "; ".join(k["failure_reasons"]).replace("|", "/")
        de_lines.append(f"| `{k['candidate_id']}` | {k['scaffold_class']} | `{k['signature_hash']}` | {k['killing_gate']} | {reasons_str} |")

    de_lines += [
        "",
        "## Reference Controls (Benchmarked, Excluded from Novel Discovery Pool)",
        "",
        "| Control ID | Name | Outcome | Killing Gate | Exact Metrics |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    for c in controls_out:
        status = "Benchmark Pass" if c["survived_all_gates"] else f"Killed ({c['killing_gate']})"
        detail = "; ".join(c["failure_reasons"]) if c["failure_reasons"] else f"IC50_cat(pH5.2)={c['gate2_metrics']['IC50_cat_pH52_uM']} uM, L444P dTm={c['gate3_metrics']['delta_Tm_L444P_K']} K"
        de_lines.append(f"| `{c['candidate_id']}` | {c['name']} | {status} | {c['killing_gate'] or 'N/A'} | {detail} |")

    with open(dead_ends_path or (ROOT / "DEAD_ENDS.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(de_lines) + "\n")

    # Write SURVIVORS.md
    sv_lines = [
        "# SURVIVORS.md — Surviving Computational Chaperone Candidates (MON-11)",
        "",
        f"Surviving Candidates: **{len(survivors)} / {len(cand_doc['candidates'])}**",
        "",
    ]
    for s in survivors:
        g1, g2, g3, g4 = s["gate1_metrics"], s["gate2_metrics"], s["gate3_metrics"], s["gate4_metrics"]
        sv_lines += [
            f"## {s['candidate_id']} ({s['name']})",
            f"- **Scaffold Class:** {s['scaffold_class']}",
            f"- **SMILES:** `{s['smiles']}`",
            f"- **InChIKey:** `{s['inchikey']}`",
            f"- **Gate 1 (CNS Chemistry):** `CNS MPO = {g1['cns_mpo']}`, `LogBB = {g1['log_bb']}`, `TPSA = {g1['tpsa']} A^2`, `SA = {g1['sa_score']}`",
            f"- **Gate 2 (Dual-pH Selectivity):** `Kd_allo(pH 7.4) = {g2['Kd_allo_pH74_uM']} uM`, `Kd_allo(pH 5.2) = {g2['Kd_allo_pH52_uM']} uM`, `IC50_cat(pH 5.2) = {g2['IC50_cat_pH52_uM']} uM`, `max_strain = {g2['max_strain_kcal_mol']} kcal/mol`",
            f"- **Gate 3 (Mutant Rescue & Glycosidase):** `dTm(N370S) = +{g3['delta_Tm_N370S_K']} K`, `dTm(L444P) = +{g3['delta_Tm_L444P_K']} K`, `min_selectivity = {g3['min_glycosidase_selectivity_fold']}x`",
            f"- **Gate 4 (Trafficking ODE & MC-500):** `L444P flux = {g4['l444p_flux_restoration_fold']}x`, `GlcCer reduction = {g4['glccer_72h_reduction_pct']}%`, `MC-500 = {g4['mc500_survival_probability']:.3f}`",
            f"- **Gate 5 (Novelty):** `max ECFP4 Tanimoto = {s['max_ecfp4_tanimoto']}` (nearest: `{s['nearest_known_ligand']}`)",
            "",
        ]
    with open(survivors_md_path or (ROOT / "SURVIVORS.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(sv_lines) + "\n")

    print(f"Falsification audit complete: {len(survivors)}/{len(cand_doc['candidates'])} survived, {len(killed)} killed.")
    return doc


if __name__ == "__main__":
    run_falsification_audit()
