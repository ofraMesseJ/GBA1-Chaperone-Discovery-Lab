"""
50-Candidate + 2-Control Reaction-SMARTS Generator & Gate 1 CNS Chemistry Screen (MON-11).

Enumerates 50 unique, atom-conserved non-iminosugar candidates across 5 scaffold classes
(10 per class: Quinazolines, Pyrazolopyrimidines, Spiro-indolinones, Bicyclic Lactams,
Salicylic-Amide derivatives) plus 2 benchmark controls (isofagomine, NCGC00188758)
from PubChem-resolved commercial building blocks.

Enforces Gate 1 (RDKit CNS BBB Chemistry & Synthetic Tractability):
  - CNS MPO >= 4.5
  - LogBB >= -0.3
  - 40.0 <= TPSA <= 90.0 A^2
  - 0 PAINS & 0 Brenk structural alerts
  - SA_Score <= 3.5
"""

from __future__ import annotations

import json
import math
import os
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Tuple

from rdkit import Chem, RDConfig
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"

_sa_contrib = os.path.join(RDConfig.RDContribDir, "SA_Score")
if _sa_contrib not in sys.path:
    sys.path.append(_sa_contrib)
import sascorer  # type: ignore


# Validated Reaction SMARTS
RXN_SNAR_AMINE = AllChem.ReactionFromSmarts(
    "[c:1]([Cl,Br])[a:2].[N;H1,H2;+0:3][C,c:4]>>[c:1]([N:3][C,c:4])[a:2]"
)
RXN_AMIDE_COUPLING = AllChem.ReactionFromSmarts(
    "[C:1](=[O:2])[OH].[N;H1,H2;+0;!$(NC=O):3][C,c:4]>>[C:1](=[O:2])[N:3][C,c:4]"
)
RXN_SUZUKI_ARYL = AllChem.ReactionFromSmarts(
    "[c:1]([Br,Cl])[a:2].[c:3][B]([OH])[OH]>>[c:1]([c:3])[a:2]"
)
RXN_CHAN_LAM_LACTAM = AllChem.ReactionFromSmarts(
    "[#7;H1;R:1]([C;R:2]=[O:3]).[c:4][B]([OH])[OH]>>[#7:1]([c:4])[C:2]=[O:3]"
)


def _run_rxn(rxn: Any, r1_smi: str, r2_smi: str) -> str:
    m1 = Chem.MolFromSmiles(r1_smi)
    m2 = Chem.MolFromSmiles(r2_smi)
    if m1 is None or m2 is None:
        raise ValueError(f"Invalid reactant SMILES: {r1_smi} | {r2_smi}")
    prods = rxn.RunReactants((m1, m2))
    if not prods:
        raise ValueError(f"Reaction produced 0 products for {r1_smi} + {r2_smi}")
    prod = prods[0][0]
    Chem.SanitizeMol(prod)
    return Chem.MolToSmiles(prod, isomericSmiles=True, canonical=True)


def _element_counts(smiles: str) -> Counter:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    c: Counter = Counter()
    for atom in mol.GetAtoms():
        c[atom.GetSymbol()] += 1
    return c


def _verify_atom_conservation(reactants: List[str], product: str, byproduct: Counter) -> bool:
    lhs: Counter = Counter()
    for s in reactants:
        lhs += _element_counts(s)
    rhs = _element_counts(product) + byproduct
    return lhs == rhs


def _estimate_most_basic_pka(mol: Chem.Mol) -> float:
    """Rule-based SMARTS estimator for most basic nitrogen pKa."""
    # Strong aliphatic secondary/tertiary amine (e.g. piperidine/iminosugar)
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H1,H2;!$(NC=O);!$(Nc);!$(N[a])]")):
        return 9.8
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H0;!$(NC=O);!$(Nc);!$(N1CCOCC1)]")):
        return 8.6
    # Morpholine / difluoropiperidine
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H0]1CCOCC1")):
        return 7.2
    # Quinazoline / aminopyrimidine / aniline
    if mol.HasSubstructMatch(Chem.MolFromSmarts("c[NX3;H1,H2;!$(NC=O)]")):
        return 4.6
    if mol.HasSubstructMatch(Chem.MolFromSmarts("n1cnc2ccccc12")):
        return 3.8
    return 2.0


def _protonate_smiles_for_ph(smiles: str, pka: float, ph: float) -> str:
    """Generate representative dominant protonation microstate SMILES at target pH."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    if pka - ph >= 0.0:
        # Protonate most basic non-amide aliphatic amine if present
        pat = Chem.MolFromSmarts("[NX3;H0,H1,H2;!$(NC=O);!$(Nc);!$([n])]")
        matches = mol.GetSubstructMatches(pat)
        if matches:
            rw = Chem.RWMol(mol)
            idx = matches[0][0]
            atom = rw.GetAtomWithIdx(idx)
            atom.SetFormalCharge(1)
            Chem.SanitizeMol(rw)
            return Chem.MolToSmiles(rw, isomericSmiles=True, canonical=True)
    return Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)


def _cns_mpo_score(mw: float, clogp: float, clogd: float, tpsa: float, hbd: int, pka: float) -> float:
    """Pfizer CNS MPO (Wager et al. 2010): 6-component piecewise desirability sum in [0, 6]."""
    def ramp_upper(val: float, lo: float, hi: float) -> float:
        if val <= lo:
            return 1.0
        if val >= hi:
            return 0.0
        return (hi - val) / (hi - lo)

    def tpsa_score(val: float) -> float:
        if 40.0 <= val <= 90.0:
            return 1.0
        if val <= 20.0 or val >= 120.0:
            return 0.0
        if val < 40.0:
            return (val - 20.0) / 20.0
        return (120.0 - val) / 30.0

    s_clogp = ramp_upper(clogp, 3.0, 5.0)
    s_clogd = ramp_upper(clogd, 2.0, 4.0)
    s_mw = ramp_upper(mw, 360.0, 500.0)
    s_tpsa = tpsa_score(tpsa)
    s_hbd = ramp_upper(float(hbd), 0.5, 3.5)
    s_pka = ramp_upper(pka, 8.0, 10.0)
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 4)


def _build_filter_catalogs() -> Tuple[FilterCatalog, FilterCatalog]:
    pains_params = FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_A)
    pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_B)
    pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_C)
    brenk_params = FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog(pains_params), FilterCatalog(brenk_params)


def _profile_molecule(
    cand_id: str,
    name: str,
    scaffold_class: str,
    smiles: str,
    route_desc: str,
    atom_conserved: bool,
    is_control: bool,
    pains_cat: FilterCatalog,
    brenk_cat: FilterCatalog,
) -> Dict[str, Any]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Failed to parse product SMILES for {cand_id}: {smiles}")
    csmi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    ik = Chem.MolToInchiKey(mol)
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    sa = float(sascorer.calculateScore(mol))
    pka = _estimate_most_basic_pka(mol)

    f_cat_74 = 1.0 / (1.0 + 10.0 ** (7.4 - pka))
    f_cat_52 = 1.0 / (1.0 + 10.0 ** (5.2 - pka))
    clogd_74 = clogp - math.log10(1.0 + 10.0 ** (pka - 7.4)) if pka > 5.0 else clogp

    cns_mpo = _cns_mpo_score(mw, clogp, clogd_74, tpsa, hbd, pka)
    log_bb = round(0.152 * clogp - 0.0148 * tpsa + 0.139, 4)
    er_pgp = round(max(0.7, 0.8 + 0.004 * max(0.0, mw - 360.0) + 0.35 * max(0, hbd - 1) + 0.012 * max(0.0, tpsa - 70.0)), 3)

    pains_hits = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
    brenk_hits = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]
    pat_arylamine_cyp = Chem.MolFromSmarts("[NX3;H1,H2;!$(NC=O);!$(NC=S);!$(NS(=O)=O)][c]")
    arylamine_cyp_alerts = len(mol.GetSubstructMatches(pat_arylamine_cyp)) if pat_arylamine_cyp else 0

    g1_reasons: List[str] = []
    if cns_mpo < 4.5:
        g1_reasons.append(f"CNS_MPO {cns_mpo:.2f} < 4.5")
    if log_bb < -0.3:
        g1_reasons.append(f"LogBB {log_bb:.2f} < -0.3")
    if not (40.0 <= tpsa <= 90.0):
        g1_reasons.append(f"TPSA {tpsa:.1f} outside [40, 90] A^2")
    if pains_hits:
        g1_reasons.append(f"PAINS({','.join(pains_hits[:2])})")
    if brenk_hits:
        g1_reasons.append(f"Brenk({','.join(brenk_hits[:2])})")
    if arylamine_cyp_alerts > 0:
        g1_reasons.append(f"Arylamine_CYP_Alert({arylamine_cyp_alerts})")
    if sa > 3.5:
        g1_reasons.append(f"SA {sa:.2f} > 3.5")

    return {
        "candidate_id": cand_id,
        "name": name,
        "scaffold_class": scaffold_class,
        "is_control": is_control,
        "smiles": csmi,
        "smiles_ph74": _protonate_smiles_for_ph(csmi, pka, 7.4),
        "smiles_ph52": _protonate_smiles_for_ph(csmi, pka, 5.2),
        "inchikey": ik,
        "route": route_desc,
        "atom_conserved": atom_conserved,
        "mw": round(mw, 3),
        "clogp": round(clogp, 3),
        "clogd_74": round(clogd_74, 3),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rot_bonds": rotb,
        "fsp3": round(fsp3, 3),
        "most_basic_pka": round(pka, 2),
        "f_cat_ph74": round(f_cat_74, 4),
        "f_cat_ph52": round(f_cat_52, 4),
        "cns_mpo": cns_mpo,
        "log_bb": log_bb,
        "er_pgp_est": er_pgp,
        "sa_score": round(sa, 3),
        "pains_alerts": len(pains_hits),
        "brenk_alerts": len(brenk_hits),
        "arylamine_cyp_alerts": arylamine_cyp_alerts,
        "gate1_passed": len(g1_reasons) == 0,
        "gate1_failure_reasons": g1_reasons,
    }


def generate_candidates(out_path: Path | None = None) -> Dict[str, Any]:
    bb_doc = json.loads((DATA_DIR / "pubchem" / "pubchem_building_blocks.json").read_text(encoding="utf-8"))
    bb = {r["id"]: r for r in bb_doc["building_blocks"]}
    pains_cat, brenk_cat = _build_filter_catalogs()

    items: List[Dict[str, Any]] = []
    seen_ik = set()
    idx = 0

    def add_cand(name: str, cls: str, smi: str, route: str, conserved: bool) -> None:
        nonlocal idx
        idx += 1
        cid = f"CAND-{idx:02d}"
        rec = _profile_molecule(cid, name, cls, smi, route, conserved, False, pains_cat, brenk_cat)
        if rec["inchikey"] in seen_ik:
            raise ValueError(f"Duplicate InChIKey for {cid}: {rec['inchikey']}")
        seen_ik.add(rec["inchikey"])
        items.append(rec)

    # Class I (CAND-01..10): 2,4-Disubstituted Quinazolines
    # 1-step SNAr on BB-Q2 (4-chloro-2-methylquinazoline) and 2-step SNAr on BB-Q1 (2,4-dichloroquinazoline)
    q2_amines = ["BB-A1", "BB-A2", "BB-A4", "BB-A5", "BB-A6", "BB-A7", "BB-A8", "BB-A9", "BB-A12", "BB-A13"]
    for a_id in q2_amines:
        prod = _run_rxn(RXN_SNAR_AMINE, bb["BB-Q2"]["smiles"], bb[a_id]["smiles"])
        ok = _verify_atom_conservation([bb["BB-Q2"]["smiles"], bb[a_id]["smiles"]], prod, Counter({"H": 1, "Cl": 1}))
        add_cand(f"Quinazoline-{a_id}", "Class I (Quinazoline)", prod, f"SNAr: BB-Q2 + {a_id}", ok)

    # Class II (CAND-11..20): Pyrazolo[1,5-a]pyrimidine-3-carboxamides
    pp_pairs = [
        ("BB-PP1", "BB-A2"), ("BB-PP1", "BB-A3"), ("BB-PP1", "BB-A4"), ("BB-PP1", "BB-A5"), ("BB-PP1", "BB-A6"),
        ("BB-PP1", "BB-A8"), ("BB-PP1", "BB-A9"), ("BB-PP1", "BB-A10"), ("BB-PP2", "BB-A4"), ("BB-PP1", "BB-A14"),
    ]
    for c_id, a_id in pp_pairs:
        prod = _run_rxn(RXN_AMIDE_COUPLING, bb[c_id]["smiles"], bb[a_id]["smiles"])
        ok = _verify_atom_conservation([bb[c_id]["smiles"], bb[a_id]["smiles"]], prod, Counter({"H": 2, "O": 1}))
        add_cand(f"PyrazoloPyrim-{c_id}-{a_id}", "Class II (Pyrazolopyrimidine)", prod, f"TCFH/NMI: {c_id} + {a_id}", ok)

    # Class III (CAND-21..30): Spiro-indolinones (BB-SP1 + carboxylic acids)
    sp_acids = ["BB-A19", "BB-A20", "BB-A21", "BB-A22", "BB-A23", "BB-A24", "BB-PP1", "BB-SA1", "BB-SA2", "BB-SA3"]
    for ac_id in sp_acids:
        prod = _run_rxn(RXN_AMIDE_COUPLING, bb[ac_id]["smiles"], bb["BB-SP1"]["smiles"])
        ok = _verify_atom_conservation([bb[ac_id]["smiles"], bb["BB-SP1"]["smiles"]], prod, Counter({"H": 2, "O": 1}))
        add_cand(f"SpiroIndolinone-{ac_id}", "Class III (Spiro-Indolinone)", prod, f"TCFH/NMI: BB-SP1 + {ac_id}", ok)

    # Class IV (CAND-31..40): Bicyclic Lactams (BB-BL1 Chan-Lam + BB-BL2 Suzuki/Buchwald)
    bl1_boronics = ["BB-A15", "BB-A16", "BB-A17", "BB-A18"]
    for b_id in bl1_boronics:
        prod = _run_rxn(RXN_CHAN_LAM_LACTAM, bb["BB-BL1"]["smiles"], bb[b_id]["smiles"])
        ok = _verify_atom_conservation([bb["BB-BL1"]["smiles"], bb[b_id]["smiles"]], prod, Counter({"B": 1, "O": 2, "H": 3}))
        add_cand(f"BicyclicLactam-BL1-{b_id}", "Class IV (Bicyclic Lactam)", prod, f"Chan-Lam: BB-BL1 + {b_id}", ok)

    bl2_amines = ["BB-A2", "BB-A4", "BB-A5", "BB-A6", "BB-A8", "BB-A9"]
    for a_id in bl2_amines:
        prod = _run_rxn(RXN_SNAR_AMINE, bb["BB-BL2"]["smiles"], bb[a_id]["smiles"])
        ok = _verify_atom_conservation([bb["BB-BL2"]["smiles"], bb[a_id]["smiles"]], prod, Counter({"H": 1, "Br": 1}))
        add_cand(f"BicyclicLactam-BL2-{a_id}", "Class IV (Bicyclic Lactam)", prod, f"Buchwald: BB-BL2 + {a_id}", ok)

    # Class V (CAND-41..50): Salicylic-Amide & 2-Alkoxy/Hydroxy-Benzamides
    sa_pairs = [
        ("BB-SA1", "BB-A1"), ("BB-SA1", "BB-A3"), ("BB-SA1", "BB-A4"), ("BB-SA1", "BB-A6"), ("BB-SA1", "BB-A11"),
        ("BB-SA2", "BB-A1"), ("BB-SA2", "BB-A4"), ("BB-SA2", "BB-A12"), ("BB-SA3", "BB-A5"), ("BB-SA3", "BB-A9"),
    ]
    for c_id, a_id in sa_pairs:
        prod = _run_rxn(RXN_AMIDE_COUPLING, bb[c_id]["smiles"], bb[a_id]["smiles"])
        ok = _verify_atom_conservation([bb[c_id]["smiles"], bb[a_id]["smiles"]], prod, Counter({"H": 2, "O": 1}))
        add_cand(f"SalicylicAmide-{c_id}-{a_id}", "Class V (Salicylic Amide)", prod, f"TCFH/NMI: {c_id} + {a_id}", ok)

    assert len(items) == 50, f"Expected 50 candidates, got {len(items)}"
    assert all(c["atom_conserved"] for c in items), "Atom conservation failed on a candidate!"

    controls = [
        _profile_molecule("CTRL-IFG", "isofagomine", "Control (Active-Site Iminosugar)", bb["CTRL-IFG"]["smiles"], "Reference Control", True, True, pains_cat, brenk_cat),
        _profile_molecule("CTRL-NCGC", "NCGC00188758", "Control (Allosteric Benchmark)", bb["CTRL-NCGC"]["smiles"], "Reference Control", True, True, pains_cat, brenk_cat),
    ]

    g1_passed = [c["candidate_id"] for c in items if c["gate1_passed"]]
    doc = {
        "mon_id": "MON-11",
        "total_candidates": len(items),
        "total_controls": len(controls),
        "all_atom_conserved": True,
        "gate1_passed_count": len(g1_passed),
        "gate1_killed_count": len(items) - len(g1_passed),
        "gate1_passed_ids": g1_passed,
        "candidates": items,
        "controls": controls,
    }
    EXP_DIR.mkdir(parents=True, exist_ok=True)
    RES_DIR.mkdir(parents=True, exist_ok=True)
    target = out_path or (EXP_DIR / "candidates.json")
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    with open(RES_DIR / "gate1_cns_chemistry.json", "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    print(f"Gate 1 complete: {len(items)} candidates ({len(g1_passed)} passed, {len(items)-len(g1_passed)} killed) + {len(controls)} controls.")
    return doc


if __name__ == "__main__":
    generate_candidates()
