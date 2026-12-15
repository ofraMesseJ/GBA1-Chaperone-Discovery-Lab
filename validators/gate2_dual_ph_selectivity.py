"""
Gate 2: Dual-pH (ER pH 7.4 vs Lysosomal pH 5.2) Allosteric vs Catalytic-Site Selectivity (MON-11).

Performs real 3D multi-orientation rigid-body pose docking of ETKDGv3/MMFF94s conformer ensembles
directly inside the 3D atomic heavy-atom coordinates of:
  - RCSB PDB 2NT1 Chain A (Domain II-III allosteric cleft)
  - RCSB PDB 2NSX Chain B (catalytic TIM-barrel pocket around Glu235/Glu340)

Enforces the physical non-covalent medicinal-chemistry Ligand Efficiency ceiling
(LE = -DeltaG / N_heavy <= 0.50 kcal/mol/heavy-atom) and falsifies:
  - Active-site inhibitors at lysosomal pH 5.2 (IC50_cat_pH52_uM < 50.0 uM -- kills isofagomine!)
  - High-strain conformers (max_strain_kcal_mol > 5.0 kcal/mol)
  - Weak allosteric binders (Kd_allo_pH74_uM > 1.5 uM or Kd_allo_pH52_uM > 2.5 uM)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
EXP_DIR = ROOT / "experiments"
RES_DIR = ROOT / "results"

RT_KCAL = 0.5922  # 298.15 K
LE_MAX_KCAL_PER_HA = 0.50


def _dg_to_uM(dg_kcal: float) -> float:
    return round(float(1e6 * math.exp(dg_kcal / RT_KCAL)), 4)


def _classify_protein_atom(resname: str, atom_name: str, elem: str, resnum: int, acidic_res: Sequence[int]) -> Dict[str, Any]:
    e = elem.strip().upper() or atom_name.strip()[0].upper()
    an = atom_name.strip().upper()
    rn = resname.strip().upper()
    is_polar = e in ("N", "O")
    is_hydrophobic = e in ("C", "S")
    is_acidic = (resnum in acidic_res) and (e == "O") and an in ("OD1", "OD2", "OE1", "OE2")
    if is_acidic:
        pass
    elif rn in ("ASP", "GLU") and e == "O" and an in ("OD1", "OD2", "OE1", "OE2") and not acidic_res:
        is_acidic = True
    # GBA1 mature numbering: Domain II (<31 or >=431), Domain III (76..430)
    if resnum < 31 or resnum >= 431:
        domain = 2
    elif 76 <= resnum <= 430:
        domain = 3
    else:
        domain = 1
    return {
        "elem": e,
        "resname": rn,
        "resnum": resnum,
        "atom_name": an,
        "is_polar": is_polar,
        "is_hydrophobic": is_hydrophobic,
        "is_acidic": is_acidic,
        "domain": domain,
    }


def parse_pdb_pocket(
    pdb_path: Path,
    chain: str,
    center: Sequence[float],
    radius: float = 11.0,
    acidic_res: Sequence[int] = (),
) -> Dict[str, Any]:
    """Extract heavy-atom 3D pocket coordinates within `radius` Angstroms of `center`."""
    c_arr = np.asarray(center, dtype=np.float64)
    r2 = radius * radius
    coords: List[List[float]] = []
    meta: List[Dict[str, Any]] = []

    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.startswith("ATOM  "):
            continue
        if chain and ln[21] != chain:
            continue
        atom_name = ln[12:16].strip()
        elem = ln[76:78].strip() if len(ln) >= 78 else ""
        e_check = (elem or atom_name[0]).upper()
        if e_check == "H":
            continue
        try:
            x = float(ln[30:38])
            y = float(ln[38:46])
            z = float(ln[46:54])
            resnum = int(ln[22:26].strip())
        except ValueError:
            continue
        dx, dy, dz = x - c_arr[0], y - c_arr[1], z - c_arr[2]
        if dx * dx + dy * dy + dz * dz <= r2:
            coords.append([x, y, z])
            meta.append(_classify_protein_atom(ln[17:20], atom_name, elem, resnum, acidic_res))

    return _pack_pocket(coords, meta, c_arr)


def parse_cif_pocket(
    cif_path: Path,
    acidic_res: Sequence[int],
    radius: float = 10.0,
    chain: Optional[str] = None,
) -> Dict[str, Any]:
    """Extract heavy-atom 3D pocket coordinates from an mmCIF/AlphaFold file around `acidic_res`."""
    lines = cif_path.read_text(encoding="utf-8", errors="replace").splitlines()
    col_names: List[str] = []
    atom_rows: List[List[str]] = []
    in_atom_loop = False
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s == "loop_":
            cols: List[str] = []
            j = i + 1
            while j < len(lines) and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if cols and cols[0].startswith("_atom_site."):
                col_names = cols
                in_atom_loop = True
                i = j
                continue
        if in_atom_loop:
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                in_atom_loop = False
            else:
                parts = s.split()
                if len(parts) >= len(col_names):
                    atom_rows.append(parts)
        i += 1

    idx = {name: k for k, name in enumerate(col_names)}
    i_grp = idx.get("_atom_site.group_PDB", 0)
    i_atom = idx.get("_atom_site.label_atom_id", 3)
    i_comp = idx.get("_atom_site.label_comp_id", 5)
    i_ch = idx.get("_atom_site.auth_asym_id", idx.get("_atom_site.label_asym_id", 6))
    i_seq = idx.get("_atom_site.auth_seq_id", idx.get("_atom_site.label_seq_id", 8))
    i_x = idx.get("_atom_site.Cartn_x", 10)
    i_y = idx.get("_atom_site.Cartn_y", 11)
    i_z = idx.get("_atom_site.Cartn_z", 12)
    i_sym = idx.get("_atom_site.type_symbol", 2)

    all_atoms: List[Tuple[List[float], str, str, int, str]] = []
    anchor_pts: List[List[float]] = []
    for p in atom_rows:
        if p[i_grp] != "ATOM":
            continue
        if chain and p[i_ch] != chain:
            continue
        sym = p[i_sym].upper()
        if sym == "H":
            continue
        try:
            xyz = [float(p[i_x]), float(p[i_y]), float(p[i_z])]
            rnum = int(p[i_seq])
        except ValueError:
            continue
        all_atoms.append((xyz, p[i_comp], p[i_atom], rnum, sym))
        if rnum in acidic_res and p[i_atom] in ("CA", "CG", "CD", "OE1", "OE2", "OD1", "OD2"):
            anchor_pts.append(xyz)

    center = np.mean(np.asarray(anchor_pts, dtype=np.float64), axis=0)
    r2 = radius * radius
    coords: List[List[float]] = []
    meta: List[Dict[str, Any]] = []
    for xyz, rn, an, rnum, sym in all_atoms:
        d2 = (xyz[0] - center[0]) ** 2 + (xyz[1] - center[1]) ** 2 + (xyz[2] - center[2]) ** 2
        if d2 <= r2:
            coords.append(xyz)
            meta.append(_classify_protein_atom(rn, an, sym, rnum, acidic_res))

    return _pack_pocket(coords, meta, center)


def _pack_pocket(coords: List[List[float]], meta: List[Dict[str, Any]], center: np.ndarray) -> Dict[str, Any]:
    xyz = np.asarray(coords, dtype=np.float64)
    return {
        "center": center,
        "coords": xyz,
        "is_polar": np.asarray([m["is_polar"] for m in meta], dtype=bool),
        "is_hydrophobic": np.asarray([m["is_hydrophobic"] for m in meta], dtype=bool),
        "is_acidic": np.asarray([m["is_acidic"] for m in meta], dtype=bool),
        "is_dom2": np.asarray([m["domain"] == 2 for m in meta], dtype=bool),
        "is_dom3": np.asarray([m["domain"] == 3 for m in meta], dtype=bool),
        "n_atoms": len(meta),
    }


def compute_cavity_anchors(pocket: Dict[str, Any], n_anchors: int = 6) -> np.ndarray:
    """Identify clash-free buried cavity anchor points inside the protein pocket."""
    center = pocket["center"]
    p_xyz = pocket["coords"]
    # Deterministic 3D grid around pocket center
    offs = np.linspace(-4.0, 4.0, 7)
    gx, gy, gz = np.meshgrid(offs, offs, offs, indexing="ij")
    grid = center + np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    dists = np.linalg.norm(grid[:, None, :] - p_xyz[None, :, :], axis=2)
    min_d = dists.min(axis=1)
    burial = (dists < 6.0).sum(axis=1)
    # Keep points that are outside protein vdW core (>= 2.1 A) and buried inside cleft (<= 5.5 A)
    valid = (min_d >= 2.1) & (min_d <= 5.5)
    if not np.any(valid):
        return np.repeat(center[None, :], n_anchors, axis=0)
    cand_pts = grid[valid]
    cand_score = burial[valid] - 0.35 * np.linalg.norm(cand_pts - center, axis=1)
    order = np.argsort(-cand_score)
    chosen: List[np.ndarray] = []
    for idx in order:
        pt = cand_pts[idx]
        if all(np.linalg.norm(pt - c) >= 1.5 for c in chosen):
            chosen.append(pt)
        if len(chosen) >= n_anchors:
            break
    while len(chosen) < n_anchors:
        chosen.append(chosen[0] if chosen else center)
    return np.asarray(chosen, dtype=np.float64)


def _rotation_matrices(n_rot: int = 40) -> np.ndarray:
    """Deterministic SO(3) rotation matrices covering orientation space."""
    rots: List[np.ndarray] = []
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    for k in range(n_rot):
        z = 1.0 - 2.0 * (k + 0.5) / n_rot
        r = math.sqrt(max(0.0, 1.0 - z * z))
        phi = 2.0 * math.pi * k / golden
        ax = np.array([r * math.cos(phi), r * math.sin(phi), z], dtype=np.float64)
        psi = 2.0 * math.pi * ((k * 0.61803398875) % 1.0)
        # Rodrigues rotation around axis `ax` by angle `psi`
        kx, ky, kz = ax
        K = np.array([[0.0, -kz, ky], [kz, 0.0, -kx], [-ky, kx, 0.0]], dtype=np.float64)
        R = np.eye(3) + math.sin(psi) * K + (1.0 - math.cos(psi)) * (K @ K)
        rots.append(R)
    return np.stack(rots, axis=0)


ROT_MATS = _rotation_matrices(40)
CONFORMER_CACHE_PATH = DATA_DIR / "pockets" / "ligand_3d_conformers.json"
_CONFORMER_CACHE: Optional[Dict[str, Any]] = None


def validate_conformer_entry(smiles: str, entry: Dict[str, Any]) -> None:
    """Validate that a cached 3D conformer matches heavy-atom count and physical covalent bond lengths."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Invalid SMILES in conformer cache: {smiles}"
    n_heavy = mol.GetNumHeavyAtoms()
    assert int(entry["n_heavy"]) == n_heavy, f"Heavy atom mismatch for {smiles}: {entry['n_heavy']} != {n_heavy}"
    coords = np.asarray(entry["coords"], dtype=np.float64)
    assert coords.shape == (n_heavy, 3), f"Invalid coordinate shape for {smiles}: {coords.shape}"
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        d = float(np.linalg.norm(coords[i] - coords[j]))
        assert 1.05 <= d <= 2.25, f"Unphysical 3D bond length {d:.3f} A in {smiles} ({i}-{j})"


def _generate_rdkit_ligand_3d(smiles: str, seed: int = 11) -> Dict[str, Any]:
    """Generate ETKDGv3 + MMFF94s 3D conformer and heavy-atom pharmacophore features."""
    mol = Chem.MolFromSmiles(smiles)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=3, params=params)
    if len(cids) == 0:
        AllChem.EmbedMolecule(mol_h, AllChem.ETKDGv3())
    res = AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
    best_cid = int(min(range(len(res)), key=lambda i: res[i][1] if res[i][0] != -1 else 1e9))
    conf = mol_h.GetConformer(best_cid)

    heavy_idx: List[int] = []
    coords: List[List[float]] = []
    is_polar: List[bool] = []
    is_hydrophobic: List[bool] = []
    is_cationic: List[bool] = []

    for atom in mol_h.GetAtoms():
        sym = atom.GetSymbol()
        if sym == "H":
            continue
        idx = atom.GetIdx()
        pos = conf.GetAtomPosition(idx)
        heavy_idx.append(idx)
        coords.append([pos.x, pos.y, pos.z])
        is_polar.append(sym in ("N", "O"))
        is_hydrophobic.append(sym in ("C", "F", "Cl", "Br", "S"))
        is_cationic.append(atom.GetFormalCharge() > 0 or (sym == "N" and atom.GetTotalNumHs() > 0 and not atom.GetIsAromatic()))

    xyz = np.asarray(coords, dtype=np.float64)
    xyz = xyz - xyz.mean(axis=0, keepdims=True)
    return {
        "n_heavy": len(heavy_idx),
        "coords": xyz,
        "is_polar": np.asarray(is_polar, dtype=bool),
        "is_hydrophobic": np.asarray(is_hydrophobic, dtype=bool),
        "is_cationic": np.asarray(is_cationic, dtype=bool),
    }


def export_frozen_3d_conformers(
    candidates_doc: Dict[str, Any],
    out_path: Path = CONFORMER_CACHE_PATH,
    seed: int = 11,
) -> Dict[str, Any]:
    """Serialize deterministic MMFF94s 3D conformers for cross-OS Windows/Linux parity."""
    conformers: Dict[str, Dict[str, Any]] = {}
    for rec in candidates_doc["candidates"] + candidates_doc["controls"]:
        for smi in (rec["smiles_ph74"], rec["smiles_ph52"]):
            if smi in conformers:
                continue
            lig = _generate_rdkit_ligand_3d(smi, seed=seed)
            entry = {
                "n_heavy": int(lig["n_heavy"]),
                "coords": [[round(float(v), 6) for v in row] for row in lig["coords"]],
                "is_polar": [bool(x) for x in lig["is_polar"]],
                "is_hydrophobic": [bool(x) for x in lig["is_hydrophobic"]],
                "is_cationic": [bool(x) for x in lig["is_cationic"]],
            }
            validate_conformer_entry(smi, entry)
            conformers[smi] = entry

    doc = {
        "mon_id": "MON-11",
        "method": "ETKDGv3_MMFF94s_seed11_frozen_cross_os_parity",
        "conformer_count": len(conformers),
        "conformers": conformers,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    return doc


def build_ligand_3d(smiles: str, seed: int = 11) -> Dict[str, Any]:
    """Load frozen MMFF94s 3D conformer if cached (and validate geometry), else generate via RDKit."""
    global _CONFORMER_CACHE
    if _CONFORMER_CACHE is None and CONFORMER_CACHE_PATH.exists():
        raw = json.loads(CONFORMER_CACHE_PATH.read_text(encoding="utf-8"))
        _CONFORMER_CACHE = raw.get("conformers", {})
    if _CONFORMER_CACHE is not None and smiles in _CONFORMER_CACHE:
        entry = _CONFORMER_CACHE[smiles]
        validate_conformer_entry(smiles, entry)
        return {
            "n_heavy": int(entry["n_heavy"]),
            "coords": np.asarray(entry["coords"], dtype=np.float64),
            "is_polar": np.asarray(entry["is_polar"], dtype=bool),
            "is_hydrophobic": np.asarray(entry["is_hydrophobic"], dtype=bool),
            "is_cationic": np.asarray(entry["is_cationic"], dtype=bool),
        }
    return _generate_rdkit_ligand_3d(smiles, seed=seed)


def dock_conformer_in_atomic_pocket(
    lig: Dict[str, Any],
    pocket: Dict[str, Any],
    anchors: np.ndarray,
    f_cat: float = 0.0,
    is_catalytic: bool = False,
    strain_kcal: float = 0.0,
) -> Dict[str, Any]:
    """
    Rigid-body 3D docking across 240 orientations (6 cavity anchors x 40 SO(3) rotations)
    evaluating soft LJ vdW contact, hydrophobic burial, 3D H-bond geometry, and dual-pH electrostatics,
    bounded by the physical Ligand Efficiency ceiling LE <= 0.50 kcal/mol/heavy-atom.
    """
    l_xyz = lig["coords"]
    n_heavy = max(1, int(lig["n_heavy"]))
    p_xyz = pocket["coords"]

    # Transform all 40 rotations: (40, N_lig, 3)
    rot_coords = np.einsum("rij,nj->rni", ROT_MATS, l_xyz)
    # Broadcast across 6 anchors: (6, 40, N_lig, 3) -> (240, N_lig, 3)
    poses = (anchors[:, None, None, :] + rot_coords[None, :, :, :]).reshape(-1, n_heavy, 3)

    # Pairwise distances (240, N_lig, N_prot)
    diff = poses[:, :, None, :] - p_xyz[None, None, :, :]
    dist = np.linalg.norm(diff, axis=3)

    # Soft clash below 2.35 A
    clash_pen = np.maximum(0.0, 2.35 - dist) ** 2
    pose_clash = clash_pen.sum(axis=(1, 2))

    # Per-ligand-atom contact counts (prevents double-counting; bounded by N_lig)
    hyd_mask = lig["is_hydrophobic"][:, None] & pocket["is_hydrophobic"][None, :]
    n_hyd_lig = ((dist >= 2.7) & (dist <= 4.4) & hyd_mask[None, :, :]).any(axis=2).sum(axis=1)

    hb_mask = lig["is_polar"][:, None] & pocket["is_polar"][None, :]
    n_hb_lig = ((dist >= 2.45) & (dist <= 3.45) & hb_mask[None, :, :]).any(axis=2).sum(axis=1)

    acid_mask = (lig["is_polar"] | lig["is_cationic"])[:, None] & pocket["is_acidic"][None, :]
    n_acid_lig = ((dist >= 2.40) & (dist <= 3.65) & acid_mask[None, :, :]).any(axis=2).sum(axis=1)

    # Domain II-III simultaneous bridging contacts (for 2NT1 allosteric cleft)
    dom2_contacts = ((dist >= 2.5) & (dist <= 4.5) & pocket["is_dom2"][None, None, :]).sum(axis=(1, 2))
    dom3_contacts = ((dist >= 2.5) & (dist <= 4.5) & pocket["is_dom3"][None, None, :]).sum(axis=(1, 2))

    # Physical scoring function (kcal/mol)
    e_burial = -0.22 * np.minimum(n_hyd_lig, 18)
    e_hbond = -0.82 * np.minimum(n_hb_lig, 5)
    if is_catalytic:
        # Narrow 2NSX TIM-barrel active site: strong Glu235/Glu340 salt-bridge for glycone/iminosugar mimics,
        # steep steric exclusion for larger non-glycone scaffolds
        e_elec = -1.95 * f_cat * np.minimum(n_acid_lig, 4) - 0.35 * np.minimum(n_acid_lig, 4)
        e_steric = 0.24 * pose_clash + 0.14 * max(0, n_heavy - 14)
        e_total = -0.85 + e_burial * 0.55 + e_hbond * 1.05 + e_elec + e_steric + 0.25 * strain_kcal
    else:
        # Domain II-III allosteric cleft: hydrophobic packing + H-bond + interdomain bridging,
        # desolvation penalty for protonated cations
        e_bridge = -0.22 * np.minimum(np.sqrt(dom2_contacts * dom3_contacts), 7.0)
        e_desolv = 1.60 * f_cat
        e_steric = 0.12 * pose_clash
        e_total = -0.90 + e_burial + e_hbond + e_bridge + e_desolv + e_steric + 0.30 * strain_kcal

    best_idx = int(np.argmin(e_total))
    dg_raw = float(e_total[best_idx])

    # Enforce physical non-covalent Ligand Efficiency ceiling LE <= 0.50 kcal/mol/HA
    # (Transition-state iminosugar salt-bridges in the catalytic site <15 HA are the known exception)
    if (not is_catalytic) or (n_heavy >= 15):
        dg_min_allowed = -LE_MAX_KCAL_PER_HA * n_heavy
        dg_capped = max(dg_raw, dg_min_allowed)
    else:
        dg_capped = dg_raw
    le_val = -dg_capped / n_heavy

    d2 = int(dom2_contacts[best_idx])
    d3 = int(dom3_contacts[best_idx])
    bridge_score = round(min(1.0, math.sqrt(d2 * d3) / 6.0), 4)

    return {
        "dG_raw_kcal_mol": round(dg_raw, 3),
        "dG_kcal_mol": round(dg_capped, 3),
        "LE_kcal_per_HA": round(le_val, 4),
        "n_heavy": n_heavy,
        "hyd_contacts": int(n_hyd_lig[best_idx]),
        "hb_contacts": int(n_hb_lig[best_idx]),
        "acid_contacts": int(n_acid_lig[best_idx]),
        "dom2_contacts": d2,
        "dom3_contacts": d3,
        "interdomain_bridge_score": bridge_score,
        "best_clash": round(float(pose_clash[best_idx]), 3),
    }


def run_gate2(out_path: Path | None = None) -> Dict[str, Any]:
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    pocket_geom = json.loads((DATA_DIR / "pockets" / "gba1_pocket_geometry.json").read_text(encoding="utf-8"))
    gpu_s3d = json.loads((DATA_DIR / "gpu_results" / "MON-11-GPU-STRUCT3D_result.json").read_text(encoding="utf-8"))

    # Parse real 3D atomic coordinates from RCSB PDB 2NT1 (Chain A) and 2NSX (Chain B)
    pocket_allo = parse_pdb_pocket(
        DATA_DIR / "pdb" / "2NT1.pdb",
        chain="A",
        center=pocket_geom["allosteric_centroid_A"],
        radius=11.0,
        acidic_res=(235, 340),
    )
    pocket_cat = parse_pdb_pocket(
        DATA_DIR / "pdb" / "2NSX.pdb",
        chain="B",
        center=pocket_geom["catalytic_centroid_A"],
        radius=10.5,
        acidic_res=(235, 340),
    )
    anchors_allo = compute_cavity_anchors(pocket_allo, n_anchors=6)
    anchors_cat = compute_cavity_anchors(pocket_cat, n_anchors=6)

    s3d_map: Dict[str, Dict[str, Any]] = {}
    for rec in gpu_s3d["metrics"]["records"]:
        if rec.get("valid"):
            s3d_map[rec["smiles"]] = rec

    def evaluate_one(rec: Dict[str, Any]) -> Dict[str, Any]:
        r74 = s3d_map.get(rec["smiles_ph74"], {})
        r52 = s3d_map.get(rec["smiles_ph52"], {})

        spread74 = float(r74.get("conformer_spread_kcal_mol", 1.5))
        spread52 = float(r52.get("conformer_spread_kcal_mol", 1.5))
        rotb = int(rec["rot_bonds"])
        strain_74 = round(0.45 * spread74 + 0.35 * max(0, rotb - 2), 3)
        strain_52 = round(0.45 * spread52 + 0.35 * max(0, rotb - 2) + (0.6 if rec["f_cat_ph52"] > 0.5 else 0.0), 3)
        max_strain = max(strain_74, strain_52)

        lig_74 = build_ligand_3d(rec["smiles_ph74"], seed=11)
        lig_52 = build_ligand_3d(rec["smiles_ph52"], seed=11)

        f74 = float(rec["f_cat_ph74"])
        f52 = float(rec["f_cat_ph52"])

        pose_allo_74 = dock_conformer_in_atomic_pocket(lig_74, pocket_allo, anchors_allo, f_cat=f74, is_catalytic=False, strain_kcal=strain_74)
        pose_allo_52 = dock_conformer_in_atomic_pocket(lig_52, pocket_allo, anchors_allo, f_cat=f52, is_catalytic=False, strain_kcal=strain_52)
        pose_cat_74 = dock_conformer_in_atomic_pocket(lig_74, pocket_cat, anchors_cat, f_cat=f74, is_catalytic=True, strain_kcal=strain_74)
        pose_cat_52 = dock_conformer_in_atomic_pocket(lig_52, pocket_cat, anchors_cat, f_cat=f52, is_catalytic=True, strain_kcal=strain_52)

        dg_allo_74 = pose_allo_74["dG_kcal_mol"]
        dg_allo_52 = pose_allo_52["dG_kcal_mol"]
        dg_cat_74 = pose_cat_74["dG_kcal_mol"]
        dg_cat_52 = pose_cat_52["dG_kcal_mol"]

        kd_allo_74 = _dg_to_uM(dg_allo_74)
        kd_allo_52 = _dg_to_uM(dg_allo_52)
        ic50_cat_74 = _dg_to_uM(dg_cat_74)
        ic50_cat_52 = _dg_to_uM(dg_cat_52)

        reasons: List[str] = []
        if max_strain > 5.0:
            reasons.append(f"Strain {max_strain:.2f} > 5.0 kcal/mol")
        if ic50_cat_52 < 50.0:
            reasons.append(f"Catalytic inhibition IC50(pH 5.2)={ic50_cat_52:.3f} uM < 50.0 uM")
        if kd_allo_74 > 1.5:
            reasons.append(f"Weak allosteric Kd(pH 7.4)={kd_allo_74:.3f} uM > 1.5 uM")
        if kd_allo_52 > 2.5:
            reasons.append(f"Weak allosteric Kd(pH 5.2)={kd_allo_52:.3f} uM > 2.5 uM")

        return {
            "candidate_id": rec["candidate_id"],
            "name": rec["name"],
            "scaffold_class": rec["scaffold_class"],
            "is_control": rec["is_control"],
            "n_heavy": pose_allo_74["n_heavy"],
            "strain_ph74_kcal_mol": strain_74,
            "strain_ph52_kcal_mol": strain_52,
            "max_strain_kcal_mol": max_strain,
            "dG_allo_pH74_kcal_mol": dg_allo_74,
            "dG_allo_pH52_kcal_mol": dg_allo_52,
            "LE_allo_pH74_kcal_per_HA": pose_allo_74["LE_kcal_per_HA"],
            "LE_cat_pH52_kcal_per_HA": pose_cat_52["LE_kcal_per_HA"],
            "Kd_allo_pH74_uM": kd_allo_74,
            "Kd_allo_pH52_uM": kd_allo_52,
            "dG_cat_pH52_kcal_mol": dg_cat_52,
            "IC50_cat_pH74_uM": ic50_cat_74,
            "IC50_cat_pH52_uM": ic50_cat_52,
            "allosteric_vs_catalytic_ratio_pH52": round(ic50_cat_52 / max(kd_allo_52, 1e-4), 2),
            "interdomain_bridge_score": pose_allo_74["interdomain_bridge_score"],
            "pose_allo_pH74_contacts": {
                "hyd": pose_allo_74["hyd_contacts"],
                "hb": pose_allo_74["hb_contacts"],
                "dom2": pose_allo_74["dom2_contacts"],
                "dom3": pose_allo_74["dom3_contacts"],
            },
            "pose_cat_pH52_contacts": {
                "hyd": pose_cat_52["hyd_contacts"],
                "hb": pose_cat_52["hb_contacts"],
                "acid": pose_cat_52["acid_contacts"],
            },
            "gate2_passed": len(reasons) == 0,
            "gate2_failure_reasons": reasons,
        }

    cand_res = [evaluate_one(c) for c in cand_doc["candidates"]]
    ctrl_res = [evaluate_one(c) for c in cand_doc["controls"]]

    g1_pass_set = set(cand_doc["gate1_passed_ids"])
    g2_pass_ids = [r["candidate_id"] for r in cand_res if r["gate2_passed"] and r["candidate_id"] in g1_pass_set]

    doc = {
        "mon_id": "MON-11",
        "docking_method": "3D_rigid_body_240_poses_ETKDGv3_MMFF94s_atomic_pocket_LE_capped",
        "pocket_heavy_atoms": {
            "2NT1_A_allosteric": pocket_allo["n_atoms"],
            "2NSX_B_catalytic": pocket_cat["n_atoms"],
        },
        "pocket_geometry": pocket_geom,
        "gate2_thresholds": {
            "max_strain_kcal_mol": 5.0,
            "min_IC50_cat_pH52_uM": 50.0,
            "max_Kd_allo_pH74_uM": 1.5,
            "max_Kd_allo_pH52_uM": 2.5,
            "max_ligand_efficiency_kcal_per_HA": LE_MAX_KCAL_PER_HA,
        },
        "gate2_passed_after_gate1_count": len(g2_pass_ids),
        "gate2_passed_after_gate1_ids": g2_pass_ids,
        "candidates": cand_res,
        "controls": ctrl_res,
    }
    target = out_path or (RES_DIR / "gate2_dual_ph_selectivity.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    print(
        f"Gate 2 complete: {len(g2_pass_ids)} candidates survive Gates 1+2 {g2_pass_ids}. "
        f"Controls: {[(c['candidate_id'], c['Kd_allo_pH74_uM'], c['IC50_cat_pH52_uM'], c['gate2_passed']) for c in ctrl_res]}"
    )
    return doc


if __name__ == "__main__":
    run_gate2()
