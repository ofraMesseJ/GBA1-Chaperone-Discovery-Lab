"""
Live Multi-Database Human GBA1 Stack Harvester for GBA1-Chaperone-Discovery-Lab (MON-11).

Fetches and SHA-256-hashes real public human datasets using Antigravity Science Skill CLIs:
  1. UniProtKB (P04062 GBA1, Q9HCG7 GBA2, Q9H227 GBA3, P10253 GAA, P16278 GLB1)
  2. RCSB PDB (2NSX GBA1+isofagomine, 2NT1 GBA1 neutral pH, 3GXI GBA1, 5NN8 GAA, 3THC GLB1)
  3. AlphaFold DB (AF-P04062-F1, AF-Q9HCG7-F1, AF-Q9H227-F1)
  4. ClinVar (pathogenic GBA1 N370S/Asn409Ser & L444P/Leu483Pro variants with GRCh38 coords)
  5. GTEx v10 (54-tissue median TPM expression for GBA1/GBA2/GBA3/GAA/GLB1)
  6. ChEMBL (human GBA1 & off-target glycosidase bioactivities + known GBA1 ligand SMILES)
  7. PubChem (commercial building blocks + controls isofagomine & NCGC00188758)
  8. Europe PMC (open-access literature on GBA1 allosteric pharmacological chaperones)

When SKIP_LIVE_API=1, verifies cached data SHA-256 hashes against data/data_manifest.json
with zero external HTTP requests.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

PLUGINS_DIR = Path.home() / ".gemini" / "config" / "plugins"
SCRIPTS = {
    "uniprot": PLUGINS_DIR / "structural-biology/skills/uniprot_database/scripts/uniprot_tools.py",
    "af_fetch": PLUGINS_DIR / "structural-biology/skills/alphafold_database_fetch_and_analyze/scripts/fetch_structure.py",
    "af_plddt": PLUGINS_DIR / "structural-biology/skills/alphafold_database_fetch_and_analyze/scripts/analyze_plddt.py",
    "af_pae": PLUGINS_DIR / "structural-biology/skills/alphafold_database_fetch_and_analyze/scripts/analyze_pae.py",
    "pdb_dl": PLUGINS_DIR / "structural-biology/skills/pdb_database/scripts/download_coordinate_files.py",
    "pdb_meta": PLUGINS_DIR / "structural-biology/skills/pdb_database/scripts/fetch_pdb_metadata.py",
    "clinvar": PLUGINS_DIR / "genomics/skills/clinvar_database/scripts/clinvar_api.py",
    "chembl": PLUGINS_DIR / "chemistry/skills/chembl_database/scripts/chembl_api.py",
    "pubchem": PLUGINS_DIR / "chemistry/skills/pubchem_database/scripts/pubchem_api.py",
    "gtex": PLUGINS_DIR / "genomics/skills/gtex_database/scripts/gtex_cli.py",
    "europepmc": PLUGINS_DIR / "scientific-literature/skills/literature_search_europepmc/scripts/europepmc_api.py",
}

TARGETS = [
    {"symbol": "GBA1", "gtex_symbol": "GBA", "uniprot": "P04062", "ensembl": "ENSG00000177628", "role": "primary_target"},
    {"symbol": "GBA2", "uniprot": "Q9HCG7", "ensembl": "ENSG00000070610", "role": "offtarget_cytosolic_glycosidase"},
    {"symbol": "GBA3", "uniprot": "Q9H227", "ensembl": "ENSG00000109701", "role": "offtarget_cytosolic_glycosidase"},
    {"symbol": "GAA", "uniprot": "P10253", "ensembl": "ENSG00000171298", "role": "offtarget_lysosomal_glucosidase"},
    {"symbol": "GLB1", "uniprot": "P16278", "ensembl": "ENSG00000170266", "role": "offtarget_lysosomal_galactosidase"},
]

PDB_STRUCTURES = [
    {"name": "GBA1_IFM_acidic", "pdb_id": "2NSX", "target": "GBA1", "role": "catalytic_active_site_ref"},
    {"name": "GBA1_neutral_ER", "pdb_id": "2NT1", "target": "GBA1", "role": "neutral_pH_allosteric_ref"},
    {"name": "GBA1_N370S_ref", "pdb_id": "3GXI", "target": "GBA1", "role": "mutant_N370S_structural_ref"},
    {"name": "GAA_human", "pdb_id": "5NN8", "target": "GAA", "role": "offtarget_GAA_ref"},
    {"name": "GLB1_human", "pdb_id": "3THC", "target": "GLB1", "role": "offtarget_GLB1_ref"},
]

KNOWN_CONTROLS = [
    {"id": "CTRL-IFG", "name": "isofagomine", "role": "active_site_control"},
    {"id": "CTRL-NCGC", "name": "NCGC00188758", "smiles": "Cc1cc(C)n2ncc(C(=O)Nc3ccc(C#C)cc3)c2n1", "role": "allosteric_literature_benchmark"},
]

# Commercial building blocks for 5 non-iminosugar allosteric scaffold classes
BUILDING_BLOCKS = [
    # Cores (5)
    {"id": "BB-Q1", "name": "2,4-dichloroquinazoline", "role": "quinazoline_core"},
    {"id": "BB-Q2", "name": "4-chloro-2-methylquinazoline", "role": "quinazoline_core"},
    {"id": "BB-PP1", "name": "pyrazolo[1,5-a]pyrimidine-3-carboxylic acid", "role": "pyrazolopyrimidine_core"},
    {"id": "BB-PP2", "name": "5-methylpyrazolo[1,5-a]pyrimidine-3-carboxylic acid", "role": "pyrazolopyrimidine_core"},
    {"id": "BB-SP1", "name": "spiro[indoline-3,4'-piperidin]-2-one", "role": "spiro_indolinone_core"},
    {"id": "BB-BL1", "name": "3,4-dihydroisoquinolin-1(2H)-one", "role": "bicyclic_lactam_core"},
    {"id": "BB-BL2", "name": "5-bromoisoindolin-1-one", "role": "bicyclic_lactam_core"},
    {"id": "BB-SA1", "name": "2-methoxybenzoic acid", "role": "salicylic_amide_core"},
    {"id": "BB-SA2", "name": "2-hydroxybenzoic acid", "role": "salicylic_amide_core"},
    {"id": "BB-SA3", "name": "5-fluoro-2-methoxybenzoic acid", "role": "salicylic_amide_core"},
    # Amines / Linkers / Caps (15)
    {"id": "BB-A1", "name": "4-(trifluoromethyl)aniline", "role": "lipophilic_cap"},
    {"id": "BB-A2", "name": "4-fluoroaniline", "role": "fluoroaryl_cap"},
    {"id": "BB-A3", "name": "3-chloro-4-fluoroaniline", "role": "haloaryl_cap"},
    {"id": "BB-A4", "name": "bicyclo[1.1.1]pentan-1-amine", "role": "sp3_bridge_cap"},
    {"id": "BB-A5", "name": "3,3-difluorocyclobutan-1-amine", "role": "sp3_fluoro_cap"},
    {"id": "BB-A6", "name": "1-(trifluoromethyl)cyclopropan-1-amine", "role": "sp3_cf3_cap"},
    {"id": "BB-A7", "name": "2-methoxyethan-1-amine", "role": "polar_alkyl_cap"},
    {"id": "BB-A8", "name": "morpholine", "role": "alicyclic_amine"},
    {"id": "BB-A9", "name": "4,4-difluoropiperidine", "role": "fluoropiperidine"},
    {"id": "BB-A10", "name": "2-oxa-6-azaspiro[3.3]heptane", "role": "spiro_oxetane_amine"},
    {"id": "BB-A11", "name": "4-aminophenol", "role": "phenolic_amine"},
    {"id": "BB-A12", "name": "3,4-dimethoxyaniline", "role": "electron_rich_aniline"},
    {"id": "BB-A13", "name": "4-nitroaniline", "role": "alert_nitro_aniline"},
    {"id": "BB-A14", "name": "prop-2-yn-1-amine", "role": "alert_alkyne_amine"},
    {"id": "BB-A15", "name": "4-chlorophenylboronic acid", "role": "suzuki_cap"},
    {"id": "BB-A16", "name": "4-fluorophenylboronic acid", "role": "suzuki_cap"},
    {"id": "BB-A17", "name": "3-(trifluoromethyl)phenylboronic acid", "role": "suzuki_cap"},
    {"id": "BB-A18", "name": "4-(methylsulfonyl)phenylboronic acid", "role": "suzuki_polar_cap"},
    {"id": "BB-A19", "name": "benzoic acid", "role": "acyl_cap"},
    {"id": "BB-A20", "name": "4-fluorobenzoic acid", "role": "acyl_cap"},
    {"id": "BB-A21", "name": "3-(trifluoromethyl)benzoic acid", "role": "acyl_cap"},
    {"id": "BB-A22", "name": "3,4-dihydroxybenzoic acid", "role": "alert_catechol_acid"},
    {"id": "BB-A23", "name": "1-methyl-1H-pyrazole-4-carboxylic acid", "role": "heteroaryl_acid"},
    {"id": "BB-A24", "name": "5-methylisoxazole-3-carboxylic acid", "role": "heteroaryl_acid"},
]


def _uv_bin() -> str:
    uv_exe = shutil.which("uv")
    if uv_exe:
        return uv_exe
    for cand in (
        Path.home() / ".local" / "bin" / "uv.exe",
        ROOT.parent / ".venv" / "Scripts" / "uv.exe",
    ):
        if cand.exists():
            return str(cand)
    raise RuntimeError("uv executable not found on PATH")


def _run_uv(script: Path, args: List[str], capture_stdout: bool = False) -> str:
    cmd = [_uv_bin(), "run", str(script)] + args
    env = os.environ.copy()
    env["PATH"] = f"{Path.home() / '.local' / 'bin'};" + env.get("PATH", "")
    env.setdefault("POLITE_HTTP_USER_AGENT", "ofraMesseJ-GBA1ChaperoneLab/1.0 (https://oframessej.com)")
    res = subprocess.run(cmd, cwd=str(ROOT.parent), env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout[:800]}\nSTDERR:\n{res.stderr[:800]}"
        )
    return res.stdout if capture_stdout else ""


def _write_lf_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text.replace("\r\n", "\n"))


def _write_lf_json(path: Path, obj: Any) -> None:
    _write_lf_text(path, json.dumps(obj, indent=2, ensure_ascii=False) + "\n")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _extract_pdb_pocket_geometry(pdb_2nsx: Path, pdb_2nt1: Path) -> Dict[str, Any]:
    """Extract real 3D catalytic TIM-barrel and Domain II-III allosteric pocket centroids from RCSB PDB."""
    def parse_ca_and_lig(pdb_path: Path, chain: str = "A"):
        ca: Dict[int, List[float]] = {}
        ifm_pts: List[List[float]] = []
        for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA" and ln[21] == chain:
                try:
                    rnum = int(ln[22:26].strip())
                    if rnum not in ca:
                        ca[rnum] = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
                except ValueError:
                    pass
            elif ln.startswith("HETATM") and ln[17:20].strip() == "IFM" and ln[21] == chain:
                try:
                    ifm_pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                except ValueError:
                    pass
        return ca, ifm_pts

    ca_2nsx, ifm_pts = parse_ca_and_lig(pdb_2nsx, chain="B")
    ca_2nt1, _ = parse_ca_and_lig(pdb_2nt1, chain="A")

    cat_res = [127, 179, 234, 235, 313, 340, 381, 396]
    allo_res = [316, 317, 359, 370, 402, 444, 467, 487]

    def centroid(pts: List[List[float]]) -> List[float]:
        n = max(1, len(pts))
        return [round(sum(p[i] for p in pts) / n, 3) for i in range(3)]

    cat_pts = ifm_pts if ifm_pts else [ca_2nsx[r] for r in cat_res if r in ca_2nsx]
    allo_pts = [ca_2nt1[r] for r in allo_res if r in ca_2nt1]
    allo_pts_2nsx = [ca_2nsx[r] for r in allo_res if r in ca_2nsx]
    cat_c = centroid(cat_pts)
    allo_c = centroid(allo_pts)
    allo_c_2nsx = centroid(allo_pts_2nsx) if allo_pts_2nsx else allo_c
    dist = math.sqrt(sum((cat_c[i] - allo_c_2nsx[i]) ** 2 for i in range(3)))

    return {
        "catalytic_pdb": "2NSX",
        "catalytic_chain": "B",
        "allosteric_pdb": "2NT1",
        "allosteric_chain": "A",
        "catalytic_residues_mature": cat_res,
        "allosteric_residues_mature": allo_res,
        "catalytic_centroid_A": cat_c,
        "allosteric_centroid_A": allo_c,
        "inter_pocket_distance_A": round(dist, 3),
        "n370_ca_2nt1_A": ca_2nt1.get(370),
        "l444_ca_2nt1_A": ca_2nt1.get(444),
    }


def _extract_clinvar_variants(force: bool = False) -> Dict[str, Any]:
    """Query ClinVar for pathogenic GBA1 N370S (Asn409Ser) & L444P (Leu483Pro) with GRCh38 coords."""
    out_file = DATA_DIR / "clinvar" / "gba1_pathogenic_variants.json"
    if not force and out_file.exists():
        existing = json.loads(out_file.read_text(encoding="utf-8"))
        titles = " ".join(str(v.get("title", "")) for v in existing.get("variants", []))
        if len(existing.get("variants", [])) >= 2 and "Asn409Ser" in titles and "Leu483Pro" in titles:
            return existing

    queries = {
        "N370S": 'GBA1[gene] AND "c.1226A>G"',
        "L444P": 'GBA1[gene] AND "c.1448T>C"',
    }
    records: List[Dict[str, Any]] = []
    for label, q in queries.items():
        s_file = DATA_DIR / "clinvar" / f"search_{label}.json"
        _run_uv(SCRIPTS["clinvar"], ["search", "--query", q, "--retmax", "10", "--output", str(s_file)])
        _write_lf_text(s_file, s_file.read_text(encoding="utf-8"))
        sdata = json.loads(s_file.read_text(encoding="utf-8"))
        vids = [str(v) for v in sdata.get("variant_ids", [])[:10]]
        if label == "L444P" and "4288" not in vids:
            vids.insert(0, "4288")
        if not vids:
            continue
        sum_file = DATA_DIR / "clinvar" / f"summary_{label}.json"
        _run_uv(SCRIPTS["clinvar"], ["summary", "--variant_ids"] + vids + ["--output", str(sum_file)])
        _write_lf_text(sum_file, sum_file.read_text(encoding="utf-8"))
        sums = json.loads(sum_file.read_text(encoding="utf-8"))
        target_aa = "Asn409Ser" if label == "N370S" else "Leu483Pro"
        chosen = next(
            (x for x in sums if target_aa in str(x.get("title", "")) and "single nucleotide" in str(x.get("variation_type", "")).lower()),
            next((x for x in sums if target_aa in str(x.get("title", ""))), sums[0] if sums else None),
        )
        if chosen:
            vid = str(chosen["variant_id"])
            ev_file = DATA_DIR / "clinvar" / f"evidence_{label}_{vid}.json"
            _run_uv(SCRIPTS["clinvar"], ["evidence", "--variant_id", vid, "--output", str(ev_file)])
            _write_lf_text(ev_file, ev_file.read_text(encoding="utf-8"))
            ev = json.loads(ev_file.read_text(encoding="utf-8"))
            ai = ev.get("allele_info") or {}
            chrom = str(ai.get("chromosome", "")).replace("chr", "")
            pos = ai.get("position_start", "")
            ref = ai.get("reference_allele", "")
            alt = ai.get("alternate_allele", "")
            coord = f"chr{chrom}:{pos}:{ref}>{alt}" if (chrom and pos and ref and alt) else f"chr1:{pos or 'GRCh38'}"
            records.append({
                "variant_alias": label,
                "clinvar_variant_id": vid,
                "title": chosen.get("title"),
                "clinical_significance": chosen.get("clinical_significance"),
                "review_status": chosen.get("review_status"),
                "grch38_coord": coord,
                "dbsnp_rsid": ai.get("dbsnp_rsid"),
                "conditions": [c.get("name") for c in ev.get("conditions", [])[:4]],
            })
    doc = {"gene": "GBA1", "variants": records}
    _write_lf_json(out_file, doc)
    return doc


def write_manifest() -> Dict[str, Any]:
    manifest_path = DATA_DIR / "data_manifest.json"
    file_hashes: Dict[str, str] = {}
    files_meta: Dict[str, Dict[str, Any]] = {}
    for p in sorted(DATA_DIR.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts or p.name in {"fetch_gba1_stack_data.py", "data_manifest.json", "__init__.py"}:
            continue
        if p.name.endswith((".gz", ".pyc")):
            continue
        rel_data = p.relative_to(DATA_DIR).as_posix()
        rel_root = p.relative_to(ROOT).as_posix()
        digest = _sha256(p)
        file_hashes[rel_data] = digest
        files_meta[rel_root] = {"sha256": digest, "bytes": p.stat().st_size}

    manifest = {
        "mon_id": "MON-11",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "targets": TARGETS,
        "pdb_structures": PDB_STRUCTURES,
        "file_count": len(file_hashes),
        "file_sha256": file_hashes,
        "files": files_meta,
    }
    _write_lf_json(manifest_path, manifest)
    return manifest


def fetch_all(force: bool = False) -> Dict[str, Any]:
    manifest_path = DATA_DIR / "data_manifest.json"
    if os.environ.get("SKIP_LIVE_API") == "1":
        if not manifest_path.exists():
            raise FileNotFoundError(f"SKIP_LIVE_API=1 set, but {manifest_path} is missing.")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        for rel_path, expected_hash in manifest.get("file_sha256", {}).items():
            fp = DATA_DIR / rel_path
            if not fp.exists():
                raise FileNotFoundError(f"Cached data artifact missing: data/{rel_path}")
            actual = _sha256(fp)
            if actual != expected_hash:
                raise ValueError(f"SHA-256 mismatch for data/{rel_path}: {actual} != {expected_hash}")
        return manifest

    for sub in ("uniprot", "alphafold", "pdb", "pockets", "clinvar", "gtex", "chembl", "pubchem", "europepmc", "gpu_results", "novelty"):
        (DATA_DIR / sub).mkdir(parents=True, exist_ok=True)

    # 1. UniProtKB
    print("[1/8] Fetching UniProtKB human glycosidase records...", flush=True)
    for t in TARGETS:
        out_json = DATA_DIR / "uniprot" / f"{t['uniprot']}.json"
        if force or not out_json.exists():
            txt = _run_uv(SCRIPTS["uniprot"], ["get", t["uniprot"], "--format", "json"], capture_stdout=True)
            _write_lf_text(out_json, txt)

    # 2. RCSB PDB + Pocket Geometry
    print("[2/8] Fetching RCSB PDB experimental structures...", flush=True)
    meta_out = DATA_DIR / "pdb" / "pdb_metadata.json"
    if force or not meta_out.exists():
        gql = f'{{ entries(entry_ids: {json.dumps([p["pdb_id"] for p in PDB_STRUCTURES])}) {{ rcsb_id struct {{ title }} rcsb_entry_info {{ resolution_combined }} exptl {{ method }} }} }}'
        _run_uv(SCRIPTS["pdb_meta"], ["--query", gql, "--output", str(meta_out)])
        _write_lf_text(meta_out, meta_out.read_text(encoding="utf-8"))

    for p in PDB_STRUCTURES:
        pid = p["pdb_id"]
        gz_path = DATA_DIR / "pdb" / f"pdb_0000{pid.lower()}.pdb.gz"
        pdb_path = DATA_DIR / "pdb" / f"{pid}.pdb"
        if force or not pdb_path.exists():
            if not gz_path.exists():
                _run_uv(SCRIPTS["pdb_dl"], ["--ids", pid, "--format", "pdb", "--output_dir", str(DATA_DIR / "pdb")])
            with gzip.open(gz_path, "rb") as f_in:
                raw_pdb = f_in.read().decode("utf-8", errors="replace").replace("\r\n", "\n")
            _write_lf_text(pdb_path, raw_pdb)

    pocket_geom = _extract_pdb_pocket_geometry(DATA_DIR / "pdb" / "2NSX.pdb", DATA_DIR / "pdb" / "2NT1.pdb")
    _write_lf_json(DATA_DIR / "pockets" / "gba1_pocket_geometry.json", pocket_geom)

    # 3. AlphaFold DB
    print("[3/8] Fetching AlphaFold DB structures (GBA1, GBA2, GBA3)...", flush=True)
    for acc in ("P04062", "Q9HCG7", "Q9H227"):
        af_dir = DATA_DIR / "alphafold" / acc
        af_dir.mkdir(parents=True, exist_ok=True)
        meta_file = af_dir / f"AF-{acc}-F1-metadata.json"
        if force or not meta_file.exists():
            _run_uv(SCRIPTS["af_fetch"], [acc, "-o", str(af_dir)])
        plddt_txt = _run_uv(SCRIPTS["af_plddt"], [str(meta_file)], capture_stdout=True)
        pae_files = list(af_dir.glob("*predicted_aligned_error*.json"))
        pae_txt = _run_uv(SCRIPTS["af_pae"], [str(pae_files[0])], capture_stdout=True) if pae_files else ""
        _write_lf_text(af_dir / "plddt_analysis.txt", plddt_txt)
        _write_lf_text(af_dir / "pae_analysis.txt", pae_txt)
        for jf in af_dir.glob("*.json"):
            _write_lf_text(jf, jf.read_text(encoding="utf-8"))
        for pf in af_dir.glob("*.pdb"):
            _write_lf_text(pf, pf.read_text(encoding="utf-8"))
        for cf in af_dir.glob("*.cif"):
            _write_lf_text(cf, cf.read_text(encoding="utf-8"))

    # 4. ClinVar Pathogenic GBA1 N370S & L444P
    print("[4/8] Fetching ClinVar pathogenic GBA1 N370S & L444P variants...", flush=True)
    _extract_clinvar_variants(force=force)

    # 5. GTEx v10 54-Tissue Expression
    print("[5/8] Fetching GTEx v10 54-tissue median TPM expression...", flush=True)
    for t in TARGETS:
        id_file = DATA_DIR / "gtex" / f"{t['symbol']}_gencode.json"
        expr_file = DATA_DIR / "gtex" / f"{t['symbol']}_median_tpm.json"
        if force or not id_file.exists():
            _run_uv(SCRIPTS["gtex"], ["resolve-gencode-id", t.get("gtex_symbol", t["symbol"]), "--output", str(id_file)])
            _write_lf_text(id_file, id_file.read_text(encoding="utf-8"))
        gdata = json.loads(id_file.read_text(encoding="utf-8"))
        gencode_id = None
        if isinstance(gdata, dict):
            gencode_id = gdata.get("gencode_id") or gdata.get("gencodeId")
            if not gencode_id and gdata.get("data"):
                gencode_id = gdata["data"][0].get("gencode_id") or gdata["data"][0].get("gencodeId")
        elif isinstance(gdata, list) and gdata:
            gencode_id = gdata[0].get("gencodeId") or gdata[0].get("gencode_id")
        if (force or not expr_file.exists()) and gencode_id:
            _run_uv(SCRIPTS["gtex"], ["get-median-expression", gencode_id, "--output", str(expr_file)])
            _write_lf_text(expr_file, expr_file.read_text(encoding="utf-8"))

    # 6. ChEMBL Bioactivities & Known GBA1 Ligands
    print("[6/8] Fetching ChEMBL human glycosidase bioactivities...", flush=True)
    from rdkit import Chem

    known_smiles_map: Dict[str, Dict[str, Any]] = {}
    for t in TARGETS:
        t_file = DATA_DIR / "chembl" / f"target_{t['symbol']}.json"
        if force or not t_file.exists():
            _run_uv(SCRIPTS["chembl"], ["target", "--filter", f"target_components__accession={t['uniprot']}", "--limit", "5", "--output", str(t_file)])
            _write_lf_text(t_file, t_file.read_text(encoding="utf-8"))
        tdata = json.loads(t_file.read_text(encoding="utf-8"))
        chembl_tid = next((x["target_chembl_id"] for x in tdata.get("targets", []) if x.get("target_type") == "SINGLE PROTEIN"), None)
        if not chembl_tid and tdata.get("targets"):
            chembl_tid = tdata["targets"][0]["target_chembl_id"]
        for stype in ("IC50", "Ki", "EC50", "AC50"):
            act_file = DATA_DIR / "chembl" / f"activities_{t['symbol']}_{stype}.json"
            if (force or not act_file.exists()) and chembl_tid:
                _run_uv(
                    SCRIPTS["chembl"],
                    ["activity", "--filter", f"target_chembl_id={chembl_tid}", f"standard_type={stype}", "--normalize", "--limit", "100", "--output", str(act_file)],
                )
                _write_lf_text(act_file, act_file.read_text(encoding="utf-8"))
            if t["symbol"] == "GBA1" and act_file.exists():
                adata = json.loads(act_file.read_text(encoding="utf-8"))
                for rec in adata.get("activities", []):
                    smi = rec.get("canonical_smiles")
                    if smi:
                        mol = Chem.MolFromSmiles(smi)
                        if mol is not None:
                            csmi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
                            known_smiles_map.setdefault(csmi, {
                                "canonical_smiles": csmi,
                                "inchikey": Chem.MolToInchiKey(mol),
                                "molecule_chembl_id": rec.get("molecule_chembl_id"),
                                "standard_type": stype,
                                "standard_value_nM": rec.get("standard_value"),
                            })
    _write_lf_json(DATA_DIR / "chembl" / "gba1_known_ligands.json", {"count": len(known_smiles_map), "ligands": list(known_smiles_map.values())})

    # 7. PubChem Building Blocks & Controls
    print("[7/8] Resolving PubChem commercial building blocks & controls...", flush=True)
    bb_out = DATA_DIR / "pubchem" / "pubchem_building_blocks.json"
    if force or not bb_out.exists():
        bb_records = []
        for item in BUILDING_BLOCKS + KNOWN_CONTROLS:
            tmp_res = DATA_DIR / "pubchem" / f"{item['id']}_resolve.json"
            if item.get("smiles"):
                from rdkit import Chem
                m_ctrl = Chem.MolFromSmiles(item["smiles"])
                inchi_str = Chem.MolToInchi(m_ctrl)
                if force or not tmp_res.exists():
                    _run_uv(SCRIPTS["pubchem"], ["resolve", "--inchi", inchi_str, "--output", str(tmp_res)])
                    _write_lf_text(tmp_res, tmp_res.read_text(encoding="utf-8"))
                rdata = json.loads(tmp_res.read_text(encoding="utf-8"))
                cids = (rdata.get("identifiers") or {}).get("IdentifierList", {}).get("CID", [])
                cid = cids[0] if cids else None
                smiles = Chem.MolToSmiles(m_ctrl, isomericSmiles=True, canonical=True)
                inchikey = Chem.MolToInchiKey(m_ctrl)
            else:
                if force or not tmp_res.exists():
                    _run_uv(SCRIPTS["pubchem"], ["resolve", "--name", item["name"], "--output", str(tmp_res)])
                    _write_lf_text(tmp_res, tmp_res.read_text(encoding="utf-8"))
                rdata = json.loads(tmp_res.read_text(encoding="utf-8"))
                cids = (rdata.get("identifiers") or {}).get("IdentifierList", {}).get("CID", [])
                props_list = (rdata.get("properties") or {}).get("PropertyTable", {}).get("Properties", [])
                cid = cids[0] if cids else None
                p0 = props_list[0] if props_list else {}
                smiles = p0.get("CanonicalSMILES") or p0.get("ConnectivitySMILES") or p0.get("IsomericSMILES")
                inchikey = p0.get("InChIKey")
            if cid and not smiles:
                tmp_prop = DATA_DIR / "pubchem" / f"{item['id']}_props.json"
                if force or not tmp_prop.exists():
                    _run_uv(SCRIPTS["pubchem"], ["properties", "--cid", str(cid), "--output", str(tmp_prop)])
                    _write_lf_text(tmp_prop, tmp_prop.read_text(encoding="utf-8"))
                pdata = json.loads(tmp_prop.read_text(encoding="utf-8"))
                p0 = pdata.get("PropertyTable", {}).get("Properties", [{}])[0]
                smiles = p0.get("CanonicalSMILES") or p0.get("ConnectivitySMILES") or p0.get("IsomericSMILES")
                inchikey = inchikey or p0.get("InChIKey")
            if not cid or not smiles:
                raise RuntimeError(f"PubChem resolution failed for {item['id']} ({item['name']})")
            bb_records.append({
                "id": item["id"],
                "name": item["name"],
                "role": item["role"],
                "cid": cid,
                "smiles": smiles,
                "inchikey": inchikey,
            })
        _write_lf_json(bb_out, {"building_blocks": bb_records})

    # 8. Europe PMC Literature
    print("[8/8] Querying Europe PMC open-access literature...", flush=True)
    epmc_out = DATA_DIR / "europepmc" / "gba1_chaperone_literature.json"
    if force or not epmc_out.exists():
        _run_uv(
            SCRIPTS["europepmc"],
            [
                "search",
                '("GBA1" OR "glucocerebrosidase") AND ("allosteric" OR "pharmacological chaperone") AND ("N370S" OR "L444P" OR "Parkinson")',
                "--sort", "CITED desc",
                "--max_results", "10",
                "--output", str(epmc_out),
            ],
        )
        _write_lf_text(epmc_out, epmc_out.read_text(encoding="utf-8"))

    manifest = write_manifest()
    print(f"Manifest written: {manifest_path} ({manifest['file_count']} SHA-256-verified files).", flush=True)
    return manifest


if __name__ == "__main__":
    fetch_all(force="--force" in sys.argv)
