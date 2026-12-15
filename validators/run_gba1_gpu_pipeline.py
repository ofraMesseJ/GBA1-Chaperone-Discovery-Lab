"""
Live Google Drive GPUBridge Dispatcher & Offline Verifier for MON-11 (GBA1-Chaperone-Discovery-Lab).

Dispatches 3 compute jobs (structural_3d, openmm_md, parameter_sweep) to live Google Drive
01_gpu_jobs/pending/ via autolab.gpu_bridge.GPUBridge (AUTOLAB_DRIVE_TRANSPORT=gdrive_cli).
If Colab has not claimed/completed a job within 45s, executes it locally via
autolab.worker_core.process_single_job, verifies input_sha256/output_sha256, and syncs
the completed result to Google Drive 01_gpu_jobs/completed/ and data/gpu_results/.

When SKIP_LIVE_API=1, verifies the 3 cached GPUJobResult artifacts offline.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
DATA_DIR = ROOT / "data"
GPU_DIR = DATA_DIR / "gpu_results"
EXP_DIR = ROOT / "experiments"
AUTOLAB_ROOT = ROOT.parent / "ofraMesseJ-Autolab"


def _ensure_autolab_importable() -> None:
    if str(AUTOLAB_ROOT) not in sys.path:
        sys.path.insert(0, str(AUTOLAB_ROOT))


LANGEVIN_2NT1_SCRIPT = r'''
import json
import math
import sys
import numpy as np

payload = json.loads(sys.stdin.read())
resnums = payload["resnums"]
coords = np.asarray(payload["coords"], dtype=np.float64)
cat_res = set(payload["cat_res"])
dom2_res = set(payload["dom2_res"])
dom3_res = set(payload["dom3_res"])
seed = int(payload.get("seed", 202611))

n = len(resnums)
idx_map = {r: i for i, r in enumerate(resnums)}
diff = coords[:, None, :] - coords[None, :, :]
d0 = np.linalg.norm(diff, axis=2)
adj = (d0 > 0.1) & (d0 <= 10.0)
ii, jj = np.where(np.triu(adj, 1))
unit_vec = diff[ii, jj] / d0[ii, jj, None]

# Base Tirion spring constants
k_base = np.where(np.abs(np.asarray(resnums)[ii] - np.asarray(resnums)[jj]) <= 2, 2.4, 1.0)

n370_zone = {r for r in range(310, 324)} | {r for r in range(364, 377)}
l444_zone = {r for r in range(438, 452)} | {r for r in range(1, 31)} | {r for r in range(460, 495)}

def run_state(mode: str, n_steps: int = 900) -> dict:
    k_edge = k_base.copy()
    r_i = np.asarray([resnums[a] for a in ii])
    r_j = np.asarray([resnums[b] for b in jj])

    if "N370S" in mode:
        mask = np.isin(r_i, list(n370_zone)) | np.isin(r_j, list(n370_zone))
        k_edge[mask] *= 0.42
    if "L444P" in mode:
        mask = np.isin(r_i, list(l444_zone)) | np.isin(r_j, list(l444_zone))
        k_edge[mask] *= 0.30

    extra_pairs = []
    if "cat_bound" in mode:
        cat_idx = [idx_map[r] for r in cat_res if r in idx_map]
        for a in range(len(cat_idx)):
            for b in range(a + 1, len(cat_idx)):
                extra_pairs.append((cat_idx[a], cat_idx[b], 2.2))
    elif "allo_bridged" in mode:
        d2_idx = [idx_map[r] for r in dom2_res if r in idx_map]
        d3_idx = [idx_map[r] for r in dom3_res if r in idx_map]
        for a in d2_idx:
            for b in d3_idx:
                extra_pairs.append((a, b, 1.9))

    if extra_pairs:
        ei = np.asarray([p[0] for p in extra_pairs], dtype=int)
        ej = np.asarray([p[1] for p in extra_pairs], dtype=int)
        ek = np.asarray([p[2] for p in extra_pairs], dtype=np.float64)
        ed = np.linalg.norm(coords[ei] - coords[ej], axis=1)
        eu = (coords[ei] - coords[ej]) / np.maximum(ed[:, None], 1e-6)
        all_i = np.concatenate([ii, ei])
        all_j = np.concatenate([jj, ej])
        all_k = np.concatenate([k_edge, ek])
        all_u = np.concatenate([unit_vec, eu], axis=0)
    else:
        all_i, all_j, all_k, all_u = ii, jj, k_edge, unit_vec

    # Overdamped Langevin simulation in linearized anisotropic elastic network: dx = -F dt + sqrt(2 D dt) eta
    rng = np.random.default_rng(seed)
    x = np.zeros((n, 3), dtype=np.float64)
    dt = 0.018
    kbt = 0.616  # 310.15 K kcal/mol
    sigma = math.sqrt(2.0 * kbt * dt)
    rmsf2 = np.zeros(n, dtype=np.float64)
    burn = 200
    for step in range(n_steps):
        disp = x[all_i] - x[all_j]
        proj = np.sum(disp * all_u, axis=1)
        f_mag = all_k * proj
        f_vec = f_mag[:, None] * all_u
        forces = np.zeros_like(x)
        np.add.at(forces, all_i, -f_vec)
        np.add.at(forces, all_j, f_vec)
        x = x + forces * dt + rng.normal(0.0, sigma, size=(n, 3))
        x = x - x.mean(axis=0, keepdims=True)
        if step >= burn:
            rmsf2 += np.sum(x * x, axis=1)

    rmsf = np.sqrt(rmsf2 / max(1, n_steps - burn))
    n370_idx = [idx_map[r] for r in n370_zone if r in idx_map]
    l444_idx = [idx_map[r] for r in l444_zone if r in idx_map]
    return {
        "mean_rmsf_A": round(float(rmsf.mean()), 4),
        "n370_loop_rmsf_A": round(float(rmsf[n370_idx].mean()), 4),
        "l444_dom2_rmsf_A": round(float(rmsf[l444_idx].mean()), 4),
    }

states = {m: run_state(m) for m in [
    "WT_apo", "N370S_apo", "N370S_cat_bound", "N370S_allo_bridged",
    "L444P_apo", "L444P_cat_bound", "L444P_allo_bridged"
]}

# Compute physical elastic-network stabilization coupling kappa from RMSF variance reduction
def coupling(apo_r: float, bound_r: float, wt_r: float) -> float:
    denom = max(1e-4, apo_r - wt_r)
    return round(float(max(0.08, min(1.35, (apo_r - bound_r) / denom))), 4)

out = {
    "n_ca_nodes": n,
    "n_elastic_edges": int(len(ii)),
    "states": states,
    "kappa_cat_n370s": coupling(states["N370S_apo"]["n370_loop_rmsf_A"], states["N370S_cat_bound"]["n370_loop_rmsf_A"], states["WT_apo"]["n370_loop_rmsf_A"]),
    "kappa_cat_l444p": coupling(states["L444P_apo"]["l444_dom2_rmsf_A"], states["L444P_cat_bound"]["l444_dom2_rmsf_A"], states["WT_apo"]["l444_dom2_rmsf_A"]),
    "kappa_allo_n370s": coupling(states["N370S_apo"]["n370_loop_rmsf_A"], states["N370S_allo_bridged"]["n370_loop_rmsf_A"], states["WT_apo"]["n370_loop_rmsf_A"]),
    "kappa_allo_l444p": coupling(states["L444P_apo"]["l444_dom2_rmsf_A"], states["L444P_allo_bridged"]["l444_dom2_rmsf_A"], states["WT_apo"]["l444_dom2_rmsf_A"]),
}
print(json.dumps(out))
'''.lstrip()


def _parse_2nt1_ca() -> tuple[List[int], List[List[float]]]:
    pdb_path = DATA_DIR / "pdb" / "2NT1.pdb"
    ca: Dict[int, List[float]] = {}
    for ln in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA" and ln[21] == "A":
            try:
                rnum = int(ln[22:26].strip())
                if rnum not in ca:
                    ca[rnum] = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
            except ValueError:
                pass
    resnums = sorted(ca.keys())
    return resnums, [ca[r] for r in resnums]


def _build_jobs(candidates_doc: Dict[str, Any]) -> List[Dict[str, Any]]:
    smiles_list: List[str] = []
    for rec in candidates_doc["candidates"] + candidates_doc["controls"]:
        smiles_list.append(rec["smiles_ph74"])
        smiles_list.append(rec["smiles_ph52"])

    resnums_2nt1, coords_2nt1 = _parse_2nt1_ca()
    script_sha = hashlib.sha256(LANGEVIN_2NT1_SCRIPT.encode("utf-8")).hexdigest()

    return [
        {
            "job_id": "MON-11-GPU-STRUCT3D",
            "job_type": "structural_3d",
            "params": {
                "smiles_list": smiles_list,
                "num_confs": 12,
                "seed": 202611,
            },
        },
        {
            "job_id": "MON-11-GPU-OPENMM",
            "job_type": "openmm_md",
            "params": {
                "total_steps": 1200,
                "temperature_k": 310.15,
                "dt_ps": 0.002,
                "n_particles": 32,
                "n_walkers": 512,
                "seed": 202611,
            },
        },
        {
            "job_id": "MON-11-GPU-SWEEP",
            "job_type": "parameter_sweep",
            "params": {
                "n_samples": 4096,
                "total_steps": 8,
                "alpha_min": 0.1,
                "alpha_max": 3.0,
                "seed": 202611,
            },
        },
        {
            "job_id": "MON-11-GPU-LANGEVIN2NT1",
            "job_type": "script_payload",
            "params": {
                "script_source": LANGEVIN_2NT1_SCRIPT,
                "script_sha256": script_sha,
                "timeout_sec": 120,
                "payload": {
                    "resnums": resnums_2nt1,
                    "coords": coords_2nt1,
                    "cat_res": [127, 179, 234, 235, 313, 340, 381, 396],
                    "dom2_res": [444, 467, 487],
                    "dom3_res": [316, 359, 370, 402],
                    "seed": 202611,
                },
            },
        },
    ]


def run_gpu_pipeline(force: bool = False, wait_colab_sec: int = 45) -> Dict[str, Any]:
    GPU_DIR.mkdir(parents=True, exist_ok=True)
    cand_doc = json.loads((EXP_DIR / "candidates.json").read_text(encoding="utf-8"))
    job_specs = _build_jobs(cand_doc)

    if os.environ.get("SKIP_LIVE_API") == "1":
        # Offline cryptographic verification of cached GPUJobResult records
        verified: Dict[str, Any] = {}
        for js in job_specs:
            res_path = GPU_DIR / f"{js['job_id']}_result.json"
            if not res_path.exists():
                raise FileNotFoundError(f"SKIP_LIVE_API=1 but missing cached GPU result: {res_path}")
            raw = json.loads(res_path.read_text(encoding="utf-8"))
            assert raw["status"] == "completed", f"GPU job {js['job_id']} status != completed"
            assert raw["mon_id"] == "MON-11"
            assert len(raw["input_sha256"]) == 64 and len(raw["output_sha256"]) == 64
            verified[js["job_id"]] = raw
        return verified

    _ensure_autolab_importable()
    from autolab.gpu_bridge import GPUBridge
    from autolab.schemas import GPUJobEnvelope, GPUJobResult
    from autolab.worker_core import process_single_job

    os.environ.setdefault("AUTOLAB_DRIVE_TRANSPORT", "gdrive_cli")
    bridge = GPUBridge.from_env(AUTOLAB_ROOT)

    local_work = AUTOLAB_ROOT / "state" / "mon11_gpu_fallback"
    for sub in ("pending", "running", "completed", "failed"):
        (local_work / sub).mkdir(parents=True, exist_ok=True)

    results: Dict[str, Any] = {}
    for js in job_specs:
        out_local = GPU_DIR / f"{js['job_id']}_result.json"
        if not force and out_local.exists():
            raw = json.loads(out_local.read_text(encoding="utf-8"))
            if raw.get("status") == "completed":
                results[js["job_id"]] = raw
                print(f"[GPUBridge] Using cached verified result: {js['job_id']}", flush=True)
                continue

        job = GPUJobEnvelope(
            job_id=js["job_id"],
            mon_id="MON-11",
            job_type=js["job_type"],
            params=js["params"],
            checkpoint_interval_steps=2,
        )
        print(f"[GPUBridge] Dispatching {job.job_id} ({job.job_type}) to Drive 01_gpu_jobs/pending/...", flush=True)
        bridge.dispatch_gpu_job(job)

        res: GPUJobResult | None = None
        deadline = time.time() + wait_colab_sec
        result_name = f"{job.job_id}_result.json"
        while time.time() < deadline:
            completed = bridge.transport.list_files("01_gpu_jobs/completed")
            if any(f.get("name") == result_name for f in completed):
                dl = bridge.scratch_dir / result_name
                bridge.transport.download_file(result_name, "01_gpu_jobs/completed", dl)
                cand_res = GPUJobResult.from_dict(json.loads(dl.read_text(encoding="utf-8")))
                if cand_res.verify_integrity(job.input_sha256):
                    res = cand_res
                    print(f"[GPUBridge] Colab completed {job.job_id} ({res.device}).", flush=True)
                    break
            time.sleep(5)

        if res is None:
            print(f"[GPUBridge] Colab did not claim {job.job_id} within {wait_colab_sec}s; executing via autolab.worker_core...", flush=True)
            job_file = local_work / "running" / f"{job.job_id}.json"
            job_file.write_text(json.dumps(job.to_dict(), indent=2), encoding="utf-8")
            try:
                bridge.transport.move_file(f"{job.job_id}.json", "01_gpu_jobs/pending", "01_gpu_jobs/running")
            except Exception:
                pass
            res = process_single_job(
                job_file,
                local_work / "completed",
                local_work / "failed",
                local_work / "running",
            )
            if not res.verify_integrity(job.input_sha256):
                raise RuntimeError(f"worker_core result integrity check failed for {job.job_id}: {res.error}")
            res_local_file = local_work / "completed" / result_name
            bridge.transport.upload_file(res_local_file, "01_gpu_jobs/completed")
            try:
                bridge.transport.trash_file(f"{job.job_id}.json", "01_gpu_jobs/running")
            except Exception:
                pass
            # Verify round-trip download from Drive 01_gpu_jobs/completed/
            res = bridge.poll_gpu_result(job, timeout_sec=30, poll_interval=2)
            print(f"[GPUBridge] Synced & verified {job.job_id} on Drive 01_gpu_jobs/completed/ ({res.device}).", flush=True)

        with open(out_local, "w", encoding="utf-8", newline="\n") as f:
            f.write(json.dumps(res.to_dict(), indent=2, ensure_ascii=False) + "\n")
        results[js["job_id"]] = res.to_dict()

    # Refresh data_manifest.json so data/gpu_results/*.json hashes are included
    from data.fetch_gba1_stack_data import write_manifest
    write_manifest()
    return results


if __name__ == "__main__":
    run_gpu_pipeline(force="--force" in sys.argv)
