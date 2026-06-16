#!/usr/bin/env python3
"""
Compute AF3 weighted-interface epitope scores for one complex and write
the top-ranked model as a PDB with per-residue scores in the B-factor column.

Antigen residues get their epitope score (normalized 0–100).
Antibody/other residues get B-factor = 0.

Directory layout expected:
    {complex_dir}/seed-*_sample-*/model.cif
    {complex_dir}/seed-*_sample-*/summary_confidences.json

Usage:
    conda run -n epitope-base python scripts/af3_scores_to_bfactor.py \\
        --complex-dir /Users/gravityphy/Downloads/AF3100seeds/7sjo \\
        --antigen-chains A \\
        --antibody-chains H L \\
        --output 7sjo_epitope_scores.pdb

    # For 7z4t (parallel with 8 workers):
    conda run -n epitope-base python scripts/af3_scores_to_bfactor.py \\
        --complex-dir /Users/gravityphy/Downloads/AF3100seeds/7z4t \\
        --antigen-chains I \\
        --antibody-chains H L \\
        --workers 8 \\
        --output 7z4t_epitope_scores.pdb
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO
from Bio.PDB.Polypeptide import is_aa

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger(__name__)

_CUTOFF = 5.0


def collect_models(complex_dir: Path) -> list[dict]:
    models = []
    for subdir in sorted(complex_dir.iterdir()):
        if not subdir.is_dir():
            continue
        cif = subdir / "model.cif"
        conf = subdir / "summary_confidences.json"
        if cif.exists() and conf.exists():
            try:
                data = json.loads(conf.read_text())
                models.append({
                    "cif": cif,
                    "iptm": float(data["iptm"]),
                    "ranking_score": float(data["ranking_score"]),
                })
            except (KeyError, ValueError):
                continue
    return models


def load_cif(path: Path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return MMCIFParser(QUIET=True).get_structure("s", str(path))


def _score_model_worker(args: tuple) -> dict[str, float]:
    """Unpack tuple for ProcessPoolExecutor.map()."""
    return score_model(*args)


def score_model(cif_path: Path, antigen_chains: list[str], antibody_chains: list[str],
                iptm: float, iptm_0: float) -> dict[str, float]:
    """Return weighted per-residue contact scores for antigen residues."""
    struct = load_cif(cif_path)
    model = next(struct.get_models())

    ab_coords: list = []
    ag_res_keys: list[str] = []
    ag_coords: list = []

    for chain in model:
        for res in chain:
            if not is_aa(res) or res.id[0] != " ":
                continue
            res_key = f"{chain.id}:{res.id[1]}"
            for atom in res:
                coord = atom.get_coord()
                if chain.id in antibody_chains:
                    ab_coords.append(coord)
                elif chain.id in antigen_chains:
                    ag_res_keys.append(res_key)
                    ag_coords.append(coord)

    if not ab_coords or not ag_coords:
        return {}

    ab_arr = np.array(ab_coords)
    ag_arr = np.array(ag_coords)

    dists = np.linalg.norm(ag_arr[:, None, :] - ab_arr[None, :, :], axis=2)
    ag_idx, ab_idx = np.where(dists < _CUTOFF)

    contact_pairs = set(zip(ag_idx.tolist(), ab_idx.tolist()))
    l_j = max(len(contact_pairs), 1)
    v = math.exp((iptm - iptm_0) / 100.0) / l_j

    scores: dict[str, float] = {}
    for ai, _ in contact_pairs:
        rk = ag_res_keys[ai]
        scores[rk] = scores.get(rk, 0.0) + v

    return scores


def write_bfactor_pdb(top_cif: Path, contact_scores: dict[str, float],
                      antigen_chains: list[str], output_path: Path) -> None:
    """Load top-ranked CIF, set B-factors to normalized epitope scores, write PDB."""
    struct = load_cif(top_cif)
    model = next(struct.get_models())

    # Normalize scores to 0–100 range for B-factor column
    if contact_scores:
        vals = np.array(list(contact_scores.values()))
        lo, hi = vals.min(), vals.max()
        if hi > lo:
            normalized = {k: 100.0 * (v - lo) / (hi - lo) for k, v in contact_scores.items()}
        else:
            normalized = {k: 0.0 for k in contact_scores}
    else:
        normalized = {}

    for chain in model:
        for res in chain:
            if not is_aa(res) or res.id[0] != " ":
                continue
            res_key = f"{chain.id}:{res.id[1]}"
            if chain.id in antigen_chains:
                bfac = normalized.get(res_key, 0.0)
            else:
                bfac = 0.0
            for atom in res:
                atom.set_bfactor(bfac)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(struct)
    io.save(str(output_path))
    log.info("Wrote B-factor PDB → %s", output_path)


def main() -> None:
    ap = argparse.ArgumentParser(description="AF3 epitope scores → B-factor PDB")
    ap.add_argument("--complex-dir", required=True,
                    help="Dir with seed-*_sample-*/ subdirs (e.g. .../AF3100seeds/7sjo)")
    ap.add_argument("--antigen-chains", nargs="+", required=True,
                    help="Antigen chain IDs in the AF3 model (e.g. A)")
    ap.add_argument("--antibody-chains", nargs="+", required=True,
                    help="Antibody chain IDs in the AF3 model (e.g. B C)")
    ap.add_argument("--output", required=True,
                    help="Output PDB file path")
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()

    complex_dir = Path(args.complex_dir)
    output_path = Path(args.output)

    models = collect_models(complex_dir)
    if not models:
        log.error("No model.cif + summary_confidences.json pairs found in %s", complex_dir)
        return

    models.sort(key=lambda m: m["ranking_score"], reverse=True)
    iptm_0 = models[0]["iptm"]
    log.info("Found %d models. Top model: iptm=%.3f ranking_score=%.3f",
             len(models), iptm_0, models[0]["ranking_score"])

    worker_args = [
        (m["cif"], args.antigen_chains, args.antibody_chains, m["iptm"], iptm_0)
        for m in models
    ]
    contact_scores: dict[str, float] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for i, partial in enumerate(executor.map(_score_model_worker, worker_args)):
            for res_id, score in partial.items():
                contact_scores[res_id] = contact_scores.get(res_id, 0.0) + score
            if (i + 1) % 50 == 0:
                log.info("  Scored %d / %d models …", i + 1, len(models))

    if not contact_scores:
        log.error("No contacts found. Check that --antigen-chains / --antibody-chains match "
                  "the chain IDs in the CIF files.")
        return

    n_scored = sum(1 for v in contact_scores.values() if v > 0)
    log.info("Scored %d antigen residues with non-zero contact score", n_scored)

    write_bfactor_pdb(models[0]["cif"], contact_scores, args.antigen_chains, output_path)

    # Print a summary table
    scores_sorted = sorted(contact_scores.items(), key=lambda x: x[1], reverse=True)
    vals = np.array([v for _, v in scores_sorted])
    lo, hi = vals.min(), vals.max()
    norm = lambda v: 100.0 * (v - lo) / (hi - lo) if hi > lo else 0.0

    print(f"\nTop 20 antigen residues by epitope score:")
    print(f"{'Residue':12}  {'Raw score':>12}  {'B-factor (0-100)':>16}")
    print("-" * 44)
    for res_id, raw in scores_sorted[:20]:
        print(f"{res_id:12}  {raw:12.6f}  {norm(raw):16.1f}")
    print(f"\nOutput: {output_path}")
    print("Visualize in PyMOL:  spectrum b, white_yellow_blue, (chain A)")
    print("Visualize in ChimeraX:  color bfactor palette 0,white:50,yellow:100,blue")


if __name__ == "__main__":
    main()
