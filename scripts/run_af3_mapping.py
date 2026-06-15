#!/usr/bin/env python3
"""
Run AlphaFold3 weighted-interface epitope mapping on all 26 benchmark complexes.

AF3 produces CIF files (not PDB). Directory layout expected:
    {af3_dir}/{pdb_id}/seed-*_sample-*/model.cif + summary_confidences.json

or (flat format):
    {af3_dir}/{pdb_id}/fold_*_model_N.cif + fold_*_summary_confidences_N.json

For each complex this script:
  1. Discovers AF3 model subdirs containing both model.cif and
     summary_confidences.json, reads iptm and ranking_score.
  2. Sorts models by ranking_score descending; iptm_0 is the top model's iptm.
  3. For each model j, computes atom-atom contacts between antibody and antigen
     (within 5 Å), counts unique contact pairs l_j, and accumulates weighted
     per-residue scores:
         v = exp((iptm_j - iptm_0) / 100) / l_j
  4. Aligns AF3 antigen residues to bound PDB antigen residues (globalxx).
  5. Computes ROC-AUC and PR-AUC per complex.

Usage:
    conda run -n epitope-base python scripts/run_af3_mapping.py \\
        --af3-dir /projectnb2/docking/imhaoyu/24_epitope_project_clean/\\
24_epitope_project/database/ABAG/AF3/multiseed/unzip/unbound \\
        --structures data/benchmark/structures \\
        --complexes examples/benchmark_26/complexes.csv \\
        --output data/results/af3_mapping
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import protein_letters_3to1 as AA3TO1
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval.benchmark import BenchmarkDataset
from epitope_eval.metrics import compute_roc_auc, compute_pr_auc

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

_CUTOFF = 5.0

_ALIGNER = PairwiseAligner()
_ALIGNER.mode = "global"
_ALIGNER.match_score = 1
_ALIGNER.mismatch_score = 0
_ALIGNER.gap_score = 0


# ---------------------------------------------------------------------------
# Structure loading
# ---------------------------------------------------------------------------

def _load_cif(path: Path, name: str = "s"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return MMCIFParser(QUIET=True).get_structure(name, str(path))


def _load_pdb(path: Path, name: str = "s"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return PDBParser(QUIET=True).get_structure(name, str(path))


def _get_residues(structure, chain_ids: list[str]) -> list[tuple[str, str]]:
    """Return [(res_id, one-letter-AA), ...] for the given chains."""
    model = next(structure.get_models())
    result: list[tuple[str, str]] = []
    for ch_id in chain_ids:
        if ch_id not in model:
            continue
        for res in model[ch_id]:
            if is_aa(res) and res.id[0] == " ":
                aa = AA3TO1.get(res.resname, "X")
                result.append((f"{ch_id}:{res.id[1]}", aa))
    return result


# ---------------------------------------------------------------------------
# Model discovery
# ---------------------------------------------------------------------------

def _collect_af3_models(complex_dir: Path) -> list[dict]:
    """
    Discover AF3 models with both model.cif and summary_confidences.json.
    Supports nested (seed-*_sample-*/) and flat (fold_*_model_N.cif) layouts.
    """
    models = []

    # Nested layout: seed-*_sample-*/model.cif + summary_confidences.json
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

    if models:
        return models

    # Flat layout: fold_*_model_N.cif + fold_*_summary_confidences_N.json
    for cif in sorted(complex_dir.glob("fold_*_model_*.cif")):
        conf_name = cif.stem.replace("_model_", "_summary_confidences_") + ".json"
        conf = cif.parent / conf_name
        if conf.exists():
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


# ---------------------------------------------------------------------------
# Weighted contact scoring
# ---------------------------------------------------------------------------

def _weighted_contacts_from_cif(args: tuple) -> dict[str, float]:
    """
    Compute weighted per-residue antigen contact scores from one AF3 CIF model.

    Unique atom-atom contact pairs between antibody and antigen are found.
    l_j = number of unique pairs; v = exp((iptm - iptm_0) / 100) / l_j.
    Each antigen atom's residue accumulates v for every pair it participates in.
    """
    cif_path, antigen_chains, antibody_chains, iptm, iptm_0 = args

    struct = _load_cif(cif_path)
    model_struct = next(struct.get_models())

    rec_coords: list = []
    ag_res_keys: list[str] = []  # one entry per antigen atom
    ag_coords: list = []

    for chain in model_struct:
        for res in chain:
            if not is_aa(res) or res.id[0] != " ":
                continue
            res_key = f"{chain.id}:{res.id[1]}"
            for atom in res:
                coord = atom.get_coord()
                if chain.id in antibody_chains:
                    rec_coords.append(coord)
                elif chain.id in antigen_chains:
                    ag_res_keys.append(res_key)
                    ag_coords.append(coord)

    if not rec_coords or not ag_coords:
        return {}

    rec_arr = np.array(rec_coords)
    ag_arr = np.array(ag_coords)

    diffs = ag_arr[:, None, :] - rec_arr[None, :, :]  # (n_ag, n_rec, 3)
    dists = np.linalg.norm(diffs, axis=2)              # (n_ag, n_rec)
    ag_idx, rec_idx = np.where(dists < _CUTOFF)

    contact_pairs = set(zip(ag_idx.tolist(), rec_idx.tolist()))
    l_j = max(len(contact_pairs), 1)
    v = math.exp((iptm - iptm_0) / 100.0) / l_j

    residue_scores: dict[str, float] = {}
    for ai, _ in contact_pairs:
        rk = ag_res_keys[ai]
        residue_scores[rk] = residue_scores.get(rk, 0.0) + v

    return residue_scores


# ---------------------------------------------------------------------------
# Sequence-alignment score mapping
# ---------------------------------------------------------------------------

def _align_scores(
    af3_scores: dict[str, float],
    af3_residues: list[tuple[str, str]],
    bound_residues: list[tuple[str, str]],
    epitope_residues: set[str],
) -> tuple[list[int], list[float], list[str]]:
    af3_seq = "".join(aa for _, aa in af3_residues)
    bound_seq = "".join(aa for _, aa in bound_residues)

    if not af3_seq or not bound_seq:
        return [], [], []

    alignment = _ALIGNER.align(af3_seq, bound_seq)[0]
    aligned_af3 = alignment[0]
    aligned_bound = alignment[1]

    i_af3 = i_bound = 0
    y_true, y_score, res_ids = [], [], []

    for a, b in zip(aligned_af3, aligned_bound):
        if a != "-" and b != "-":
            af3_id = af3_residues[i_af3][0]
            bound_id = bound_residues[i_bound][0]
            score = af3_scores.get(af3_id, 0.0)
            y_true.append(1 if bound_id in epitope_residues else 0)
            y_score.append(score)
            res_ids.append(bound_id)
            i_af3 += 1
            i_bound += 1
        elif a != "-":
            i_af3 += 1
        elif b != "-":
            i_bound += 1

    return y_true, y_score, res_ids


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description="AF3 weighted-interface epitope mapping")
    ap.add_argument("--af3-dir", required=True,
                    help="Root dir with {pdb_id}/ subdirs of AF3 CIF files")
    ap.add_argument("--structures", default="data/benchmark/structures")
    ap.add_argument("--complexes", default="examples/benchmark_26/complexes.csv")
    ap.add_argument("--output", default="data/results/af3_mapping")
    ap.add_argument("--pdb-ids", nargs="*", default=None)
    ap.add_argument("--antigen-chains", nargs="*", default=None,
                    help="Override antigen chain IDs (e.g. A)")
    ap.add_argument("--antibody-chains", nargs="*", default=None,
                    help="Override antibody chain IDs (e.g. H L)")
    ap.add_argument("--workers", type=int, default=1,
                    help="Number of worker processes for CIF scoring (default: 1)")
    args = ap.parse_args()

    af3_dir = Path(args.af3_dir)
    structures_dir = Path(args.structures)
    output_dir = Path(args.output)
    raw_dir = output_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    dataset = BenchmarkDataset.load(args.complexes, structures_dir)
    chain_map = dataset.get_af3_chain_map()

    pdb_ids = args.pdb_ids or [c.pdb_id for c in dataset]
    records: list[dict] = []

    for pdb_id in pdb_ids:
        log.info("Processing %s …", pdb_id)

        complex_ = dataset.complexes.get(pdb_id)
        if complex_ is None:
            log.warning("Unknown pdb_id %s, skipping", pdb_id)
            continue

        af3_complex_dir = af3_dir / pdb_id
        if not af3_complex_dir.exists():
            log.warning("AF3 dir not found: %s", af3_complex_dir)
            continue

        bound_pdb = structures_dir / f"{pdb_id}.pdb"
        if not bound_pdb.exists():
            log.warning("Bound PDB not found: %s", bound_pdb)
            continue

        per_complex = chain_map.get(pdb_id, {})
        af3_ag = args.antigen_chains or per_complex.get("antigen", ["A"])
        af3_ab = args.antibody_chains or per_complex.get("antibody", ["B", "C"])

        # Discover models with iptm and ranking_score
        models = _collect_af3_models(af3_complex_dir)
        if not models:
            log.warning("%s: no CIF files with summary_confidences.json found", pdb_id)
            continue

        # Sort by ranking_score descending; iptm_0 from top model
        models.sort(key=lambda m: m["ranking_score"], reverse=True)
        iptm_0 = models[0]["iptm"]

        log.info("  %s: scoring %d CIF models (iptm_0=%.3f), antigen=%s antibody=%s",
                 pdb_id, len(models), iptm_0, af3_ag, af3_ab)

        # Accumulate weighted contact scores across all models
        worker_args = [
            (m["cif"], af3_ag, af3_ab, m["iptm"], iptm_0) for m in models
        ]
        contact_scores: dict[str, float] = {}
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            for partial_scores in executor.map(_weighted_contacts_from_cif, worker_args):
                for res_id, score in partial_scores.items():
                    contact_scores[res_id] = contact_scores.get(res_id, 0.0) + score

        if not contact_scores:
            log.warning("%s: no contacts found", pdb_id)
            continue

        # Reference residues from top model for sequence alignment
        ref_struct = _load_cif(models[0]["cif"])
        af3_residues = _get_residues(ref_struct, af3_ag)

        # Ground truth
        try:
            epitope = dataset.get_epitope_residues(pdb_id)
        except Exception as exc:
            log.warning("%s epitope failed: %s", pdb_id, exc)
            continue

        bound_struct = _load_pdb(bound_pdb)
        bound_residues = _get_residues(bound_struct, complex_.antigen_chains)

        y_true, y_score, aligned_ids = _align_scores(
            contact_scores, af3_residues, bound_residues, epitope
        )

        if len(np.unique(y_true)) < 2:
            log.warning("%s: only one class in labels, skipping metrics", pdb_id)
            continue

        roc = compute_roc_auc(y_true, y_score)
        pr = compute_pr_auc(y_true, y_score)
        n_epi = int(sum(y_true))
        n_res = len(y_true)

        log.info("  %s: ROC-AUC=%.3f  PR-AUC=%.3f  epitope=%d/%d",
                 pdb_id, roc, pr, n_epi, n_res)

        records.append({
            "pdb_id": pdb_id,
            "method": "AF3Mapping",
            "option": 6,
            "roc_auc": roc,
            "pr_auc": pr,
            "n_epitope": n_epi,
            "n_residues": n_res,
        })

        raw_rows = [
            {"residue_id": rid, "epitope": yt, "score": ys}
            for rid, yt, ys in zip(aligned_ids, y_true, y_score)
        ]
        pd.DataFrame(raw_rows).to_csv(raw_dir / f"{pdb_id}_af3.csv", index=False)

    results = pd.DataFrame(records)
    results.to_csv(output_dir / "results.csv", index=False)

    if not results.empty:
        mean_roc = results["roc_auc"].mean()
        mean_pr = results["pr_auc"].mean()
        print(f"\n{'PDB':8}  {'ROC-AUC':>8}  {'PR-AUC':>8}  {'epi/res':>10}")
        print("-" * 44)
        for _, row in results.iterrows():
            print(f"{row['pdb_id']:8}  {row['roc_auc']:8.3f}  {row['pr_auc']:8.3f}"
                  f"  {int(row['n_epitope']):4}/{int(row['n_residues']):<5}")
        print("-" * 44)
        print(f"{'Mean':8}  {mean_roc:8.3f}  {mean_pr:8.3f}")
        print(f"\nResults saved to {output_dir / 'results.csv'}")
    else:
        print("No results produced.")


if __name__ == "__main__":
    main()
