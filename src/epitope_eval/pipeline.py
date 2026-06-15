"""
run_evaluation: orchestrate all (method × option × complex) combinations.

Sequence alignment between predicted-structure residues and the ground-truth
antigen residues uses a global alignment with no penalties (globalxx equivalent)
to handle numbering differences between predicted and bound/unbound structures.
"""

from __future__ import annotations

import logging
import warnings
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Data.IUPACData import protein_letters_3to1 as AA3TO1

from .benchmark import BenchmarkDataset, Complex
from .input_options import InputOption
from .methods.base import AbstractEpitopePredictor
from .metrics import compute_roc_auc, compute_pr_auc

logger = logging.getLogger(__name__)


def run_evaluation(
    dataset: BenchmarkDataset,
    methods: Sequence[AbstractEpitopePredictor],
    options: Sequence[InputOption],
    structures_dir: Path,
    output_dir: Path | None = None,
) -> pd.DataFrame:
    """
    Run all (method, option, complex) combinations.

    Args:
        dataset: BenchmarkDataset with complex metadata.
        methods: Method wrappers to evaluate.
        options: InputOption values to test.
        structures_dir: Root directory containing per-option antigen/antibody PDBs.
            Layout:  {structures_dir}/{option_name}/{pdb_id}_antigen.pdb
                     {structures_dir}/{option_name}/{pdb_id}_antibody.pdb
        output_dir: If provided, save raw scores as CSVs under output_dir/raw/.

    Returns:
        DataFrame with columns:
            pdb_id, method, option, roc_auc, pr_auc, n_epitope, n_residues
    """
    if output_dir:
        (Path(output_dir) / "raw").mkdir(parents=True, exist_ok=True)

    records: list[dict] = []
    # Cache agnostic-method scores keyed by (method_name, antigen_key, pdb_id)
    agnostic_cache: dict[tuple, dict[str, float]] = {}

    for option in options:
        for method in methods:
            if not method.supports_option(option):
                logger.info("Skipping %s for %s (unsupported)", method.name, option)
                continue

            for complex_ in dataset:
                pdb_id = complex_.pdb_id
                antigen_key = option.antigen_key
                cache_key = (method.name, antigen_key, pdb_id)

                try:
                    epitope_residues = dataset.get_epitope_residues(pdb_id)
                except (FileNotFoundError, ValueError) as exc:
                    logger.warning("Skipping %s: %s", pdb_id, exc)
                    continue

                # Retrieve or compute scores
                if method.antibody_agnostic and cache_key in agnostic_cache:
                    raw_scores = agnostic_cache[cache_key]
                else:
                    antigen_pdb = _get_structure_path(structures_dir, option, pdb_id, "antigen")
                    antibody_pdb = (
                        None
                        if method.antibody_agnostic
                        else _get_structure_path(structures_dir, option, pdb_id, "antibody")
                    )
                    if not antigen_pdb.exists():
                        logger.warning("Missing antigen PDB: %s", antigen_pdb)
                        continue
                    if antibody_pdb is not None and not antibody_pdb.exists():
                        logger.warning("Missing antibody PDB: %s", antibody_pdb)
                        continue

                    try:
                        raw_scores = method.predict(antigen_pdb, antibody_pdb, option)
                    except Exception as exc:
                        logger.error("predict() failed for %s/%s/%s: %s", method.name, option, pdb_id, exc)
                        continue

                    if method.antibody_agnostic:
                        agnostic_cache[cache_key] = raw_scores

                # Align predicted residues to ground truth antigen residues
                antigen_pdb_path = _get_structure_path(structures_dir, option, pdb_id, "antigen")
                gt_residues = dataset.get_antigen_residues(pdb_id)
                y_true, y_score = _align_scores(
                    raw_scores, gt_residues, epitope_residues, antigen_pdb_path
                )

                if len(np.unique(y_true)) < 2:
                    logger.warning("%s/%s: only one class in y_true, skipping", pdb_id, option)
                    continue

                roc = compute_roc_auc(y_true, y_score)
                pr = compute_pr_auc(y_true, y_score)
                n_epi = int(sum(y_true))
                n_res = len(y_true)

                records.append({
                    "pdb_id": pdb_id,
                    "method": method.name,
                    "option": option.value,
                    "roc_auc": roc,
                    "pr_auc": pr,
                    "n_epitope": n_epi,
                    "n_residues": n_res,
                })

                if output_dir:
                    _save_raw_scores(
                        raw_scores, y_true, y_score, gt_residues,
                        Path(output_dir) / "raw" / f"{pdb_id}_{method.name}_opt{option.value}.csv"
                    )

    return pd.DataFrame(records)


def _get_structure_path(
    structures_dir: Path, option: InputOption, pdb_id: str, role: str
) -> Path:
    """Return {structures_dir}/{pdb_id}_{role}_opt{N}.pdb — matches prepare_inputs.py output."""
    return Path(structures_dir) / f"{pdb_id}_{role}_opt{option.value}.pdb"


def _align_scores(
    predicted_scores: dict[str, float],
    gt_residues: list[str],
    epitope_residues: set[str],
    antigen_pdb: Path,
) -> tuple[list[int], list[float]]:
    """
    Align predicted residues to the ground-truth antigen residue list using
    global sequence alignment (globalxx). Returns (y_true, y_score) vectors.

    If residue IDs match directly (same chain+numbering), alignment is skipped.
    """
    # Fast path: IDs overlap well without alignment
    pred_ids = set(predicted_scores.keys())
    gt_ids = set(gt_residues)
    if len(pred_ids & gt_ids) >= len(gt_ids) * 0.9:
        y_true, y_score = [], []
        for res_id in gt_residues:
            score = predicted_scores.get(res_id)
            if score is None:
                continue
            y_true.append(1 if res_id in epitope_residues else 0)
            y_score.append(score)
        return y_true, y_score

    # Fallback: sequence alignment to handle renumbering
    return _align_via_sequence(predicted_scores, gt_residues, epitope_residues, antigen_pdb)


_ALIGNER = PairwiseAligner()
_ALIGNER.mode = "global"
_ALIGNER.match_score = 1
_ALIGNER.mismatch_score = 0
_ALIGNER.gap_score = 0


def _align_via_sequence(
    predicted_scores: dict[str, float],
    gt_residues: list[str],
    epitope_residues: set[str],
    antigen_pdb: Path,
) -> tuple[list[int], list[float]]:
    """
    Use global pairwise alignment (globalxx) between the predicted structure
    sequence and the ground-truth sequence to map scores onto gt_residues.
    Mirrors the align_seq_bfactor logic from the reference codebase.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parser = PDBParser(QUIET=True)
        pred_structure = parser.get_structure("pred", str(antigen_pdb))

    pred_model = next(pred_structure.get_models())
    pred_residues: list[tuple[str, str]] = []  # (res_id, aa_code)
    for chain in pred_model:
        for res in chain:
            if is_aa(res) and res.id[0] == " ":
                aa = AA3TO1.get(res.resname, "X")
                pred_residues.append((f"{chain.id}:{res.id[1]}", aa))

    pred_seq = "".join(aa for _, aa in pred_residues)
    gt_seq = _seq_from_residue_ids(gt_residues, antigen_pdb)

    if not pred_seq or not gt_seq:
        return [], []

    alignment = _ALIGNER.align(pred_seq, gt_seq)[0]
    aligned_pred = alignment[0]
    aligned_gt = alignment[1]

    i_pred = i_gt = 0
    y_true, y_score = [], []

    for ap, ag in zip(aligned_pred, aligned_gt):
        if ap != "-" and ag != "-":
            pred_id = pred_residues[i_pred][0]
            gt_id = gt_residues[i_gt]
            score = predicted_scores.get(pred_id, 0.0)
            y_true.append(1 if gt_id in epitope_residues else 0)
            y_score.append(score)
            i_pred += 1
            i_gt += 1
        elif ap != "-":
            i_pred += 1
        elif ag != "-":
            i_gt += 1

    return y_true, y_score


def _seq_from_residue_ids(residue_ids: list[str], pdb_path: Path) -> str:
    """Extract amino acid sequence for the residues listed, from the PDB."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("gt", str(pdb_path))

    model = next(structure.get_models())
    id_to_aa: dict[str, str] = {}
    for chain in model:
        for res in chain:
            if is_aa(res) and res.id[0] == " ":
                rid = f"{chain.id}:{res.id[1]}"
                id_to_aa[rid] = AA3TO1.get(res.resname, "X")
    return "".join(id_to_aa.get(rid, "X") for rid in residue_ids)


def _save_raw_scores(
    raw_scores: dict[str, float],
    y_true: list[int],
    y_score: list[float],
    gt_residues: list[str],
    out_path: Path,
) -> None:
    rows = []
    for i, res_id in enumerate(gt_residues):
        if i >= len(y_true):
            break
        rows.append({
            "residue_id": res_id,
            "epitope": y_true[i],
            "score": y_score[i],
        })
    pd.DataFrame(rows).to_csv(out_path, index=False)
