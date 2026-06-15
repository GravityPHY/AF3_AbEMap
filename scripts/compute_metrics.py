#!/usr/bin/env python3
"""
Compute ROC AUC and PR AUC for one (pdb_id, method, option) result.

Reads:
  --scores  : residue_id,score CSV (output of run_method.py)
  --epitope : one chain:resnum per line (output of prepare_inputs.py)

Writes:
  --output  : JSON with keys pdb_id, method, option, roc_auc, pr_auc,
              n_epitope, n_residues, roc_ci_lo, roc_ci_hi, pr_ci_lo, pr_ci_hi

Usage:
    python scripts/compute_metrics.py \
        --scores  7Z4T_discotope_option2.csv \
        --epitope 7Z4T_epitope.txt \
        --pdb_id  7Z4T \
        --method  discotope \
        --option  2 \
        --output  7Z4T_discotope_option2_metrics.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval.metrics import compute_roc_auc, compute_pr_auc, bootstrap_ci


def load_scores(scores_path: Path) -> dict[str, float]:
    df = pd.read_csv(scores_path)
    return dict(zip(df["residue_id"], df["score"]))


def load_epitope(epitope_path: Path) -> set[str]:
    return {
        line.strip()
        for line in epitope_path.read_text().splitlines()
        if line.strip()
    }


def build_vectors(
    scores: dict[str, float], epitope: set[str]
) -> tuple[list[int], list[float]]:
    """Align scores to epitope labels; keep only residues present in scores."""
    y_true, y_score = [], []
    for res_id, score in scores.items():
        y_true.append(1 if res_id in epitope else 0)
        y_score.append(score)
    return y_true, y_score


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute epitope prediction metrics")
    parser.add_argument("--scores",  required=True)
    parser.add_argument("--epitope", required=True)
    parser.add_argument("--pdb_id",  required=True)
    parser.add_argument("--method",  required=True)
    parser.add_argument("--option",  required=True, type=int)
    parser.add_argument("--output",  required=True)
    parser.add_argument("--n_bootstrap", type=int, default=1000)
    args = parser.parse_args()

    scores  = load_scores(Path(args.scores))
    epitope = load_epitope(Path(args.epitope))

    if not scores:
        print(f"WARNING: empty scores for {args.pdb_id} {args.method} opt{args.option}; writing null result",
              file=sys.stderr)
        result = {
            "pdb_id": args.pdb_id, "method": args.method, "option": args.option,
            "roc_auc": None, "pr_auc": None, "n_epitope": 0, "n_residues": 0,
            "roc_ci_lo": None, "roc_ci_hi": None, "pr_ci_lo": None, "pr_ci_hi": None,
        }
        Path(args.output).write_text(json.dumps(result, indent=2))
        return

    y_true, y_score = build_vectors(scores, epitope)

    if len(set(y_true)) < 2:
        print(f"WARNING: only one class in y_true for {args.pdb_id} {args.method} opt{args.option}; skipping",
              file=sys.stderr)
        result = {
            "pdb_id": args.pdb_id, "method": args.method, "option": args.option,
            "roc_auc": None, "pr_auc": None,
            "n_epitope": int(sum(y_true)), "n_residues": len(y_true),
            "roc_ci_lo": None, "roc_ci_hi": None,
            "pr_ci_lo": None,  "pr_ci_hi": None,
        }
    else:
        roc = compute_roc_auc(y_true, y_score)
        pr  = compute_pr_auc(y_true, y_score)
        roc_lo, roc_hi = bootstrap_ci(y_true, y_score, compute_roc_auc, args.n_bootstrap)
        pr_lo,  pr_hi  = bootstrap_ci(y_true, y_score, compute_pr_auc,  args.n_bootstrap)
        result = {
            "pdb_id":     args.pdb_id,
            "method":     args.method,
            "option":     args.option,
            "roc_auc":    round(roc, 6),
            "pr_auc":     round(pr, 6),
            "n_epitope":  int(sum(y_true)),
            "n_residues": len(y_true),
            "roc_ci_lo":  round(roc_lo, 6),
            "roc_ci_hi":  round(roc_hi, 6),
            "pr_ci_lo":   round(pr_lo, 6),
            "pr_ci_hi":   round(pr_hi, 6),
        }

    Path(args.output).write_text(json.dumps(result, indent=2))
    print(f"{args.pdb_id} {args.method} opt{args.option}: ROC={result['roc_auc']:.3f}  PR={result['pr_auc']:.3f}")


if __name__ == "__main__":
    main()
