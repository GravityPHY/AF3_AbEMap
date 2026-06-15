#!/usr/bin/env python3
"""
Generate ROC and PR curve figures for one (pdb_id, method, option).

Usage:
    python scripts/make_plots.py \
        --scores  7Z4T_discotope_option2.csv \
        --epitope 7Z4T_epitope.txt \
        --pdb_id  7Z4T \
        --method  discotope \
        --option  2 \
        --outdir  data/results/<run_id>/figures/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval.metrics import compute_roc_auc, compute_pr_auc, get_roc_curve, get_pr_curve


def load_scores(scores_path: Path) -> dict[str, float]:
    df = pd.read_csv(scores_path)
    return dict(zip(df["residue_id"], df["score"]))


def load_epitope(epitope_path: Path) -> set[str]:
    return {l.strip() for l in epitope_path.read_text().splitlines() if l.strip()}


def build_vectors(scores: dict[str, float], epitope: set[str]):
    y_true = [1 if r in epitope else 0 for r in scores]
    y_score = list(scores.values())
    return y_true, y_score


def plot_roc(y_true, y_score, pdb_id: str, method: str, option: int, out_path: Path) -> None:
    fpr, tpr = get_roc_curve(y_true, y_score)
    auc_val  = compute_roc_auc(y_true, y_score)

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot([0, 1], [0, 1], "k--", linewidth=0.8, label="Random")
    ax.plot(fpr, tpr, label=f"{method} ({auc_val:.3f})")
    ax.set_xlabel("FPR")
    ax.set_ylabel("TPR")
    ax.set_title(f"{pdb_id} — ROC AUC (Option {option})")
    ax.legend(fontsize=9)
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.01, 1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_pr(y_true, y_score, pdb_id: str, method: str, option: int, out_path: Path) -> None:
    recall, precision = get_pr_curve(y_true, y_score)
    auc_val = compute_pr_auc(y_true, y_score)

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(recall, precision, label=f"{method} ({auc_val:.3f})")
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.set_title(f"{pdb_id} — PR AUC (Option {option})")
    ax.legend(fontsize=9)
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.01, 1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate ROC/PR curve figures")
    parser.add_argument("--scores",  required=True)
    parser.add_argument("--epitope", required=True)
    parser.add_argument("--pdb_id",  required=True)
    parser.add_argument("--method",  required=True)
    parser.add_argument("--option",  required=True, type=int)
    parser.add_argument("--outdir",  required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    scores  = load_scores(Path(args.scores))
    epitope = load_epitope(Path(args.epitope))
    y_true, y_score = build_vectors(scores, epitope)

    if len(set(y_true)) < 2:
        print(f"WARNING: only one class — skipping plots for {args.pdb_id} {args.method} opt{args.option}",
              file=sys.stderr)
        return

    roc_path = outdir / f"roc_{args.pdb_id}_{args.method}_option{args.option}.png"
    pr_path  = outdir / f"pr_{args.pdb_id}_{args.method}_option{args.option}.png"

    plot_roc(y_true, y_score, args.pdb_id, args.method, args.option, roc_path)
    plot_pr( y_true, y_score, args.pdb_id, args.method, args.option, pr_path)

    print(f"Figures: {roc_path.name}  {pr_path.name}")


if __name__ == "__main__":
    main()
