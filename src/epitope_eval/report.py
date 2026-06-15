"""
Tables and ROC/PR curve plots.

Produces:
  - Table 1: per-method ROC AUC (mean ± SE across complexes)
  - Table 2: per-method PR AUC (mean ± SE across complexes)
  - Per-complex ROC and PR curve figures
  - Pairwise t-test heatmap
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .metrics import compute_roc_auc, compute_pr_auc, run_ttest, get_roc_curve, get_pr_curve


def make_roc_auc_table(results: pd.DataFrame) -> pd.DataFrame:
    """
    Returns a DataFrame with methods as rows and options as columns.
    Cell values: 'mean ± SE' string.
    """
    return _aggregate_table(results, metric="roc_auc")


def make_pr_auc_table(results: pd.DataFrame) -> pd.DataFrame:
    return _aggregate_table(results, metric="pr_auc")


def _aggregate_table(results: pd.DataFrame, metric: str) -> pd.DataFrame:
    pivot = (
        results.groupby(["method", "option"])[metric]
        .agg(["mean", "sem"])
        .reset_index()
    )
    pivot["value"] = pivot.apply(
        lambda r: f"{r['mean']:.3f} ± {r['sem']:.3f}", axis=1
    )
    table = pivot.pivot(index="method", columns="option", values="value")
    table.columns.name = "Option"
    return table


def plot_roc_curves(
    scores_by_method: dict[str, tuple[list[int], list[float]]],
    pdb_id: str,
    output_path: Path,
) -> None:
    """
    Plot ROC curves for all methods on one complex.

    Args:
        scores_by_method: {method_name: (y_true, y_score)}
        pdb_id: Used in the plot title.
        output_path: PNG file path.
    """
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot([0, 1], [0, 1], "k--", linewidth=0.8, label="Random")

    for method_name, (y_true, y_score) in scores_by_method.items():
        if len(np.unique(y_true)) < 2:
            continue
        fpr, tpr = get_roc_curve(y_true, y_score)
        auc_val = compute_roc_auc(y_true, y_score)
        ax.plot(fpr, tpr, label=f"{method_name} ({auc_val:.3f})")

    ax.set_xlabel("FPR", fontsize=12)
    ax.set_ylabel("TPR", fontsize=12)
    ax.set_title(f"{pdb_id} — ROC AUC", fontsize=13)
    ax.legend(fontsize=9)
    ax.set_xlim(-0.005, 1.005)
    ax.set_ylim(-0.005, 1.005)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def plot_pr_curves(
    scores_by_method: dict[str, tuple[list[int], list[float]]],
    pdb_id: str,
    output_path: Path,
) -> None:
    """Plot PR curves for all methods on one complex."""
    fig, ax = plt.subplots(figsize=(6, 6))

    for method_name, (y_true, y_score) in scores_by_method.items():
        if len(np.unique(y_true)) < 2:
            continue
        recall, precision = get_pr_curve(y_true, y_score)
        pr_val = compute_pr_auc(y_true, y_score)
        ax.plot(recall, precision, label=f"{method_name} ({pr_val:.3f})")

    ax.set_xlabel("Recall", fontsize=12)
    ax.set_ylabel("Precision", fontsize=12)
    ax.set_title(f"{pdb_id} — PR AUC", fontsize=13)
    ax.legend(fontsize=9)
    ax.set_xlim(-0.005, 1.005)
    ax.set_ylim(-0.005, 1.005)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def plot_ttest_heatmap(
    results: pd.DataFrame,
    metric: str = "roc_auc",
    output_path: Path | None = None,
) -> plt.Figure:
    """
    Pairwise paired t-test heatmap across methods.
    Cell value = p-value; significant cells (p<0.05) marked with *.
    """
    methods = results["method"].unique().tolist()
    n = len(methods)
    p_matrix = np.ones((n, n))

    method_scores: dict[str, list[float]] = {}
    for m in methods:
        # Use mean per-complex score across options
        method_scores[m] = (
            results[results["method"] == m]
            .groupby("pdb_id")[metric]
            .mean()
            .tolist()
        )

    for i, m1 in enumerate(methods):
        for j, m2 in enumerate(methods):
            if i == j:
                continue
            s1 = method_scores[m1]
            s2 = method_scores[m2]
            min_len = min(len(s1), len(s2))
            if min_len < 2:
                continue
            _, pval = run_ttest(s1[:min_len], s2[:min_len])
            p_matrix[i, j] = pval

    fig, ax = plt.subplots(figsize=(max(4, n), max(4, n)))
    im = ax.imshow(p_matrix, cmap="RdYlGn", vmin=0, vmax=0.1)
    plt.colorbar(im, ax=ax, label="p-value")
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(methods, rotation=45, ha="right")
    ax.set_yticklabels(methods)
    ax.set_title(f"Pairwise t-test p-values ({metric})")

    for i in range(n):
        for j in range(n):
            marker = "*" if (i != j and p_matrix[i, j] < 0.05) else ""
            ax.text(j, i, f"{p_matrix[i,j]:.3f}{marker}", ha="center", va="center", fontsize=8)

    fig.tight_layout()
    if output_path:
        fig.savefig(output_path, dpi=150)
    return fig
