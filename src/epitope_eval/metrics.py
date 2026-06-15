"""
Evaluation metrics for epitope prediction.

ROC-AUC uses sklearn.metrics.roc_auc_score.
PR-AUC uses auc(recall, precision) from precision_recall_curve — this matches
the reference scripts and differs slightly from average_precision_score.
"""

from __future__ import annotations

import numpy as np
from sklearn.metrics import (
    roc_auc_score,
    precision_recall_curve,
    auc,
    roc_curve,
)
from scipy import stats
from typing import Callable, Sequence


def compute_roc_auc(y_true: Sequence[int], y_score: Sequence[float]) -> float:
    if len(set(y_true)) < 2:
        raise ValueError("ROC AUC requires at least two classes in y_true.")
    return float(roc_auc_score(y_true, y_score))


def compute_pr_auc(y_true: Sequence[int], y_score: Sequence[float]) -> float:
    if len(set(y_true)) < 2:
        raise ValueError("PR AUC requires at least two classes in y_true.")
    precision, recall, _ = precision_recall_curve(y_true, y_score)
    return float(auc(recall, precision))


def bootstrap_ci(
    y_true: Sequence[int],
    y_score: Sequence[float],
    metric_fn: Callable[[Sequence[int], Sequence[float]], float],
    n_bootstrap: int = 1000,
    confidence: float = 0.95,
    rng: np.random.Generator | None = None,
) -> tuple[float, float]:
    """Return (lower, upper) bootstrap confidence interval."""
    rng = rng or np.random.default_rng(42)
    y_true_arr = np.asarray(y_true)
    y_score_arr = np.asarray(y_score)
    n = len(y_true_arr)
    bootstrap_scores: list[float] = []
    for _ in range(n_bootstrap):
        idx = rng.integers(0, n, size=n)
        bt = y_true_arr[idx]
        bs = y_score_arr[idx]
        if len(np.unique(bt)) < 2:
            continue
        bootstrap_scores.append(metric_fn(bt, bs))
    if not bootstrap_scores:
        return (float("nan"), float("nan"))
    alpha = (1 - confidence) / 2
    lower = float(np.quantile(bootstrap_scores, alpha))
    upper = float(np.quantile(bootstrap_scores, 1 - alpha))
    return lower, upper


def run_ttest(
    scores_a: Sequence[float], scores_b: Sequence[float]
) -> tuple[float, float]:
    """Paired two-sided t-test. Returns (t_statistic, p_value)."""
    diffs = np.asarray(scores_a, dtype=float) - np.asarray(scores_b, dtype=float)
    if np.all(diffs == 0):
        return 0.0, 1.0
    result = stats.ttest_rel(scores_a, scores_b)
    return float(result.statistic), float(result.pvalue)


def get_roc_curve(
    y_true: Sequence[int], y_score: Sequence[float]
) -> tuple[np.ndarray, np.ndarray]:
    fpr, tpr, _ = roc_curve(y_true, y_score)
    return fpr, tpr


def get_pr_curve(
    y_true: Sequence[int], y_score: Sequence[float]
) -> tuple[np.ndarray, np.ndarray]:
    precision, recall, _ = precision_recall_curve(y_true, y_score)
    return recall, precision
