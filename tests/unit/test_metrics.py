"""Unit tests for metrics.py — all pure-Python, no external calls."""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent.parent / "src"))

import numpy as np
import pytest

from epitope_eval.metrics import (
    compute_roc_auc,
    compute_pr_auc,
    bootstrap_ci,
    run_ttest,
)


def _perfect_labels():
    y_true = [0, 0, 0, 1, 1, 1]
    y_score = [0.1, 0.2, 0.3, 0.8, 0.9, 1.0]
    return y_true, y_score


def _random_labels(seed=42):
    rng = np.random.default_rng(seed)
    y_true = rng.integers(0, 2, size=50).tolist()
    y_score = rng.uniform(0, 1, size=50).tolist()
    return y_true, y_score


class TestComputeRocAuc:
    def test_perfect(self):
        y_true, y_score = _perfect_labels()
        assert compute_roc_auc(y_true, y_score) == pytest.approx(1.0)

    def test_random(self):
        y_true, y_score = _random_labels()
        auc = compute_roc_auc(y_true, y_score)
        assert 0.0 <= auc <= 1.0

    def test_all_same_score_raises(self):
        with pytest.raises(Exception):
            compute_roc_auc([1, 1, 1], [0.5, 0.5, 0.5])


class TestComputePrAuc:
    def test_perfect(self):
        y_true, y_score = _perfect_labels()
        pr = compute_pr_auc(y_true, y_score)
        assert pr == pytest.approx(1.0)

    def test_between_zero_and_one(self):
        y_true, y_score = _random_labels()
        pr = compute_pr_auc(y_true, y_score)
        assert 0.0 <= pr <= 1.0

    def test_only_one_class_raises(self):
        with pytest.raises(Exception):
            compute_pr_auc([0, 0, 0], [0.1, 0.5, 0.9])


class TestBootstrapCi:
    def test_returns_interval(self):
        y_true, y_score = _random_labels()
        lo, hi = bootstrap_ci(y_true, y_score, compute_roc_auc, n_bootstrap=200)
        assert lo <= hi
        assert 0.0 <= lo <= 1.0
        assert 0.0 <= hi <= 1.0

    def test_interval_width_reasonable(self):
        y_true, y_score = _random_labels()
        lo, hi = bootstrap_ci(y_true, y_score, compute_roc_auc, n_bootstrap=500)
        assert hi - lo < 0.5

    def test_single_class_returns_nan(self):
        lo, hi = bootstrap_ci([0, 0, 0, 0], [0.1, 0.5, 0.9, 0.3], compute_roc_auc)
        assert np.isnan(lo) or np.isnan(hi)


class TestRunTtest:
    def test_identical_returns_nan_or_zero_pval(self):
        scores = [0.5, 0.6, 0.7, 0.8]
        t, p = run_ttest(scores, scores)
        assert t == pytest.approx(0.0, abs=1e-10)
        assert p == pytest.approx(1.0, abs=1e-5)

    def test_different_distributions(self):
        a = [0.3, 0.4, 0.35, 0.38, 0.42]
        b = [0.8, 0.85, 0.78, 0.82, 0.9]
        t, p = run_ttest(a, b)
        assert p < 0.05

    def test_returns_floats(self):
        t, p = run_ttest([0.5, 0.6], [0.7, 0.8])
        assert isinstance(t, float)
        assert isinstance(p, float)
