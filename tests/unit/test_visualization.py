"""Unit tests for visualization.py color logic — no PyMOL needed."""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent.parent / "src"))

import pytest
from epitope_eval.visualization import _score_to_rgb, _normalize


class TestScoreToRgb:
    def test_zero_is_white(self):
        r, g, b = _score_to_rgb(0.0)
        assert r == pytest.approx(1.0)
        assert g == pytest.approx(1.0)
        assert b == pytest.approx(1.0)

    def test_half_is_yellow(self):
        r, g, b = _score_to_rgb(0.5)
        assert r == pytest.approx(1.0)
        assert g == pytest.approx(1.0)
        assert b == pytest.approx(0.0)

    def test_one_is_blue(self):
        r, g, b = _score_to_rgb(1.0)
        assert r == pytest.approx(0.0)
        assert g == pytest.approx(0.0)
        assert b == pytest.approx(1.0)

    def test_clamps_below_zero(self):
        assert _score_to_rgb(-0.5) == _score_to_rgb(0.0)

    def test_clamps_above_one(self):
        assert _score_to_rgb(1.5) == _score_to_rgb(1.0)

    def test_quarter_is_between_white_and_yellow(self):
        r, g, b = _score_to_rgb(0.25)
        assert r == pytest.approx(1.0)
        assert g == pytest.approx(1.0)
        assert 0.0 < b < 1.0


class TestNormalize:
    def test_min_is_zero_max_is_one(self):
        scores = {"A:1": 0.0, "A:2": 5.0, "A:3": 10.0}
        norm = _normalize(scores)
        assert norm["A:1"] == pytest.approx(0.0)
        assert norm["A:3"] == pytest.approx(1.0)

    def test_all_same_gives_zeros(self):
        scores = {"A:1": 3.0, "A:2": 3.0}
        norm = _normalize(scores)
        assert all(v == pytest.approx(0.0) for v in norm.values())

    def test_empty_returns_empty(self):
        assert _normalize({}) == {}

    def test_single_residue(self):
        norm = _normalize({"A:1": 7.5})
        assert norm["A:1"] == pytest.approx(0.0)
