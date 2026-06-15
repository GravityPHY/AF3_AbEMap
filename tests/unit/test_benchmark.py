"""
Unit tests for BenchmarkDataset using a minimal synthetic PDB fixture.
External PDB downloads are mocked.
"""

import sys
import tempfile
import textwrap
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent.parent / "src"))

import pytest
from epitope_eval.benchmark import BenchmarkDataset, Complex

# Minimal synthetic PDB: antigen chain A (3 residues), antibody chain H (1 residue)
# Antibody residue at (0,0,0); antigen residues at (2,0,0), (10,0,0), (20,0,0)
# Residue A:1 is within 5 Å of H:1; A:2 and A:3 are not.
_MINI_PDB = textwrap.dedent("""\
    ATOM      1  CA  ALA A   1       2.000   0.000   0.000  1.00  0.00           C
    ATOM      2  CA  GLY A   2      10.000   0.000   0.000  1.00  0.00           C
    ATOM      3  CA  VAL A   3      20.000   0.000   0.000  1.00  0.00           C
    ATOM      4  CA  LEU H   1       0.000   0.000   0.000  1.00  0.00           C
    END
""")

_COMPLEXES_CSV = textwrap.dedent("""\
    pdb_id,antigen_chains,antibody_chains,notes
    TEST,A,H,mini test complex
""")


@pytest.fixture
def mini_dataset(tmp_path):
    """Create a temporary dataset with the synthetic PDB."""
    pdb_path = tmp_path / "TEST.pdb"
    pdb_path.write_text(_MINI_PDB)

    csv_path = tmp_path / "complexes.csv"
    csv_path.write_text(_COMPLEXES_CSV)

    return BenchmarkDataset.load(csv_path, tmp_path)


class TestBenchmarkDataset:
    def test_load(self, mini_dataset):
        assert len(mini_dataset) == 1
        assert "TEST" in mini_dataset.complexes

    def test_validate_exists(self, mini_dataset):
        missing = mini_dataset.validate()
        assert missing == []

    def test_validate_missing(self, tmp_path):
        csv_path = tmp_path / "complexes.csv"
        csv_path.write_text(_COMPLEXES_CSV)
        ds = BenchmarkDataset.load(csv_path, tmp_path / "nonexistent")
        missing = ds.validate()
        assert len(missing) == 1

    def test_epitope_residues(self, mini_dataset):
        epitope = mini_dataset.get_epitope_residues("TEST")
        # A:1 is at distance 2 Å from H:1 → should be epitope
        assert "A:1" in epitope
        # A:2 is at 10 Å → not epitope
        assert "A:2" not in epitope

    def test_epitope_caching(self, mini_dataset):
        epi1 = mini_dataset.get_epitope_residues("TEST")
        epi2 = mini_dataset.get_epitope_residues("TEST")
        assert epi1 is epi2  # same object from cache

    def test_get_antigen_residues(self, mini_dataset):
        residues = mini_dataset.get_antigen_residues("TEST")
        assert "A:1" in residues
        assert "A:2" in residues
        assert "A:3" in residues
        assert "H:1" not in residues  # antibody chain excluded

    def test_iter(self, mini_dataset):
        complexes = list(mini_dataset)
        assert len(complexes) == 1
        assert complexes[0].pdb_id == "TEST"
