"""
Unit tests for AlphaFoldPredictor and AF2 chain mapping.
"""

import sys
import textwrap
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent.parent / "src"))

import pytest
from epitope_eval.benchmark import BenchmarkDataset
from epitope_eval.methods.alphafold import AlphaFoldPredictor
from epitope_eval.input_options import InputOption

# Minimal complexes CSV with AF2 chain columns covering diverse cases
_COMPLEXES_CSV = textwrap.dedent("""\
    pdb_id,antigen_chains,antibody_chains,af2_antigen_chains,af2_antibody_chains,notes
    7SGM,A,H;L,A,B;C,
    7T73,E,H;L,C,A;B,antibody-first
    7TFO,A,H;L,A,C;D,extra chain B
    8GV6,C;D,H;G,A;B,C;D,multimeric antigen
    8F8X,B,C,A,B,nanobody
""")

# Minimal AF2 model PDB: antigen chain A (2 residues), antibody chain B (1 residue)
# Antibody CA at origin; antigen CA at 2 Å and 15 Å
_MINI_AF2_PDB = textwrap.dedent("""\
    ATOM      1  CA  ALA A   1       2.000   0.000   0.000  1.00 50.00           C
    ATOM      2  CA  GLY A   2      15.000   0.000   0.000  1.00 50.00           C
    ATOM      3  CA  LEU B   1       0.000   0.000   0.000  1.00 50.00           C
    END
""")

# Minimal PDB with antigen=C, antibody=A,B (like 7T73)
_MINI_AF2_PDB_ALT = textwrap.dedent("""\
    ATOM      1  CA  LEU A   1       0.000   0.000   0.000  1.00 50.00           C
    ATOM      2  CA  LEU B   1       1.000   0.000   0.000  1.00 50.00           C
    ATOM      3  CA  ALA C   1       2.500   0.000   0.000  1.00 50.00           C
    ATOM      4  CA  GLY C   2      15.000   0.000   0.000  1.00 50.00           C
    END
""")


@pytest.fixture
def dataset_with_af2(tmp_path):
    csv_path = tmp_path / "complexes.csv"
    csv_path.write_text(_COMPLEXES_CSV)
    # Create minimal bound PDBs so validate() doesn't complain
    for pdb_id in ["7SGM", "7T73", "7TFO", "8GV6", "8F8X"]:
        (tmp_path / f"{pdb_id}.pdb").write_text("END\n")
    return BenchmarkDataset.load(csv_path, tmp_path)


class TestAF2ChainMapLoading:
    def test_load_af2_chains(self, dataset_with_af2):
        c = dataset_with_af2.complexes["7T73"]
        assert c.af2_antigen_chains == ["C"]
        assert c.af2_antibody_chains == ["A", "B"]

    def test_load_multimeric_antigen(self, dataset_with_af2):
        c = dataset_with_af2.complexes["8GV6"]
        assert c.af2_antigen_chains == ["A", "B"]
        assert c.af2_antibody_chains == ["C", "D"]

    def test_load_single_antibody_chain(self, dataset_with_af2):
        c = dataset_with_af2.complexes["8F8X"]
        assert c.af2_antigen_chains == ["A"]
        assert c.af2_antibody_chains == ["B"]

    def test_get_af2_chain_map(self, dataset_with_af2):
        chain_map = dataset_with_af2.get_af2_chain_map()
        assert "7T73" in chain_map
        assert chain_map["7T73"]["antigen"] == ["C"]
        assert chain_map["7T73"]["antibody"] == ["A", "B"]
        assert chain_map["7SGM"]["antigen"] == ["A"]
        assert chain_map["7SGM"]["antibody"] == ["B", "C"]

    def test_chain_map_all_complexes(self, dataset_with_af2):
        chain_map = dataset_with_af2.get_af2_chain_map()
        # All 5 complexes in test CSV have AF2 chains defined
        assert len(chain_map) == 5


class TestAlphaFoldPredictor:
    def test_default_chains_used_when_no_chain_map(self, tmp_path):
        pdb_dir = tmp_path / "7SGM"
        pdb_dir.mkdir()
        (pdb_dir / "model_0.pdb").write_text(_MINI_AF2_PDB)

        predictor = AlphaFoldPredictor(tmp_path)
        antigen_pdb = tmp_path / "7SGM_antigen_opt6.pdb"
        antigen_pdb.write_text("END\n")

        scores = predictor.predict(antigen_pdb, None, InputOption.OPT6)
        # A:1 is within 5 Å of B:1 → gets a contact count → appears in scores
        # A:2 is 15 Å away → no contacts → absent from scores
        assert "A:1" in scores
        assert "A:2" not in scores

    def test_chain_map_override(self, tmp_path):
        # Model has antigen=C, antibody=A,B (like 7T73)
        pdb_dir = tmp_path / "7T73"
        pdb_dir.mkdir()
        (pdb_dir / "model_0.pdb").write_text(_MINI_AF2_PDB_ALT)

        chain_map = {"7T73": {"antigen": ["C"], "antibody": ["A", "B"]}}
        predictor = AlphaFoldPredictor(tmp_path, chain_map=chain_map)
        antigen_pdb = tmp_path / "7T73_antigen_opt6.pdb"
        antigen_pdb.write_text("END\n")

        scores = predictor.predict(antigen_pdb, None, InputOption.OPT6)
        # C:1 is within 2.5 Å of antibody atoms A:1/B:1 → appears in scores
        # C:2 is 15 Å away → absent from scores
        assert "C:1" in scores
        assert "C:2" not in scores

    def test_chain_map_from_benchmark(self, tmp_path, dataset_with_af2):
        pdb_dir = tmp_path / "7T73"
        pdb_dir.mkdir()
        (pdb_dir / "model_0.pdb").write_text(_MINI_AF2_PDB_ALT)

        chain_map = dataset_with_af2.get_af2_chain_map()
        predictor = AlphaFoldPredictor(tmp_path, chain_map=chain_map)
        antigen_pdb = tmp_path / "7T73_antigen_opt6.pdb"
        antigen_pdb.write_text("END\n")

        scores = predictor.predict(antigen_pdb, None, InputOption.OPT6)
        assert "C:1" in scores

    def test_raises_for_non_predicted_option(self, tmp_path):
        predictor = AlphaFoldPredictor(tmp_path)
        antigen_pdb = tmp_path / "7SGM_antigen_opt1.pdb"
        antigen_pdb.write_text("END\n")
        with pytest.raises(ValueError, match="Options 5 and 6"):
            predictor.predict(antigen_pdb, None, InputOption.OPT1)

    def test_raises_when_dir_missing(self, tmp_path):
        predictor = AlphaFoldPredictor(tmp_path)
        antigen_pdb = tmp_path / "XXXX_antigen_opt6.pdb"
        antigen_pdb.write_text("END\n")
        with pytest.raises(FileNotFoundError):
            predictor.predict(antigen_pdb, None, InputOption.OPT6)

    def test_supports_option_5_and_6(self, tmp_path):
        predictor = AlphaFoldPredictor(tmp_path)
        assert predictor.supports_option(InputOption.OPT5)
        assert predictor.supports_option(InputOption.OPT6)
        assert not predictor.supports_option(InputOption.OPT1)
        assert not predictor.supports_option(InputOption.OPT3)
