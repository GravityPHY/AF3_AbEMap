"""
Integration smoke test: runs DiscoTope 3.0 end-to-end on 7Z4T (26 residues,
smallest antigen in the 26-complex benchmark).

Requires network access. Skip with:  pytest -m "not integration"

Regression criterion (from AGENTS.md):
    DiscoTope 3.0 Option 2 ROC AUC must be within 0.70 ± 0.05
"""

import subprocess
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent.parent / "src"))

import pytest

STRUCTURES_DIR = Path("data/benchmark/structures")
COMPLEXES_CSV = Path("examples/benchmark_26/complexes.csv")
SCRIPTS_DIR = Path(__file__).parent.parent.parent / "scripts"

pytestmark = pytest.mark.integration


@pytest.fixture(scope="module")
def dataset():
    from epitope_eval import BenchmarkDataset
    if not COMPLEXES_CSV.exists():
        pytest.skip(f"Complexes CSV not found: {COMPLEXES_CSV}")
    ds = BenchmarkDataset.load(COMPLEXES_CSV, STRUCTURES_DIR)
    if "7Z4T" not in ds.complexes:
        pytest.skip("7Z4T not in complexes CSV")
    pdb = STRUCTURES_DIR / "7Z4T.pdb"
    if not pdb.exists():
        pytest.skip(f"7Z4T.pdb not found at {pdb}")

    # Prepare Option 2 inputs (antigen/antibody PDBs) if not already present.
    antigen_opt2 = STRUCTURES_DIR / "7Z4T_antigen_opt2.pdb"
    if not antigen_opt2.exists():
        complex_ = ds.complexes["7Z4T"]
        ag_chains = ";".join(complex_.antigen_chains)
        ab_chains = ";".join(complex_.antibody_chains)
        subprocess.run(
            [
                sys.executable,
                str(SCRIPTS_DIR / "prepare_inputs.py"),
                "--pdb_id", "7Z4T",
                "--pdb", str(pdb),
                "--ag_chains", ag_chains,
                "--ab_chains", ab_chains,
                "--option", "2",
                "--outdir", str(STRUCTURES_DIR),
            ],
            check=True,
        )

    return ds


@pytest.fixture(scope="module")
def discotope():
    from epitope_eval.methods import DiscoTope3Predictor
    return DiscoTope3Predictor()


def test_discotope_7z4t_smoke(dataset, discotope, tmp_path):
    from epitope_eval import InputOption, run_evaluation

    results = run_evaluation(
        dataset=dataset,
        methods=[discotope],
        options=[InputOption.OPT2],
        structures_dir=STRUCTURES_DIR,
        output_dir=tmp_path,
    )

    assert not results.empty, "No results returned"
    row = results[(results["pdb_id"] == "7Z4T") & (results["option"] == 2)]
    assert not row.empty, "7Z4T Option 2 missing from results"
    roc = float(row["roc_auc"].iloc[0])
    assert 0.65 <= roc <= 0.75, (
        f"DiscoTope 3.0 Option 2 ROC AUC for 7Z4T = {roc:.3f}, "
        f"expected 0.70 ± 0.05"
    )
