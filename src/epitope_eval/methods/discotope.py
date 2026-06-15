"""
DiscoTope 3.0 wrapper — local installation.

Calls the DiscoTope 3.0 CLI (conda env: inverse) via subprocess.
DiscoTope splits the input PDB into single-chain files internally, embeds
each chain with ESM-IF1, and runs an ensemble of 100 XGBoost models.

Output CSVs: {out_dir}/{stem}/{stem}_{chain}_discotope3.csv
Columns include `chain` and `res_id` (original PDB residue numbers).

Antibody-agnostic: the antibody_structure argument is ignored.

Reference: https://github.com/Magnushhoie/discotope3_web
"""

from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from ..input_options import InputOption
from .base import AbstractEpitopePredictor

_DISCOTOPE3_DIR = Path("/projectnb2/docking/imhaoyu/25_epitope_pLM/DiscoTope-3.0")
_DISCOTOPE3_SCRIPT = _DISCOTOPE3_DIR / "discotope3" / "main.py"
_MODELS_DIR = _DISCOTOPE3_DIR / "models"
_CONDA_ENV = "inverse"


class DiscoTope3Predictor(AbstractEpitopePredictor):
    """Runs the local DiscoTope 3.0 installation via subprocess."""

    antibody_agnostic = True

    def __init__(self, cpu_only: bool = True) -> None:
        self.cpu_only = cpu_only

    def predict(
        self,
        antigen_structure: Path,
        antibody_structure: Path | None,
        option: InputOption,
    ) -> dict[str, float]:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            self._run_discotope(antigen_structure, tmp_path)
            return self._parse_output(antigen_structure, tmp_path)

    def _run_discotope(self, pdb_path: Path, out_dir: Path) -> None:
        cmd = [
            "conda", "run", "-n", _CONDA_ENV, "--no-capture-output",
            "python", str(_DISCOTOPE3_SCRIPT),
            "--pdb_or_zip_file", str(pdb_path.resolve()),
            "--struc_type", "solved",
            "--out_dir", str(out_dir),
            "--models_dir", str(_MODELS_DIR),
        ]
        if self.cpu_only:
            cmd.append("--cpu_only")

        subprocess.run(
            cmd,
            check=True,
            cwd=str(_DISCOTOPE3_DIR),
            capture_output=True,
        )

    def _parse_output(self, pdb_path: Path, out_dir: Path) -> dict[str, float]:
        """
        Read per-chain CSVs. The `chain` and `res_id` columns directly give
        the original PDB chain ID and residue number.
        """
        stem = pdb_path.stem
        chain_dir = out_dir / stem
        csv_files = list(chain_dir.glob("*_discotope3.csv"))

        scores: dict[str, float] = {}
        for csv_file in csv_files:
            df = pd.read_csv(csv_file)
            for _, row in df.iterrows():
                key = f"{row['chain']}:{int(row['res_id'])}"
                scores[key] = float(row["DiscoTope-3.0_score"])

        return scores
