"""
ScanNet wrapper — local installation.

Calls the local ScanNet predict_bindingsites.py (conda env: py_scannet) in
epitope mode without MSA (--noMSA), which is how the paper benchmark was run.

Output CSV columns: Model, Chain, Residue Index, Sequence, Binding site probability
Output path: {out_dir}/{stem}_single_ScanNet_epitope_noMSA/predictions_{stem}.csv

Antibody-agnostic: the antibody_structure argument is ignored.

Reference: /projectnb2/docking/imhaoyu/25_epitope_pLM/ScanNet/
"""

from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from ..input_options import InputOption
from .base import AbstractEpitopePredictor

_SCANNET_DIR = Path("/projectnb2/docking/imhaoyu/25_epitope_pLM/ScanNet")
_SCANNET_SCRIPT = _SCANNET_DIR / "predict_bindingsites.py"
_CONDA_ENV = "py_scannet"


class ScanNetPredictor(AbstractEpitopePredictor):
    """Runs the local ScanNet installation via subprocess."""

    antibody_agnostic = True

    def predict(
        self,
        antigen_structure: Path,
        antibody_structure: Path | None,
        option: InputOption,
    ) -> dict[str, float]:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            self._run_scannet(antigen_structure, tmp_path)
            return self._parse_output(antigen_structure, tmp_path)

    def _run_scannet(self, pdb_path: Path, out_dir: Path) -> None:
        cmd = [
            "conda", "run", "-n", _CONDA_ENV, "--no-capture-output",
            "python", str(_SCANNET_SCRIPT),
            str(pdb_path.resolve()),
            "--mode", "epitope",
            "--noMSA",
            "--predictions_folder", str(out_dir) + "/",
        ]
        subprocess.run(
            cmd,
            check=True,
            cwd=str(_SCANNET_DIR),
            capture_output=True,
        )

    def _parse_output(self, pdb_path: Path, out_dir: Path) -> dict[str, float]:
        stem = pdb_path.stem
        csv_path = out_dir / f"{stem}_single_ScanNet_epitope_noMSA" / f"predictions_{stem}.csv"
        df = pd.read_csv(csv_path)
        scores: dict[str, float] = {}
        for _, row in df.iterrows():
            key = f"{row['Chain']}:{int(row['Residue Index'])}"
            scores[key] = float(row["Binding site probability"])
        return scores
