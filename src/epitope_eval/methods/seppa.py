"""
SEPPA 3.0 wrapper.

Submits antigen PDB to the SEPPA 3.0 web server and parses the B-factor
column (CA atom) of the returned PDB as the per-residue epitope propensity.

Antibody-agnostic: the antibody_structure argument is ignored.

Reference server: http://badd.tongji.edu.cn/seppa3/
"""

from __future__ import annotations

import io
import time
from pathlib import Path

import requests

from ..input_options import InputOption
from .base import AbstractEpitopePredictor
from ._pdb_utils import parse_bfactor_scores

_SUBMIT_URL = "http://badd.tongji.edu.cn/seppa3/predict/"
_POLL_INTERVAL = 15


class SEPPA3Predictor(AbstractEpitopePredictor):
    """Calls the public SEPPA 3.0 web server."""

    antibody_agnostic = True

    def __init__(self, poll_interval: int = _POLL_INTERVAL, timeout: int = 900) -> None:
        self.poll_interval = poll_interval
        self.timeout = timeout

    def predict(
        self,
        antigen_structure: Path,
        antibody_structure: Path | None,
        option: InputOption,
    ) -> dict[str, float]:
        result_pdb = self._submit_and_fetch(antigen_structure)
        scores = parse_bfactor_scores(result_pdb, ca_only=True)
        return scores

    def _submit_and_fetch(self, pdb_path: Path) -> Path:
        result_path = pdb_path.parent / f"{pdb_path.stem}_seppa3.pdb"
        if result_path.exists():
            return result_path

        with open(pdb_path, "rb") as fh:
            response = requests.post(
                _SUBMIT_URL,
                files={"pdb": fh},
                timeout=30,
            )
        response.raise_for_status()

        result_url = self._parse_result_url(response.text, response.url)
        elapsed = 0
        while elapsed < self.timeout:
            time.sleep(self.poll_interval)
            elapsed += self.poll_interval
            r = requests.get(result_url, timeout=30)
            if r.status_code == 200 and r.content:
                result_path.write_bytes(r.content)
                return result_path

        raise TimeoutError(f"SEPPA 3.0 job timed out after {self.timeout}s for {pdb_path}")

    @staticmethod
    def _parse_result_url(html: str, base_url: str) -> str:
        import re
        match = re.search(r'href="([^"]*\.pdb)"', html)
        if match:
            href = match.group(1)
            if href.startswith("http"):
                return href
            from urllib.parse import urljoin
            return urljoin(base_url, href)
        raise ValueError(f"Could not find result PDB URL in SEPPA response:\n{html[:500]}")
