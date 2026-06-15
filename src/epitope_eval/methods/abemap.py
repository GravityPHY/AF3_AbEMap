"""
ClusPro AbEMap wrapper.

Submits antigen+antibody PDB pair to the ClusPro AbEMap server.
Scores are parsed as the **sum of all atomic B-factors** per residue
(reference: utils.get_sequence_bfactor_rank(..., sum=True)).

Antibody-specific: requires both antigen and antibody structures.

Reference server: https://abemap.cluspro.org/
"""

from __future__ import annotations

import time
import zipfile
import io
from pathlib import Path

import requests

from ..input_options import InputOption
from .base import AbstractEpitopePredictor
from ._pdb_utils import parse_bfactor_scores

_SUBMIT_URL = "https://abemap.cluspro.org/submit"
_POLL_INTERVAL = 30


class AbEMapPredictor(AbstractEpitopePredictor):
    """Calls the ClusPro AbEMap web server."""

    antibody_agnostic = False

    def __init__(self, poll_interval: int = _POLL_INTERVAL, timeout: int = 3600) -> None:
        self.poll_interval = poll_interval
        self.timeout = timeout

    def predict(
        self,
        antigen_structure: Path,
        antibody_structure: Path | None,
        option: InputOption,
    ) -> dict[str, float]:
        if antibody_structure is None:
            raise ValueError(f"{self.name} requires an antibody structure.")
        result_pdb = self._submit_and_fetch(antigen_structure, antibody_structure)
        # AbEMap: sum all atomic B-factors per antigen residue
        scores = parse_bfactor_scores(result_pdb, ca_only=False)
        return scores

    def _submit_and_fetch(self, antigen_pdb: Path, antibody_pdb: Path) -> Path:
        tag = f"{antigen_pdb.stem}_abemap"
        result_path = antigen_pdb.parent / f"{tag}.pdb"
        if result_path.exists():
            return result_path

        with open(antigen_pdb, "rb") as ag, open(antibody_pdb, "rb") as ab:
            response = requests.post(
                _SUBMIT_URL,
                files={"antigen": ag, "antibody": ab},
                timeout=60,
            )
        response.raise_for_status()

        result_url = self._parse_result_url(response.text)
        elapsed = 0
        while elapsed < self.timeout:
            time.sleep(self.poll_interval)
            elapsed += self.poll_interval
            r = requests.get(result_url, timeout=60)
            if r.status_code == 200 and r.content:
                self._save_result(r, result_path)
                return result_path

        raise TimeoutError(f"AbEMap job timed out after {self.timeout}s for {antigen_pdb}")

    @staticmethod
    def _parse_result_url(html: str) -> str:
        import re
        match = re.search(r'href="([^"]+)"', html)
        if match:
            return match.group(1)
        raise ValueError(f"Could not find AbEMap result URL:\n{html[:500]}")

    @staticmethod
    def _save_result(response: requests.Response, out_path: Path) -> None:
        content_type = response.headers.get("Content-Type", "")
        if "zip" in content_type:
            with zipfile.ZipFile(io.BytesIO(response.content)) as zf:
                for name in zf.namelist():
                    if name.endswith(".pdb"):
                        out_path.write_bytes(zf.read(name))
                        return
        else:
            out_path.write_bytes(response.content)
