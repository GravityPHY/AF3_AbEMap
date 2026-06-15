"""
Shared utilities for parsing method-output PDB files.

All methods output scores as B-factors in PDB files. Two extraction modes:
  - ca_only=True:  use the CA atom B-factor (DiscoTope, ScanNet, SEPPA)
  - ca_only=False: sum all atomic B-factors per residue (AbEMap)
"""

from __future__ import annotations

import warnings
from pathlib import Path

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa


def parse_bfactor_scores(
    pdb_path: Path,
    chains: list[str] | None = None,
    ca_only: bool = True,
) -> dict[str, float]:
    """
    Extract per-residue scores from B-factors in a method-output PDB.

    Args:
        pdb_path: Path to PDB file with scores in the B-factor column.
        chains: Which chains to extract (None = all chains).
        ca_only: If True, use CA atom B-factor; if False, sum all atoms.

    Returns:
        dict mapping "chain:resnum" to score.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("scored", str(pdb_path))

    model = next(structure.get_models())
    scores: dict[str, float] = {}

    for chain in model:
        if chains is not None and chain.id not in chains:
            continue
        for residue in chain:
            if not is_aa(residue) or residue.id[0] != " ":
                continue
            res_id = f"{chain.id}:{residue.id[1]}"
            if ca_only:
                if "CA" in residue:
                    scores[res_id] = residue["CA"].get_bfactor()
            else:
                atoms = [a for a in residue.get_atoms() if a.element != "H"]
                if atoms:
                    scores[res_id] = sum(a.get_bfactor() for a in atoms)

    return scores


def normalize_scores(scores: dict[str, float]) -> dict[str, float]:
    """Min-max normalize scores to [0, 1]."""
    if not scores:
        return scores
    vals = list(scores.values())
    lo, hi = min(vals), max(vals)
    if hi == lo:
        return {k: 0.0 for k in scores}
    return {k: (v - lo) / (hi - lo) for k, v in scores.items()}
