"""
PyMOL session generation for per-complex epitope visualization.

For each complex, writes:
  <pdb_id>.pse  — multi-state PyMOL session:
      State 1: ground-truth epitope (dark blue)
      State 2+: one state per method, color ramp white→yellow→blue
  <pdb_id>.py   — companion PyMOL script that reproduces the session

Color ramp matches the paper (Figures 2-4):
    0.0 → white  (1.0, 1.0, 1.0)
    0.5 → yellow (1.0, 1.0, 0.0)
    1.0 → blue   (0.0, 0.0, 1.0)

Scores are min-max normalized per complex before coloring.
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import numpy as np


def generate_pymol_session(
    pdb_id: str,
    antigen_pdb: Path,
    scores: dict[str, dict[str, float]],
    epitope_residues: set[str],
    output_dir: Path,
) -> None:
    """
    Write <pdb_id>.pse and <pdb_id>.py to output_dir/pymol/.

    Args:
        pdb_id: PDB identifier.
        antigen_pdb: Path to the antigen PDB used for display coordinates.
        scores: {method_name: {residue_id: score}}.
        epitope_residues: Set of "chain:resnum" strings for ground truth.
        output_dir: Parent output directory; files go into output_dir/pymol/.
    """
    pymol_dir = Path(output_dir) / "pymol"
    pymol_dir.mkdir(parents=True, exist_ok=True)

    py_script = _build_pymol_script(pdb_id, antigen_pdb, scores, epitope_residues)

    script_path = pymol_dir / f"{pdb_id}.py"
    script_path.write_text(py_script)

    session_path = pymol_dir / f"{pdb_id}.pse"
    _run_pymol_headless(py_script, session_path)


def _run_pymol_headless(script: str, session_path: Path) -> None:
    """Execute the PyMOL script headlessly and save the .pse session."""
    try:
        import pymol2
    except ImportError:
        raise ImportError(
            "pymol2 is required for visualization. "
            "Install it with: conda install -c conda-forge pymol-open-source"
        )

    with pymol2.PyMOL() as pymol:
        pymol.cmd.do(script)
        pymol.cmd.save(str(session_path))


def _build_pymol_script(
    pdb_id: str,
    antigen_pdb: Path,
    scores: dict[str, dict[str, float]],
    epitope_residues: set[str],
) -> str:
    """Return a PyMOL command string that builds the multi-state session."""
    lines: list[str] = [
        "reinitialize",
        f"load {antigen_pdb}, {pdb_id}_gt",
        "hide everything",
        f"show cartoon, {pdb_id}_gt",
        "color white",
    ]

    # State 1: ground truth — dark blue epitope, white non-epitope
    if epitope_residues:
        epi_sel = _residues_to_selection(epitope_residues, pdb_id + "_gt")
        lines += [
            f"select epitope_gt, {epi_sel}",
            "color 0x0000CC, epitope_gt",
        ]

    # States 2+: one per method
    for method_name, method_scores in scores.items():
        norm = _normalize(method_scores)
        lines += [
            f"load {antigen_pdb}, {pdb_id}_{method_name}",
            f"hide everything, {pdb_id}_{method_name}",
            f"show cartoon, {pdb_id}_{method_name}",
        ]
        for res_id, score in norm.items():
            rgb = _score_to_rgb(score)
            hex_color = f"0x{int(rgb[0]*255):02X}{int(rgb[1]*255):02X}{int(rgb[2]*255):02X}"
            chain, resnum = res_id.split(":")
            sel = f"{pdb_id}_{method_name} and chain {chain} and resi {resnum}"
            lines.append(f"color {hex_color}, {sel}")

    lines.append("zoom")
    return "\n".join(lines)


def _residues_to_selection(residue_ids: set[str], obj: str) -> str:
    parts: list[str] = []
    for res_id in residue_ids:
        chain, resnum = res_id.split(":")
        parts.append(f"({obj} and chain {chain} and resi {resnum})")
    return " or ".join(parts) if parts else "none"


def _normalize(scores: dict[str, float]) -> dict[str, float]:
    if not scores:
        return {}
    vals = np.array(list(scores.values()))
    lo, hi = vals.min(), vals.max()
    if hi == lo:
        return {k: 0.0 for k in scores}
    return {k: float((v - lo) / (hi - lo)) for k, v in scores.items()}


def _score_to_rgb(score: float) -> tuple[float, float, float]:
    """
    Color ramp:
        0.0 → white  (1, 1, 1)
        0.5 → yellow (1, 1, 0)
        1.0 → blue   (0, 0, 1)
    """
    score = max(0.0, min(1.0, score))
    if score <= 0.5:
        t = score / 0.5
        # white → yellow: decrease B channel
        r, g, b = 1.0, 1.0, 1.0 - t
    else:
        t = (score - 0.5) / 0.5
        # yellow → blue: decrease R and G, increase B
        r, g, b = 1.0 - t, 1.0 - t, t
    return r, g, b
