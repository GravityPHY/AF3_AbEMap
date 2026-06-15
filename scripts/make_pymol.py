#!/usr/bin/env python3
"""
Generate PyMOL .pse session and companion .py script for one complex.

Usage:
    python scripts/make_pymol.py \
        --pdb_id  7Z4T \
        --antigen path/to/7Z4T_antigen_opt1.pdb \
        --epitope 7Z4T_epitope.txt \
        --scores  7Z4T_discotope_option1.csv 7Z4T_abemap_option1.csv \
        --outdir  data/results/<run_id>/pymol/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval.visualization import generate_pymol_session


def load_scores(path: Path) -> tuple[str, dict[str, float]]:
    """Return (method_name, scores_dict) inferred from filename."""
    df = pd.read_csv(path)
    scores = dict(zip(df["residue_id"], df["score"]))
    # infer method name from filename pattern: <pdb_id>_<method>_option<N>.csv
    stem = path.stem  # e.g. "7Z4T_discotope_option2"
    parts = stem.split("_")
    method = parts[1] if len(parts) >= 2 else stem
    return method, scores


def load_epitope(path: Path) -> set[str]:
    return {l.strip() for l in path.read_text().splitlines() if l.strip()}


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate PyMOL session for one complex")
    parser.add_argument("--pdb_id",  required=True)
    parser.add_argument("--antigen", required=True)
    parser.add_argument("--epitope", required=True)
    parser.add_argument("--scores",  nargs="+", required=True,
                        help="One or more scores CSV files (one per method)")
    parser.add_argument("--outdir",  required=True)
    args = parser.parse_args()

    outdir  = Path(args.outdir)
    antigen = Path(args.antigen)
    epitope = load_epitope(Path(args.epitope))

    all_scores: dict[str, dict[str, float]] = {}
    for scores_path in args.scores:
        method, scores = load_scores(Path(scores_path))
        all_scores[method] = scores

    generate_pymol_session(
        pdb_id=args.pdb_id,
        antigen_pdb=antigen,
        scores=all_scores,
        epitope_residues=epitope,
        output_dir=outdir,
    )
    print(f"PyMOL session written to {outdir / 'pymol' / args.pdb_id}.pse")


if __name__ == "__main__":
    main()
