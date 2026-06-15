#!/usr/bin/env python3
"""
Dispatch to the appropriate method wrapper and write a scores CSV.

The output CSV has two columns:
    residue_id  — "chain:resnum" format
    score       — normalized to [0, 1]

Usage:
    python scripts/run_method.py \
        --method   discotope \
        --pdb_id   7Z4T \
        --antigen  7Z4T_antigen_opt2.pdb \
        --option   2 \
        --output   7Z4T_discotope_option2.csv

    python scripts/run_method.py \
        --method   abemap \
        --pdb_id   7Z4T \
        --antigen  7Z4T_antigen_opt1.pdb \
        --antibody 7Z4T_antibody_opt1.pdb \
        --option   1 \
        --output   7Z4T_abemap_option1.csv

    python scripts/run_method.py \
        --method   af3 \
        --pdb_id   7Z4T \
        --antigen  7Z4T_antigen_opt5.pdb \
        --antibody 7Z4T_antibody_opt5.pdb \
        --option   5 \
        --seeds    100 --models_per_seed 5 \
        --af3_binary $AF3_BINARY \
        --weights_dir $AF3_WEIGHTS_DIR \
        --output   7Z4T_af3_option5.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval.input_options import InputOption
from epitope_eval.methods._pdb_utils import normalize_scores


def scores_to_csv(scores: dict[str, float], out_path: Path) -> None:
    import csv
    normalized = normalize_scores(scores)
    with open(out_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["residue_id", "score"])
        for res_id, score in sorted(normalized.items()):
            writer.writerow([res_id, f"{score:.6f}"])


def main() -> None:
    parser = argparse.ArgumentParser(description="Run one epitope prediction method")
    parser.add_argument("--method",    required=True,
                        choices=["discotope", "seppa", "scannet", "abemap", "af2", "af3"])
    parser.add_argument("--pdb_id",    required=True)
    parser.add_argument("--antigen",   required=True)
    parser.add_argument("--antibody",  default=None)
    parser.add_argument("--option",    required=True, type=int, choices=[1, 2, 3, 4, 5, 6])
    parser.add_argument("--output",    required=True)
    # AF2/AF3 specific
    parser.add_argument("--seeds",          type=int, default=100)
    parser.add_argument("--models_per_seed", type=int, default=5)
    parser.add_argument("--af3_binary",     default=None)
    parser.add_argument("--weights_dir",    default=None)
    # AF pre-computed results dir (AlphaFoldPredictor)
    parser.add_argument("--af_results_dir", default=None)
    args = parser.parse_args()

    antigen   = Path(args.antigen)
    antibody  = Path(args.antibody) if args.antibody else None
    option    = InputOption(args.option)
    out_path  = Path(args.output)

    method = args.method

    if method == "discotope":
        from epitope_eval.methods.discotope import DiscoTope3Predictor
        predictor = DiscoTope3Predictor()
        scores = predictor.predict(antigen, antibody, option)

    elif method == "seppa":
        from epitope_eval.methods.seppa import SEPPA3Predictor
        predictor = SEPPA3Predictor()
        scores = predictor.predict(antigen, antibody, option)

    elif method == "scannet":
        from epitope_eval.methods.scannet import ScanNetPredictor
        predictor = ScanNetPredictor()
        scores = predictor.predict(antigen, antibody, option)

    elif method == "abemap":
        from epitope_eval.methods.abemap import AbEMapPredictor
        predictor = AbEMapPredictor()
        scores = predictor.predict(antigen, antibody, option)

    elif method in ("af2", "af3"):
        af_dir = args.af_results_dir
        if af_dir is None:
            print(f"ERROR: --af_results_dir required for {method}", file=sys.stderr)
            sys.exit(1)
        from epitope_eval.methods.alphafold import AlphaFoldPredictor
        predictor = AlphaFoldPredictor(af_results_dir=af_dir)
        scores = predictor.predict(antigen, antibody, option)

    else:
        print(f"Unknown method: {method}", file=sys.stderr)
        sys.exit(1)

    scores_to_csv(scores, out_path)
    print(f"Wrote {len(scores)} residue scores → {out_path}")


if __name__ == "__main__":
    main()
