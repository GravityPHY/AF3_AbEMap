#!/usr/bin/env python3
"""
CLI entry point for running the full evaluation benchmark.

Usage:
    python scripts/run_benchmark.py \
        --complexes examples/benchmark_26/complexes.csv \
        --methods discotope seppa scannet abemap af3 \
        --options 1 2 3 4 5 6 \
        --structures data/benchmark/structures/ \
        --output data/results/benchmark_26/

    # RSV case study with visualization
    python scripts/run_benchmark.py \
        --complexes examples/rsv_case_study/complexes.csv \
        --methods discotope abemap af3 \
        --options 1 2 5 \
        --structures data/benchmark/structures/ \
        --output data/results/rsv/ \
        --visualize
"""

import argparse
import sys
from pathlib import Path

# Make src importable without install
sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval import BenchmarkDataset, InputOption, run_evaluation
from epitope_eval.methods import (
    DiscoTope3Predictor,
    SEPPA3Predictor,
    ScanNetPredictor,
    AbEMapPredictor,
    AlphaFoldPredictor,
)
from epitope_eval.report import (
    make_roc_auc_table,
    make_pr_auc_table,
    plot_roc_curves,
    plot_pr_curves,
    plot_ttest_heatmap,
)

def _make_af_predictor(af_dir: str | None, chain_map: dict) -> AlphaFoldPredictor:
    return AlphaFoldPredictor(
        af_results_dir=af_dir or "data/af2_results",
        chain_map=chain_map,
    )


def build_methods(names: list[str], af_results_dir: str | None, chain_map: dict):
    registry = {
        "discotope": lambda: DiscoTope3Predictor(),
        "seppa": lambda: SEPPA3Predictor(),
        "scannet": lambda: ScanNetPredictor(),
        "abemap": lambda: AbEMapPredictor(),
        "af2": lambda: _make_af_predictor(af_results_dir, chain_map),
        "af3": lambda: _make_af_predictor(af_results_dir, chain_map),
    }
    methods = []
    for name in names:
        if name not in registry:
            print(f"Unknown method: {name}. Valid: {list(registry)}", file=sys.stderr)
            sys.exit(1)
        methods.append(registry[name]())
    return methods


def main() -> None:
    parser = argparse.ArgumentParser(description="Run epitope prediction benchmark")
    parser.add_argument("--complexes", required=True)
    parser.add_argument("--methods", nargs="+", required=True,
                        choices=list(METHOD_REGISTRY))
    parser.add_argument("--options", nargs="+", type=int, default=[1, 2],
                        choices=[1, 2, 3, 4, 5, 6])
    parser.add_argument("--structures", default="data/benchmark/structures/",
                        help="Directory with structure PDBs")
    parser.add_argument("--output", required=True)
    parser.add_argument("--af-results-dir", default=None,
                        help="Directory with pre-computed AF model ensembles")
    parser.add_argument("--visualize", action="store_true",
                        help="Generate PyMOL .pse sessions")
    args = parser.parse_args()

    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)
    figures_dir = output_dir / "figures"
    figures_dir.mkdir(exist_ok=True)

    dataset = BenchmarkDataset.load(args.complexes, args.structures)
    missing = dataset.validate()
    if missing:
        print(f"WARNING: {len(missing)} structure(s) not found. Run download_structures.py first.")
        for m in missing[:5]:
            print(f"  {m}")

    chain_map = dataset.get_af2_chain_map()
    methods = build_methods(args.methods, args.af_results_dir, chain_map)
    options = [InputOption(o) for o in args.options]

    print(f"Running {len(methods)} methods × {len(options)} options × {len(dataset)} complexes")
    results = run_evaluation(dataset, methods, options, args.structures, output_dir)

    results.to_csv(output_dir / "results.csv", index=False)
    print(f"Results saved to {output_dir / 'results.csv'}")

    roc_table = make_roc_auc_table(results)
    pr_table = make_pr_auc_table(results)
    roc_table.to_csv(output_dir / "table1_roc_auc.csv")
    pr_table.to_csv(output_dir / "table2_pr_auc.csv")
    print("Tables saved.")

    if len(results["method"].unique()) > 1:
        plot_ttest_heatmap(results, output_path=figures_dir / "ttest_heatmap.png")

    if args.visualize:
        from epitope_eval.visualization import generate_pymol_session
        for complex_ in dataset:
            pdb_id = complex_.pdb_id
            antigen_pdb = Path(args.structures) / "bound" / f"{pdb_id}_antigen.pdb"
            if not antigen_pdb.exists():
                continue
            method_scores: dict[str, dict[str, float]] = {}
            for method in methods:
                subset = results[
                    (results["pdb_id"] == pdb_id) & (results["method"] == method.name)
                ]
                if subset.empty:
                    continue
                raw_csv = output_dir / "raw" / f"{pdb_id}_{method.name}_opt{options[0].value}.csv"
                if raw_csv.exists():
                    import pandas as pd
                    df = pd.read_csv(raw_csv)
                    method_scores[method.name] = dict(zip(df["residue_id"], df["score"]))
            if method_scores:
                epitope = dataset.get_epitope_residues(pdb_id)
                generate_pymol_session(pdb_id, antigen_pdb, method_scores, epitope, output_dir)

    print("Done.")


if __name__ == "__main__":
    main()
