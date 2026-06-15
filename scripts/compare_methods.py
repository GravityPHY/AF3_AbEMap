#!/usr/bin/env python3
"""
Pairwise t-tests + significance table.

Compares a results CSV against expected values from paper tables.

Usage:
    python scripts/compare_methods.py \
        --results data/results/benchmark_26/ \
        --expected examples/benchmark_26/expected_results/
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))
from epitope_eval.metrics import run_ttest
from epitope_eval.report import make_roc_auc_table, make_pr_auc_table, plot_ttest_heatmap


def compare_to_expected(computed: pd.DataFrame, expected_path: Path, metric: str) -> pd.DataFrame:
    """Report absolute difference between computed and expected table values."""
    expected = pd.read_csv(expected_path, index_col=0)
    rows: list[dict] = []
    for method in expected.index:
        if method not in computed.index:
            continue
        for opt in expected.columns:
            if opt not in computed.columns:
                continue
            try:
                exp_val = float(expected.loc[method, opt].split("±")[0].strip())
                cmp_val = float(computed.loc[method, opt].split("±")[0].strip())
                rows.append({
                    "method": method,
                    "option": opt,
                    f"{metric}_expected": exp_val,
                    f"{metric}_computed": cmp_val,
                    f"{metric}_diff": abs(cmp_val - exp_val),
                })
            except (ValueError, AttributeError, TypeError):
                pass
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare results against paper values")
    parser.add_argument("--results", required=True, help="Directory with results.csv")
    parser.add_argument("--expected", required=True, help="Directory with expected_results CSVs")
    parser.add_argument("--metric", default="roc_auc", choices=["roc_auc", "pr_auc"])
    args = parser.parse_args()

    results_dir = Path(args.results)
    expected_dir = Path(args.expected)

    results = pd.read_csv(results_dir / "results.csv")

    if args.metric == "roc_auc":
        computed_table = make_roc_auc_table(results)
        expected_path = expected_dir / "table1_roc_auc.csv"
    else:
        computed_table = make_pr_auc_table(results)
        expected_path = expected_dir / "table2_pr_auc.csv"

    print(f"\nComputed {args.metric.upper()} table:")
    print(computed_table.to_string())

    if expected_path.exists():
        diff_df = compare_to_expected(computed_table, expected_path, args.metric)
        print(f"\nComparison vs paper ({args.metric.upper()}):")
        print(diff_df.to_string(index=False))
        max_diff = diff_df[f"{args.metric}_diff"].max()
        if max_diff > 0.05:
            print(f"\nWARNING: max difference {max_diff:.3f} exceeds 0.05 tolerance")
            sys.exit(1)
        else:
            print(f"\nAll values within 0.05 tolerance (max diff = {max_diff:.3f})")
    else:
        print(f"\nExpected results not found at {expected_path}; skipping comparison")

    # Pairwise t-test table
    print("\nPairwise t-test p-values:")
    for m1 in results["method"].unique():
        for m2 in results["method"].unique():
            if m1 >= m2:
                continue
            s1 = results[results["method"] == m1]["roc_auc"].tolist()
            s2 = results[results["method"] == m2]["roc_auc"].tolist()
            min_n = min(len(s1), len(s2))
            if min_n < 2:
                continue
            _, pval = run_ttest(s1[:min_n], s2[:min_n])
            sig = "*" if pval < 0.05 else ""
            print(f"  {m1} vs {m2}: p={pval:.4f}{sig}")


if __name__ == "__main__":
    main()
