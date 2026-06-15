#!/usr/bin/env python3
"""
Aggregate all per-complex metrics JSONs into summary tables (Table 1 and Table 2).

Usage:
    python scripts/aggregate_results.py \
        --metrics_dir data/results/<run_id>/metrics/ \
        --outdir      data/results/<run_id>/tables/
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from epitope_eval.metrics import run_ttest


def load_all_metrics(metrics_dir: Path) -> pd.DataFrame:
    records = []
    for json_path in sorted(metrics_dir.glob("*_metrics.json")):
        try:
            rec = json.loads(json_path.read_text())
            if rec.get("roc_auc") is not None:
                records.append(rec)
        except Exception as exc:
            print(f"WARNING: could not parse {json_path}: {exc}")
    return pd.DataFrame(records)


def make_summary_table(df: pd.DataFrame, metric: str) -> pd.DataFrame:
    """Mean ± SE per (method, option), formatted as strings."""
    pivot = (
        df.groupby(["method", "option"])[metric]
        .agg(["mean", "sem"])
        .reset_index()
    )
    pivot["value"] = pivot.apply(
        lambda r: f"{r['mean']:.3f} ± {r['sem']:.3f}", axis=1
    )
    table = pivot.pivot(index="method", columns="option", values="value")
    table.columns.name = "Option"
    return table


def make_ttest_table(df: pd.DataFrame, metric: str = "roc_auc") -> pd.DataFrame:
    """Pairwise paired t-test p-values across methods."""
    methods = sorted(df["method"].unique())
    records = []
    for m1 in methods:
        for m2 in methods:
            if m1 >= m2:
                continue
            s1 = df[df["method"] == m1].groupby("pdb_id")[metric].mean().tolist()
            s2 = df[df["method"] == m2].groupby("pdb_id")[metric].mean().tolist()
            n = min(len(s1), len(s2))
            if n < 2:
                continue
            _, pval = run_ttest(s1[:n], s2[:n])
            records.append({"method_a": m1, "method_b": m2, "p_value": round(pval, 6),
                            "significant": pval < 0.05})
    return pd.DataFrame(records)


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate metrics into tables")
    parser.add_argument("--metrics_dir", required=True)
    parser.add_argument("--outdir",      required=True)
    args = parser.parse_args()

    metrics_dir = Path(args.metrics_dir)
    outdir      = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = load_all_metrics(metrics_dir)
    if df.empty:
        print("No metrics found — nothing to aggregate.", file=sys.stderr)
        sys.exit(1)

    print(f"Loaded {len(df)} metric records for {df['pdb_id'].nunique()} complexes, "
          f"{df['method'].nunique()} methods, {df['option'].nunique()} options")

    roc_table = make_summary_table(df, "roc_auc")
    pr_table  = make_summary_table(df, "pr_auc")
    tt_table  = make_ttest_table(df)

    roc_path = outdir / "table1_roc_auc.csv"
    pr_path  = outdir / "table2_pr_auc.csv"
    tt_path  = outdir / "ttest_pvalues.csv"

    roc_table.to_csv(roc_path)
    pr_table.to_csv(pr_path)
    tt_table.to_csv(tt_path, index=False)

    print(f"\nTable 1 (ROC AUC):\n{roc_table.to_string()}")
    print(f"\nTable 2 (PR AUC):\n{pr_table.to_string()}")
    print(f"\nSaved → {roc_path}, {pr_path}, {tt_path}")


if __name__ == "__main__":
    main()
