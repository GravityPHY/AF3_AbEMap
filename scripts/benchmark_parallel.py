#!/usr/bin/env python3
"""
Benchmark parallel speedup of af3_scores_to_bfactor scoring loop.

Runs the contact-scoring step with workers = 1, 2, 4, 8 and saves
a slide-style PNG with wall time and speedup.

Usage:
    conda run -n epitope-base python scripts/benchmark_parallel.py \\
        --complex-dir /Users/gravityphy/Downloads/AF3100seeds/7z4t \\
        --antigen-chains I \\
        --antibody-chains H L \\
        --output benchmark_parallel.png
"""

from __future__ import annotations

import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).parent))
from af3_scores_to_bfactor import collect_models, _score_model_worker


def run_scoring(models: list[dict], antigen_chains: list[str],
                antibody_chains: list[str], workers: int) -> float:
    """Score all models with the given worker count; return wall time in seconds."""
    worker_args = [
        (m["cif"], antigen_chains, antibody_chains, m["iptm"], models[0]["iptm"])
        for m in models
    ]
    t0 = time.perf_counter()
    contact_scores: dict[str, float] = {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for partial in executor.map(_score_model_worker, worker_args):
            for res_id, score in partial.items():
                contact_scores[res_id] = contact_scores.get(res_id, 0.0) + score
    return time.perf_counter() - t0


def make_slide(worker_counts: list[int], times: list[float],
               n_models: int, output_path: Path) -> None:
    speedups = [times[0] / t for t in times]

    # ── layout ──────────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(14, 7.875), facecolor="#0D1117")   # 16:9 slide
    fig.patch.set_facecolor("#0D1117")

    gs = fig.add_gridspec(1, 2, left=0.08, right=0.95, top=0.78, bottom=0.18,
                          wspace=0.38)
    ax_time   = fig.add_subplot(gs[0])
    ax_speed  = fig.add_subplot(gs[1])

    ACCENT  = "#58A6FF"   # blue
    GREEN   = "#3FB950"   # green
    BG      = "#161B22"   # panel bg
    TEXT    = "#E6EDF3"
    SUBTEXT = "#8B949E"

    # ── title & subtitle ────────────────────────────────────────────────────
    fig.text(0.5, 0.93, "Parallel Speedup — AF3 Contact Scoring",
             ha="center", va="center", fontsize=20, fontweight="bold",
             color=TEXT, fontfamily="DejaVu Sans")
    fig.text(0.5, 0.865,
             f"{n_models} CIF models · 8-core machine · ProcessPoolExecutor · 7Z4T antigen (chain I)",
             ha="center", va="center", fontsize=11, color=SUBTEXT)

    def _style_ax(ax, title):
        ax.set_facecolor(BG)
        for spine in ax.spines.values():
            spine.set_edgecolor("#30363D")
        ax.tick_params(colors=TEXT, labelsize=11)
        ax.xaxis.label.set_color(TEXT)
        ax.yaxis.label.set_color(TEXT)
        ax.set_title(title, color=TEXT, fontsize=13, pad=10)
        ax.grid(axis="y", color="#30363D", linewidth=0.8, linestyle="--")
        ax.set_axisbelow(True)

    x = np.arange(len(worker_counts))
    bar_w = 0.5

    # ── left: wall time ──────────────────────────────────────────────────────
    bars = ax_time.bar(x, times, width=bar_w, color=ACCENT, alpha=0.85,
                       edgecolor="#1F6FEB", linewidth=0.8)
    for bar, t in zip(bars, times):
        ax_time.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.5,
                     f"{t:.1f}s", ha="center", va="bottom",
                     color=TEXT, fontsize=11, fontweight="bold")
    ax_time.set_xticks(x)
    ax_time.set_xticklabels([f"{w}" for w in worker_counts])
    ax_time.set_xlabel("Workers", fontsize=12)
    ax_time.set_ylabel("Wall time (s)", fontsize=12)
    ax_time.set_ylim(0, max(times) * 1.22)
    _style_ax(ax_time, "Wall Time")

    # ── right: speedup ───────────────────────────────────────────────────────
    bars2 = ax_speed.bar(x, speedups, width=bar_w, color=GREEN, alpha=0.85,
                         edgecolor="#238636", linewidth=0.8)
    # ideal speedup reference line
    ideal = [w / worker_counts[0] for w in worker_counts]
    ax_speed.plot(x, ideal, color="#F0883E", linewidth=1.6,
                  linestyle="--", label="Ideal linear speedup")
    for bar, s in zip(bars2, speedups):
        ax_speed.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.03,
                      f"{s:.2f}×", ha="center", va="bottom",
                      color=TEXT, fontsize=11, fontweight="bold")
    ax_speed.set_xticks(x)
    ax_speed.set_xticklabels([f"{w}" for w in worker_counts])
    ax_speed.set_xlabel("Workers", fontsize=12)
    ax_speed.set_ylabel("Speedup (×)", fontsize=12)
    ax_speed.set_ylim(0, max(max(speedups), max(ideal)) * 1.22)
    legend = ax_speed.legend(facecolor="#161B22", edgecolor="#30363D",
                              labelcolor="#F0883E", fontsize=10)
    _style_ax(ax_speed, "Speedup vs. Single Worker")

    # ── footer stats ─────────────────────────────────────────────────────────
    best_w  = worker_counts[speedups.index(max(speedups))]
    best_s  = max(speedups)
    best_t  = min(times)
    serial_t = times[0]
    efficiency = best_s / best_w * 100
    footer = (f"Best: {best_w} workers → {best_t:.1f}s  ({best_s:.2f}× speedup, "
              f"{efficiency:.0f}% parallel efficiency)    "
              f"Serial baseline: {serial_t:.1f}s")
    fig.text(0.5, 0.075, footer, ha="center", va="center",
             fontsize=11, color=SUBTEXT)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
    print(f"Slide saved → {output_path}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Benchmark parallel AF3 scoring")
    ap.add_argument("--complex-dir",     required=True)
    ap.add_argument("--antigen-chains",  nargs="+", required=True)
    ap.add_argument("--antibody-chains", nargs="+", required=True)
    ap.add_argument("--worker-counts",   nargs="+", type=int, default=[1, 2, 4, 8])
    ap.add_argument("--output",          default="benchmark_parallel.png")
    args = ap.parse_args()

    complex_dir = Path(args.complex_dir)
    models = collect_models(complex_dir)
    if not models:
        print(f"ERROR: no models found in {complex_dir}")
        return

    models.sort(key=lambda m: m["ranking_score"], reverse=True)
    print(f"Loaded {len(models)} models from {complex_dir.name}")
    print(f"Worker counts to benchmark: {args.worker_counts}\n")

    times = []
    for w in args.worker_counts:
        print(f"  Running with {w} worker(s) …", flush=True)
        t = run_scoring(models, args.antigen_chains, args.antibody_chains, w)
        times.append(t)
        print(f"    → {t:.2f}s")

    print()
    print(f"{'Workers':>8}  {'Time (s)':>10}  {'Speedup':>8}")
    print("-" * 32)
    for w, t in zip(args.worker_counts, times):
        print(f"{w:>8}  {t:>10.2f}  {times[0]/t:>8.2f}×")

    make_slide(args.worker_counts, times, len(models), Path(args.output))


if __name__ == "__main__":
    main()
