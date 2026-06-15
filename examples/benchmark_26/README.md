# Example 1: 26-Complex Benchmark

Reproduces Tables 1 & 2 from Yu et al. 2025 (Drug Discovery Today).

## Usage

```bash
# 1. Install
pip install -e ".[dev]"

# 2. Download the 26 bound structures
python scripts/download_structures.py \
    --complexes examples/benchmark_26/complexes.csv \
    --output data/benchmark/structures/

# 3. Smoke test (one complex, DiscoTope only, fast)
pytest tests/integration/test_pipeline_smoke.py -v

# 4. Full benchmark
python scripts/run_benchmark.py \
    --complexes examples/benchmark_26/complexes.csv \
    --methods discotope seppa scannet abemap af2 af3 \
    --options 1 2 3 4 5 6 \
    --structures data/benchmark/structures/ \
    --output data/results/benchmark_26/

# 5. Regression check vs paper values
python scripts/compare_methods.py \
    --results data/results/benchmark_26/ \
    --expected examples/benchmark_26/expected_results/
```

## Expected Outputs

- `data/results/benchmark_26/table1_roc_auc.csv` — matches paper Table 1 within SE
- `data/results/benchmark_26/table2_pr_auc.csv` — matches paper Table 2 within SE
- `data/results/benchmark_26/figures/ttest_heatmap.png`
