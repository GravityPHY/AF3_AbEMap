# Example 2: RSV F Protein Case Study

Reproduces Figures 2–4 from Yu et al. 2025.

## Usage

```bash
# Download 5TOJ, 6OE4, 8ULK
python scripts/download_structures.py \
    --complexes examples/rsv_case_study/complexes.csv \
    --output data/benchmark/structures/

# Run AbEMap, DiscoTope 3.0, and AF3+AbEMap with visualization
python scripts/run_benchmark.py \
    --complexes examples/rsv_case_study/complexes.csv \
    --methods discotope abemap af3 \
    --options 1 2 5 \
    --structures data/benchmark/structures/ \
    --output data/results/rsv/ \
    --visualize
```

## Expected Outputs

- `data/results/rsv/figures/roc_curves_5TOJ.png`
- `data/results/rsv/figures/pr_curves_5TOJ.png`
- `data/results/rsv/pymol/5TOJ.pse` — states: ground truth, AbEMap, DiscoTope, AF3+AbEMap
- `data/results/rsv/pymol/5TOJ.py` — companion script

## PyMOL Session Structure

Each `.pse` file has states:
1. Ground truth epitope (dark blue)
2. Method 1 scores: white→yellow→blue color ramp
3. Method 2 scores: same ramp
4. ...
