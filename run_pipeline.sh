#!/bin/bash -l
#$ -P docking
#$ -N epitope-nf
#$ -j y
#$ -o nextflow.log
#$ -l h_rt=24:00:00
#$ -l mem_per_core=8G

# Nextflow master job — runs on a single slot and manages all downstream SGE jobs.
# Submit with: qsub run_pipeline.sh [extra nextflow args]
# Resume with: qsub run_pipeline.sh -resume

cd /projectnb/docking/imhaoyu/26_epitope_eval

module load java/17

NEXTFLOW=/share/pkg.8/nextflow/24.04.4/install/bin/nextflow

$NEXTFLOW run main.nf \
    -profile scc \
    --complexes examples/benchmark_26/complexes.csv \
    --methods discotope,scannet,af2,af3 \
    --run_options 1,2,6 \
    "$@"
