// modules/compute_metrics.nf
// Compute ROC AUC and PR AUC for one (pdb_id, method, option) result.

process COMPUTE_METRICS {

    tag "${pdb_id}_${method}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/metrics", mode: 'copy'

    input:
    tuple val(pdb_id), val(method), val(option),
          path(scores_csv), path(epitope_txt)

    output:
    path("${pdb_id}_${method}_option${option}_metrics.json")

    script:
    """
    python ${projectDir}/scripts/compute_metrics.py \\
        --scores  ${scores_csv}                     \\
        --epitope ${epitope_txt}                    \\
        --pdb_id  ${pdb_id}                         \\
        --method  ${method}                         \\
        --option  ${option}                         \\
        --output  ${pdb_id}_${method}_option${option}_metrics.json
    """
}
