// modules/plot.nf
// Generate ROC and PR curve figures for one (pdb_id, method, option).

process PLOT {

    tag "${pdb_id}_${method}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/figures", mode: 'copy'

    input:
    tuple val(pdb_id), val(method), val(option),
          path(scores_csv), path(epitope_txt)

    output:
    path("roc_${pdb_id}_${method}_option${option}.png"), optional: true
    path("pr_${pdb_id}_${method}_option${option}.png"),  optional: true

    script:
    """
    python ${projectDir}/scripts/make_plots.py \\
        --scores  ${scores_csv}               \\
        --epitope ${epitope_txt}              \\
        --pdb_id  ${pdb_id}                   \\
        --method  ${method}                   \\
        --option  ${option}                   \\
        --outdir  .
    """
}
