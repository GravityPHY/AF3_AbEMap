// modules/aggregate.nf
// Collect all per-complex metrics JSONs and write Table 1 + Table 2 CSVs.

process AGGREGATE {

    publishDir "${outdir}/${run_id}/tables", mode: 'copy'

    input:
    path(metrics_jsons)
    val(outdir)
    val(run_id)

    output:
    path("table1_roc_auc.csv")
    path("table2_pr_auc.csv")
    path("ttest_pvalues.csv")

    script:
    """
    python ${projectDir}/scripts/aggregate_results.py \\
        --metrics_dir . \\
        --outdir      .
    """
}
