// modules/visualize.nf
// Generate PyMOL .pse session for one complex (all methods as states).

process VISUALIZE {

    tag "${pdb_id}"
    publishDir "${params.outdir}/${params.run_id}/pymol", mode: 'copy'

    input:
    tuple val(pdb_id), val(scores_list)

    output:
    path("${pdb_id}.pse"), optional: true
    path("${pdb_id}.py")

    script:
    def scores_args = scores_list.collect { "--scores ${it}" }.join(' ')
    """
    python ${projectDir}/scripts/make_pymol.py \\
        --pdb_id ${pdb_id}                     \\
        ${scores_args}                         \\
        --outdir .
    """
}
