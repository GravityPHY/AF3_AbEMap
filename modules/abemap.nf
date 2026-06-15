// modules/abemap.nf
// Run ClusPro AbEMap (antibody-specific web server).

process RUN_ABEMAP {

    tag "${pdb_id}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/scores", mode: 'copy'

    input:
    tuple val(pdb_id), val(option), path(antigen_pdb), path(antibody_pdb), path(epitope_txt)

    output:
    tuple val(pdb_id), val('abemap'), val(option),
          path("${pdb_id}_abemap_option${option}.csv"),
          path(epitope_txt)

    script:
    """
    python ${projectDir}/scripts/run_method.py \\
        --method   abemap                      \\
        --pdb_id   ${pdb_id}                   \\
        --antigen  ${antigen_pdb}              \\
        --antibody ${antibody_pdb}             \\
        --option   ${option}                   \\
        --output   ${pdb_id}_abemap_option${option}.csv
    """
}
