// modules/seppa.nf
// Run SEPPA 3.0 (antibody-agnostic web server).

process RUN_SEPPA {

    tag "${pdb_id}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/scores", mode: 'copy'

    input:
    tuple val(pdb_id), val(option), path(antigen_pdb), path(antibody_pdb), path(epitope_txt)

    output:
    tuple val(pdb_id), val('seppa'), val(option),
          path("${pdb_id}_seppa_option${option}.csv"),
          path(epitope_txt)

    script:
    """
    python ${projectDir}/scripts/run_method.py \\
        --method  seppa                        \\
        --pdb_id  ${pdb_id}                    \\
        --antigen ${antigen_pdb}               \\
        --option  ${option}                    \\
        --output  ${pdb_id}_seppa_option${option}.csv
    """
}
