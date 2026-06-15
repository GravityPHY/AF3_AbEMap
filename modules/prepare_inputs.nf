// modules/prepare_inputs.nf
// Extract per-option antigen/antibody PDB files and write ground-truth epitope.txt.
// Runs once per (complex, option) pair.

process PREPARE_INPUTS {

    tag "${pdb_id}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/structures/${pdb_id}", mode: 'copy'

    input:
    tuple val(pdb_id), val(ag_chains), val(ab_chains), path(pdb_file), val(option)

    output:
    tuple val(pdb_id), val(option),
          path("${pdb_id}_antigen_opt${option}.pdb"),
          path("${pdb_id}_antibody_opt${option}.pdb"),
          path("${pdb_id}_epitope.txt")

    script:
    """
    python ${projectDir}/scripts/prepare_inputs.py \\
        --pdb_id    "${pdb_id}"                    \\
        --pdb       "${pdb_file}"                  \\
        --ag_chains "${ag_chains}"                 \\
        --ab_chains "${ab_chains}"                 \\
        --option    "${option}"                    \\
        --outdir    .
    """
}
