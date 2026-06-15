// modules/alphafold2.nf
// AF2 contact-frequency epitope scoring using pre-computed multiseed models.
//
// Reads 500 pre-computed AF2-Multimer PDB files from params.af2_results_dir
// and computes binary contact-frequency scores (1 = any heavy atom within
// 5 Å of any antibody heavy atom in that model).  Sequence alignment maps
// AF2 chain IDs back to the original bound-PDB chain IDs.
//
// Pre-computed data (set in nextflow.config or --af2_results_dir on CLI):
//   params.af2_results_dir

process RUN_AF2 {

    tag "${pdb_id}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/scores", mode: 'copy'

    input:
    tuple val(pdb_id), val(option), path(antigen_pdb), path(antibody_pdb), path(epitope_txt)

    output:
    tuple val(pdb_id), val('af2'), val(option),
          path("${pdb_id}_af2_option${option}.csv"),
          path(epitope_txt)

    script:
    """
    python ${projectDir}/scripts/run_af2_mapping.py \\
        --af2-dir    ${params.af2_results_dir}       \\
        --structures ${projectDir}/data/benchmark/structures \\
        --complexes  ${projectDir}/examples/benchmark_26/complexes.csv \\
        --output     .                               \\
        --pdb-ids    ${pdb_id}

    # Extract residue_id,score columns; write empty CSV if no data
    python -c "
import pandas as pd, pathlib
raw = pathlib.Path('raw/${pdb_id}_af2.csv')
if raw.exists():
    df = pd.read_csv(raw)[['residue_id','score']]
    df.to_csv('${pdb_id}_af2_option${option}.csv', index=False)
    print(f'Wrote {len(df)} residues to ${pdb_id}_af2_option${option}.csv')
else:
    pd.DataFrame(columns=['residue_id','score']).to_csv('${pdb_id}_af2_option${option}.csv', index=False)
    print('No AF2 data for ${pdb_id} — writing empty scores CSV')
"
    """
}
