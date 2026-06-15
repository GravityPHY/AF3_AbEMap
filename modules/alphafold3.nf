// modules/alphafold3.nf
// AF3 contact-frequency epitope scoring using pre-computed multiseed models.
//
// Reads 50 pre-computed AF3 CIF files (10 seeds × 5 models) from
// params.af3_results_dir and computes binary contact-frequency scores.
// Sequence alignment maps AF3 chain IDs back to original bound-PDB chain IDs.
//
// Pre-computed data (set in nextflow.config or --af3_results_dir on CLI):
//   params.af3_results_dir

process RUN_AF3 {

    tag "${pdb_id}_opt${option}"
    publishDir "${params.outdir}/${params.run_id}/scores", mode: 'copy'

    input:
    tuple val(pdb_id), val(option), path(antigen_pdb), path(antibody_pdb), path(epitope_txt)

    output:
    tuple val(pdb_id), val('af3'), val(option),
          path("${pdb_id}_af3_option${option}.csv"),
          path(epitope_txt)

    script:
    """
    python ${projectDir}/scripts/run_af3_mapping.py \\
        --af3-dir    ${params.af3_results_dir}       \\
        --structures ${projectDir}/data/benchmark/structures \\
        --complexes  ${projectDir}/examples/benchmark_26/complexes.csv \\
        --output     .                               \\
        --pdb-ids    ${pdb_id}

    # Extract residue_id,score columns; write empty CSV if no data (e.g. 8F8X missing AF3)
    python -c "
import pandas as pd, pathlib, sys
raw = pathlib.Path('raw/${pdb_id}_af3.csv')
if raw.exists():
    df = pd.read_csv(raw)[['residue_id','score']]
    df.to_csv('${pdb_id}_af3_option${option}.csv', index=False)
    print(f'Wrote {len(df)} residues to ${pdb_id}_af3_option${option}.csv')
else:
    pd.DataFrame(columns=['residue_id','score']).to_csv('${pdb_id}_af3_option${option}.csv', index=False)
    print('No AF3 data for ${pdb_id} — writing empty scores CSV')
"
    """
}
