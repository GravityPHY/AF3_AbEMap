// modules/download.nf
// Resolve the bound complex PDB for one complex.
//
// Resolution order:
//   1. Local cache in data/benchmark/structures/{pdb_id}.pdb (covers assembled
//      complexes 7T73, 7T77, 7TFO that cannot be fetched directly from RCSB).
//   2. Download from RCSB if not cached.

process DOWNLOAD {

    tag "${pdb_id}"
    publishDir "${params.outdir}/${params.run_id}/structures/raw", mode: 'copy'

    input:
    tuple val(pdb_id), val(ag_chains), val(ab_chains)

    output:
    tuple val(pdb_id), val(ag_chains), val(ab_chains), path("${pdb_id}.pdb")

    script:
    def local = "${projectDir}/data/benchmark/structures/${pdb_id}.pdb"
    """
    if [ -f "${local}" ]; then
        cp "${local}" ${pdb_id}.pdb
        echo "${pdb_id}: using local cache"
    else
        python ${projectDir}/scripts/download_structures.py \\
            --pdb_ids ${pdb_id} \\
            --output_dir .
        mv ${pdb_id}.pdb ${pdb_id}.pdb 2>/dev/null || true
    fi
    """
}
