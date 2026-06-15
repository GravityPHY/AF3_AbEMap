// main.nf  —  Epitope prediction evaluation pipeline (DSL2)
//
// Active methods (web-server methods AbEMap and SEPPA are skipped):
//   discotope  — DiscoTope 3.0, options 1 & 2, antibody-agnostic
//   scannet    — ScanNet,       options 1 & 2, antibody-agnostic
//   af2        — AF2 pre-computed contact-frequency, option 6 only
//   af3        — AF3 pre-computed contact-frequency, option 6 only
//
// Usage (SCC cluster):
//   module load nextflow
//   nextflow run main.nf -profile scc \
//       --complexes examples/benchmark_26/complexes.csv \
//       --methods discotope,scannet,af2,af3
//
// Usage (local, one complex):
//   nextflow run main.nf -profile local \
//       --complexes tests/integration/single_complex.csv \
//       --methods discotope --options 1,2

nextflow.enable.dsl = 2

params.complexes       = 'examples/benchmark_26/complexes.csv'
params.methods         = 'discotope,scannet,af2,af3'
params.run_options         = '1,2,6'
params.outdir          = 'data/results'
params.visualize       = false
params.run_id          = new java.util.Date().format('yyyyMMdd_HHmmss')
// params.af2_results_dir and params.af3_results_dir are set in nextflow.config

include { DOWNLOAD }        from './modules/download'
include { PREPARE_INPUTS }  from './modules/prepare_inputs'
include { RUN_DISCOTOPE }   from './modules/discotope'
include { RUN_SCANNET }     from './modules/scannet'
include { RUN_AF2 }         from './modules/alphafold2'
include { RUN_AF3 }         from './modules/alphafold3'
include { COMPUTE_METRICS } from './modules/compute_metrics'
include { AGGREGATE }       from './modules/aggregate'
include { PLOT }            from './modules/plot'
include { VISUALIZE }       from './modules/visualize'

workflow {

    def requested = params.methods.split(',').collect { it.trim() }
    

    // -------------------------------------------------------------------------
    // Step 1: read input CSV
    // Emits: [pdb_id, ag_chains, ab_chains]
    // -------------------------------------------------------------------------
    complexes_ch = Channel
        .fromPath(params.complexes)
        .splitCsv(header: true)
        .map { row -> tuple(row.pdb_id, row.antigen_chains, row.antibody_chains) }

    // -------------------------------------------------------------------------
    // Step 2: download bound PDB for each complex from RCSB
    // Emits: [pdb_id, ag_chains, ab_chains, pdb_file]
    // -------------------------------------------------------------------------
    downloaded_ch = DOWNLOAD(complexes_ch)

    // -------------------------------------------------------------------------
    // Step 3: prepare per-option antigen/antibody PDBs + ground-truth epitope
    // Emits: [pdb_id, option, antigen_pdb, antibody_pdb, epitope_txt]
    // -------------------------------------------------------------------------
    options_ch = Channel
        .value(params.run_options.toString())
        .flatMap { s -> s.split(',').collect { it.trim() } }
    prepare_in = downloaded_ch.combine(options_ch)
    inputs_ch  = PREPARE_INPUTS(prepare_in)

    // -------------------------------------------------------------------------
    // Step 4: route inputs to methods
    // -------------------------------------------------------------------------

    // Antibody-agnostic methods — options 1 and 2 only
    agnostic_in = inputs_ch.filter { _id, opt, _ag, _ab, _epi ->
        opt in ['1', '2']
    }

    // AF pre-computed methods — option 6 only
    af_in = inputs_ch.filter { _id, opt, _ag, _ab, _epi ->
        opt == '6'
    }

    // Build list of active score channels
    def score_channels = []
    if ('discotope' in requested) score_channels << RUN_DISCOTOPE(agnostic_in)
    if ('scannet'   in requested) score_channels << RUN_SCANNET(agnostic_in)
    if ('af2'       in requested) score_channels << RUN_AF2(af_in)
    if ('af3'       in requested) score_channels << RUN_AF3(af_in)

    if (score_channels.isEmpty()) {
        error "No valid methods requested. Choose from: discotope, scannet, af2, af3"
    }

    // Merge all method score channels
    // Each item: [pdb_id, method, option, scores_csv, epitope_txt]
    def all_scores_ch = score_channels[0]
    score_channels.tail().each { ch -> all_scores_ch = all_scores_ch.mix(ch) }

    // -------------------------------------------------------------------------
    // Step 5: compute per-complex ROC-AUC and PR-AUC
    // -------------------------------------------------------------------------
    metrics_ch = COMPUTE_METRICS(all_scores_ch)

    // -------------------------------------------------------------------------
    // Step 6: aggregate into summary tables
    // -------------------------------------------------------------------------
    AGGREGATE(metrics_ch.collect(), params.outdir, params.run_id)

    // -------------------------------------------------------------------------
    // Step 7: ROC/PR curve figures
    // -------------------------------------------------------------------------
    PLOT(all_scores_ch)

    // -------------------------------------------------------------------------
    // Step 8: PyMOL sessions (optional)
    // -------------------------------------------------------------------------
    if (params.visualize) {
        grouped_ch = all_scores_ch.groupTuple(by: 0)
        VISUALIZE(grouped_ch)
    }
}
