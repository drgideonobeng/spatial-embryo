#!/usr/bin/env nextflow
// =============================================================================
// phase1/main.nf  — Per-slice spatial QC pipeline (spatial-embryo)
// -----------------------------------------------------------------------------
// Slide-seqV2 whole-embryo E9.5 slices (biological replicates, distinct embryos).
// Each slice processed independently; no merging in Phase 1.
//
// Steps: 01 LOAD/ANNOTATE -> 02 VISUALIZE_QC -> 03 FILTER -> 04 NORMALIZE.
// Two-pass intent: run once, inspect step-02 QC plots, set thresholds in
// nextflow.config (defaults{} / samples{}), re-run with -resume.
//
// Departures from the scRNA-seq Tbx1/Kdr Phase 1 (both deliberate):
//   - no SOUPX_CORRECTION  (Slide-seq has no Cell Ranger droplet output)
//   - no DETECT_DOUBLETS   (beads are not droplet-encapsulated cells)
// =============================================================================

nextflow.enable.dsl = 2

def log_params() {
    log.info """
        ╔══════════════════════════════════════════╗
        ║      spatial-embryo — Phase 1 QC         ║
        ╚══════════════════════════════════════════╝
        samples_yaml : ${params.samples_yaml}
        raw_dir      : ${params.raw_dir}
        outdir       : ${params.outdir}
        ── Step 03 QC thresholds (Global Defaults)─
        min_features : ${params.defaults.min_features}
        max_features : ${params.defaults.max_features}
        min_counts   : ${params.defaults.min_counts}
        max_counts   : ${params.defaults.max_counts}
        max_mt_pct   : ${params.defaults.max_mt_pct}
        ───────────────────────────────────────────
    """.stripIndent()
}

// Helper function to fetch slice-specific QC thresholds (override beats default)
def getQCHelper(sample_id, metric) {
    if (params.samples && params.samples.containsKey(sample_id) && params.samples[sample_id].containsKey(metric)) {
        return params.samples[sample_id][metric]
    }
    return params.defaults[metric]
}

// ── processes ─────────────────────────────────────────────────────────────────

process LOAD_AND_ANNOTATE {
    tag "${meta.id}"
    label 'medium'
    publishDir "${params.outdir}/01_load_and_annotate", mode: 'copy'

    input:
    tuple val(meta), path(h5ad_file)

    output:
    tuple val(meta), path("${meta.id}_01_raw.rds"), emit: seurat_raw

    script:
    """
    01_load_and_annotate.R \\
        --in_h5ad   ${h5ad_file} \\
        --sample_id ${meta.id} \\
        --puck_id   ${meta.puck_id} \\
        --donor_id  ${meta.donor_id} \\
        --timepoint ${meta.timepoint} \\
        --replicate ${meta.replicate} \\
        --genotype  ${meta.genotype} \\
        --out_rds   ${meta.id}_01_raw.rds
    """
}

process VISUALIZE_QC {
    tag "${meta.id}"
    label 'medium'
    publishDir "${params.outdir}/02_visualize_qc", mode: 'copy'

    input:
    tuple val(meta), path(seurat_in), val(min_feat), val(max_feat), val(min_cnt), val(max_cnt), val(max_mt)

    output:
    tuple val(meta), path("${meta.id}_02_with_qc.rds"), emit: seurat_with_qc
    tuple val(meta), path("${meta.id}_02_qc_plots.pdf"), emit: qc_plots
    tuple val(meta), path("${meta.id}_02_qc_summary.csv"), emit: qc_summary

    script:
    """
    02_qc_metrics.R \\
        --in_rds         ${seurat_in} \\
        --sample_id      ${meta.id} \\
        --min_features   ${min_feat} \\
        --max_features   ${max_feat} \\
        --min_counts     ${min_cnt} \\
        --max_counts     ${max_cnt} \\
        --max_percent_mt ${max_mt} \\
        --out_rds        ${meta.id}_02_with_qc.rds \\
        --out_pdf        ${meta.id}_02_qc_plots.pdf \\
        --out_csv        ${meta.id}_02_qc_summary.csv
    """
}

process FILTER_CELLS {
    tag "${meta.id}"
    label 'medium'
    publishDir "${params.outdir}/03_filter_cells", mode: 'copy'

    input:
    tuple val(meta), path(seurat_in), val(min_feat), val(max_feat), val(min_cnt), val(max_cnt), val(max_mt)

    output:
    tuple val(meta), path("${meta.id}_03_filtered.rds"), emit: seurat_filtered
    tuple val(meta), path("${meta.id}_03_filter_summary.csv"), emit: filter_summary

    script:
    """
    03_filter.R \\
        --in_rds         ${seurat_in} \\
        --sample_id      ${meta.id} \\
        --min_features   ${min_feat} \\
        --max_features   ${max_feat} \\
        --min_counts     ${min_cnt} \\
        --max_counts     ${max_cnt} \\
        --max_percent_mt ${max_mt} \\
        --out_rds        ${meta.id}_03_filtered.rds \\
        --out_csv        ${meta.id}_03_filter_summary.csv
    """
}

process NORMALIZE_DATA {
    tag "${meta.id}"
    label 'high'
    publishDir "${params.outdir}/04_normalize_data", mode: 'copy'

    input:
    tuple val(meta), path(seurat_in)

    output:
    tuple val(meta), path("${meta.id}_04_normalized.rds"), emit: seurat_normalized

    script:
    """
    04_normalize.R \\
        --in_rds    ${seurat_in} \\
        --sample_id ${meta.id} \\
        --nfeatures ${params.n_hvgs} \\
        --seed      ${params.seed} \\
        --out_rds   ${meta.id}_04_normalized.rds
    """
}

// ── workflow ──────────────────────────────────────────────────────────────────
workflow {
    log_params()

    def yamlSlurper = new groovy.yaml.YamlSlurper()
    def parsedYaml  = yamlSlurper.parse(file(params.samples_yaml))

    // Safe structure evaluation (handles both Maps and flat Lists)
    def rawSampleList = (parsedYaml instanceof Map && parsedYaml.containsKey('samples')) ?
                     parsedYaml.samples : parsedYaml

    // Materialize into plain Groovy LinkedHashMaps immediately. YamlSlurper can
    // return lazy/custom Map-like types that break when traversed more than
    // once (symptom: "Cannot load from object array because this.keys is
    // null"). sampleList is read once here, but keep the guard for parity with
    // the scRNA-seq pipeline and safety against re-traversal.
    def sampleList = rawSampleList.collect { new LinkedHashMap(it) }

    ch_samples = Channel.fromList(sampleList)
        .map { s ->
            def meta = [
                id        : s.id,
                puck_id   : s.puck_id,
                donor_id  : s.donor_id,
                timepoint : s.timepoint,
                replicate : s.replicate,
                genotype  : s.genotype
            ]
            def h5ad_path = s.containsKey('path') ? s.path : "${params.raw_dir}/${s.id}.h5ad"
            [ meta, file(h5ad_path) ]
        }

    LOAD_AND_ANNOTATE(ch_samples)

    ch_qc_inputs = LOAD_AND_ANNOTATE.out.seurat_raw.map { meta, rds ->
        [ meta, rds,
          getQCHelper(meta.id, 'min_features'), getQCHelper(meta.id, 'max_features'),
          getQCHelper(meta.id, 'min_counts'),   getQCHelper(meta.id, 'max_counts'),
          getQCHelper(meta.id, 'max_mt_pct') ]
    }
    VISUALIZE_QC(ch_qc_inputs)

    ch_filter_inputs = VISUALIZE_QC.out.seurat_with_qc.map { meta, rds ->
        [ meta, rds,
          getQCHelper(meta.id, 'min_features'), getQCHelper(meta.id, 'max_features'),
          getQCHelper(meta.id, 'min_counts'),   getQCHelper(meta.id, 'max_counts'),
          getQCHelper(meta.id, 'max_mt_pct') ]
    }
    FILTER_CELLS(ch_filter_inputs)

    NORMALIZE_DATA(FILTER_CELLS.out.seurat_filtered)
}
