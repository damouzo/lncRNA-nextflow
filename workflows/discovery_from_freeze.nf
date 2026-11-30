// Reuse a previously frozen annotation instead of re-running Discovery.
//
// Emits the same channels as DISCOVERY (same names, types and cardinality) so
// QUANTIFICATION, BUILD_DECOY_INDEX and the reporting layer stay untouched.
// Every artefact is resolved with checkIfExists, and the frozen strandedness
// must cover every sample of the current run: a missing artefact fails at start.

workflow DISCOVERY_FROM_FREEZE {

    take:
    frozen_dir      // frozen run's results/ (raw/, run_info/, deliverables/)
    ch_samplesheet  // current run samplesheet (sample, condition, batch, fq1, fq2, bam, extra)

    main:
    // Provenance + integrity: these must resolve before anything downstream runs.
    ch_manifest  = file("${frozen_dir}/raw/annotation_freeze/frozen_manifest.json", checkIfExists: true)
    ch_checksums = file("${frozen_dir}/raw/annotation_freeze/frozen_checksums.sha256", checkIfExists: true)

    // Strandedness: resolve the frozen per-sample table for every sample of the
    // current run. A sample the freeze never saw fails here (checkIfExists),
    // before Salmon and Phase B, not mid-run.
    ch_strand_checked = ch_samplesheet
        .map { s -> file("${frozen_dir}/raw/strandedness/${s[0]}.strandedness.txt", checkIfExists: true) }
        .distinct()
        .collect()

    emit:
    // Tool versions come from this run's own probes; the annotation is frozen.
    versions            = Channel.empty()
    novelty             = Channel.value(file("${frozen_dir}/run_info/novelty_status.tsv", checkIfExists: true))
    frozen_gtf          = Channel.value(file("${frozen_dir}/raw/annotation_freeze/frozen_lncrna.gtf", checkIfExists: true))
    quant_universe      = Channel.value(file("${frozen_dir}/raw/annotation_freeze/quant_universe.gtf", checkIfExists: true))
    tx2gene_detailed    = Channel.value(file("${frozen_dir}/raw/tx2gene/tx2gene_detailed.tsv", checkIfExists: true))
    novel_isoforms      = Channel.value(file("${frozen_dir}/raw/tx2gene/novel_isoforms.tsv", checkIfExists: true))
    gene_catalog        = Channel.value(file("${frozen_dir}/raw/gene_catalog/gene_catalog.tsv", checkIfExists: true))
    catalog_genes       = Channel.value(file("${frozen_dir}/deliverables/catalog/catalog_genes.tsv", checkIfExists: true))
    strand_consensus    = ch_strand_checked
    coding_consensus    = Channel.value(file("${frozen_dir}/raw/coding_consensus/coding_consensus.tsv", checkIfExists: true))
    recurrence          = Channel.value(file("${frozen_dir}/raw/expression_recurrence/recurrence_filtered.tsv", checkIfExists: true))
    cpat_hexamer        = Channel.value(params.cpat_hexamer)
    cpat_logit          = Channel.value(params.cpat_logit_model)
    catalog_ids         = Channel.value(file("${frozen_dir}/raw/catalog_ids/catalog_ids.tsv", checkIfExists: true))
    catalog_tx          = Channel.value(file("${frozen_dir}/raw/catalog_ids/catalog_tx.tsv", checkIfExists: true))
    catalog_gtf         = Channel.value(file("${frozen_dir}/raw/catalog_ids/frozen_lncrna.catalog.gtf", checkIfExists: true))
    catalog_master      = Channel.value(file("${frozen_dir}/raw/catalog_master/novel_catalog_master.tsv", checkIfExists: true))
    candidates_all      = Channel.value(file("${frozen_dir}/deliverables/catalog/candidates_all.tsv", checkIfExists: true))
    catalog_transcripts = Channel.value(file("${frozen_dir}/raw/catalog_master/novel_transcripts.tsv", checkIfExists: true))
    thresholds          = Channel.value(file("${frozen_dir}/run_info/thresholds_used.tsv", checkIfExists: true))
    tier_sensitivity    = Channel.value(file("${frozen_dir}/raw/tier_final/tier_final_sensitivity.tsv", checkIfExists: true))
    tier_by_class       = Channel.value(file("${frozen_dir}/raw/tier_final/tier_final_by_class.tsv", checkIfExists: true))
}
