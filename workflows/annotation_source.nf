// Source of the frozen annotation.
//
// Real Discovery by default; when params.frozen_dir is set, reuse a previously
// frozen run and skip Discovery entirely. Emits exactly the same channels as
// DISCOVERY so the rest of the workflow is source-agnostic.

include { DISCOVERY }            from './discovery'
include { DISCOVERY_FROM_FREEZE } from './discovery_from_freeze'

workflow ANNOTATION_SOURCE {

    take:
    ch_samplesheet
    genome_fa
    reference_gtf
    outdir
    frozen_dir

    main:
    // Bind each source's outputs to a single name. Keeping the two branches
    // explicit avoids referencing the outputs of a workflow that was not invoked.
    if (frozen_dir) {
        DISCOVERY_FROM_FREEZE(frozen_dir, ch_samplesheet)
        ch_versions            = DISCOVERY_FROM_FREEZE.out.versions
        ch_novelty             = DISCOVERY_FROM_FREEZE.out.novelty
        ch_frozen_gtf          = DISCOVERY_FROM_FREEZE.out.frozen_gtf
        ch_quant_universe      = DISCOVERY_FROM_FREEZE.out.quant_universe
        ch_tx2gene_detailed    = DISCOVERY_FROM_FREEZE.out.tx2gene_detailed
        ch_novel_isoforms      = DISCOVERY_FROM_FREEZE.out.novel_isoforms
        ch_gene_catalog        = DISCOVERY_FROM_FREEZE.out.gene_catalog
        ch_catalog_genes       = DISCOVERY_FROM_FREEZE.out.catalog_genes
        ch_strand_consensus    = DISCOVERY_FROM_FREEZE.out.strand_consensus
        ch_coding_consensus    = DISCOVERY_FROM_FREEZE.out.coding_consensus
        ch_recurrence          = DISCOVERY_FROM_FREEZE.out.recurrence
        ch_cpat_hexamer        = DISCOVERY_FROM_FREEZE.out.cpat_hexamer
        ch_cpat_logit          = DISCOVERY_FROM_FREEZE.out.cpat_logit
        ch_catalog_ids         = DISCOVERY_FROM_FREEZE.out.catalog_ids
        ch_catalog_tx          = DISCOVERY_FROM_FREEZE.out.catalog_tx
        ch_catalog_gtf         = DISCOVERY_FROM_FREEZE.out.catalog_gtf
        ch_catalog_master      = DISCOVERY_FROM_FREEZE.out.catalog_master
        ch_candidates_all      = DISCOVERY_FROM_FREEZE.out.candidates_all
        ch_catalog_transcripts = DISCOVERY_FROM_FREEZE.out.catalog_transcripts
        ch_thresholds          = DISCOVERY_FROM_FREEZE.out.thresholds
        ch_tier_sensitivity    = DISCOVERY_FROM_FREEZE.out.tier_sensitivity
        ch_tier_by_class       = DISCOVERY_FROM_FREEZE.out.tier_by_class
    } else {
        DISCOVERY(ch_samplesheet, genome_fa, reference_gtf, outdir)
        ch_versions            = DISCOVERY.out.versions
        ch_novelty             = DISCOVERY.out.novelty
        ch_frozen_gtf          = DISCOVERY.out.frozen_gtf
        ch_quant_universe      = DISCOVERY.out.quant_universe
        ch_tx2gene_detailed    = DISCOVERY.out.tx2gene_detailed
        ch_novel_isoforms      = DISCOVERY.out.novel_isoforms
        ch_gene_catalog        = DISCOVERY.out.gene_catalog
        ch_catalog_genes       = DISCOVERY.out.catalog_genes
        ch_strand_consensus    = DISCOVERY.out.strand_consensus
        ch_coding_consensus    = DISCOVERY.out.coding_consensus
        ch_recurrence          = DISCOVERY.out.recurrence
        ch_cpat_hexamer        = DISCOVERY.out.cpat_hexamer
        ch_cpat_logit          = DISCOVERY.out.cpat_logit
        ch_catalog_ids         = DISCOVERY.out.catalog_ids
        ch_catalog_tx          = DISCOVERY.out.catalog_tx
        ch_catalog_gtf         = DISCOVERY.out.catalog_gtf
        ch_catalog_master      = DISCOVERY.out.catalog_master
        ch_candidates_all      = DISCOVERY.out.candidates_all
        ch_catalog_transcripts = DISCOVERY.out.catalog_transcripts
        ch_thresholds          = DISCOVERY.out.thresholds
        ch_tier_sensitivity    = DISCOVERY.out.tier_sensitivity
        ch_tier_by_class       = DISCOVERY.out.tier_by_class
    }

    emit:
    versions            = ch_versions
    novelty             = ch_novelty
    frozen_gtf          = ch_frozen_gtf
    quant_universe      = ch_quant_universe
    tx2gene_detailed    = ch_tx2gene_detailed
    novel_isoforms      = ch_novel_isoforms
    gene_catalog        = ch_gene_catalog
    catalog_genes       = ch_catalog_genes
    strand_consensus    = ch_strand_consensus
    coding_consensus    = ch_coding_consensus
    recurrence          = ch_recurrence
    cpat_hexamer        = ch_cpat_hexamer
    cpat_logit          = ch_cpat_logit
    catalog_ids         = ch_catalog_ids
    catalog_tx          = ch_catalog_tx
    catalog_gtf         = ch_catalog_gtf
    catalog_master      = ch_catalog_master
    candidates_all      = ch_candidates_all
    catalog_transcripts = ch_catalog_transcripts
    thresholds          = ch_thresholds
    tier_sensitivity    = ch_tier_sensitivity
    tier_by_class       = ch_tier_by_class
}
