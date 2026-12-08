#!/usr/bin/env nextflow
/*
 * Herring :: downsample workflow (PLAN.md 3.5, phase 2; docs/validation.md).
 * The truth-set fish's alignments, thinned to each of downsample_depths, with
 * the depth tracks copy number needs.
 *
 *   per sample x depth: DOWNSAMPLE (samtools view -s, seeded) -> MOSDEPTH (q0, q20)
 *
 * Each depth is published as its own pseudo-BioProject, laid out like a real
 * one, so `herring copynumber` and workflows/callers take it unchanged:
 *   alignments/<BP>-ds<D>x/<sample>/<sample>.<ASSEMBLY>.cram(.crai), .downsample.json
 *   depth/<BP>-ds<D>x/<sample>/<sample>.<ASSEMBLY>.{w<W>,genes}.q{0,20}.regions.bed.gz
 *
 *   nextflow run workflows/downsample -profile raven
 *   nextflow run workflows/downsample -profile test -stub
 */

nextflow.enable.dsl = 2

include { DOWNSAMPLE } from '../../modules/validation.nf'
include { MOSDEPTH } from '../../modules/align.nf'
include { readValidationSheet; alignedSamples; RUN_MANIFEST } from '../../modules/validation_utils.nf'

workflow {
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fasta  = file("${bundle}/genomic.fna", checkIfExists: true)
    def fai    = file("${bundle}/genomic.fna.fai", checkIfExists: true)
    def genesBed = file("${bundle}/features/genes.bed")
    def genes  = genesBed.exists() ? genesBed : file("${projectDir}/../../assets/NO_FILE")

    def ids = readValidationSheet(params.validation_sheet)
        .findAll { it.illumina == 'true' && it.sample_id }
        .findAll { !params.fish || (params.fish.toString().tokenize(',') as List).contains(it.fish) }*.sample_id
    if (!ids) error "no truth-set fish with Illumina reads in ${params.validation_sheet}"
    def bp = params.truth_bioproject
    def depths = (params.downsample_depths as List).collect { it as int }
    def samples = alignedSamples(bp, ids)
    log.info "downsample: ${samples.size()} sample(s) of ${bp} -> ${depths.collect { it + 'x' }.join(', ')}"

    inputs = Channel.fromList(samples).map { meta, cram, crai ->
        def depth = file("${params.outdir}/depth/${bp}/${meta.sample_id}/${meta.sample_id}.${params.genome_assembly}.w${params.window_size}.q0.regions.bed.gz",
                         checkIfExists: true)
        tuple(meta, cram, crai, depth)
    }.combine(Channel.fromList(depths))

    DOWNSAMPLE(inputs, fasta, fai)
    MOSDEPTH(DOWNSAMPLE.out.cram.combine(Channel.fromList([0, 20])), fasta, fai, genes)

    versions = MOSDEPTH.out.versions.first().map { it.text }
        .mix(DOWNSAMPLE.out.json.mix(MOSDEPTH.out.depth).filter { false })
        .collect()
    RUN_MANIFEST(versions, groovy.json.JsonOutput.toJson([
        workflow: 'downsample', bioproject: bp, samples: ids, depths: depths, seed: params.downsample_seed,
        window_size: params.window_size, min_chrom_len: params.min_chrom_len]))
}
