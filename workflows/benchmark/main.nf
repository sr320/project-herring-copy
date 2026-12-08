#!/usr/bin/env nextflow
/*
 * Herring :: benchmark workflow (PLAN.md 3.5, phase 2; docs/validation.md).
 * Each truth-set fish's calls, at every depth and from every caller, scored
 * against its assembly-based truth with truvari, separately for losses (DEL)
 * and gains (DUP and INS), only where both haplotypes resolve the reference.
 *
 *   per fish:                         RESOLVED_BED (from herring truthset-cn)
 *   per fish x set x caller x class:  TRUVARI
 *
 * Needs, under params.outdir:
 *   truthset/<fish>/<fish>.svim_asm.{DEL,GAIN}.vcf.gz      (workflows/truthset)
 *   truthset/<fish>/<fish>.<ASSEMBLY>.w<W>.truth_cn.tsv.gz  (herring truthset-cn)
 *   calls/<set>/<sample>/<sample>.<caller>.{DEL,GAIN}.vcf.gz (workflows/callers)
 * Writes validation/truvari/<set>/<fish>/<caller>.<class>/ (summary.json and
 * the tp/fp/fn VCFs); herring validate summarises them by size and depth.
 *
 *   nextflow run workflows/benchmark -profile raven
 *   nextflow run workflows/benchmark -profile test -stub
 */

nextflow.enable.dsl = 2

include { RESOLVED_BED; TRUVARI } from '../../modules/validation.nf'
include { readValidationSheet; RUN_MANIFEST } from '../../modules/validation_utils.nf'

workflow {
    def rows = readValidationSheet(params.validation_sheet)
        .findAll { it.illumina == 'true' && it.sample_id }
        .findAll { !params.fish || (params.fish.toString().tokenize(',') as List).contains(it.fish) }
    def bp = params.truth_bioproject
    def sets = [bp] + (params.downsample_depths as List).collect { "${bp}-ds${it}x".toString() }
    def callers = params.callers as List
    def out = params.outdir

    def jobs = []
    rows.each { r ->
        sets.each { set ->
            callers.each { caller ->
                ['DEL', 'GAIN'].each { cls ->
                    def calls = file("${out}/calls/${set}/${r.sample_id}/${r.sample_id}.${caller}.${cls}.vcf.gz")
                    if (!calls.exists()) {
                        log.warn "skip ${r.fish} ${set} ${caller} ${cls}: no ${calls}"
                        return
                    }
                    def truth = file("${out}/truthset/${r.fish}/${r.fish}.svim_asm.${cls}.vcf.gz", checkIfExists: true)
                    jobs << [[fish: r.fish, sample_id: r.sample_id, set: set, caller: caller, cls: cls],
                             truth, file("${truth}.tbi", checkIfExists: true), calls, file("${calls}.tbi", checkIfExists: true)]
                }
            }
        }
    }
    if (!jobs) error "nothing to benchmark: run workflows/callers first"
    log.info "benchmark: ${rows.size()} fish x ${sets.size()} set(s) x ${callers.size()} caller(s) x 2 classes = ${jobs.size()} comparisons"

    beds = Channel.fromList(rows).map { r ->
        tuple(r.fish, file("${out}/truthset/${r.fish}/${r.fish}.${params.genome_assembly}.w${params.window_size}.truth_cn.tsv.gz",
                           checkIfExists: true))
    }
    RESOLVED_BED(beds)

    TRUVARI(Channel.fromList(jobs).map { it as List }
        .map { j -> tuple(j[0].fish, j) }
        .combine(RESOLVED_BED.out.bed, by: 0)
        .map { fish, j, bed -> tuple(j[0], j[1], j[2], j[3], j[4], bed) })

    RUN_MANIFEST(TRUVARI.out.dir.filter { false }.collect().ifEmpty([]), groovy.json.JsonOutput.toJson([
        workflow: 'benchmark', fish: rows*.fish, sets: sets, callers: callers,
        truvari: [refdist: params.truvari_refdist, pctsize: params.truvari_pctsize, pctovl: params.truvari_pctovl,
                  sizemin: params.min_sv_size, sizemax: params.truvari_sizemax, pctseq: 0]]))
}
