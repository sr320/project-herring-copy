#!/usr/bin/env nextflow
/*
 * Herring :: callers workflow, the individual tier of PLAN.md 3.4
 * (docs/validation.md). Aligned samples in; normalised SV/CNV calls out.
 *
 *   per sample: CNVPYTOR (read depth, each of cnvpytor_bins)
 *               DELLY    (paired-end and split reads)
 *               MANTA    (paired-end and split reads, local assembly)
 *               -> VCF_PREP each -> SURVIVOR (breakpoint callers + CNVpytor at
 *                  the largest bin, >= survivor_min agreeing) -> VCF_PREP
 *
 * Published under params.outdir:
 *   calls/<BP>/<sample>/<sample>.{cnvpytor1k,cnvpytor10k,delly,manta,merged}.vcf.gz
 *   (+ .DEL and .GAIN splits, .tbi)
 *
 * --bioprojects takes real or downsampled pseudo-BioProjects
 * (PRJNA1023520,PRJNA1023520-ds15x,...); --samples limits to sample_ids.
 * Without --bioprojects, the truth set at every depth.
 *
 *   nextflow run workflows/callers -profile raven
 *   nextflow run workflows/callers -profile test -stub
 */

nextflow.enable.dsl = 2

include { CNVPYTOR; DELLY; MANTA; SURVIVOR; VCF_PREP; VCF_PREP as VCF_PREP_MERGED } from '../../modules/validation.nf'
include { readValidationSheet; alignedSamples; RUN_MANIFEST } from '../../modules/validation_utils.nf'

workflow {
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fasta  = file("${bundle}/genomic.fna", checkIfExists: true)
    def fai    = file("${bundle}/genomic.fna.fai", checkIfExists: true)
    def normaliser = file("${projectDir}/../../assets/sv_normalise.awk", checkIfExists: true)

    def bps = params.bioprojects ? params.bioprojects.toString().tokenize(',')
            : [params.truth_bioproject] + (params.downsample_depths as List).collect { "${params.truth_bioproject}-ds${it}x".toString() }
    def ids = params.samples ? params.samples.toString().tokenize(',') : null
    if (!params.bioprojects && !ids) {
        ids = readValidationSheet(params.validation_sheet).findAll { it.illumina == 'true' && it.sample_id }*.sample_id
    }
    def samples = bps.collectMany { bp -> alignedSamples(bp, ids) }
    log.info "callers: ${samples.size()} sample(s) in ${bps.join(', ')}"

    crams = Channel.fromList(samples)
    CNVPYTOR(crams, fasta, fai)
    DELLY(crams, fasta, fai)
    MANTA(crams, fasta, fai)

    raw = CNVPYTOR.out.vcf.flatMap { meta, vcfs ->
              (vcfs instanceof List ? vcfs : [vcfs]).collect { v -> tuple(meta, v, v.name.tokenize('.')[-2]) }
          }
          .mix(DELLY.out.vcf.map { meta, v -> tuple(meta, v, 'delly') },
               MANTA.out.vcf.map { meta, v -> tuple(meta, v, 'manta') })
          .map { meta, v, label ->
              tuple(meta + [id: meta.sample_id, label: label, publish: "calls/${meta.bioproject}/${meta.sample_id}".toString()], v)
          }
    VCF_PREP(raw, fai, normaliser)

    // SURVIVOR on delly, manta and CNVpytor at the largest bin
    def mergeBin = "cnvpytor${((params.cnvpytor_bins as List).max() as int).intdiv(1000)}k".toString()
    to_merge = VCF_PREP.out.plain
        .filter { meta, v -> meta.label in ['delly', 'manta', mergeBin] }
        .map { meta, v -> tuple(groupKey("${meta.bioproject}\t${meta.sample_id}".toString(), 3),
                                [sample_id: meta.sample_id, bioproject: meta.bioproject], v) }
        .groupTuple()
        .map { key, metas, vs -> tuple(metas[0], vs.sort { it.name }) }
    SURVIVOR(to_merge)
    VCF_PREP_MERGED(SURVIVOR.out.vcf.map { meta, v ->
                        tuple(meta + [id: meta.sample_id, label: 'merged', publish: "calls/${meta.bioproject}/${meta.sample_id}".toString()], v)
                    }, fai, normaliser)

    versions = CNVPYTOR.out.versions.first().mix(DELLY.out.versions.first(), MANTA.out.versions.first())
        .map { it.text }
        .mix(VCF_PREP_MERGED.out.vcf.filter { false })
        .collect()
    RUN_MANIFEST(versions, groovy.json.JsonOutput.toJson([
        workflow: 'callers', bioprojects: bps, samples: samples.collect { "${it[0].bioproject}/${it[0].sample_id}" },
        cnvpytor_bins: params.cnvpytor_bins, survivor_dist: params.survivor_dist, survivor_min: params.survivor_min,
        survivor_inputs: ['delly', 'manta', mergeBin], min_sv_size: params.min_sv_size, min_chrom_len: params.min_chrom_len]))
}
