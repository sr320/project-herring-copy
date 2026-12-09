#!/usr/bin/env nextflow
/*
 * Herring :: truthset workflow (PLAN.md 3.5, phase 2; docs/validation.md).
 * Haplotype assemblies in; what herring truthset-cn needs, and assembly SV
 * calls, out.
 *
 *   per haplotype: HAP_ALIGN (minimap2 asm5 to the reference) -> HAP_BAM
 *                  -> HAP_BLOCKS  (reference intervals the haplotype spans)
 *                  HAP_COPIES     (reference windows and genes mapped back to it)
 *   per fish:      SVIM_ASM (diploid, both haplotypes) -> VCF_PREP
 *
 * Published under params.outdir:
 *   truthset/<fish>/<fish>.hap{1,2}.<ASSEMBLY>.blocks.bed.gz, .copies.paf.gz
 *   truthset/<fish>/<fish>.svim_asm.vcf.gz (+ .DEL/.GAIN, normalised, .tbi)
 *   runs/<run name>/run_manifest.json
 *
 * Inputs: samplesheets/validation.tsv (herring fetch-truthset, then herring
 * validation-sheet) and the reference bundle built by workflows/reference.
 *
 *   nextflow run workflows/truthset -profile raven
 *   nextflow run workflows/truthset -profile test -stub
 */

nextflow.enable.dsl = 2

include { QUERY_FASTA; MINIMAP2_INDEX; HAP_ALIGN; HAP_BAM; HAP_BLOCKS; HAP_COPIES; SVIM_ASM; VCF_PREP } from '../../modules/validation.nf'
include { readValidationSheet; RUN_MANIFEST } from '../../modules/validation_utils.nf'

workflow {
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fasta  = file("${bundle}/genomic.fna", checkIfExists: true)
    def fai    = file("${bundle}/genomic.fna.fai", checkIfExists: true)
    def windows = file("${bundle}/windows/windows_${params.window_size}.tsv.gz", checkIfExists: true)
    def genesBed = file("${bundle}/features/genes.bed")
    def genes  = genesBed.exists() ? genesBed : file("${projectDir}/../../assets/NO_FILE")
    def normaliser = file("${projectDir}/../../assets/sv_normalise.awk", checkIfExists: true)

    def rows = readValidationSheet(params.validation_sheet)
        .findAll { !params.fish || (params.fish.toString().tokenize(',') as List).contains(it.fish) }
    if (!rows) error "no fish selected from ${params.validation_sheet}"
    log.info "truthset: ${rows.size()} fish (${rows*.fish.join(', ')}) -> ${params.genome_assembly}"

    haps = Channel.fromList(rows).flatMap { r ->
        ['hap1', 'hap2'].collect { h -> tuple([fish: r.fish, hap: h], file(r[h], checkIfExists: true)) }
    }

    QUERY_FASTA(fasta, fai, windows, genes)
    MINIMAP2_INDEX(fasta)
    HAP_ALIGN(haps, MINIMAP2_INDEX.out.mmi)
    HAP_BAM(HAP_ALIGN.out.sam)
    HAP_BLOCKS(HAP_BAM.out.bam)
    HAP_COPIES(haps, QUERY_FASTA.out.fasta)

    pairs = HAP_BAM.out.bam
        .map { meta, bam, bai -> tuple(meta.fish, meta.hap, bam, bai) }
        .groupTuple(size: 2)
        .map { fish, hs, bams, bais ->
            def i1 = hs.indexOf('hap1')
            def i2 = hs.indexOf('hap2')
            tuple(fish, bams[i1], bais[i1], bams[i2], bais[i2])
        }
    SVIM_ASM(pairs, fasta, fai)
    VCF_PREP(SVIM_ASM.out.vcf.map { fish, vcf -> tuple([id: fish, label: 'svim_asm', publish: "truthset/${fish}".toString()], vcf) },
             fai, normaliser)

    // versions, released only once every published output exists
    versions = HAP_ALIGN.out.versions.first().map { it.text }
        .mix(HAP_BLOCKS.out.bed.mix(HAP_BLOCKS.out.aligned, HAP_COPIES.out.paf, VCF_PREP.out.vcf).filter { false })
        .collect()
    RUN_MANIFEST(versions, groovy.json.JsonOutput.toJson([
        workflow: 'truthset', fish: rows*.fish, validation_sheet: params.validation_sheet.toString(),
        copies_max: params.copies_max, min_sv_size: params.min_sv_size, window_size: params.window_size,
        min_chrom_len: params.min_chrom_len]))
}
