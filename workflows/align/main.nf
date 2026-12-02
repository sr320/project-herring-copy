#!/usr/bin/env nextflow
/*
 * Herring :: align workflow. Mirrored FASTQ in; CRAM, QC and depth tracks for
 * copy number out (PLAN.md 3.3-3.4; docs/workflows.md).
 *
 *   FASTP (MD5 check, trim, split into chunks of chunk_reads)
 *     -> BWAMEM2_MEM per chunk (read group per run)
 *     -> MERGE_MARKDUP per sample (all runs; CRAM)
 *     -> SAMPLE_STATS (samtools stats, flagstat)
 *     -> MOSDEPTH at each depth_mapq (windows of window_size, and genes if annotated)
 *     -> RUN_MANIFEST
 *
 * Published under params.outdir with gannet's layout, ready to rsync there:
 *   alignments/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.cram(.crai), qc/
 *   depth/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.{w<W>,genes}.q<MAPQ>.regions.bed.gz
 *   runs/<run name>/run_manifest.json, samplesheet.tsv
 *
 * The sample sheet comes from `herring samplesheet --accession <BIOPROJECT>`.
 * The reference bundle must have been built by workflows/reference.
 *
 *   nextflow run workflows/align -profile raven --samplesheet samplesheets/PRJNA1023520.tsv
 *   nextflow run workflows/align -profile test -stub          # DAG smoke test
 *   nextflow run workflows/align -profile test,docker         # every tool, simulated reads
 */

nextflow.enable.dsl = 2

include { FASTP; BWAMEM2_MEM; MERGE_MARKDUP; SAMPLE_STATS; MOSDEPTH; fastpSplit } from '../../modules/align.nf'

// The sample sheet, checked whole before anything runs.
def readSheet(path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { it.trim() }
    def header = lines[0].split('\t', -1) as List
    def missing = ['sample_id', 'bioproject', 'run_accession', 'layout', 'fastq_1', 'fastq_2', 'md5_1', 'md5_2'] - header
    if (missing) error "${path}: missing column(s) ${missing}"
    def rows = lines.drop(1).collect { line ->
        def v = line.split('\t', -1) as List
        [header, v + [''] * Math.max(0, header.size() - v.size())].transpose().collectEntries()
    }
    if (!rows) error "${path} has no rows"
    def dup = rows.countBy { it.run_accession }.findAll { it.value > 1 }.keySet()
    if (dup) error "${path}: run(s) listed twice: ${dup.take(5)}"
    rows.groupBy { it.sample_id }.each { s, rs ->
        if (rs*.bioproject.unique().size() > 1) error "${path}: sample ${s} spans BioProjects ${rs*.bioproject.unique()}"
    }
    rows.each { r ->
        if (!(r.sample_id ==~ /[A-Za-z0-9._-]+/)) error "${path}: sample_id ${r.sample_id} is not path-safe"
        if (!(r.layout in ['PAIRED', 'SINGLE'])) error "${path}: ${r.run_accession} layout must be PAIRED or SINGLE"
        def need = r.layout == 'PAIRED' ? ['fastq_1', 'fastq_2', 'md5_1', 'md5_2'] : ['fastq_1', 'md5_1']
        need.each { c -> if (!r[c]) error "${path}: ${r.run_accession} has no ${c}" }
    }
    return rows
}

// <fastq_source>/<BIOPROJECT>/<file>: a local directory or gannet over HTTPS
// (Nextflow stages remote files into the work directory; FASTP checks the MD5).
def fastqFile(String bioproject, String name) {
    def src = params.fastq_source.toString().replaceAll('/+$', '')
    def f = file("${src}/${bioproject}/${name}")
    if (!(src ==~ /^(https?|s3|gs):.*/) && !f.exists()) error "FASTQ not found: ${f}"
    return f
}

// The bwa-mem2 index must be a real one, built from the bundle's current genomic.fna.
def checkIndex(String bundle) {
    def index = file("${bundle}/bwamem2")
    if (!index.resolve('genome.sha256').exists()) {
        error "${bundle} has no bwa-mem2 index; build it first: nextflow run workflows/reference --genome_assembly ${params.genome_assembly}"
    }
    if (index.resolve('STUB').exists() && !workflow.stubRun) {
        error "${index} is an empty index left by a -stub run; delete it and run workflows/reference."
    }
    def prov = file("${bundle}/reference_provenance.json")
    if (!prov.exists()) return index
    def want = new groovy.json.JsonSlurper().parse(prov.toFile()).files.find { it.file == 'genomic.fna' }?.sha256
    if (want && index.resolve('genome.sha256').text.trim() != want) {
        error "The bwa-mem2 index ${index} was built from a different genomic.fna than the bundle holds. Delete it and run workflows/reference."
    }
    return index
}

// Tool versions, parameters and the sample sheet, written by Nextflow itself.
process RUN_MANIFEST {
    publishDir "${params.outdir}/runs/${workflow.runName}", mode: params.publish_mode

    input:
    val versions
    val samplesheet
    val run_params

    output:
    path "run_manifest.json"
    path "samplesheet.tsv"

    exec:
    def doc = new groovy.json.JsonSlurper().parseText(run_params)
    doc.versions = parseVersions(versions)
    task.workDir.resolve('run_manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(doc)) + '\n'
    task.workDir.resolve('samplesheet.tsv').text = samplesheet
}

workflow {
    if (!params.samplesheet) error "--samplesheet is required (herring samplesheet --accession <BIOPROJECT>)"
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fasta  = file("${bundle}/genomic.fna", checkIfExists: true)
    def fai    = file("${bundle}/genomic.fna.fai")
    if (!fai.exists()) error "${fai} is missing; run workflows/reference first"
    def index  = checkIndex(bundle)
    def genesBed = file("${bundle}/features/genes.bed")
    def genes  = genesBed.exists() ? genesBed : file("${projectDir}/../../assets/NO_FILE")

    def rows   = readSheet(params.samplesheet)
    def nRuns  = rows.countBy { it.sample_id }
    log.info "align: ${rows.size()} run(s), ${nRuns.size()} sample(s) -> ${params.genome_assembly}; FASTQ from ${params.fastq_source}"

    reads_ch = Channel.fromList(rows).map { r ->
        def paired = r.layout == 'PAIRED'
        def meta = [sample_id: r.sample_id, bioproject: r.bioproject, run: r.run_accession, layout: r.layout,
                    md5: paired ? [r.md5_1, r.md5_2] : [r.md5_1], n_runs: nRuns[r.sample_id],
                    read_count: r.read_count ?: null]
        // fastp threads (the task's CPUs) and chunk size, from the read count
        def split = fastpSplit(meta, params.fastp_cpus as int, params.chunk_reads as long)
        meta += [fastp_threads: split.threads, fastp_split_reads: split.reads]
        def reads = paired ? [fastqFile(r.bioproject, r.fastq_1), fastqFile(r.bioproject, r.fastq_2)]
                           : [fastqFile(r.bioproject, r.fastq_1)]
        tuple(meta, reads)
    }

    FASTP(reads_ch)

    // fastp names chunks 0001.<run>_1.fastq.gz, 0001.<run>_2.fastq.gz, ...
    chunks_ch = FASTP.out.chunks.flatMap { meta, files ->
        def byChunk = (files instanceof List ? files : [files]).groupBy { it.name.tokenize('.')[0] }
        byChunk.collect { idx, fs -> tuple(meta + [chunk: idx, n_chunks: byChunk.size()], fs.sort { it.name }) }
    }

    BWAMEM2_MEM(chunks_ch, index)

    // Chunks -> runs (each run's chunk count is known once its FASTP is done),
    // then runs -> samples, so a sample merges as soon as its last chunk aligns.
    sample_bams = BWAMEM2_MEM.out.bam
        .map { meta, bam -> tuple(groupKey("${meta.sample_id}\t${meta.run}".toString(), meta.n_chunks), meta, bam) }
        .groupTuple()
        .map { key, metas, bams ->
            def m = metas[0]
            tuple(groupKey(m.sample_id, m.n_runs), [sample_id: m.sample_id, bioproject: m.bioproject], bams)
        }
        .groupTuple()
        .map { key, metas, bamLists -> tuple(metas[0], bamLists.flatten().sort { it.name }) }

    MERGE_MARKDUP(sample_bams, fasta, fai)
    SAMPLE_STATS(MERGE_MARKDUP.out.cram, fasta, fai)

    depth_in = MERGE_MARKDUP.out.cram.combine(Channel.fromList(params.depth_mapq as List))
    MOSDEPTH(depth_in, fasta, fai, genes)

    versions = FASTP.out.versions.first()
        .mix(BWAMEM2_MEM.out.versions.first(), MOSDEPTH.out.versions.first())
        .map { it.text }
        .mix(SAMPLE_STATS.out.stats.filter { false })      // wait for the last sample
        .collect()
    def run_params = groovy.json.JsonOutput.toJson([
        workflow: 'align', genome_assembly: params.genome_assembly, samplesheet: params.samplesheet.toString(),
        fastq_source: params.fastq_source, runs: rows.size(), samples: nRuns.size(),
        chunk_reads: params.chunk_reads, fastp_cpus: params.fastp_cpus, fastp_args: params.fastp_args, bwamem2_args: params.bwamem2_args,
        window_size: params.window_size, depth_mapq: params.depth_mapq, genes_bed: genesBed.exists(),
        profile: workflow.profile, nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
        commit: workflow.commitId ?: gitCommit(), session: workflow.sessionId.toString(), stub: workflow.stubRun,
    ])
    RUN_MANIFEST(versions, file(params.samplesheet).text, run_params)
}

// versions_*.yml texts ("PROCESS:\n  tool: \"x.y\"") -> [PROCESS: [tool: 'x.y']]
def parseVersions(List texts) {
    def out = [:]
    texts.findAll { it }.sort().each { text ->
        def proc = null
        text.eachLine { line ->
            if (!line.startsWith(' ')) { proc = line.trim().replaceAll(/:$/, ''); out[proc] = [:] }
            else if (line.contains(':')) {
                def (k, v) = line.trim().split(':', 2) as List
                out[proc][k.trim()] = v.trim().replaceAll(/^"|"$/, '')
            }
        }
    }
    return out
}

def gitCommit() {
    try {
        def proc = ['git', '-C', projectDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        return proc.exitValue() == 0 ? proc.text.trim() : null
    } catch (Exception ignored) {
        return null
    }
}
