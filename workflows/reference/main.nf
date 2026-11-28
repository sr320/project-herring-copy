#!/usr/bin/env nextflow
/*
 * Herring :: reference workflow. Builds what alignment and copy number
 * estimation need from a bundle fetched by `herring fetch-reference`
 * (PLAN.md 3.3-3.4; docs/workflows.md), all into the bundle directory:
 *
 *   genomic.fna.fai                                   samtools faidx
 *   bwamem2/genome.*                                  bwa-mem2 index (+ genome.sha256)
 *   masks/mappability_k<K>_e<E>.bedgraph.gz           genmap
 *   windows/windows_<W>.tsv.gz                        GC, N fraction, mean mappability per window
 *   masks/busco_single_copy.bed                       BUSCO complete single-copy genes (copy number 2)
 *   reference_workflow.json                           tool versions and parameters
 *
 * Every step is stored (storeDir), so a re-run only builds what is missing.
 *
 *   nextflow run workflows/reference -profile raven                                  # Ch_v3.1
 *   nextflow run workflows/reference -profile raven --genome_assembly GCA_056790095.1 # Kotzebue Sound
 *   nextflow run workflows/reference -profile test -stub                             # DAG smoke test
 */

nextflow.enable.dsl = 2

include { FAIDX; BWAMEM2_INDEX; GENMAP; WINDOW_TRACKS; BUSCO } from '../../modules/reference.nf'

// Tool versions and parameters, written by Nextflow itself (no container).
process REFERENCE_MANIFEST {
    tag "${params.genome_assembly}"
    publishDir "${params.reference_dir}/${params.genome_assembly}", mode: params.publish_mode

    input:
    val versions
    val run_params

    output:
    path "reference_workflow.json"

    exec:
    def doc = new groovy.json.JsonSlurper().parseText(run_params)
    doc.versions = parseVersions(versions)
    task.workDir.resolve('reference_workflow.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(doc)) + '\n'
}

workflow {
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fasta  = file("${bundle}/genomic.fna", checkIfExists: true)
    if (!file("${bundle}/reference_provenance.json").exists()) {
        error "${bundle} has no reference_provenance.json; fetch it first: herring fetch-reference --assembly ${params.genome_assembly}"
    }

    FAIDX(fasta)
    BWAMEM2_INDEX(fasta)
    GENMAP(fasta)
    WINDOW_TRACKS(fasta, FAIDX.out.fai, GENMAP.out.bedgraph)

    versions = BWAMEM2_INDEX.out.versions.mix(GENMAP.out.versions)
    if (params.busco_lineage) {
        BUSCO(fasta)
        versions = versions.mix(BUSCO.out.versions)
    }

    def run_params = groovy.json.JsonOutput.toJson([
        workflow: 'reference', genome_assembly: params.genome_assembly,
        genmap_k: params.genmap_k, genmap_e: params.genmap_e, window_size: params.window_size,
        busco_lineage: params.busco_lineage, profile: workflow.profile,
        nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
        commit: workflow.commitId ?: gitCommit(), stub: workflow.stubRun,
    ])
    // Wait for the window table too, so the manifest is written last.
    REFERENCE_MANIFEST(versions.map { it.text }.mix(WINDOW_TRACKS.out.tsv.filter { false }).collect(), run_params)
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
