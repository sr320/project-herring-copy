// Helpers shared by the phase 2 validation workflows (docs/validation.md).

// samplesheets/validation.tsv (herring validation-sheet): fish, biosample,
// illumina, sample_id, hap1, hap2.
def readValidationSheet(path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { it.trim() }
    def header = lines[0].split('\t', -1) as List
    def missing = ['fish', 'biosample', 'illumina', 'sample_id', 'hap1', 'hap2'] - header
    if (missing) error "${path}: missing column(s) ${missing}; write it with `herring validation-sheet`"
    def rows = lines.drop(1).collect { line ->
        def v = line.split('\t', -1) as List
        [header, v + [''] * Math.max(0, header.size() - v.size())].transpose().collectEntries()
    }
    if (!rows) error "${path} has no rows"
    return rows
}

// The aligned samples of one (pseudo-)BioProject in params.outdir:
// alignments/<bioproject>/<sample>/<sample>.<assembly>.cram, optionally only
// the given sample_ids. Each as [meta, cram, crai].
def alignedSamples(String bioproject, List sampleIds = null) {
    def dir = file("${params.outdir}/alignments/${bioproject}")
    if (!dir.exists()) error "${dir} does not exist: align ${bioproject} first"
    def out = []
    dir.eachDir { d ->
        if (sampleIds && !sampleIds.contains(d.name)) return
        def cram = d.resolve("${d.name}.${params.genome_assembly}.cram")
        def crai = d.resolve("${d.name}.${params.genome_assembly}.cram.crai")
        if (cram.exists() && crai.exists()) {
            out << tuple([sample_id: d.name, bioproject: bioproject], cram, crai)
        }
    }
    if (!out) error "no ${params.genome_assembly} CRAMs under ${dir}"
    return out.sort { it[0].sample_id }
}

// Tool versions and parameters, written once everything else has finished.
process RUN_MANIFEST {
    publishDir "${params.outdir}/runs/${workflow.runName}", mode: params.publish_mode

    input:
    val versions
    val run_params

    output:
    path "run_manifest.json"

    exec:
    def doc = new groovy.json.JsonSlurper().parseText(run_params)
    doc.versions = parseVersions(versions)
    doc += [profile: workflow.profile, nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
            commit: workflow.commitId ?: gitCommit(), session: workflow.sessionId.toString(), stub: workflow.stubRun,
            genome_assembly: params.genome_assembly, outdir: params.outdir.toString()]
    task.workDir.resolve('run_manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(doc)) + '\n'
}

// versions_*.yml texts ("PROCESS:\n  tool: \"x.y\"") -> [PROCESS: [tool: 'x.y']]
def parseVersions(List texts) {
    def out = [:]
    texts.findAll { it instanceof String && it }.sort().each { text ->
        def proc = null
        text.eachLine { line ->
            if (!line.startsWith(' ')) { proc = line.trim().replaceAll(/:$/, ''); out[proc] = [:] }
            else if (line.contains(':') && proc) {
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
