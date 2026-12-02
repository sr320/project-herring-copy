// Alignment and depth for copy number (PLAN.md 3.3-3.4):
//   FASTP (MD5 check against the gannet ledger, trim, split into chunks)
//   -> BWAMEM2_MEM per chunk -> MERGE_MARKDUP per sample (CRAM)
//   -> SAMPLE_STATS, MOSDEPTH (all reads and MAPQ >= 20; windows and genes)
//
// Chunks keep every task inside klone's 4.5 h checkpoint window, so a
// preemption costs one chunk, not a sample.


// fastp threads and --split_by_lines for one run. In split mode every fastp
// worker thread writes its own files, so a run gives w * ceil(N / (w * L))
// chunks: never fewer than w, however small the run (8 threads made a 3.9 M
// pair run into 8 chunks of 0.5 M). From ENA's read_count N, take the fewest
// chunks of at most chunk_reads (F = ceil(N / chunk_reads)), using the most
// threads that give that count, and size the files to the reads each thread
// gets. Pairs reach threads in packs of 1000, so the limit carries slack.
// Without a read count, fall back to maxThreads and chunk_reads.
def fastpSplit(meta, maxThreads, chunkReads) {
    def n = meta.read_count?.toString()
    if (!n?.isLong() || n.toLong() <= 0) {
        return [threads: maxThreads, reads: chunkReads]
    }
    def reads = n.toLong()
    def target = (reads + chunkReads - 1).intdiv(chunkReads)
    def plans = (1..Math.max(1, maxThreads)).collect { w -> [w, w * (target + w - 1).intdiv(w)] }
    def best = plans.min { a, b -> a[1] <=> b[1] ?: b[0] <=> a[0] }
    def perFile = (reads + best[1] - 1).intdiv(best[1])
    def slack = Math.min(perFile.intdiv(2), Math.max(1000L, perFile.intdiv(100)))
    return [threads: best[0], reads: Math.max(250L, perFile + slack)]
}

// meta: sample_id, bioproject, run, layout, md5 (list), n_runs, read_count,
// fastp_threads, fastp_split_reads (fastpSplit, set when the sheet is read)
process FASTP {
    tag "${meta.sample_id} ${meta.run}"
    label 'process_medium'
    container 'quay.io/biocontainers/fastp:1.3.5--h43da1c4_0'
    publishDir path: { "${params.outdir}/alignments/${meta.bioproject}/${meta.sample_id}/qc" }, mode: params.publish_mode, pattern: "*.fastp.json"

    input:
    tuple val(meta), path(reads, stageAs: 'in/*')

    output:
    tuple val(meta), path("chunks/*.fastq.gz"), emit: chunks
    path "${meta.run}.fastp.json", emit: json
    path "versions_fastp.yml", emit: versions

    script:
    def paired = meta.layout == 'PAIRED'
    def r = reads instanceof List ? reads : [reads]
    def md5check = r.withIndex().collect { f, i ->
        "got=\$(md5sum ${f} | cut -d' ' -f1); [ \"\$got\" = '${meta.md5[i]}' ] || { echo \"${f}: MD5 \$got, ledger says ${meta.md5[i]}\" >&2; exit 1; }"
    }.join('\n')
    def io = paired ? "-i ${r[0]} -I ${r[1]} -o chunks/${meta.run}_1.fastq.gz -O chunks/${meta.run}_2.fastq.gz --detect_adapter_for_pe"
                    : "-i ${r[0]} -o chunks/${meta.run}.fastq.gz"
    def split = [threads: meta.fastp_threads, reads: meta.fastp_split_reads]
    """
    # The copy staged from gannet must be the one the mirror verified.
    ${md5check}
    mkdir chunks
    # ${meta.read_count ?: 'unknown'} reads -> ${split.threads} thread(s), files of up to ${split.reads} reads
    fastp ${io} -w ${split.threads} -z 4 \\
        --split_by_lines ${4L * split.reads} --split_prefix_digits 4 \\
        -j ${meta.run}.fastp.json -h ${meta.run}.fastp.html ${params.fastp_args}
    printf 'FASTP:\\n  fastp: "%s"\\n' "\$(fastp --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_fastp.yml
    """

    stub:
    def paired = meta.layout == 'PAIRED'
    """
    mkdir chunks
    for i in 0001 0002; do
        ${paired ? "echo | gzip -c > chunks/\$i.${meta.run}_1.fastq.gz; echo | gzip -c > chunks/\$i.${meta.run}_2.fastq.gz" : "echo | gzip -c > chunks/\$i.${meta.run}.fastq.gz"}
    done
    echo '{}' > ${meta.run}.fastp.json
    printf 'FASTP:\\n  fastp: "stub"\\n' > versions_fastp.yml
    """
}

// One chunk; read group ID = run, SM = sample. Mate-fixed (for markdup) and
// coordinate-sorted in one stream.
process BWAMEM2_MEM {
    tag "${meta.sample_id} ${meta.run} ${meta.chunk}"
    label 'process_high'
    container 'quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.run}.${meta.chunk}.bam"), emit: bam
    path "versions_bwamem2.yml", emit: versions

    script:
    def threads = Math.max(1, (task.cpus as int) - 2)
    def rg = "@RG\\tID:${meta.run}\\tSM:${meta.sample_id}\\tLB:${meta.run}\\tPL:ILLUMINA"
    """
    bwa-mem2 mem -t ${threads} -R '${rg}' ${params.bwamem2_args} ${index}/genome ${reads} \\
        | samtools fixmate -m -u - - \\
        | samtools sort -@ 2 -m 1500M -T tmp_sort -o ${meta.run}.${meta.chunk}.bam -
    printf 'BWAMEM2_MEM:\\n  bwa-mem2: "%s"\\n  samtools: "%s"\\n' \\
        "\$(bwa-mem2 version 2>/dev/null | tail -1)" "\$(samtools --version | head -1 | cut -d' ' -f2)" > versions_bwamem2.yml
    """

    stub:
    """
    touch ${meta.run}.${meta.chunk}.bam
    printf 'BWAMEM2_MEM:\\n  bwa-mem2: "stub"\\n  samtools: "stub"\\n' > versions_bwamem2.yml
    """
}

// All chunks of all runs of a sample: merge, mark (not remove) duplicates,
// write CRAM against the bundle's genome.
process MERGE_MARKDUP {
    tag "${meta.sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'
    publishDir path: { "${params.outdir}/alignments/${meta.bioproject}/${meta.sample_id}" }, mode: params.publish_mode, pattern: "*.cram*"
    publishDir path: { "${params.outdir}/alignments/${meta.bioproject}/${meta.sample_id}/qc" }, mode: params.publish_mode, pattern: "*.markdup.txt"

    input:
    tuple val(meta), path(bams, stageAs: 'in/*')
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.cram"), path("${meta.sample_id}.${params.genome_assembly}.cram.crai"), emit: cram
    path "${meta.sample_id}.${params.genome_assembly}.markdup.txt", emit: stats

    script:
    def out = "${meta.sample_id}.${params.genome_assembly}.cram"
    """
    samtools merge -c -p -@ ${task.cpus} -u -o - ${bams} \\
        | samtools markdup -@ ${task.cpus} -T tmp_markdup -f ${meta.sample_id}.${params.genome_assembly}.markdup.txt \\
            --output-fmt cram,version=3.0 --reference ${fasta} - ${out}
    samtools index -@ ${task.cpus} ${out}
    """

    stub:
    """
    touch ${meta.sample_id}.${params.genome_assembly}.cram ${meta.sample_id}.${params.genome_assembly}.cram.crai
    printf 'COMMAND: stub\\nREAD: 0\\nDUPLICATE TOTAL: 0\\n' > ${meta.sample_id}.${params.genome_assembly}.markdup.txt
    """
}

// samtools stats (insert size, error rate, GC-depth) and flagstat.
process SAMPLE_STATS {
    tag "${meta.sample_id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'
    publishDir path: { "${params.outdir}/alignments/${meta.bioproject}/${meta.sample_id}/qc" }, mode: params.publish_mode

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.stats.txt"), path("${meta.sample_id}.${params.genome_assembly}.flagstat.txt"), emit: stats

    script:
    """
    samtools stats -@ ${task.cpus} --reference ${fasta} ${cram} > ${meta.sample_id}.${params.genome_assembly}.stats.txt
    samtools flagstat -@ ${task.cpus} ${cram} > ${meta.sample_id}.${params.genome_assembly}.flagstat.txt
    """

    stub:
    """
    touch ${meta.sample_id}.${params.genome_assembly}.stats.txt ${meta.sample_id}.${params.genome_assembly}.flagstat.txt
    """
}

// Depth in windows from position 0 of each sequence (matching the reference's
// windows/windows_<W>.tsv.gz) and per gene, at one MAPQ threshold. Duplicates,
// secondary, QC-fail and unmapped reads are excluded (mosdepth's default flag
// filter); mate overlaps are counted once.
process MOSDEPTH {
    tag "${meta.sample_id} Q${mapq}"
    label 'process_low'
    container 'quay.io/biocontainers/mosdepth:0.3.14--h05c3d44_1'
    publishDir path: { "${params.outdir}/depth/${meta.bioproject}/${meta.sample_id}" }, mode: params.publish_mode, saveAs: { it.startsWith('versions') ? null : it }

    input:
    tuple val(meta), path(cram), path(crai), val(mapq)
    path fasta
    path fai
    path genes

    output:
    tuple val(meta), path("*.regions.bed.gz*"), path("*.mosdepth.*.txt"), emit: depth
    path "versions_mosdepth.yml", emit: versions

    script:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    def by_genes = genes.name != 'NO_FILE'
    """
    mosdepth -t ${task.cpus} -f ${fasta} -n -Q ${mapq} --by ${params.window_size} ${prefix}.w${params.window_size}.q${mapq} ${cram}
    ${by_genes ? "mosdepth -t ${task.cpus} -f ${fasta} -n -Q ${mapq} --by ${genes} ${prefix}.genes.q${mapq} ${cram}" : ''}
    printf 'MOSDEPTH:\\n  mosdepth: "%s"\\n' "\$(mosdepth --version | cut -d' ' -f2)" > versions_mosdepth.yml
    """

    stub:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    echo | gzip -c > ${prefix}.w${params.window_size}.q${mapq}.regions.bed.gz
    touch ${prefix}.w${params.window_size}.q${mapq}.regions.bed.gz.csi ${prefix}.w${params.window_size}.q${mapq}.mosdepth.summary.txt
    ${genes.name != 'NO_FILE' ? "echo | gzip -c > ${prefix}.genes.q${mapq}.regions.bed.gz; touch ${prefix}.genes.q${mapq}.regions.bed.gz.csi ${prefix}.genes.q${mapq}.mosdepth.summary.txt" : ''}
    printf 'MOSDEPTH:\\n  mosdepth: "stub"\\n' > versions_mosdepth.yml
    """
}
