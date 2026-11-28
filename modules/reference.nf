// Reference bundle derivatives for copy number work (PLAN.md sections 3.3-3.4).
// Each process stores into the bundle directory (storeDir), so a re-run skips
// what is already built and the bundle can be uploaded to gannet whole.


process FAIDX {
    tag "${params.genome_assembly}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'
    storeDir "${params.reference_dir}/${params.genome_assembly}"

    input:
    path fasta

    output:
    path "genomic.fna.fai", emit: fai

    script:
    """
    samtools faidx ${fasta}
    """

    stub:
    """
    awk '/^>/{if(n)print n"\\t"l"\\t0\\t60\\t61"; n=substr(\$1,2); l=0; next}{l+=length(\$0)}END{print n"\\t"l"\\t0\\t60\\t61"}' ${fasta} > genomic.fna.fai
    """
}

// bwa-mem2 index, kept as <bundle>/bwamem2/genome.*. genome.sha256 records the
// FASTA it was built from; workflows/align refuses an index built from another.
process BWAMEM2_INDEX {
    tag "${params.genome_assembly}"
    label 'process_high'
    container 'quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0'
    storeDir "${params.reference_dir}/${params.genome_assembly}"

    input:
    path fasta

    output:
    path "bwamem2", emit: index
    path "versions_bwamem2_index.yml", emit: versions

    script:
    """
    mkdir bwamem2
    sha256sum ${fasta} | cut -d' ' -f1 > bwamem2/genome.sha256
    bwa-mem2 index -p bwamem2/genome ${fasta}
    printf 'BWAMEM2_INDEX:\\n  bwa-mem2: "%s"\\n' "\$(bwa-mem2 version 2>/dev/null | tail -1)" > versions_bwamem2_index.yml
    """

    stub:
    """
    mkdir bwamem2
    sha256sum ${fasta} | cut -d' ' -f1 > bwamem2/genome.sha256
    touch bwamem2/genome.0123 bwamem2/STUB      # workflows/align refuses this index in a real run
    printf 'BWAMEM2_INDEX:\\n  bwa-mem2: "stub"\\n' > versions_bwamem2_index.yml
    """
}

// genmap mappability (Pockrandt et al. 2020): for each position, 1 / the number
// of places its k-mer occurs with up to e mismatches. 1 = unique.
process GENMAP {
    tag "${params.genome_assembly}"
    label 'process_high'
    container 'quay.io/biocontainers/genmap:1.3.0--h1b792b2_1'
    storeDir "${params.reference_dir}/${params.genome_assembly}"

    input:
    path fasta

    output:
    path "masks/mappability_k${params.genmap_k}_e${params.genmap_e}.bedgraph.gz", emit: bedgraph
    path "versions_genmap.yml", emit: versions

    script:
    """
    mkdir -p masks
    genmap index -F ${fasta} -I genmap_index
    genmap map -K ${params.genmap_k} -E ${params.genmap_e} -T ${task.cpus} -I genmap_index -O mappability -bg
    gzip -c mappability.bedgraph > masks/mappability_k${params.genmap_k}_e${params.genmap_e}.bedgraph.gz
    rm -rf genmap_index mappability.bedgraph
    printf 'GENMAP:\\n  genmap: "%s"\\n' "\$(genmap --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_genmap.yml
    """

    stub:
    """
    mkdir -p masks
    awk '/^>/{if(n)print n"\\t0\\t"l"\\t1"; n=substr(\$1,2); l=0; next}{l+=length(\$0)}END{print n"\\t0\\t"l"\\t1"}' ${fasta} \\
        | gzip -c > masks/mappability_k${params.genmap_k}_e${params.genmap_e}.bedgraph.gz
    printf 'GENMAP:\\n  genmap: "stub"\\n' > versions_genmap.yml
    """
}

// One row per window from position 0 of each sequence (the windows mosdepth
// --by <window_size> reports): GC fraction of the A/C/G/T bases, fraction N,
// and mean genmap mappability. The GC correction and mappability mask of
// PLAN.md 3.4 are applied from this table.
process WINDOW_TRACKS {
    tag "${params.genome_assembly} ${params.window_size} bp"
    label 'process_low'
    container 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_2'
    storeDir "${params.reference_dir}/${params.genome_assembly}"

    input:
    path fasta
    path fai
    path mappability

    output:
    path "windows/windows_${params.window_size}.tsv.gz", emit: tsv

    script:
    """
    mkdir -p windows
    cut -f1,2 ${fai} > genome.txt
    bedtools makewindows -g genome.txt -w ${params.window_size} > windows.bed
    # nuc columns: chrom start end pct_at pct_gc A C G T N other length
    bedtools nuc -fi ${fasta} -bed windows.bed | tail -n +2 \\
        | awk 'BEGIN{OFS="\\t"} {acgt=\$6+\$7+\$8+\$9; gc=(acgt>0)?(\$7+\$8)/acgt:"NA"; print \$1,\$2,\$3,gc,\$10/\$12}' > nuc.tsv
    bedtools map -g genome.txt -a windows.bed -b ${mappability} -c 4 -o mean > map.bed
    paste nuc.tsv <(cut -f4 map.bed) \\
        | awk 'BEGIN{OFS="\\t"; print "chrom","start","end","gc","n_frac","mappability"} {if(\$6==".")\$6="NA"; print}' \\
        | gzip -c > windows/windows_${params.window_size}.tsv.gz
    """

    stub:
    """
    mkdir -p windows
    printf 'chrom\\tstart\\tend\\tgc\\tn_frac\\tmappability\\n' | gzip -c > windows/windows_${params.window_size}.tsv.gz
    """
}

// BUSCO in genome mode; its complete single-copy genes are the copy number 2
// baseline each sample's depth is normalised to (PLAN.md 3.4, 3.5).
process BUSCO {
    tag "${params.genome_assembly} ${params.busco_lineage}"
    label 'process_high'
    container 'quay.io/biocontainers/busco:5.8.3--pyhdfd78af_1'
    storeDir "${params.reference_dir}/${params.genome_assembly}"

    input:
    path fasta

    output:
    path "masks/busco_single_copy.bed", emit: bed
    path "masks/busco_${params.busco_lineage}_full_table.tsv", emit: table
    path "masks/busco_${params.busco_lineage}_short_summary.txt", emit: summary
    path "versions_busco.yml", emit: versions

    script:
    """
    mkdir -p masks
    busco -i ${fasta} -m genome -l ${params.busco_lineage} -c ${task.cpus} -o busco_out --download_path busco_downloads
    run=busco_out/run_${params.busco_lineage}
    cp \$run/full_table.tsv masks/busco_${params.busco_lineage}_full_table.tsv
    cp \$run/short_summary.txt masks/busco_${params.busco_lineage}_short_summary.txt
    # full_table: Busco id, Status, Sequence, Gene Start, Gene End, Strand, ... (1-based)
    awk -F'\\t' 'BEGIN{OFS="\\t"} !/^#/ && \$2=="Complete" {print \$3,\$4-1,\$5,\$1,".",\$6}' \$run/full_table.tsv \\
        | sort -k1,1 -k2,2n > masks/busco_single_copy.bed
    printf 'BUSCO:\\n  busco: "%s"\\n' "\$(busco --version | cut -d' ' -f2)" > versions_busco.yml
    """

    stub:
    """
    mkdir -p masks
    touch masks/busco_single_copy.bed masks/busco_${params.busco_lineage}_full_table.tsv masks/busco_${params.busco_lineage}_short_summary.txt
    printf 'BUSCO:\\n  busco: "stub"\\n' > versions_busco.yml
    """
}
