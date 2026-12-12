// Phase 2 validation (PLAN.md 3.5): truth set from haplotype assemblies,
// downsampling, individual-tier callers and benchmarking. docs/validation.md.
//
//   workflows/truthset   QUERY_FASTA, MINIMAP2_INDEX, HAP_ALIGN, HAP_BAM, HAP_BLOCKS, HAP_COPIES, SVIM_ASM, VCF_PREP
//   workflows/downsample DOWNSAMPLE (+ MOSDEPTH from modules/align.nf)
//   workflows/callers    CNVPYTOR, DELLY, MANTA, VCF_PREP, SURVIVOR
//   workflows/benchmark  RESOLVED_BED, VCF_PREP, TRUVARI

// ------------------------------------------------------------------ truth set

// Every full-length reference window on a chromosome-scale sequence, and every
// gene, as FASTA named w|<chrom>:<start+1>-<end> and g|<gene_id>, to be mapped
// back to each haplotype assembly to count copies.
process QUERY_FASTA {
    tag "${params.genome_assembly}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'

    input:
    path fasta
    path fai
    path windows
    path genes

    output:
    path "queries.fa.gz", emit: fasta

    script:
    def gene_cmd = genes.name != 'NO_FILE' ? """
    awk 'BEGIN{OFS="\\t"} {print \$1":"\$2+1"-"\$3, \$4}' ${genes} > genes.map
    cut -f1 genes.map > genes.regions
    samtools faidx -r genes.regions ${fasta} \\
        | awk 'NR==FNR{id[++n]=\$2; next} /^>/{print ">g|"id[++i]; next} {print}' genes.map - >> queries.fa
    """ : ''
    """
    awk -v min=${params.min_chrom_len} '\$2>=min{print \$1}' ${fai} > big.txt
    zcat ${windows} | awk -v w=${params.window_size} 'NR==FNR{big[\$1]=1; next}
        FNR>1 && (\$1 in big) && \$3-\$2==w && \$5!="NA" && \$5<=0.5 {print \$1":"\$2+1"-"\$3}' big.txt - > windows.regions
    samtools faidx -r windows.regions ${fasta} | sed 's/^>/>w|/' > queries.fa
    ${gene_cmd}
    gzip -c queries.fa > queries.fa.gz
    rm queries.fa
    """

    stub:
    """
    printf '>w|chr1:1-1000\\nACGT\\n' | gzip -c > queries.fa.gz
    """
}

process MINIMAP2_INDEX {
    tag "${params.genome_assembly}"
    label 'process_medium'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'

    input:
    path fasta

    output:
    path "ref.asm5.mmi", emit: mmi

    script:
    """
    minimap2 -t ${task.cpus} -x asm5 -d ref.asm5.mmi ${fasta}
    """

    stub:
    """
    touch ref.asm5.mmi
    """
}

// One haplotype assembly to the reference. Supplementary alignments kept,
// secondary not: the blocks say which reference intervals the haplotype spans.
process HAP_ALIGN {
    tag "${meta.fish} ${meta.hap}"
    label 'process_high'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'

    input:
    tuple val(meta), path(hap)
    path mmi

    output:
    tuple val(meta), path("${meta.fish}.${meta.hap}.sam"), emit: sam
    path "versions_minimap2.yml", emit: versions

    script:
    """
    minimap2 -t ${task.cpus} -a -x asm5 --cs -r2k --secondary=no ${mmi} ${hap} > ${meta.fish}.${meta.hap}.sam
    printf 'HAP_ALIGN:\\n  minimap2: "%s"\\n' "\$(minimap2 --version)" > versions_minimap2.yml
    """

    stub:
    """
    touch ${meta.fish}.${meta.hap}.sam
    printf 'HAP_ALIGN:\\n  minimap2: "stub"\\n' > versions_minimap2.yml
    """
}

process HAP_BAM {
    tag "${meta.fish} ${meta.hap}"
    label 'process_medium'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.fish}.${meta.hap}.bam"), path("${meta.fish}.${meta.hap}.bam.bai"), emit: bam

    script:
    """
    samtools sort -@ ${task.cpus} -m 2G -o ${meta.fish}.${meta.hap}.bam ${sam}
    samtools index ${meta.fish}.${meta.hap}.bam
    """

    stub:
    """
    touch ${meta.fish}.${meta.hap}.bam ${meta.fish}.${meta.hap}.bam.bai
    """
}

// chrom start end contig mapq strand, one row per aligned block.
process HAP_BLOCKS {
    tag "${meta.fish} ${meta.hap}"
    label 'process_low'
    container 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_2'
    publishDir path: { "${params.outdir}/truthset/${meta.fish}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.fish}.${meta.hap}.${params.genome_assembly}.blocks.bed.gz"), emit: bed
    tuple val(meta), path("${meta.fish}.${meta.hap}.${params.genome_assembly}.aligned.bed.gz"), emit: aligned

    script:
    """
    # blocks: whole alignment records (what the haplotype spans);
    # aligned: the same split at deletions and skips (where it has sequence)
    bedtools bamtobed -i ${bam} | gzip -c > ${meta.fish}.${meta.hap}.${params.genome_assembly}.blocks.bed.gz
    bedtools bamtobed -split -i ${bam} | cut -f1-5 | gzip -c > ${meta.fish}.${meta.hap}.${params.genome_assembly}.aligned.bed.gz
    """

    stub:
    """
    echo | gzip -c > ${meta.fish}.${meta.hap}.${params.genome_assembly}.blocks.bed.gz
    echo | gzip -c > ${meta.fish}.${meta.hap}.${params.genome_assembly}.aligned.bed.gz
    """
}

// Reference windows and genes mapped to one haplotype, every hit up to
// copies_max per query. herring truthset-cn counts the good ones per locus.
process HAP_COPIES {
    tag "${meta.fish} ${meta.hap}"
    label 'process_high'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    publishDir path: { "${params.outdir}/truthset/${meta.fish}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(hap)
    path queries

    output:
    tuple val(meta), path("${meta.fish}.${meta.hap}.${params.genome_assembly}.copies.paf.gz"), emit: paf

    script:
    """
    minimap2 -t ${task.cpus} -c -x asm5 -N ${params.copies_max} -p 0.5 --secondary=yes ${hap} ${queries} \\
        | cut -f1-12 | gzip -c > ${meta.fish}.${meta.hap}.${params.genome_assembly}.copies.paf.gz
    """

    stub:
    """
    echo | gzip -c > ${meta.fish}.${meta.hap}.${params.genome_assembly}.copies.paf.gz
    """
}

// Assembly-based SVs from both haplotypes of one fish (diploid genotypes).
process SVIM_ASM {
    tag "${fish}"
    label 'process_medium'
    container 'quay.io/biocontainers/svim-asm:1.0.3--pyhdfd78af_0'

    input:
    tuple val(fish), path(bam1), path(bai1), path(bam2), path(bai2)
    path fasta
    path fai

    output:
    tuple val(fish), path("${fish}.svim_asm.vcf"), emit: vcf

    script:
    """
    svim-asm diploid --min_sv_size ${params.min_sv_size} --sample ${fish} out ${bam1} ${bam2} ${fasta}
    mv out/variants.vcf ${fish}.svim_asm.vcf
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t${fish}\\n' > ${fish}.svim_asm.vcf
    """
}

// ------------------------------------------------------------------ VCF normalisation

// One caller's VCF -> PASS calls on chromosome-scale sequences, of the types
// copy number work uses, with SVLEN, sorted, bgzipped and indexed; plus an
// uncompressed copy for SURVIVOR. meta.label names the output.
process VCF_PREP {
    tag "${meta.id} ${meta.label}"
    label 'process_low'
    container 'quay.io/biocontainers/bcftools:1.25--h118bc1c_1'
    publishDir path: { "${params.outdir}/${meta.publish}" }, mode: params.publish_mode, pattern: "*.vcf.gz*"

    input:
    tuple val(meta), path(vcf)
    path fai
    path normaliser

    output:
    tuple val(meta), path("${meta.id}.${meta.label}.vcf.gz"), path("${meta.id}.${meta.label}.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.id}.${meta.label}.vcf"), emit: plain
    tuple val(meta), path("${meta.id}.${meta.label}.DEL.vcf.gz"), path("${meta.id}.${meta.label}.DEL.vcf.gz.tbi"),
          path("${meta.id}.${meta.label}.GAIN.vcf.gz"), path("${meta.id}.${meta.label}.GAIN.vcf.gz.tbi"), emit: classes

    script:
    """
    awk -v min=${params.min_chrom_len} 'BEGIN{OFS="\\t"} \$2>=min{print \$1,0,\$2}' ${fai} > big.bed
    # Every reference sequence goes in the header (calls on small ones are
    # dropped by -T below), and the input is made text first: BCF records
    # name their contig by its index in the header, so a new header on a BCF
    # misnames or loses them ("The CHROM is not defined").
    awk '{print "##contig=<ID="\$1",length="\$2">"}' ${fai} > contigs.txt
    bcftools view ${vcf} -Ov -o in.vcf
    # Header contigs from the reference (some callers omit them), then PASS
    # calls of DEL, DUP* and INS on big sequences, normalised by sv_normalise.awk.
    bcftools view -h in.vcf | grep -v '^##contig' > h.txt
    { grep '^##fileformat' h.txt; cat contigs.txt; grep -v -e '^##fileformat' -e '^#CHROM' h.txt; grep '^#CHROM' h.txt; } > header.txt
    grep -q '##INFO=<ID=SVLEN' header.txt || sed -i '/^#CHROM/i ##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">' header.txt
    grep -q '##INFO=<ID=END' header.txt || sed -i '/^#CHROM/i ##INFO=<ID=END,Number=1,Type=Integer,Description="End position">' header.txt
    grep -q '##INFO=<ID=SVTYPE' header.txt || sed -i '/^#CHROM/i ##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">' header.txt
    grep -q '##FORMAT=<ID=GT' header.txt || sed -i '/^#CHROM/i ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' header.txt
    bcftools reheader -h header.txt in.vcf -o rh.vcf
    bcftools view -T big.bed -i 'FILTER="PASS" || FILTER="."' rh.vcf -Ou \\
        | bcftools view -i 'INFO/SVTYPE="DEL" || INFO/SVTYPE~"^DUP" || INFO/SVTYPE="INS"' -Ov \\
        | awk -F'\\t' -v OFS='\\t' -v min=${params.min_sv_size} -f ${normaliser} \\
        | bcftools sort -Oz -o ${meta.id}.${meta.label}.vcf.gz
    bcftools index -t ${meta.id}.${meta.label}.vcf.gz
    bcftools view ${meta.id}.${meta.label}.vcf.gz > ${meta.id}.${meta.label}.vcf
    # The two classes benchmarked: losses, and gains (duplications and insertions).
    bcftools view -i 'INFO/SVTYPE="DEL"' ${meta.id}.${meta.label}.vcf.gz -Oz -o ${meta.id}.${meta.label}.DEL.vcf.gz
    # GAIN: a tandem duplication is the insertion of a copy, and assemblies
    # (svim-asm) report it that way, as a point INS; read-based callers report
    # a DUP spanning the copy. They never overlap, so each DUP becomes an INS of
    # its length at its start (ORIGTYPE=DUP) and GAIN is scored by start and size.
    bcftools view -e 'INFO/SVTYPE="DEL"' ${meta.id}.${meta.label}.vcf.gz \
        | awk -F'\t' -v OFS='\t' '
            /^#CHROM/ { print "##INFO=<ID=ORIGTYPE,Number=1,Type=String,Description=\"SV type before DUP was recast as INS\">" }
            /^#/ { print; next }
            \$8 ~ /(^|;)SVTYPE=DUP(;|\$)/ {
                sub(/(^|;)SVTYPE=DUP/, "&_", \$8); sub(/SVTYPE=DUP_/, "SVTYPE=INS", \$8)
                sub(/(^|;)END=[0-9]+/, "", \$8); sub(/^;/, "", \$8)
                \$8 = \$8 ";END=" \$2 ";ORIGTYPE=DUP"; \$5 = "<INS>"
            }
            { print }' \
        | bcftools view -Oz -o ${meta.id}.${meta.label}.GAIN.vcf.gz
    bcftools index -t ${meta.id}.${meta.label}.DEL.vcf.gz
    bcftools index -t ${meta.id}.${meta.label}.GAIN.vcf.gz
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > ${meta.id}.${meta.label}.vcf
    for x in "" .DEL .GAIN; do
        gzip -c ${meta.id}.${meta.label}.vcf > ${meta.id}.${meta.label}\$x.vcf.gz
        touch ${meta.id}.${meta.label}\$x.vcf.gz.tbi
    done
    """
}

// ------------------------------------------------------------------ downsampling

// A copy of one aligned sample at about `target` x. The input is staged under
// in/: the output has the same name, and writing it over a symlink to the
// published CRAM would destroy that CRAM. CRAM 3.0, as the align workflow
// writes, because Manta's bundled htslib cannot read CRAM 3.1. The sample's depth is the
// median of its MAPQ>=0 1 kb windows on chromosome-scale sequences (the
// align workflow's mosdepth track); samtools keeps that fraction of templates
// (seeded, so reruns are identical). Already at or below target: kept whole.
process DOWNSAMPLE {
    tag "${meta.sample_id} ${target}x"
    label 'process_medium'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'
    publishDir path: { "${params.outdir}/alignments/${meta.bioproject}-ds${target}x/${meta.sample_id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(cram, stageAs: 'in/*'), path(crai, stageAs: 'in/*'), path(depth), val(target)
    path fasta
    path fai

    output:
    tuple val(meta + [bioproject: "${meta.bioproject}-ds${target}x".toString(), target: target]),
          path("${meta.sample_id}.${params.genome_assembly}.cram"), path("${meta.sample_id}.${params.genome_assembly}.cram.crai"), emit: cram
    path "${meta.sample_id}.${params.genome_assembly}.downsample.json", emit: json

    script:
    def out = "${meta.sample_id}.${params.genome_assembly}"
    """
    awk -v min=${params.min_chrom_len} '\$2>=min{print \$1}' ${fai} > big.txt
    depth=\$(zcat ${depth} | awk 'NR==FNR{big[\$1]=1; next} (\$1 in big){print \$4}' big.txt - | sort -g \\
        | awk '{a[NR]=\$1} END{print (NR%2)?a[(NR+1)/2]:(a[NR/2]+a[NR/2+1])/2}')
    frac=\$(awk -v d="\$depth" -v t=${target} 'BEGIN{f=(d>0)?t/d:1; if(f>=1)f=1; printf "%.6f", f}')
    if [ "\$frac" = "1.000000" ]; then
        # already at or below the target: kept whole, re-encoded as CRAM 3.0 for Manta
        samtools view -@ ${task.cpus} --output-fmt cram,version=3.0 -T ${fasta} -o ${out}.cram ${cram}
    else
        samtools view -@ ${task.cpus} --output-fmt cram,version=3.0 -T ${fasta} -s ${params.downsample_seed}\${frac#0} -o ${out}.cram ${cram}
    fi
    samtools index ${out}.cram
    printf '{"sample_id": "%s", "source_median_depth": %s, "target": %s, "fraction": %s, "seed": %s}\\n' \\
        ${meta.sample_id} "\$depth" ${target} "\$frac" ${params.downsample_seed} > ${out}.downsample.json
    """

    stub:
    def out = "${meta.sample_id}.${params.genome_assembly}"
    """
    touch ${out}.cram ${out}.cram.crai
    echo '{}' > ${out}.downsample.json
    """
}

// ------------------------------------------------------------------ callers

// Read-depth CNV calls at each bin size (CNVpytor, Suvakov et al. 2021).
process CNVPYTOR {
    tag "${meta.sample_id} ${meta.bioproject}"
    label 'process_medium'
    container 'quay.io/biocontainers/cnvpytor:1.3.2--pyhdfd78af_0'

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai

    output:
    tuple val(meta), path("*.cnvpytor*.vcf"), emit: vcf
    path "versions_cnvpytor.yml", emit: versions

    script:
    def bins = (params.cnvpytor_bins as List).join(' ')
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    # CNVpytor exits (status 0, nothing done) unless the human reference
    # resources of `cnvpytor -download` exist; a read-only container cannot
    # fetch them and herring does not use them, so skip that check.
    # Without a known reference, CNVpytor calls a chromosome an autosome only
    # if its name lacks "NC", which excludes every RefSeq accession (NC_…):
    # no autosomes, no GC-correction table, and -his fails with IndexError.
    # Only chromosome-scale sequences are passed (-chrom), so all of them are
    # autosomes, none sex or mitochondrial.
    # -call takes the distance to the nearest N (np.min over the 100 bp GC
    # track) for each call; a call in the last bin of a chromosome can lie
    # past that track, and np.min of the empty slice raises ValueError. Give
    # such a call -1, CNVpytor's own value for "no GC data".
    cat > cnv.py <<'EOF'
import sys
import numpy
import cnvpytor.root
from cnvpytor.genome import Genome
from cnvpytor.__main__ import main

Genome.check_resources = classmethod(lambda cls: True)
Genome.is_autosome = classmethod(lambda cls, name: True)
Genome.is_sex_chrom = classmethod(lambda cls, name: False)
Genome.is_mt_chrom = classmethod(lambda cls, name: False)


class _Numpy:
    def __getattr__(self, name):
        return getattr(numpy, name)

    def min(self, a, *args, **kwargs):
        return numpy.min(a, *args, **kwargs) if numpy.size(a) else -1


cnvpytor.root.np = _Numpy()
sys.argv = ["cnvpytor"] + sys.argv[1:]
sys.exit(main())
EOF
    cnv() {
        python cnv.py "\$@"
    }
    chroms=\$(awk -v min=${params.min_chrom_len} '\$2>=min{print \$1}' ${fai} | tr '\\n' ' ')
    cnv -root s.pytor -rd ${cram} -T ${fasta} -chrom \$chroms -j ${task.cpus}
    cnv -root s.pytor -gc ${fasta}
    cnv -root s.pytor -his ${bins} -j ${task.cpus}
    cnv -root s.pytor -partition ${bins} -j ${task.cpus}
    # -view prints the calls stored by -call; without it the VCF is a header.
    cnv -root s.pytor -call ${bins} -j ${task.cpus}
    for b in ${bins}; do
        out=${meta.sample_id}.cnvpytor\$(( b / 1000 ))k.vcf
        printf 'set print_filename %s\\nprint calls\\n' "\$out" | cnv -root s.pytor -view \$b
        test -s "\$out" || { echo "CNVpytor wrote no \$out" >&2; exit 1; }
    done
    printf 'CNVPYTOR:\\n  cnvpytor: "%s"\\n' "\$(python -c 'import cnvpytor; print(cnvpytor.__version__)')" > versions_cnvpytor.yml
    """

    stub:
    """
    for b in ${(params.cnvpytor_bins as List).join(' ')}; do
        printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > ${meta.sample_id}.cnvpytor\$(( b / 1000 ))k.vcf
    done
    printf 'CNVPYTOR:\\n  cnvpytor: "stub"\\n' > versions_cnvpytor.yml
    """
}

// Paired-end and split-read SVs (delly, Rausch et al. 2012; `delly sr` since 2.x), one sample.
process DELLY {
    tag "${meta.sample_id} ${meta.bioproject}"
    label 'process_low'
    container 'quay.io/biocontainers/delly:2.8.2--h3752d28_0'

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.sample_id}.delly.bcf"), emit: vcf
    path "versions_delly.yml", emit: versions

    script:
    """
    delly sr -q 20 -h ${task.cpus} -g ${fasta} -o ${meta.sample_id}.delly.bcf ${cram}
    printf 'DELLY:\\n  delly: "%s"\\n' "\$(delly --version 2>&1 | grep -Eo '[0-9]+\\.[0-9.]+' | head -1)" > versions_delly.yml
    """

    stub:
    """
    touch ${meta.sample_id}.delly.bcf
    printf 'DELLY:\\n  delly: "stub"\\n' > versions_delly.yml
    """
}

// Manta germline SVs (Chen et al. 2016), one sample.
process MANTA {
    tag "${meta.sample_id} ${meta.bioproject}"
    label 'process_medium'
    container 'quay.io/biocontainers/manta:1.6.0--py27h9948957_6'

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.sample_id}.manta.vcf.gz"), emit: vcf
    path "versions_manta.yml", emit: versions

    script:
    """
    configManta.py --bam ${cram} --referenceFasta ${fasta} --runDir manta
    manta/runWorkflow.py -j ${task.cpus} -g ${task.memory.toGiga()}
    cp manta/results/variants/diploidSV.vcf.gz ${meta.sample_id}.manta.vcf.gz
    printf 'MANTA:\\n  manta: "%s"\\n' "\$(configManta.py --version 2>&1 | tail -1)" > versions_manta.yml
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' | gzip -c > ${meta.sample_id}.manta.vcf.gz
    printf 'MANTA:\\n  manta: "stub"\\n' > versions_manta.yml
    """
}

// Union of one sample's callers (SURVIVOR, Jeffares et al. 2017): calls of the
// same type with breakpoints within survivor_dist, supported by at least
// survivor_min callers.
process SURVIVOR {
    tag "${meta.sample_id} ${meta.bioproject}"
    label 'process_low'
    container 'quay.io/biocontainers/survivor:1.0.7--h077b44d_7'

    input:
    tuple val(meta), path(vcfs)

    output:
    tuple val(meta), path("${meta.sample_id}.merged.raw.vcf"), emit: vcf

    script:
    """
    ls ${vcfs.join(' ')} > list.txt
    SURVIVOR merge list.txt ${params.survivor_dist} ${params.survivor_min} 1 0 0 ${params.min_sv_size} ${meta.sample_id}.merged.raw.vcf
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > ${meta.sample_id}.merged.raw.vcf
    """
}

// ------------------------------------------------------------------ benchmark

// Intervals where both haplotypes of a fish resolve the reference (the truth
// windows with a copy number), merged: calls are scored only there.
process RESOLVED_BED {
    tag "${fish}"
    label 'process_low'
    container 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_2'
    publishDir path: { "${params.outdir}/truthset/${fish}" }, mode: params.publish_mode

    input:
    tuple val(fish), path(truth_windows)

    output:
    tuple val(fish), path("${fish}.${params.genome_assembly}.resolved.bed"), emit: bed

    script:
    """
    zcat ${truth_windows} | awk 'NR>1 && \$6!="NA"{print \$1"\\t"\$2"\\t"\$3}' | bedtools merge > ${fish}.${params.genome_assembly}.resolved.bed
    """

    stub:
    """
    touch ${fish}.${params.genome_assembly}.resolved.bed
    """
}

// truvari bench of one call set against one fish's truth, for one class of
// event (VCF_PREP's DEL or GAIN files; GAIN = DUP and INS, type ignored).
// Breakpoint distance is truvari_refdist for breakpoint callers and the bin
// size for CNVpytor.
process TRUVARI {
    tag "${meta.fish} ${meta.set} ${meta.caller} ${meta.cls}"
    label 'process_low'
    container 'quay.io/biocontainers/truvari:5.5.0--pyhdfd78af_1'
    publishDir path: { "${params.outdir}/validation/truvari/${meta.set}/${meta.fish}" }, mode: params.publish_mode,
               saveAs: { f -> f == 'out' ? "${meta.caller}.${meta.cls}" : null }

    input:
    tuple val(meta), path(truth, stageAs: 'truth/*'), path(truth_tbi, stageAs: 'truth/*'),
          path(calls, stageAs: 'calls/*'), path(calls_tbi, stageAs: 'calls/*'), path(bed)

    output:
    tuple val(meta), path("out"), emit: dir

    script:
    def refdist = meta.caller.startsWith('cnvpytor') ? (meta.caller.replaceAll(/\D/, '') as int) * 1000 : params.truvari_refdist
    def typeignore = meta.cls == 'GAIN' ? '--typeignore' : ''
    // SURVIVOR's merged VCF has one sample column per caller, and truvari
    // reads the first; it is ./. wherever that caller missed the event, so
    // `--no-ref a` would drop those calls (on CNVpytor's column, nearly all).
    // For merged calls only the truth's genotypes are filtered.
    def noref = meta.caller == 'merged' ? 'b' : 'a'
    """
    truvari bench -b ${truth} -c ${calls} --includebed ${bed} -o out \\
        --pctseq 0 --pctsize ${params.truvari_pctsize} --pctovl ${params.truvari_pctovl} --refdist ${refdist} --chunksize ${Math.max(refdist, 1000)} \\
        --sizemin ${params.min_sv_size} --sizefilt ${params.min_sv_size} --sizemax ${params.truvari_sizemax} \\
        --passonly --no-ref ${noref} ${typeignore}
    """

    stub:
    """
    mkdir out
    echo '{"TP-base": 0, "FN": 0, "FP": 0}' > out/summary.json
    """
}
