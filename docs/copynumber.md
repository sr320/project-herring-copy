# Copy number from depth

`herring copynumber` turns the align workflow's mosdepth tracks into copy
number, per sample and per BioProject (PLAN.md 3.4). It is the depth tier only:
GC correction and BUSCO normalisation. The individual-tier callers (CNVpytor,
delly, manta, SURVIVOR) are still to come.

```bash
export HERRING_REFERENCE=/home/shared/8TB_HDD_03/$USER/herring/reference HERRING_RESULTS=/home/shared/8TB_HDD_03/$USER/herring/results
```

```bash
.venv/bin/herring copynumber --bioproject PRJNA1023520
```

It runs on the machine that holds `$HERRING_RESULTS/depth`, needs no container,
and takes about 20 s per sample. Samples already done are skipped unless
`--force`; the BioProject files are rewritten every time. Pacific samples aligned
to Kotzebue Sound: `--assembly GCA_056790095.1` (windows only; that bundle has no
genes).

## Method

For each MAPQ tier (0 and 20), separately:

1. **Mask.** A 1 kb window passes if it is full length, on a sequence of at
   least 5 Mb (the 26 chromosomes of Ch_v3.1), has at most 1 % N, and has mean
   genmap mappability (k = 100, e = 2) of at least 0.9. On Ch_v3.1, 430,035 of
   818,870 windows pass, and every passing window has mappability of at
   least 0.99, so the threshold is not a fine cut. Every window still gets a copy number,
   flagged with `pass`.
2. **GC correction, window GC.** Passing windows are binned by GC (1 % bins);
   each bin's factor is its median depth over the median of all passing windows.
3. **GC correction, regional GC.** The same, on the corrected depth, by the mean
   GC of the 101 windows centred on each window (0.5 % bins). Without this pass,
   CS7's copy number fell from 2.1 to 1.1 across regional GC 0.39–0.49 even
   after step 2; with it, the curve is flat in every truth-set fish.
4. **Normalisation.** Each BUSCO complete single-copy gene's mean corrected
   depth (passing windows whose midpoint is in the gene); the median across
   genes is copy number 2. Of 3,472 BUSCO genes, 1,737 have such a window.
5. **Genes.** mosdepth's mean depth per gene, corrected with the gene's own GC
   and the regional GC at its midpoint, on the same baseline. Genes are not
   masked: for collapsed multicopy families total depth is the answer (gene
   family tier).

## Outputs

```
copynumber/<BP>/<sample>/<sample>.<ACC>.w1000.q{0,20}.cn.bed.gz   chrom start end cn pass
copynumber/<BP>/<sample>/<sample>.<ACC>.genes.q{0,20}.cn.tsv.gz    gene_id chrom start end depth gc cn
copynumber/<BP>/<sample>/<sample>.<ACC>.cn_qc.json                 QC, both GC curves, parameters
copynumber/<BP>/<BP>.<ACC>.genes.q{0,20}.cn.tsv.gz                 gene x sample copy number
copynumber/<BP>/<BP>.<ACC>.cn_qc.tsv                               one row per sample and tier
```

QC columns: `genome_median_cn` is the median copy number of passing windows
(2 if the typical window is at BUSCO depth); `genome_cn_mad` is window-to-window
noise; `busco_cn_mad` and `busco_frac_cn_1.5_2.5` are the negative control of
PLAN.md 3.5 (BUSCO genes should sit at 2); `chrom_median_cn` is per chromosome.

## First results: the 12 truth-set fish (PRJNA1023520, 2026-11-30)

| | BS1–BS6 | CS2–CS10 |
|---|---|---|
| BUSCO baseline depth (q20) | 30.5–41.9× | 31.2–40.4× |
| Genome median copy number | 1.87–1.93 | 1.79–1.89 |
| BUSCO genes within 1.5–2.5 | 89–95 % | 81–95 % |

Two biases remain after both GC passes, and both are stronger in the CS fish:

- **Gene density.** Windows in gene-dense regions have more depth than
  gene-poor ones: copy number 1.95 vs 1.87 in BS1, 1.85 vs 1.62 in CS7 (top vs
  bottom fifth of 100 kb gene density). BUSCO genes sit in gene-dense regions,
  so the genome median falls below 2. This looks like a replication-timing or
  library effect, or reference bias in polymorphic intergenic sequence; the
  BUSCO baseline is still the right copy number 2 for genes.
- **Particular chromosomes.** NC_143677.1 (chromosome 24) is at 1.73 in BS1
  and 1.44 in CS7; NC_143669.1 and NC_143671.1 (16 and 18) are also low in both
  fish checked (BS1, CS7). Not explained by GC.

Until these are understood, compare samples at the same locus (population
tier) rather than reading absolute copy number off a single fish, and check
`genome_median_cn` and `busco_frac_cn_1.5_2.5` before using a sample. A
sample-specific large-scale correction (for example against gene density, or
a panel of normals) is the likely next step; the downsampling experiment
(Phase 2) will show whether it is needed.
