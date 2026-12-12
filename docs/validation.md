# Validation: truth set, downsampling, callers, evaluation

Phase 2 (PLAN.md 3.5) measures how well short-read copy number and SV calls
recover events that haplotype-resolved assemblies show directly, at full depth
and downsampled to 15x, 5x and 2x. The result is the size and depth
thresholds used everywhere else. It runs on raven (PLAN.md 6), with the same
profiles and `HERRING_*` variables as [workflows.md](workflows.md).

## The truth set

`data/truthset.yaml` lists the fish: 14 with two contig-level haplotype
assemblies each (28 assemblies, GCA_0463342xx–8xx). The plan said 16; NCBI
has 14. Twelve of them have Illumina reads in PRJNA1023520 (BS1–6, CS2, CS4,
CS5, CS7, CS8, CS10), and those twelve are the ones scored. NSSH2 and NSSH10
have assemblies only. BS5's second haplotype is named "BS15hap2" at NCBI.

## Running it

| Step | Command | Writes |
|---|---|---|
| 1. Fetch the assemblies | `herring fetch-truthset` | `$HERRING_REFERENCE/truthset/<ACC>/`, `truthset.tsv` (MD5-verified against NCBI) |
| 2. Match fish to reads | `herring validation-sheet --samplesheet samplesheets/PRJNA1023520.tsv` | `samplesheets/validation.tsv` (fish, biosample, illumina, sample_id, hap1, hap2) |
| 3. Align the haplotypes | `nextflow run workflows/truthset -profile raven` | `$HERRING_RESULTS/truthset/<fish>/` |
| 4. Truth copy number | `herring truthset-cn` | `truthset/<fish>/<fish>.<ACC>.w1000.truth_cn.tsv.gz`, `genes.truth_cn.tsv.gz`, `truth_qc.json`; `truthset/truthset.<ACC>.truth_qc.tsv` |
| 5. Downsample | `nextflow run workflows/downsample -profile raven` | `alignments/PRJNA1023520-ds{15,5,2}x/`, `depth/…` |
| 6. Copy number at each depth | `herring copynumber --bioproject PRJNA1023520-ds15x` (and ds5x, ds2x) | `copynumber/PRJNA1023520-ds<D>x/` |
| 7. Call SVs | `nextflow run workflows/callers -profile raven` | `calls/<set>/<sample>/` |
| 8. Benchmark the calls | `nextflow run workflows/benchmark -profile raven` | `validation/truvari/<set>/<fish>/<caller>.<DEL\|GAIN>/` |
| 9. Evaluate | `herring validate` | `validation/{depth_tier,genes,calls,thresholds}.tsv`, `validation.json` |
| 10. Upload | `rsync` to gannet | `truthset/`, `calls/`, `validation/`, the ds alignments and copy number |

Steps 1–2 run once; `--plan` on `fetch-truthset` shows what it would download.
On raven, run each workflow in tmux with `nice -n 10`. Every workflow takes
`--fish` (a comma-separated subset), and `-resume` is safe.

## What each step does

**truthset.** Each haplotype is aligned to Ch_v3.1 with `minimap2 -x asm5`.
`bedtools bamtobed` gives two tracks per haplotype:

- **Blocks:** the whole alignment records, i.e. the reference the haplotype spans.
- **Aligned:** the same records split at deletions, i.e. where the haplotype has sequence.

`svim-asm diploid` calls SVs (≥ 50 bp) from the two haplotypes together.
Separately, every 1 kb reference window (N fraction ≤ 0.5) and every gene is
mapped back to each haplotype with all secondary hits (`-N 50`).

**truthset-cn.** For each haplotype:

- **Resolved:** a window is resolved if it lies inside a block. Blocks need
  MAPQ ≥ 5. Two blocks of one contig, on the same strand, less than 10 kb apart
  are joined: that gap is a deletion in the haplotype.
- **Copies:** a window's copies are the loci it aligns to.
  - A locus is the set of hits on one sequence and strand along one alignment
    diagonal. Pieces split at indels or introns stay one locus; tandem copies
    don't.
  - A locus counts if its hits cover at least half the window (genes: 80%) at
    ≥ 95% identity. Identity is measured over the shorter of the two spans, so
    indels don't count against it.
- **Unknown (NA):**
  - More than 50 hits: a repeat that minimap2 truncated.
  - No copies, but the haplotype has aligned sequence over at least half the
    window: minimap2 couldn't place the query, usually a repeat it can't seed.
  - Genes under 1 kb (tRNAs and similar), which are too short to align as queries.
- **Redundant contigs:** a contig counts for nothing if at least 80% of the
  reference it spans is already covered by longer contigs of the same
  haplotype. These are leftover haplotigs, duplicate pieces of one haplotype
  that the assembler didn't purge. Counted, they look like extra copies.
  Before this rule, 97% of the extra copies in BS1 sat on such contigs
  (median 43 kb in hap1, 74 kb in hap2), and depth saw almost none of them
  (median depth copy number 1.90). The rule sets aside 13–34 Mb per fish in
  hap1 and 6.5–22 Mb in hap2. The 50-hit limit still counts every hit.

No copies over sequence the haplotype lacks is a deletion (0). Truth copy
number is hap1 + hap2 where both haplotypes are known; elsewhere it is NA and
the window isn't scored.

On the 14 fish:

- 71–77% of windows are known in both haplotypes.
- Of those, 87–88% are at copy number 2. Most of the rest are dispersed repeats
  at 3 or more copies.
- About 22,000 genes per fish are known, 90% of them at copy number 2.

**downsample.** Each truth-set fish's CRAM is subsampled with `samtools view
-s` (seed 42) to 15x, 5x and 2x of its median window depth. Each depth is
published as a pseudo-BioProject (`PRJNA1023520-ds5x`), so `herring
copynumber` and the callers treat it like any other BioProject. Output is CRAM
3.0, which Manta can read. A fish already at or below a target depth is kept whole
at that depth (fraction 1 in its `downsample.json`).

**callers.** At full depth and at each downsampled depth:

- CNVpytor at 1 kb and 10 kb bins (read depth).
- delly (`delly sr`, split reads and pairs).
- Manta (diploid SVs, PASS only).
- SURVIVOR merges delly, Manta and CNVpytor 10 kb into a `merged` set (breakpoints within 1 kb, at least 2 callers).

Every VCF is normalised the same way (`assets/sv_normalise.awk`):

- Types are DEL, DUP and INS; `DUP:TANDEM` and the like become DUP.
- SVLEN is signed, and END is filled in.
- Calls are kept only on chromosome-scale sequences and only if PASS.
- Sites-only VCFs (CNVpytor) get a sample column, genotyped 0/1.

**benchmark.** `truvari bench` scores each caller against svim-asm's calls
for the same fish, restricted to the reference both haplotypes resolve. Two
classes:

- **DEL:** losses.
- **GAIN:** duplications and insertions, scored together with `--typeignore`.
  Assemblies report a tandem duplication as an insertion of the extra copy, a
  point event, while read-based callers report a DUP spanning the copy, and
  the two never overlap. So in GAIN files every DUP is recast as an insertion
  of its length at its start (`ORIGTYPE=DUP`), and GAIN calls match by start
  position and size.

Matching uses no sequence similarity (`--pctseq 0`), size and overlap ≥ 50%,
and breakpoints within 1 kb, or within one bin for CNVpytor.

**validate.** Two tiers:

- **Depth tier:** `herring copynumber`'s window calls at each depth against
  truth copy number. A window counts as changed if it differs from 2 by ≥ 0.5.
  Windows are scored alone and in blocks of 10 and 100 (1, 10, 100 kb), per
  fish and pooled over all fish (`POOL12`). Genes are scored the same way.
- **Calls tier:** truvari's matches, binned by event size (50 bp–1 kb,
  1–10 kb, 10–100 kb, ≥ 100 kb) for each caller and depth.

`thresholds.tsv` gives, for each depth and caller, the smallest size bin from
which every larger bin with truth events reaches recall and precision ≥ 0.8.
For the depth tier the criteria are sensitivity ≥ 0.8 and false positive rate
≤ 0.05. These thresholds are the ones PLAN.md 3.4 uses.

A block size or bin counts only if it has at least 20 truth-altered blocks
(summed over fish for the individual tier) or 20 truth events (`min_truth`).
Otherwise it reads "too few truth blocks" or "too few truth events".
`n_truth` gives the count behind each pass.

## Results (PRJNA1023520, 12 fish, 2026-12-12)

**No size or depth meets the targets.** `thresholds.tsv` has no pass for
either tier: "none tested" for every individual-tier and caller row, and "too
few truth blocks" for every pool row. The pool reaches sensitivity 1.0 at
10 kb, but on only 2 truth-altered blocks.

**Depth tier, individual fish (mean of 12, MAPQ 0).**

| Depth | 1 kb sensitivity (gain / loss) | 1 kb FPR | 1 kb precision | 10 kb sensitivity | 10 kb FPR | Genes sensitivity / FPR / precision |
|---|---|---|---|---|---|---|
| full (28–40x) | 0.30 (0.15 / 0.59) | 0.16 | 0.035 | 0.11 | 0.027 | 0.37 / 0.08 / 0.26 |
| 15x | 0.30 (0.16 / 0.59) | 0.21 | 0.027 | 0.11 | 0.030 | 0.37 / 0.09 / 0.25 |
| 5x | 0.33 (0.19 / 0.59) | 0.34 | 0.017 | 0.11 | 0.048 | 0.38 / 0.12 / 0.20 |
| 2x | 0.36 (0.24 / 0.58) | 0.50 | 0.013 | 0.15 | 0.098 | 0.39 / 0.19 / 0.14 |

- About 2% of scored 1 kb windows are truth-altered: 83,084 across the 12
  fish, against 6–7 million at copy number 2.
- Even a low FPR therefore gives low precision. At 1 kb and full depth, about
  1 in 30 windows called altered is altered in the truth.
- Sensitivity rises slightly as depth falls only because noisier estimates
  cross the 0.5 cutoff more often. The FPR rises much faster.
- No 100 kb block is truth-altered, so 100 kb isn't scored.
- Losses are found about four times as often as gains.
- Pooled over the 12 fish at 1 kb: sensitivity 0.45 with FPR 0.08 at full
  depth, and 0.43 with 0.13 at 2x.

**Calls tier (recall / precision, summed over fish).**

| Caller, DEL | full | 15x | 5x | 2x |
|---|---|---|---|---|
| Manta, all sizes | 0.33 / 0.66 | 0.19 / 0.71 | 0.03 / 0.78 | 0.00 / 0.71 |
| Manta, 1–10 kb | 0.52 / 0.67 | 0.43 / 0.73 | 0.12 / 0.81 | 0.00 / 0.63 |
| delly, all sizes | 0.24 / 0.70 | 0.18 / 0.74 | 0.06 / 0.78 | 0.01 / 0.80 |
| delly, 1–10 kb | 0.66 / 0.52 | 0.58 / 0.59 | 0.35 / 0.71 | 0.10 / 0.77 |
| merged, all sizes | 0.18 / 0.77 | 0.12 / 0.81 | 0.02 / 0.85 | 0.00 / 0.81 |

- Truth events are mostly small: 557,000 of 585,000 deletions and 635,000 of
  710,000 gains are 50 bp–1 kb.
- 10–100 kb has 440 deletions and 2,531 gains. There are no deletions of
  100 kb or more, and only 14 gains.
- Gains (DUP or INS) are rarely recovered by any caller at any depth: recall
  ≤ 0.14, mostly Manta insertions under 1 kb.
- CNVpytor recalls almost nothing at either bin size. Its best is 11% of
  10–100 kb deletions at full depth, with precision 0.12.

**What this means for phases 3–4.**

- Deletions of 1–10 kb at 15x or more are the events read calls recover best:
  about half of them, at precision 0.6–0.7.
- Below 5x, read-based calls recover almost nothing.
- Per-window depth copy number in single fish is too noisy at 1 kb to call
  events. At 10 kb it is cleaner (FPR ≤ 0.05 down to 5x) but recovers only
  about a tenth of the truth, and there are few events of that size to test.
- Copy number is therefore best used where noise averages out: means over
  genes, larger regions or populations, rather than single-fish calls.
- One caveat: the truth comes from minimap2 placements of 1 kb windows. It
  counts dispersed repeat copies that depth may not separate, so some of the
  shortfall may lie in the truth, not the reads.

## Testing

`tests/test_truthset.py` and `tests/test_validate.py` cover the Python steps.
The fixtures (`tests/fixtures/make_workflow_fixtures.py`) add two fish: F1,
and F2, whose second haplotype carries a 4 kb tandem duplication of chr1
10–14 kb. CI stub-runs all four workflows (`.github/workflows/nextflow.yml`).

With real tools on the fixtures:

- The truth set gives F2 copy number 3 over that duplication.
- delly calls it as a DUP, which scores as a true positive at full depth and 15x.
- Manta finds it but flags it `NoPairSupport`, so the PASS filter drops it.
- CNVpytor has too few bins on the tiny fixture chromosomes to call it.

The stock truvari container needs AVX2. It crashes under Docker's amd64
emulation on Apple Silicon, but runs on raven.
