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
`bedtools bamtobed` gives the blocks of reference each haplotype resolves (MAPQ
≥ 5, blocks of one contig less than 1 Mb apart bridged). `svim-asm diploid`
calls SVs (≥ 50 bp) from the two haplotypes together. Separately, every 1 kb
reference window (N fraction ≤ 0.5) and every gene is mapped back to each
haplotype with all secondary hits (`-N 50`).

**truthset-cn.** A window's copies in a haplotype are its hits with query
coverage ≥ 0.9 (genes ≥ 0.8) and identity ≥ 0.95, with hits less than 500 bp
apart counted once. Truth copy number is hap1 + hap2, and only where both
haplotypes resolve that window; elsewhere it is NA and the window is not scored.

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
