# Reference and alignment workflows

Two Nextflow workflows take the mirrored reads to depth tracks for copy
number estimation (PLAN.md 3.3–3.4). Profiles and conventions follow
project-white-whale: `desktop`, `raven` and `klone`, containers for every
tool, and no machine path in any config (each machine sets `HERRING_*`
variables instead; see `config/base.config`).

| Step | Command | Writes |
|---|---|---|
| 1. Fetch a reference | `herring fetch-reference` | `<bundle>/genomic.fna`, `genomic.gtf`, `chrom.sizes`, `features/genes.bed`, `features/exons.bed`, `gene_info.tsv`, `reference_provenance.json` |
| 2. Build its index and masks | `nextflow run workflows/reference` | `<bundle>/genomic.fna.fai`, `bwamem2/`, `masks/mappability_k100_e2.bedgraph.gz`, `masks/busco_single_copy.bed`, `windows/windows_1000.tsv.gz`, `reference_workflow.json` |
| 3. Choose runs | `herring samplesheet --accession <BIOPROJECT>` | `samplesheets/<BIOPROJECT>.tsv` |
| 4. Align and compute depth | `nextflow run workflows/align` | `$HERRING_RESULTS/alignments/`, `depth/`, `runs/` |
| 5. Copy number | `herring copynumber --bioproject <BIOPROJECT>` ([copynumber.md](copynumber.md)) | `$HERRING_RESULTS/copynumber/` |
| 6. Upload | `rsync` to gannet | `reference/`, `alignments/`, `depth/`, `copynumber/` on gannet |

`<bundle>` is `$HERRING_REFERENCE/<ACCESSION>`. There are two assemblies,
registered in `data/reference/genome_assemblies.yaml`:

- **Ch_v3.1** (`GCF_040183275.1`, RefSeq annotation `RS_2026_11`): the default. Every sample is aligned to it.
- **Clupal_KotzSound** (`GCA_056790095.1`): Pacific, unannotated, so its bundle has no gene tracks. Pacific samples are also aligned to it (`--genome_assembly GCA_056790095.1`).

## What each step does

**fetch-reference** downloads the genome, and the GTF where there is one,
from NCBI's genomes FTP. It checks both against NCBI's `md5checksums.txt`,
then derives the gene BEDs. `reference_provenance.json` records every source
and checksum. `herring fetch-reference --check` re-verifies a bundle, and
`--plan` shows what would be fetched without downloading.

**workflows/reference** builds into the bundle. Each step is stored, so a
re-run only builds what is missing.

- `samtools faidx`.
- bwa-mem2 index. `genome.sha256` records which FASTA it was built from, and the align workflow refuses an index that doesn't match.
- genmap mappability, with k = 100 and up to 2 mismatches.
- One row per 1 kb window: GC fraction (of A/C/G/T bases), N fraction and mean mappability. These are the GC covariate and the mappability mask.
- BUSCO `actinopterygii_odb10` in genome mode. Its complete single-copy genes are the copy-number-2 baseline for normalisation, and the negative control in PLAN.md 3.5.

**samplesheet** reads ENA's run report, which says which runs belong to the
same fish. It filters runs as the mirror does, and keeps a run only when
every one of its files is in the gannet ledger with ENA's current MD5. The
sheet records the ledger's MD5 of the gannet copy.

**workflows/align**, per run, then per sample:

1. **fastp** checks each FASTQ against the ledger MD5 (a bad transfer fails here), trims adapters, and splits the reads into chunks of `chunk_reads` (20 M reads or pairs). On klone that keeps every task inside the 4.5 h checkpoint window. Each fastp thread writes its own chunk files, so the thread count is set per run from the sample sheet's `read_count`: the fewest chunks of at most 20 M, with as many threads (up to `fastp_cpus`, 8) as give that count, and the task reserves only those CPUs. A 3.9 M pair run is one chunk on one thread, a 104 M run six chunks on six threads. Without a read count, fastp uses 8 threads, and every run gives at least 8 chunks.
2. **bwa-mem2 mem** aligns each chunk, with one read group per run, then `samtools fixmate -m` and sort.
3. **samtools merge** combines all chunks of all runs of a sample, then **markdup** marks duplicates without removing them, and the result is written as CRAM against the bundle's genome.
4. **samtools stats** and **flagstat** give mapping rate, insert size, duplication and a GC-depth table.
5. **mosdepth** runs at MAPQ ≥ 0 and MAPQ ≥ 20, in 1 kb windows (the same windows as the reference table) and per gene. It excludes duplicate, secondary, QC-fail and unmapped reads, and counts overlapping mates once.
6. **run_manifest.json** records tool versions, parameters, the commit and a copy of the sample sheet.

Outputs follow gannet's layout, so step 5 is a straight copy:

```
alignments/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.cram(.crai)
alignments/<BIOPROJECT>/<sample>/qc/  <run>.fastp.json, <sample>.<ASSEMBLY>.markdup.txt, .stats.txt, .flagstat.txt
depth/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.w1000.q{0,20}.regions.bed.gz, .genes.q{0,20}.regions.bed.gz
runs/<run name>/run_manifest.json, samplesheet.tsv
```

FASTQ is read from `HERRING_FASTQ_SOURCE`. By default that's gannet over HTTPS
(`.../raw`), and Nextflow stages each file into the work directory. Set it to
a local directory if the reads are already on the machine.

## On raven

Once, in the repo checkout (the same `.venv` as the mirror):

```bash
git pull && .venv/bin/pip install -e .
```

```bash
nextflow -version
```

Nextflow must be 24.10 or later. Containers run with the system Singularity
(`/usr/bin/singularity`), as in white-whale.

Pull the container images before the first run, and again after any change
to a `container` line:

```bash
bin/pull-images.sh
```

When Nextflow pulls several images at once, the pulls can collide in
Singularity's blob cache, failing with "conveyor failed to get: no descriptor
found". That broke the first reference run on raven on 2026-11-28. The script
pulls one image at a time, through a private blob cache, into the directory
the raven profile reads, and skips images already there. On klone, run
`bin/pull-images.sh klone`, which uses Apptainer and the klone cache.

In every shell that runs these steps (tmux included), put kept data on the
bulk disk:

```bash
export HERRING_REFERENCE=/home/shared/8TB_HDD_03/$USER/herring/reference HERRING_RESULTS=/home/shared/8TB_HDD_03/$USER/herring/results
```

### 1–2. References (a few hours, mostly BUSCO)

```bash
.venv/bin/herring fetch-reference
```

```bash
.venv/bin/herring fetch-reference --assembly Clupal_KotzSound
```

Then in tmux, since it runs for hours:

```bash
nextflow run workflows/reference -profile raven
```

```bash
nextflow run workflows/reference -profile raven --genome_assembly GCA_056790095.1
```

Upload both bundles. The `.gz` originals are kept so `--check` and re-runs
work:

```bash
rsync -av $HERRING_REFERENCE/ sr320@gannet.fish.washington.edu:/volume1/v1_web/project-herring-copy/reference/
```

### 3–4. Align the truth-set fish first

PRJNA1023520 is complete on gannet: 12 fish, about 100 M pairs each, 215 GB.

```bash
.venv/bin/herring samplesheet --accession PRJNA1023520
```

```bash
nextflow run workflows/align -profile raven --samplesheet samplesheets/PRJNA1023520.tsv
```

Add `-resume` after any interruption. Use `--limit 2` on `samplesheet` for a
first small test, and `--genome_assembly GCA_056790095.1` to align Pacific
samples to the Kotzebue Sound assembly.

**Disk.** The work directory is on the NVMe RAID0
(`/home/shared/16TB_HDD_01/$USER/herring/work`), which the nightly mirrors also
use. A batch needs roughly 2.5 times its FASTQ size there: the staged FASTQ,
the trimmed chunks and the chunk BAMs. Check `df -h /home/shared/16TB_HDD_01`
before a large batch.

**CPU.** At most two alignment tasks run at once, out of the 32 CPUs the
profile allows. Each takes 13 CPUs, so a sample's merge (6 CPUs) can run
beside them. Lower `HERRING_MAX_CPUS` if raven is busy; the alignment tasks
shrink with it (below 22, one alignment task runs beside a merge).

### 5. Copy number

See [copynumber.md](copynumber.md):

```bash
.venv/bin/herring copynumber --bioproject PRJNA1023520
```

### 6. Upload and clear

```bash
rsync -av $HERRING_RESULTS/alignments $HERRING_RESULTS/depth $HERRING_RESULTS/copynumber $HERRING_RESULTS/runs sr320@gannet.fish.washington.edu:/volume1/v1_web/project-herring-copy/
```

Once that has finished cleanly, remove the work directory for that batch
(`rm -rf /home/shared/16TB_HDD_01/$USER/herring/work`), and anything in
`$HERRING_RESULTS` you don't need locally.

## On klone

The same commands with `-profile klone`, after `bin/pull-images.sh klone`. As in white-whale:

- Tasks go to `ckpt-all` with account `srlab`, are capped at 4.5 h and retried six times.
- The head job runs on a non-preemptible partition.
- Work and caches are on `/gscratch/srlab`.
- fastp, bwa-mem2 and markdup use the node's `/scr`.

Klone reads gannet over HTTPS without a key. Uploading results needs one
(`~/.ssh/klone_to_gannet`, which also reads gannet over SSH).

### A BioProject batch on klone

Two batch scripts in `bin/klone/` run a whole BioProject unattended. Everything
lives under `/gscratch/srlab/$USER/herring` (`$HERRING_KLONE`): `reference/`,
`raw/`, `samplesheets/`, `work/`, `results/`, `logs/` and the image cache. The
repo checkout is `/gscratch/srlab/$USER/github/project-herring-copy`, not
the home directory, which is nearly full. Nextflow and Java come from the
`whale` conda environment.

1. Split the sample sheet into batches small enough that a batch's work
   directory fits the lab fileset's free space (about 220 fish at ~2x), and put
   them at `$HERRING_KLONE/samplesheets/<BIOPROJECT>-b<N>.tsv`. Leave out fish
   already aligned.
2. From the checkout, `sbatch --export=ALL,BIOPROJECT=<BP>,NBATCH=<N> bin/klone/stage.sbatch`.
   It copies both reference bundles and `raw/<BP>/` from gannet with rsync,
   pulls the images, checks that every FASTQ in the sheets is there, and
   submits batch 1.
3. `bin/klone/align.sbatch` aligns a batch to Ch_v3.1 and then to the
   Kotzebue Sound assembly (`ASSEMBLIES` to change that), clears each work
   directory after a clean run, uploads `alignments/`, `depth/` and `runs/` to
   gannet, and submits the next batch. If a run fails it stops and keeps
   the work directory; resubmit the same `sbatch` line to resume.

Head jobs run on `compute` (account `coenv`); tasks go to `ckpt-all`. Logs,
traces and reports are in `$HERRING_KLONE/logs`. The staged FASTQ stays until
you remove it (`rm -r $HERRING_KLONE/raw/<BP>` once every batch is on gannet).

## Testing

```bash
python tests/fixtures/make_workflow_fixtures.py
```

This writes a tiny simulated genome and four runs under `results/test/`. One
sample carries an extra copy of a 4 kb segment and should show about 1.5×
depth there.

```bash
nextflow run workflows/reference -profile test -stub && nextflow run workflows/align -profile test -stub
```

The stub runs check the DAG; CI runs them on every push
(`.github/workflows/nextflow.yml`). With Docker, `-profile test,docker` runs
every real tool except BUSCO. Run the reference workflow before align.
