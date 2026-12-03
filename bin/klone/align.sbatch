#!/bin/bash
# Nextflow head job for one batch of a BioProject on klone (docs/workflows.md,
# "On klone"). Submitted by bin/klone/stage.sbatch, then by itself for each
# following batch. Aligns the batch to every assembly in ASSEMBLIES in turn
# (tasks on ckpt-all, -profile klone), and after each assembly succeeds clears
# that batch's work directory. When all assemblies are done it uploads
# alignments/, depth/ and runs/ to gannet and submits BATCH+1.
#
# On a failure it stops, keeping the work directory: resubmit the same command
# and -resume picks up where it left off.
#
#   sbatch --export=ALL,BIOPROJECT=PRJNA972458,NBATCH=4,BATCH=2 bin/klone/align.sbatch
#SBATCH --job-name=herring-align
#SBATCH --account=coenv
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=3-00:00:00
#SBATCH --output=/gscratch/srlab/%u/herring/logs/%x-%j.log
set -uo pipefail
: "${BIOPROJECT:?set BIOPROJECT}" "${NBATCH:?set NBATCH}" "${BATCH:?set BATCH}"
ASSEMBLIES=${ASSEMBLIES:-GCF_040183275.1 GCA_056790095.1}   # Ch_v3.1, then Kotzebue Sound (Pacific)
L=${HERRING_KLONE:-/gscratch/srlab/$USER/herring}
G=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-herring-copy
SSH="ssh -i $HOME/.ssh/klone_to_gannet -o BatchMode=yes"
export PATH=/gscratch/srlab/$USER/miniforge3/envs/whale/bin:$PATH   # nextflow, java
unset TMPDIR
export NXF_HOME=$L/nxf-home NXF_TEMP=$L/tmp NXF_OPTS='-Xms1g -Xmx6g'
export HERRING_REFERENCE=$L/reference HERRING_FASTQ_SOURCE=$L/raw HERRING_RESULTS=$L/results
export HERRING_APPTAINER_CACHEDIR=$L/apptainer-cache HERRING_SLURM_ACCOUNT=srlab
sheet=$L/samplesheets/$BIOPROJECT-b$BATCH.tsv
tag=$BIOPROJECT-b$BATCH
echo "== $tag ($(($(wc -l < "$sheet") - 1)) runs) on $(hostname) at $(date); commit $(git rev-parse --short HEAD)"

for asm in $ASSEMBLIES; do
  export HERRING_WORKDIR=$L/work/$tag-$asm
  echo "== $asm start $(date)"
  nextflow run workflows/align -profile klone -resume -ansi-log false \
    --samplesheet "$sheet" --genome_assembly "$asm" \
    -with-trace "$L/logs/$tag-$asm-trace.tsv" -with-report "$L/logs/$tag-$asm-report.html"
  rc=$?
  echo "== $asm nextflow exit $rc at $(date)"
  [ $rc = 0 ] || { echo "ALIGN_FAILED $tag $asm; resubmit to resume"; exit $rc; }
  rm -rf "$HERRING_WORKDIR"
done

rsync -a -e "$SSH" "$L/results/alignments" "$L/results/depth" "$L/results/runs" "$G/" \
  || { echo "UPLOAD_FAILED $tag; results are in $L/results"; exit 1; }
echo "UPLOAD_OK $tag at $(date)"

if [ "$BATCH" -lt "$NBATCH" ]; then
  sbatch --export=ALL,BIOPROJECT="$BIOPROJECT",NBATCH="$NBATCH",BATCH=$((BATCH + 1)) bin/klone/align.sbatch
else
  echo "ALL_BATCHES_DONE $BIOPROJECT"
fi
