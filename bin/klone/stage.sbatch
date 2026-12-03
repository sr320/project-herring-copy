#!/bin/bash
# Stage one BioProject on klone, then submit its first align batch
# (docs/workflows.md, "On klone"). Copies the reference bundles and the
# BioProject's mirrored FASTQ from gannet over SSH (key ~/.ssh/klone_to_gannet),
# pulls the container images one at a time, and submits bin/klone/align.sbatch
# with BATCH=1. Resumable: rsync skips what is already here, and the job
# resubmits itself up to 5 times if a step fails.
#
#   sbatch --export=ALL,BIOPROJECT=PRJNA972458,NBATCH=4 bin/klone/stage.sbatch
#
# Run from the repo checkout on /gscratch/srlab. The sample sheets
# $HERRING_KLONE/samplesheets/<BIOPROJECT>-b<N>.tsv must be there first.
#SBATCH --job-name=herring-stage
#SBATCH --account=coenv
#SBATCH --partition=compute
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=/gscratch/srlab/%u/herring/logs/%x-%j.log
set -uo pipefail
: "${BIOPROJECT:?set BIOPROJECT}" "${NBATCH:?set NBATCH}"
ATTEMPT=${ATTEMPT:-1}
L=${HERRING_KLONE:-/gscratch/srlab/$USER/herring}
G=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-herring-copy
SSH="ssh -i $HOME/.ssh/klone_to_gannet -o BatchMode=yes"
export PATH=/gscratch/srlab/$USER/miniforge3/envs/whale/bin:$PATH   # nextflow, java
export HERRING_APPTAINER_CACHEDIR=$L/apptainer-cache
mkdir -p "$L"/{reference,raw,results,work,logs,tmp} "$HERRING_APPTAINER_CACHEDIR"
echo "== stage $BIOPROJECT attempt $ATTEMPT on $(hostname) at $(date)"

ok=1
: > "$L/logs/stage-$BIOPROJECT-missing.txt"
rsync -a --partial -e "$SSH" "$G/reference/" "$L/reference/" || ok=0
rsync -a --partial -e "$SSH" "$G/raw/$BIOPROJECT/" "$L/raw/$BIOPROJECT/" || ok=0
bin/pull-images.sh klone || ok=0

# Every FASTQ named in the batch sheets must be here (fastp checks its MD5).
for b in $(seq 1 "$NBATCH"); do
  sheet=$L/samplesheets/$BIOPROJECT-b$b.tsv
  [ -s "$sheet" ] || { echo "missing $sheet"; ok=0; continue; }
  tail -n +2 "$sheet" | cut -f6,7 | tr '\t' '\n' | grep . | while read -r f; do
    [ -s "$L/raw/$BIOPROJECT/$f" ] || echo "missing FASTQ $f"
  done | tee -a "$L/logs/stage-$BIOPROJECT-missing.txt" | grep -q . && ok=0
done
echo "reads on klone: $(du -sh "$L/raw/$BIOPROJECT" | cut -f1)"

if [ $ok = 1 ]; then
  echo STAGE_OK
  sbatch --export=ALL,BIOPROJECT="$BIOPROJECT",NBATCH="$NBATCH",BATCH=1 bin/klone/align.sbatch
elif [ "$ATTEMPT" -lt 5 ]; then
  echo "incomplete; resubmitting"
  sbatch --export=ALL,BIOPROJECT="$BIOPROJECT",NBATCH="$NBATCH",ATTEMPT=$((ATTEMPT + 1)) bin/klone/stage.sbatch
else
  echo STAGE_GAVE_UP
  exit 1
fi
