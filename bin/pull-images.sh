#!/usr/bin/env bash
# Pull every container image the workflows use, one at a time, into the
# Singularity/Apptainer cache directory Nextflow reads (docs/workflows.md).
#
# Why: when a run starts, Nextflow pulls several images at once, and parallel
# pulls can collide in Singularity's blob cache ("conveyor failed to get: no
# descriptor found"). That broke the first reference run on raven, 2026-11-28.
# Serial pulls through a private blob cache avoid it. Images already present
# are skipped, so run it after any change to a `container` line.
#
#   bin/pull-images.sh            # raven: Singularity, the raven profile's cache
#   bin/pull-images.sh klone      # klone: Apptainer, the klone profile's cache
set -euo pipefail

profile=${1:-raven}
repo=$(cd "$(dirname "$0")/.." && pwd)
case $profile in
  raven) engine=singularity
         cache=${HERRING_SINGULARITY_CACHEDIR:-/home/shared/16TB_HDD_01/$USER/herring/singularity-cache} ;;
  klone) engine=apptainer
         cache=${HERRING_APPTAINER_CACHEDIR:-/gscratch/srlab/$USER/herring/apptainer-cache} ;;
  *) echo "usage: $0 [raven|klone]" >&2; exit 2 ;;
esac
command -v "$engine" >/dev/null || { echo "$engine not found" >&2; exit 1; }

blobs="$cache/.oci-blobs"          # private blob cache, not ~/.singularity/cache
mkdir -p "$cache" "$blobs"
export SINGULARITY_CACHEDIR="$blobs" APPTAINER_CACHEDIR="$blobs"

images=$(grep -ho "container '[^']*'" "$repo"/modules/*.nf "$repo"/workflows/*/main.nf 2>/dev/null \
         | sed "s/container '\(.*\)'/\1/" | sort -u)
failed=0
for img in $images; do
  name="$(echo "$img" | tr '/:' '--').img"     # Nextflow's file name for docker://<img>
  if [ -s "$cache/$name" ]; then
    echo "have   $img"
    continue
  fi
  echo "pull   $img"
  if "$engine" -s pull "$cache/$name.part" "docker://$img"; then
    mv "$cache/$name.part" "$cache/$name"
  else
    rm -f "$cache/$name.part"
    echo "FAILED $img" >&2
    failed=1
  fi
done
exit $failed
