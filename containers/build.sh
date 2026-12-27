#!/usr/bin/env bash
# Build all grouped SIF images from the .def files in this directory.
# Run on a login/data-transfer node with Apptainer available (and network
# access to Docker Hub/conda-forge), NOT on compute nodes.
# Usage: ./build.sh [output_dir]   (default: script directory)
# NOTE: --fakeroot builds need the `newuidmap` helper (uidmap package).
# On this dev machine it is missing, so builds must run on the HPC
# login/transfer node (module apptainer environment) instead.
set -euo pipefail
cd "$(dirname "$0")"
OUT="${1:-.}"
mkdir -p "$OUT"
command -v apptainer >/dev/null || { echo "apptainer not found on PATH" >&2; exit 1; }
for def in align bbtools spades blast diamond genomad report; do
  echo "=== building $def.sif ==="
  apptainer build --fakeroot "$OUT/$def.sif" "$def.def"
done
(cd "$OUT" && sha256sum ./*.sif > SHA256SUMS)
echo "Done. Images in $OUT:"
ls -lh "$OUT"/*.sif
