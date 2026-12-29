#!/usr/bin/env bash
# Build all grouped SIF images from the .def files in this directory.
# Requirements: Apptainer on PATH and network access to pull base images
# (Docker Hub) and packages (conda-forge/bioconda).
# Run as root, or as a regular user with fakeroot set up (the newuidmap
# helper from the uidmap package plus a mapping in /etc/subuid).
# Usage: ./build.sh [output_dir]   (default: script directory)
set -euo pipefail
cd "$(dirname "$0")"
OUT="${1:-.}"
mkdir -p "$OUT"
command -v apptainer >/dev/null || { echo "apptainer not found on PATH" >&2; exit 1; }

# Root builds use real privileges; unprivileged builds need fakeroot.
FAKEROOT=()
if [ "$(id -u)" -ne 0 ]; then
  command -v newuidmap >/dev/null || {
    echo "newuidmap not found: install the uidmap package, or run as root" >&2
    exit 1
  }
  FAKEROOT=(--fakeroot)
fi

for def in align bbtools spades blast diamond genomad report; do
  echo "=== building $def.sif ==="
  apptainer build "${FAKEROOT[@]}" "$OUT/$def.sif" "$def.def"
done
(cd "$OUT" && sha256sum ./*.sif > SHA256SUMS)
echo "Done. Images in $OUT:"
ls -lh "$OUT"/*.sif
