#!/usr/bin/env bash
# Single-sample verification run of the RVS pipeline on CHPC.
# Detached (nohup+setsid): survives SSH disconnect / tmux trouble.
# Usage: ./run_test.sh [suffix]        (default suffix: verify-fastp-fix)
# Env overrides: DB, SIFS, OUT, SAMPLESHEET, APPTAINER_MODULE
set -euo pipefail
cd "$(dirname "$0")"

module load "${APPTAINER_MODULE:-apptainer}"
command -v sprocket >/dev/null || { echo "sprocket not on PATH" >&2; exit 1; }
command -v apptainer >/dev/null || { echo "apptainer not on PATH after module load" >&2; exit 1; }

DB="${DB:-/scratch/general/vast/abudge/rvs_data/databases}"
SIFS="${SIFS:-/scratch/general/vast/abudge/rvs_data/sifs}"
OUT="${OUT:-/scratch/general/vast/abudge/rvs_data/output}"
SAMPLESHEET="${SAMPLESHEET:-test.tsv}"
SUFFIX="${1:-verify-fastp-fix}"
LOG="$HOME/rvs-${SUFFIX}.log"

[ -r "$SAMPLESHEET" ] || { echo "samplesheet not found: $SAMPLESHEET" >&2; exit 1; }
[ -d "$DB" ] || { echo "DB dir not found: $DB" >&2; exit 1; }
[ -w "$OUT" ] || { echo "OUT not writable (RO mount?): $OUT" >&2; exit 1; }

nohup setsid sprocket -c sprocket.slurm.toml run rvs.wdl -t rvs \
  -o "$OUT" \
  --show-task-stderr --suffix "$SUFFIX" \
  samplesheet="$SAMPLESHEET" \
  rrna_ref="$DB/smr/smr_v6.0.2_fast_db.fasta" \
  genomad_db="$DB/genomad_db" \
  viroid_db="$DB/viroid/viroid_db" \
  diamond_db="$DB/rvdb/U-RVDBv32.0-prot_unique.dmnd" \
  uniref50_db="$DB/uniref/uniref50.dmnd" \
  complete_genomes_db="$DB/complete_genome/c_rvdb_v32.1_complete_genomes" \
  complete_genomes_fasta="$DB/complete_genome/c_rvdb_v32.1_complete_genomes.fna" \
  rvdb_prot_fasta="$DB/rvdb/U-RVDBv32.0-prot_unique.fasta" \
  uniref50_fasta="$DB/uniref/uniref50.fasta.gz" \
  host_type=plant \
  sif_dir="$SIFS" \
  > "$LOG" 2>&1 < /dev/null &

echo "sprocket pid $! — log: $LOG"
echo "watch: tail -f $LOG   |   check: pgrep -af sprocket"
