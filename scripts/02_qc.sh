#!/usr/bin/env bash
# FastQC + MultiQC on the FASTQ. Usage: [DRY_RUN=1] 02_qc.sh
set -euo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$ROOT/results/qc"
# shellcheck disable=SC2046
run fastqc -t "$THREADS" -o "$ROOT/results/qc" $(find "$FASTQ" -name '*.fastq*' 2>/dev/null || true)
run multiqc "$ROOT/results/qc" -o "$ROOT/results/qc"
