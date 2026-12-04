#!/usr/bin/env bash
# Download RNA runs and write FASTQ. Usage: [DRY_RUN=1] 01_download.sh [SRR ...]  (default: all in rna_runs.txt)
set -euo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$FASTQ"
accs=("$@"); [ ${#accs[@]} -gt 0 ] || while read -r x; do accs+=("$x"); done < "$RUNS"
for a in "${accs[@]}"; do
  # --include-technical keeps the 28 bp barcode+UMI read; --split-files writes one file per read
  run prefetch "$a" -O "$FASTQ"
  run fasterq-dump "$FASTQ/$a" -O "$FASTQ/$a" --split-files --include-technical -e "$THREADS"
done
echo "check read lengths of each output file before mapping (expect 28 bp barcode read + 90 bp cDNA read)"
