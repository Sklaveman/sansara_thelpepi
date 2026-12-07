#!/usr/bin/env bash
# Download RNA runs and write FASTQ; runs whose FASTQ exist are skipped (FORCE=1 redoes). Usage: [DRY_RUN=1] 01_download.sh [SRR ...]  (default: all in rna_runs.txt)
set -euo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$FASTQ"
accs=("$@"); [ ${#accs[@]} -gt 0 ] || while read -r x; do accs+=("$x"); done < "$RUNS"
for a in "${accs[@]}"; do
  skip_if_done "download $a" "$FASTQ/$a/${a}_1.fastq" "$FASTQ/$a/${a}_2.fastq" && continue
  skip_if_done "download $a (gzipped FASTQ already made)" "$FASTQ/$a/cr/${a}_S1_L001_R1_001.fastq.gz" "$FASTQ/$a/cr/${a}_S1_L001_R2_001.fastq.gz" && continue
  # --include-technical keeps the 28 bp barcode+UMI read; --split-files writes one file per read
  run prefetch "$a" -O "$FASTQ"
  # -t: fasterq-dump temp files default to the current directory and need several times the FASTQ size; keep them on the big disk
  run mkdir -p "$FASTQ/tmp"
  run fasterq-dump "$FASTQ/$a" -O "$FASTQ/$a" -t "$FASTQ/tmp" --split-files --include-technical -e "$THREADS"
done
echo "check read lengths of each output file before mapping (expect 28 bp barcode read + 90 bp cDNA read)"
