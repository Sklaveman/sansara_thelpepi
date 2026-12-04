#!/usr/bin/env bash
# velocyto per run, restricted to the cells in barcodes/<SRR>.tsv. Usage: [DRY_RUN=1] 05_velocyto.sh [SRR ...]
set -euo pipefail
source "$(dirname "$0")/config.sh"
accs=("$@"); [ ${#accs[@]} -gt 0 ] || while read -r x; do accs+=("$x"); done < "$RUNS"
mkdir -p "$LOOM"
for a in "${accs[@]}"; do
  run velocyto run -b "$BARCODES/$a.tsv" -o "$LOOM" -e "$a" -@ "$THREADS" \
      "$CR_OUT/$a/outs/possorted_genome_bam.bam" "$GTF"
done
