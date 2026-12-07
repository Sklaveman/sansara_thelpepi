#!/usr/bin/env bash
# velocyto per run, restricted to the cells in barcodes/<SRR>.tsv. Usage: [DRY_RUN=1] 05_velocyto.sh [SRR ...]
set -euo pipefail
source "$(dirname "$0")/config.sh"
accs=("$@"); [ ${#accs[@]} -gt 0 ] || while read -r x; do accs+=("$x"); done < "$RUNS"
mkdir -p "$LOOM"
for a in "${accs[@]}"; do
  skip_if_done "velocyto $a" "$LOOM/$a.loom" && continue
  # Cell Ranger >= 10/11 writes the BAM per sample; older versions write outs/possorted_genome_bam.bam
  bam="$CR_OUT/$a/outs/per_sample_outs/$a/sample_alignments.bam"
  [ -e "$bam" ] || [ "$DRY_RUN" = 1 ] || bam="$CR_OUT/$a/outs/possorted_genome_bam.bam"
  [ -e "$bam" ] || [ "$DRY_RUN" = 1 ] || { echo "no BAM found for $a under $CR_OUT/$a/outs" >&2; exit 1; }
  run velocyto run -b "$BARCODES/$a.tsv" -o "$LOOM" -e "$a" -@ "$THREADS" "$bam" "$GTF"
done
