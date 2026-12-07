#!/usr/bin/env bash
# cellranger count per run. BAMs (outs/per_sample_outs/<SRR>/sample_alignments.bam in Cell Ranger 11) stay unfiltered. Usage: [DRY_RUN=1] CR_REF=... 03_cellranger.sh [SRR ...]
# Nuclei data (GEO) and authors used cellranger-arc 2.0.2, which counts intronic reads, hence --include-introns=true
# (flag exists in cellranger >= 7, check on install).
# Cell Ranger expects <sample>_S1_L001_R{1,2}_001.fastq.gz; fasterq-dump names are <SRR>_1/_2 (check _3 if technical reads were split out).
set -euo pipefail
source "$(dirname "$0")/config.sh"
[ "$DRY_RUN" = 1 ] || [ -n "$CR_REF" ] || { echo "set CR_REF to the refdata-gex-GRCh38 dir" >&2; exit 1; }
accs=("$@"); [ ${#accs[@]} -gt 0 ] || while read -r x; do accs+=("$x"); done < "$RUNS"
mkdir -p "$CR_OUT"; cd "$CR_OUT"
for a in "${accs[@]}"; do
  s="$CR_OUT/$a/outs/per_sample_outs/$a"   # Cell Ranger 11 layout; older versions: $CR_OUT/$a/outs/possorted_genome_bam.bam
  skip_if_done "cellranger $a" "$s/sample_alignments.bam" "$s/metrics_summary.csv" && continue
  skip_if_done "cellranger $a (old layout)" "$CR_OUT/$a/outs/possorted_genome_bam.bam" && continue
  d="$FASTQ/$a/cr"
  run mkdir -p "$d"
  # CLEAN_FASTQ=1: delete each raw FASTQ as soon as its gzip copy is written (halves the peak disk use); the .sra is kept
  z=gzip; command -v pigz >/dev/null && z="pigz -p $THREADS"
  for r in 1 2; do
    run bash -c "$z -c '$FASTQ/$a/${a}_$r.fastq' > '$d/${a}_S1_L001_R${r}_001.fastq.gz' && { [ '$CLEAN_FASTQ' != 1 ] || rm '$FASTQ/$a/${a}_$r.fastq'; }"
  done
  run cellranger count --id="$a" --sample="$a" --fastqs="$d" --transcriptome="$CR_REF" \
      --chemistry="$CHEMISTRY" --localcores="$THREADS" --create-bam=true --include-introns=true
  # CLEAN_FASTQ=1: the gzipped FASTQ are not needed once the BAM exists
  [ "$CLEAN_FASTQ" != 1 ] || [ "$DRY_RUN" = 1 ] || [ ! -s "$s/sample_alignments.bam" ] || rm -r "$d"
done
