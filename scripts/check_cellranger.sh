#!/usr/bin/env bash
# Pre-flight check on the SERVER before the real run: does the installed Cell Ranger accept the reference,
# do the SRA FASTQs have the barcode read, and does the chemistry setting work?
# Downloads only the first MAX_SPOTS spots of one run and maps them with scripts/03_cellranger.sh.
# Usage: [DRY_RUN=1] CR_REF=/path/to/reference [MAX_SPOTS=5000000] [START_STEP=5] check_cellranger.sh [SRR]
# START_STEP=5 skips the download and the Cell Ranger run (steps 2-4) and reuses data/{fastq,cellranger}/check
# from an earlier run, e.g. after fixing the velocyto install; the report is then appended to, not overwritten.
set -euo pipefail
source "$(dirname "$0")/config.sh"
srr="${1:-SRR31395150}"; MAX_SPOTS="${MAX_SPOTS:-5000000}"; START_STEP="${START_STEP:-1}"
FASTQ_CHECK="$FASTQ/check"; CR_CHECK="$CR_OUT/check"
# everything printed below is also saved here: this one small file is what to send back
REPORT="$ROOT/results/check_cellranger_$srr.txt"; CR_LOG="$ROOT/results/check_cellranger_${srr}_cellranger.log"
mkdir -p "$ROOT/results"; if [ "$START_STEP" -gt 1 ]; then exec > >(tee -a "$REPORT") 2>&1; else exec > >(tee "$REPORT") 2>&1; fi
echo "report: $REPORT   $(date)"

echo "== 1. software and hardware"
run cellranger --version
run bash -c "grep -m1 -o -w avx2 /proc/cpuinfo || echo 'NO avx2 flag (Cell Ranger 11 needs it)'"
run bash -c "cellranger count --help | grep -E -- '--(create-bam|include-introns|chemistry|transcriptome|localmem)'"
echo "reference: $CR_REF"; run bash -c "cat '$CR_REF/reference.json' && ls '$CR_REF' '$CR_REF/genes' '$CR_REF/star' | head -30"

if [ "$START_STEP" -le 4 ]; then
echo "== 2. first $MAX_SPOTS spots of $srr (not the whole run)"
mkdir -p "$FASTQ_CHECK"
# fastq-dump keeps technical reads by default (it only has --skip-technical); fasterq-dump in 01_download.sh needs --include-technical
run fastq-dump -X "$MAX_SPOTS" --split-files -O "$FASTQ_CHECK/$srr" "$srr"

echo "== 3. read lengths (expect 28 bp barcode+UMI read and 90 bp cDNA read; which file is which?)"
run bash -c "for f in '$FASTQ_CHECK/$srr'/*.fastq; do echo \$f; head -n 400000 \$f | awk 'NR%4==2{print length(\$0)}' | sort -n | uniq -c | sort -k1,1nr | head -3; done"

echo "== 4. cellranger count on the subset (same script and flags as the real run)"
# the long Cell Ranger output goes to its own log; only the tail is kept in the report
if ! (FASTQ="$FASTQ_CHECK" CR_OUT="$CR_CHECK" run "$(dirname "$0")/03_cellranger.sh" "$srr") > "$CR_LOG" 2>&1; then
  echo "cellranger FAILED, last 40 lines of $CR_LOG:"; tail -n 40 "$CR_LOG"; exit 1
fi
echo "cellranger finished, last lines of $CR_LOG:"; tail -n 8 "$CR_LOG"
else echo "(steps 2-4 skipped, START_STEP=$START_STEP)"; fi

echo "== 5. result (Cell Ranger >= 10 writes per_sample_outs/<SRR>/...)"
sample="$CR_CHECK/$srr/outs/per_sample_outs/$srr"
run bash -c "ls '$CR_CHECK/$srr/outs' && cat '$sample/metrics_summary.csv'"
run bash -c "ls -la '$sample' | head -30"

echo "== 6. BAM tags and velocyto on the subset BAM (needs data/metadata/library_map.csv and the GTF)"
bam="$sample/sample_alignments.bam"
run bash -c "samtools view '$bam' | head -n 100000 | awk '{for(i=12;i<=NF;i++){t=substr(\$i,1,2); n[t]++}} END{print \"reads sampled: \" NR; print \"CB:\" n[\"CB\"] \" UB:\" n[\"UB\"] \" NH:\" n[\"NH\"]}'"
run python "$(dirname "$0")/04_barcodes.py" --out "$BARCODES"
LOOM="$LOOM/check" CR_OUT="$CR_CHECK" run "$(dirname "$0")/05_velocyto.sh" "$srr"
run python -W ignore -c "
import loompy
with loompy.connect('$LOOM/check/$srr.loom') as d:
    print('loom', d.shape, 'cells; first ids', list(d.ca.CellID[:2]), 'layers', list(d.layers.keys()))
    print('spliced', float(d.layers['spliced'][:, :].sum()), 'unspliced', float(d.layers['unspliced'][:, :].sum()))"
echo "Send back: $REPORT"
echo "Pass = CB/UB/NH counts are about the reads sampled, the loom has cells with spliced and unspliced counts, and ids look like <SRR>:<BARCODE>x."
echo "Pass (step 4) = Cell Ranger got through alignment with this reference. A later 'too few cells' message on a subset is fine."
