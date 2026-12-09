#!/usr/bin/env bash
# Do the reads carry adapters (is trimming needed)? Two quick checks on ONE finished library:
#  1. FastQC on the first N_SPOTS spots of the cDNA read (read from the .sra, no 118 GB FASTQ needed)
#  2. soft-clipping in the Cell Ranger BAM on a random SAMPLE fraction of aligned reads
# Usage: [DRY_RUN=1] [ONLY=fastqc|bam] [N_SPOTS=1000000] [SAMPLE=0.001] check_adapters.sh [SRR]
# Report (small, send it back): results/<SRR>/check_adapters_<SRR>.txt; FastQC html/zip: results/<SRR>/fastqc_<SRR>/
set -euo pipefail
ROOT="${ROOT:-$(cd "$(dirname "$0")/.." && pwd)}"
DATA_ROOT="${DATA_ROOT:-/projects/splicing/th_multiome_GSE282266}"   # same as data_root in config/config.yaml
FASTQ="${FASTQ:-$DATA_ROOT/fastq}"; CR_OUT="${CR_OUT:-$DATA_ROOT/cellranger}"; THREADS="${THREADS:-8}"; DRY_RUN="${DRY_RUN:-0}"
run() { if [ "$DRY_RUN" = 1 ]; then echo "+ $*"; else "$@"; fi; }   # DRY_RUN=1 prints commands instead of running them
_T0=$SECONDS; trap 'echo "[time] check_adapters.sh finished in $((SECONDS - _T0))s"' EXIT
srr="${1:-SRR31395150}"; N_SPOTS="${N_SPOTS:-1000000}"; SAMPLE="${SAMPLE:-0.001}"; ONLY="${ONLY:-}"
REPORT="$ROOT/results/$srr/check_adapters_$srr.txt"; FQC="$ROOT/results/$srr/fastqc_$srr"; TMP="$FASTQ/check_adapters/$srr"
mkdir -p "$ROOT/results/$srr"; exec > >(tee "$REPORT") 2>&1
echo "report: $REPORT   $(date)"

if [ "$ONLY" != bam ]; then
  echo "== 1. FastQC on the first $N_SPOTS spots of the cDNA read (_2, 90 bp)"
  sra="$FASTQ/$srr/$srr.sra"; [ -s "$sra" ] || sra="$srr"   # falls back to downloading the first spots by accession
  run mkdir -p "$FQC" "$TMP"
  run fastq-dump -X "$N_SPOTS" --split-files -O "$TMP" "$sra"
  run fastqc -t 2 --outdir "$FQC" "$TMP/${srr}_2.fastq"
  z="$FQC/${srr}_2_fastqc.zip"; d="${srr}_2_fastqc"
  echo "-- FastQC module verdicts (PASS/WARN/FAIL)"
  run bash -c "unzip -p '$z' $d/summary.txt"
  echo "-- adapter content: column names, then the last row = highest cumulative % of reads with each adapter"
  run bash -c "unzip -p '$z' $d/fastqc_data.txt | sed -n '/>>Adapter Content/,/>>END_MODULE/p' | grep -v '^>>' | sed -n '1p;\$p'"
  echo "-- overrepresented sequences (top rows)"
  run bash -c "unzip -p '$z' $d/fastqc_data.txt | sed -n '/>>Overrepresented/,/>>END_MODULE/p' | head -n 8"
  [ "$DRY_RUN" = 1 ] || rm -r "$TMP"
fi

if [ "$ONLY" != fastqc ]; then
  echo "== 2. soft-clipping in the Cell Ranger BAM (random $SAMPLE of aligned reads; reads the whole BAM, takes minutes)"
  bam="$CR_OUT/$srr/outs/per_sample_outs/$srr/sample_alignments.bam"
  # 3' end of a read = trailing clip on the forward strand, leading clip on the reverse strand; only forward reads give clipped sequences
  run bash -c "samtools view -@ '$THREADS' -F 0x904 -s '42${SAMPLE#0}' '$bam' | awk '
  { n++; flag=\$2; cig=\$6; seq=\$10; lead=0; trail=0
    if (match(cig,/^[0-9]+S/)) lead=substr(cig,1,RLENGTH-1)+0
    if (match(cig,/[0-9]+S\$/)) trail=substr(cig,RSTART,RLENGTH-1)+0
    if (flag%32>=16) { c3=lead; c5=trail } else { c3=trail; c5=lead }
    if (c3+c5>0) any++; if (c3>=10) a3++; if (c5>=10) a5++; clip+=c3+c5
    b = (c3==0)?\"0\":(c3<10)?\"1-9\":(c3<20)?\"10-19\":(c3<40)?\"20-39\":\"40+\"; bin[b]++
    if (\$5==255) uniq++
    if (flag%32<16 && trail>=12) kc[substr(seq,length(seq)-trail+1,12)]++
    for (i=12;i<=NF;i++) if (\$i ~ /^RE:A:/) re[substr(\$i,6)]++ }
  END { printf \"reads sampled: %d\\n\", n
    printf \"reads with any soft clip: %.1f%%; 3-prime clip >=10 bases: %.1f%%; 5-prime clip >=10 bases: %.1f%%\\n\", 100*any/n, 100*a3/n, 100*a5/n
    printf \"mean clipped bases per read: %.2f; MAPQ 255 (unique): %.1f%%\\n\", clip/n, 100*uniq/n
    printf \"3-prime clip length bins (reads):\"; for (b in bin) printf \" %s=%d\", b, bin[b]; printf \"\\n\"
    printf \"region (RE tag, E=exon N=intron I=intergenic):\"; for (r in re) printf \" %s=%.1f%%\", r, 100*re[r]/n; printf \"\\n\"
    print \"top first-12-bases of clipped 3-prime ends (forward reads): count, sequence\"
    for (k in kc) print kc[k], k | \"sort -nr | head -10\" }'"
  echo "Read it: a clipped-sequence list led by one sequence that looks like an adapter (e.g. AGATCGGAAGAG, CTGTCTCTTATA) means adapter read-through;"
  echo "poly-A (AAAAAAAAAAAA) or a 10x template-switch sequence at the clipped end is expected library chemistry, not a reason to trim."
  echo "No 3-prime clip >= 10 bases in more than a few % of reads, and FastQC adapter content ~0%, means no trimming is needed."
fi
echo "Send back: $REPORT"
