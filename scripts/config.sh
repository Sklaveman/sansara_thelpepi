# Shared settings for the shell stages. Override any of them from the environment.
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
META="${META:-$ROOT/data/metadata}"
RUNS="${RUNS:-$META/rna_runs.txt}"             # written by 00_select_runs.py
# heavy data (SRA, FASTQ, Cell Ranger, looms) lives on the big project disk; reports, logs and SANSARA results stay in $ROOT
DATA_ROOT="${DATA_ROOT:-/projects/splicing/th_multiome_GSE282266}"
FASTQ="${FASTQ:-$DATA_ROOT/fastq}"
CR_OUT="${CR_OUT:-$DATA_ROOT/cellranger}"      # one dir per SRR; BAMs here are never deleted
BARCODES="${BARCODES:-$ROOT/data/barcodes}"    # written by 04_barcodes.py
LOOM="${LOOM:-$DATA_ROOT/loom}"
THREADS="${THREADS:-8}"
CR_REF="${CR_REF:-/projects/cdr3_common/reference/single_cell/human_GRCh38_ver_2020-A}"                           # path to refdata-gex-GRCh38-* (required on the server)
GTF="${GTF:-$CR_REF/genes/genes.gtf}"
CHEMISTRY="${CHEMISTRY:-ARC-v1}"               # shortcut: unverified for plain `cellranger count`, check 10x docs
FORCE="${FORCE:-0}"                            # FORCE=1 redoes stages whose output already exists (otherwise they are skipped)
CLEAN_FASTQ="${CLEAN_FASTQ:-1}"                # CLEAN_FASTQ=1: 03 deletes raw FASTQ after gzipping and gzipped FASTQ after Cell Ranger (the .sra stays)
DRY_RUN="${DRY_RUN:-0}"                        # DRY_RUN=1 prints commands instead of running them

# skip_if_done <label> <file...>: true (and says so) when every file exists and is non-empty, unless FORCE=1
skip_if_done() { local l="$1" f; shift; [ "$FORCE" = 1 ] && return 1; for f in "$@"; do [ -s "$f" ] || return 1; done; echo "skip $l: output exists (FORCE=1 to redo)"; }

# run "$@" or just print it when DRY_RUN=1
run() { if [ "$DRY_RUN" = 1 ]; then echo "+ $*"; else "$@"; fi; }

# every shell stage that sources this file prints its wall-clock time and exit code when it ends
_T0=$SECONDS
_report_time() { local rc=$?; local t=$((SECONDS - _T0)); printf '[time] %s finished in %dh %02dm %02ds (exit %d)\n' "$(basename "$0")" $((t/3600)) $((t%3600/60)) $((t%60)) "$rc"; }
trap _report_time EXIT
