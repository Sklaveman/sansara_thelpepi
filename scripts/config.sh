# Shared settings for the shell stages. Override any of them from the environment.
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
META="${META:-$ROOT/data/metadata}"
RUNS="${RUNS:-$META/rna_runs.txt}"             # written by 00_select_runs.py
FASTQ="${FASTQ:-$ROOT/data/fastq}"
CR_OUT="${CR_OUT:-$ROOT/data/cellranger}"      # one dir per SRR; BAMs here are never deleted
BARCODES="${BARCODES:-$ROOT/data/barcodes}"    # written by 04_barcodes.py
LOOM="${LOOM:-$ROOT/data/loom}"
THREADS="${THREADS:-8}"
CR_REF="${CR_REF:-/projects/cdr3_common/reference/single_cell/human_GRCh38_ver_2020-A}"                           # path to refdata-gex-GRCh38-* (required on the server)
GTF="${GTF:-$CR_REF/genes/genes.gtf}"
CHEMISTRY="${CHEMISTRY:-ARC-v1}"               # shortcut: unverified for plain `cellranger count`, check 10x docs
FORCE="${FORCE:-0}"                            # FORCE=1 redoes stages whose output already exists (otherwise they are skipped)
DRY_RUN="${DRY_RUN:-0}"                        # DRY_RUN=1 prints commands instead of running them

# skip_if_done <label> <file...>: true (and says so) when every file exists and is non-empty, unless FORCE=1
skip_if_done() { local l="$1" f; shift; [ "$FORCE" = 1 ] && return 1; for f in "$@"; do [ -s "$f" ] || return 1; done; echo "skip $l: output exists (FORCE=1 to redo)"; }

# run "$@" or just print it when DRY_RUN=1
run() { if [ "$DRY_RUN" = 1 ]; then echo "+ $*"; else "$@"; fi; }
