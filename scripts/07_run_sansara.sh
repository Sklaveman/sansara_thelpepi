#!/usr/bin/env bash
# Run SANSARA on one contrast folder made by 06.
# Usage: [DRY_RUN=1] [SANSARA_DIR=...] 07_run_sansara.sh <contrast_dir> [loom_file] [extra SANSARA flags...]
# loom_file is taken only if the 2nd argument does not start with "-" (default $LOOM/merged.loom).
# Extra flags go last, so they override the defaults below, e.g. --n-top-genes 3000 --n-pcs 20
set -euo pipefail
source "$(dirname "$0")/config.sh"
d="${1:?contrast dir}"; shift
loom="$LOOM/merged.loom"
if [ $# -gt 0 ] && [[ "$1" != -* ]]; then loom="$1"; shift; fi
: "${SANSARA_DIR:=$ROOT/../SANSARA}"
# prefix/postfix are passed explicitly (empty): 06 already names cells <SRR>_<BC>-1 in both loom and metadata
run python "$SANSARA_DIR/pipeline/SANSARA_pipeline.py" --loom-file "$loom" -wd "$d" \
    --gene-names-file gene_names.csv --barcode-prefix "" --barcode-postfix "" "$@"
