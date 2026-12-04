#!/usr/bin/env bash
# Gene (gCF) and site (sCF) concordance factors on a reference species tree.
# Usage: 01_concordance_factors.sh REF_TREE GENE_TREES ALIGNMENT_DIR PREFIX [SCF_QUARTETS]
set -euo pipefail
iqtree -t "$1" --gcf "$2" -p "$3" --scf "${5:-100}" --prefix "$4" -T "${THREADS:-10}"
