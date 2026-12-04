#!/usr/bin/env bash
# ML gene trees with IQ-TREE 2; resumable (skips alignments that already have a treefile).
# Usage (inside the alignment directory): 01_gene_trees.sh
# Environment: THREADS, JOBS, OPTS
# Model-set sensitivity run: OPTS="-m MFP+LM -bb 1000 -alrt 1000 -bnni -seed 12345"
set -euo pipefail
THREADS="${THREADS:-2}"
JOBS="${JOBS:-16}"
export THREADS
export OPTS="${OPTS:--m MFP -bb 1000 -alrt 1000 -bnni -seed 12345}"

run_one() { iqtree2 -s "$1" -st DNA -nt "$THREADS" $OPTS; }
export -f run_one

shopt -s nullglob
pending=()
for aln in *.trimmed.fasta; do [[ -s "$aln.treefile" ]] || pending+=("$aln"); done
[[ ${#pending[@]} -gt 0 ]] || { echo "Nothing to do."; exit 0; }
printf '%s\n' "${pending[@]}" | parallel --eta --joblog iqtree_parallel.log -j "$JOBS" run_one
