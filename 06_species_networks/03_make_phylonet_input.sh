#!/usr/bin/env bash
# Build a PhyloNet InferNetwork_ML NEXUS file from the *.nwk gene trees in a directory.
# Usage: 03_make_phylonet_input.sh TREE_DIR RETICULATIONS OUTPUT.nex
set -euo pipefail
{
  printf '#NEXUS\n\nBEGIN TREES;\n'
  i=1
  for t in "$1"/*.nwk; do printf 'Tree gt%d = ' "$i"; cat "$t"; i=$((i+1)); done
  printf '\nEND;\n\nBEGIN PHYLONET;\nInferNetwork_ML (all) %d -bl;\nEND;\n' "$2"
} > "$3"
