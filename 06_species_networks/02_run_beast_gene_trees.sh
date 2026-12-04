#!/usr/bin/env bash
# Run BEAST 2, summarise with TreeAnnotator (10% burn-in) and convert to Newick; resumable.
# Usage: 02_run_beast_gene_trees.sh XML_DIR [JOBS]   (beast, treeannotator, R+ape on PATH)
set -euo pipefail
cd "$1"
for x in *.xml; do [[ -f "${x%.xml}.trees" ]] || echo "$x"; done | parallel -j "${2:-16}" beast -overwrite {}
for t in *.trees; do [[ -f "${t%.trees}.tre" ]] || echo "$t"; done | parallel -j "${2:-16}" treeannotator -burnin 10 {} {.}.tre
for t in *.tre; do
  Rscript -e 'a <- commandArgs(TRUE); ape::write.tree(ape::read.nexus(a[1]), a[2])' "$t" "${t%.tre}.nwk"
done
