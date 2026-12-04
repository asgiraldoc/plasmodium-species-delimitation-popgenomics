#!/usr/bin/env bash
# mPTP MCMC on each gene tree, with --minbr estimated from the matching alignment.
# Usage: run_mptp.sh multi|single TREE_DIR OUTPUT_DIR [JOBS]
# For tree X.contree the alignment X must be in TREE_DIR.
set -euo pipefail
export MODE="$1" OUT="$3"
JOBS="${4:-30}"
export ITER=50000000 BURNIN=5000000 SAMPLE=10000 SEED=420
export OUTGROUP="${OUTGROUP:-}"   # optional; the outgroup is cropped when set
mkdir -p "$OUT"

run_one() {
  local tree="$1" aln="${1%.contree}" base raw minbr
  base="$(basename "$aln")"
  [[ -f "$aln" ]] || { echo "Alignment not found: $aln" >&2; return 0; }
  raw="$(mptp --minbr_auto "$aln" --tree_file "$tree" --output_file /dev/null 2>&1 || true)"
  # first number on the "minimum branch" line
  minbr="$(awk 'tolower($0) ~ /minimum branch/ {for(i=1;i<=NF;i++) if($i ~ /^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/){print $i; exit}}' <<<"$raw")"
  [[ -n "$minbr" ]] || { echo "No minbr for $base" >&2; return 0; }
  # subtract 1e-4 without reaching zero
  minbr="$(awk -v x="$minbr" 'BEGIN{v=x-0.0001; if(v<=0) v=x; printf "%.10g", v}')"
  local extra=()
  [[ -z "$OUTGROUP" ]] || extra=(--outgroup "$OUTGROUP" --outgroup_crop)
  mptp "--$MODE" "${extra[@]}" --minbr "$minbr" --mcmc "$ITER" --mcmc_burnin "$BURNIN" \
       --mcmc_sample "$SAMPLE" --mcmc_log --seed "$SEED" \
       --tree_file "$tree" --output_file "$OUT/$base"
}
export -f run_one
find "$2" -maxdepth 1 -name '*.contree' | sort | parallel -j "$JOBS" run_one
