#!/usr/bin/env bash
# PhyKIT polytomy test, one hypothesis per line of the group file.
# Usage: 04_polytomy_test.sh TREE_LIST HYPOTHESES OUTPUT
set -euo pipefail
tmp="$(mktemp)"; trap 'rm -f "$tmp"' EXIT
: > "$3"
while IFS= read -r line || [[ -n "$line" ]]; do
  [[ -z "$line" || "$line" == \#* ]] && continue
  echo "$line" > "$tmp"
  echo ">>> Hypothesis: ${line%%[[:space:]]*}" >> "$3"
  phykit ptt -t "$1" -g "$tmp" >> "$3"
done < "$2"
