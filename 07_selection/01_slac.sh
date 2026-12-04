#!/usr/bin/env bash
# HyPhy SLAC per locus. Run where OGx.contree sits next to alignment OGx.
set -euo pipefail
mkdir -p slac_results/json slac_results/logs
ls OG*.contree | parallel -j "${JOBS:-24}" --joblog slac_results/parallel.log \
  'hyphy slac --alignment {.} --tree {} --output slac_results/json/{/.}_slac.json > slac_results/logs/{/.}.log 2>&1'
